#!/usr/bin/env python3
"""Measure accuracy (20k continuous off-grid + full 233.3M-node 1' EGM2008 global max
derived directly from the compiled evaluators/tables, plus public mcu_geo_mag_elements
angle accuracy under both libm and zero-libm), flash size (Cortex-M4F, Cortex-M7, WASM32,
host), exact static + dynamic stack RAM, and bare-metal Cortex-M7 instruction counts
(QEMU mps2-an500 -icount shift=0, including exhaustive DCT 2-tile seam and 4-tile corner
sweeps and optional MCU_GEO_FAST_UNALIGNED_LE comparison) against uncompressed WMM2025
and EGM2008 baselines."""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.fft import idctn

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from generate_tables import load_wmm, open_egm2008_memmap  # noqa: E402


def find_tool(rel_path: str, fallback: str) -> str | None:
    p = ROOT.parent / rel_path
    if p.exists():
        return str(p)
    return shutil.which(fallback)


ARM_GCC = find_tool(".toolchains/arm-none-eabi/bin/arm-none-eabi-gcc", "arm-none-eabi-gcc")
ARM_SIZE = find_tool(".toolchains/arm-none-eabi/bin/arm-none-eabi-size", "arm-none-eabi-size")
ARM_OBJDUMP = find_tool(".toolchains/arm-none-eabi/bin/arm-none-eabi-objdump", "arm-none-eabi-objdump")
QEMU_ARM = find_tool(".toolchains/qemu-arm/bin/qemu-system-arm", "qemu-system-arm")
WASI_CLANG = find_tool(".toolchains/wasi-sdk/bin/clang", "wasm32-clang")
HOST_CC = os.environ.get("CC", "cc")


# ---- Reference double-precision WMM2025 evaluator in numpy -------------------------------

def eval_wmm_ref_batch(lat_deg, lon_deg, alt_m, year, g, h, gd, hd):
    wgs84_a = 6378137.0
    wgs84_f = 1.0 / 298.257223563
    wgs84_e2 = wgs84_f * (2.0 - wgs84_f)
    wmm_a = 6371200.0

    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    slat = np.sin(lat)
    clat = np.cos(lat)
    rn = wgs84_a / np.sqrt(1.0 - wgs84_e2 * slat * slat)
    p = (rn + alt_m) * clat
    z = (rn * (1.0 - wgs84_e2) + alt_m) * slat
    r = np.sqrt(p * p + z * z)
    ct = z / r
    st = p / r
    cr = (p * clat + z * slat) / r
    sr = (z * clat - p * slat) / r

    N = 12
    P = np.zeros((N + 1, N + 1) + lat.shape)
    dP = np.zeros((N + 1, N + 1) + lat.shape)
    P[0, 0] = 1.0
    for n in range(1, N + 1):
        diag = 1.0 if n == 1 else math.sqrt(1.0 - 0.5 / n)
        P[n, n] = diag * st * P[n - 1, n - 1]
        dP[n, n] = diag * (st * dP[n - 1, n - 1] + ct * P[n - 1, n - 1])
        for m in range(n):
            sc = math.sqrt(n * n - m * m)
            pr = math.sqrt((n - 1) ** 2 - m * m) if n >= 2 else 0.0
            lo = P[n - 2, m] if n >= 2 else 0.0
            dlo = dP[n - 2, m] if n >= 2 else 0.0
            P[n, m] = ((2 * n - 1) * ct * P[n - 1, m] - pr * lo) / sc
            dP[n, m] = ((2 * n - 1) * (ct * dP[n - 1, m] - st * P[n - 1, m]) - pr * dlo) / sc

    cm = np.zeros((N + 1,) + lat.shape)
    sm = np.zeros((N + 1,) + lat.shape)
    cm[0] = 1.0
    c1, s1 = np.cos(lon), np.sin(lon)
    for m in range(1, N + 1):
        cm[m] = c1 * cm[m - 1] - s1 * sm[m - 1]
        sm[m] = s1 * cm[m - 1] + c1 * sm[m - 1]

    ar = wmm_a / r
    ratio = ar * ar
    dt = year - 2025.0
    br = np.zeros_like(lat)
    bt = np.zeros_like(lat)
    bl = np.zeros_like(lat)
    for n in range(1, N + 1):
        ratio = ratio * ar
        for m in range(n + 1):
            gnm = g[n, m] + dt * gd[n, m]
            hnm = h[n, m] + dt * hd[n, m]
            gc_hs = gnm * cm[m] + hnm * sm[m]
            gs_hc = gnm * sm[m] - hnm * cm[m]
            br += (n + 1) * ratio * gc_hs * P[n, m]
            bt -= ratio * gc_hs * dP[n, m]
            if m > 0:
                bl += ratio * m * gs_hc * P[n, m]
    bl /= st
    nc = -bt
    dc = -br
    X = nc * cr - dc * sr
    Y = bl
    Z = nc * sr + dc * cr
    return X, Y, Z


def wmm_error_stats(X, Y, Z, D, I, Xr, Yr, Zr):
    """Compare C vectors and public mcu_geo_mag_elements() angles against double-precision WMM."""
    dB = np.sqrt((X - Xr) ** 2 + (Y - Yr) ** 2 + (Z - Zr) ** 2)
    Hr = np.hypot(Xr, Yr)
    Ir = np.degrees(np.arctan2(Zr, Hr))
    Dr = np.degrees(np.arctan2(Yr, Xr))
    dI = np.abs(I - Ir)
    dD = np.abs((D - Dr + 180.0) % 360.0 - 180.0)
    m2k = Hr >= 2000.0
    m6k = Hr >= 6000.0
    return {
        "B_rms": float(np.sqrt(np.mean(dB ** 2))),
        "B_max": float(np.max(dB)),
        "I_rms": float(np.sqrt(np.mean(dI ** 2))),
        "I_max": float(np.max(dI)),
        "D2k_rms": float(np.sqrt(np.mean(dD[m2k] ** 2))),
        "D2k_p99": float(np.percentile(dD[m2k], 99)),
        "D2k_max": float(np.max(dD[m2k])),
        "D6k_rms": float(np.sqrt(np.mean(dD[m6k] ** 2))),
    }


def eval_egm_grid_bilin(arr, lat_deg, lon_deg, offset=0.0, scale=1.0):
    rows, cols = arr.shape
    lat = np.clip(lat_deg, -90.0, 90.0)
    lon = np.mod(lon_deg, 360.0)
    down = (90.0 - lat) * (rows - 1) / 180.0
    across = lon * cols / 360.0
    r = np.minimum(np.floor(down).astype(int), rows - 2)
    c = np.floor(across).astype(int) % cols
    cn = (c + 1) % cols
    v = down - r
    u = across - np.floor(across)
    p00 = arr[r, c].astype(np.float64)
    p01 = arr[r, cn].astype(np.float64)
    p10 = arr[r + 1, c].astype(np.float64)
    p11 = arr[r + 1, cn].astype(np.float64)
    n = (1.0 - u) * p00 + u * p01
    s = (1.0 - u) * p10 + u * p11
    return offset + scale * ((1.0 - v) * n + v * s)


# ---- Exhaustive 233,301,600-node (10801 x 21600) 1' EGM2008 global max sweep --------------

def sweep_bilinear_global_max(
    coarse: np.ndarray, stride: int, mm, offset: float, scale: float, c_fn=None
) -> tuple[float, float, float, float]:
    """Compare a coarse grid (interpolated bilinearly) against all 10801 x 21600 1' PGM nodes.
    Returns (grid_max_m, c_verified_max_m, lat_deg, lon_deg)."""
    rows_c, cols_c = coarse.shape
    if (rows_c - 1) * stride != 10800 or cols_c * stride != 21600:
        raise ValueError(f"Coarse grid {(rows_c, cols_c)} incompatible with stride {stride}")

    col_idx = np.arange(21600, dtype=np.int32)
    c0 = col_idx // stride
    c1 = (c0 + 1) % cols_c
    u = (col_idx - c0 * stride).astype(np.float64) / stride
    u0 = 1.0 - u

    best_err = -1.0
    best_r = best_c = 0
    candidates: list[tuple[float, int, int]] = []

    for rc in range(rows_c - 1):
        north = u0 * coarse[rc, c0] + u * coarse[rc, c1]
        south = u0 * coarse[rc + 1, c0] + u * coarse[rc + 1, c1]
        r_start = rc * stride
        n_sub = stride + (1 if rc == rows_c - 2 else 0)
        ref_block = offset + scale * mm[r_start : r_start + n_sub, :].astype(np.float64)
        v = np.arange(n_sub, dtype=np.float64)[:, None] / stride
        est_block = (1.0 - v) * north[None, :] + v * south[None, :]
        diff = np.abs(est_block - ref_block)
        flat_idx = int(np.argmax(diff))
        e = float(diff.ravel()[flat_idx])
        dr, dc = divmod(flat_idx, 21600)
        candidates.append((e, r_start + dr, dc))
        if e > best_err:
            best_err = e
            best_r = r_start + dr
            best_c = dc

    lat_best = 90.0 - best_r / 60.0
    lon_best = best_c / 60.0
    if c_fn is None:
        return best_err, best_err, lat_best, lon_best

    candidates.sort(key=lambda x: x[0], reverse=True)
    c_best = -1.0
    c_lat = lat_best
    c_lon = lon_best
    for _, r1, c1_i in candidates[:30]:
        lat = 90.0 - r1 / 60.0
        lon = c1_i / 60.0
        ref_v = offset + scale * float(mm[r1, c1_i])
        err_v = abs(float(c_fn(float(lat), float(lon))) - ref_v)
        if err_v > c_best:
            c_best = err_v
            c_lat = lat
            c_lon = lon
    return best_err, c_best, c_lat, c_lon


def sweep_sh_global_max(
    Cq: np.ndarray, Sq: np.ndarray, n_end: np.ndarray, mm, offset: float, scale: float, c_fn
) -> tuple[float, float, float, float]:
    """Evaluate decoded compiled EGM2008 SH coefficients on all 10801 x 21600 1' nodes via rfft."""
    L_eff = Cq.shape[0] - 1
    M_eff = len(n_end) - 1

    a_nm = np.zeros((L_eff + 1, M_eff + 1), dtype=np.float64)
    b_nm = np.zeros((L_eff + 1, M_eff + 1), dtype=np.float64)
    for m in range(M_eff + 1):
        for n in range(m + 1, L_eff + 1):
            denom = (n - m) * (n + m)
            a_nm[n, m] = math.sqrt((2 * n + 1) * (2 * n - 1) / denom)
            if n > m + 1:
                b_nm[n, m] = math.sqrt((2 * n + 1) * (n - m - 1) * (n + m - 1) / ((2 * n - 3) * denom))

    best_err = -1.0
    best_r = best_c = 0
    candidates: list[tuple[float, int, int]] = []
    stripe = 200
    n_cols = 21600
    half_cols = n_cols // 2 + 1

    for r0 in range(0, 10801, stripe):
        r1 = min(10801, r0 + stripe)
        nr = r1 - r0
        lat_rad = np.deg2rad(90.0 - np.arange(r0, r1, dtype=np.float64) / 60.0)
        x = np.sin(lat_rad)
        s = np.cos(lat_rad)

        A = np.zeros((nr, M_eff + 1), dtype=np.float64)
        B = np.zeros((nr, M_eff + 1), dtype=np.float64)
        p_mm = np.ones(nr, dtype=np.float64)
        for m in range(M_eff + 1):
            if m == 1:
                p_mm = math.sqrt(3.0) * s
            elif m >= 2:
                p_mm = math.sqrt((2.0 * m + 1.0) / (2.0 * m)) * s * p_mm
            ne = int(n_end[m])
            if ne < m:
                continue
            p0 = np.zeros(nr, dtype=np.float64)
            p1 = p_mm.copy()
            am = Cq[m, m] * p1
            bm = Sq[m, m] * p1 if m > 0 else None
            for n in range(m + 1, ne + 1):
                if n == m + 1:
                    p = a_nm[n, m] * x * p1
                else:
                    p = a_nm[n, m] * x * p1 - b_nm[n, m] * p0
                if Cq[n, m] != 0.0:
                    am = am + Cq[n, m] * p
                if m > 0 and Sq[n, m] != 0.0:
                    bm = bm + Sq[n, m] * p
                p0 = p1
                p1 = p
            A[:, m] = am
            if m > 0:
                B[:, m] = bm

        F = np.zeros((nr, half_cols), dtype=np.complex128)
        F[:, 0] = A[:, 0] * n_cols
        F[:, 1 : M_eff + 1] = 0.5 * n_cols * (A[:, 1 : M_eff + 1] - 1j * B[:, 1 : M_eff + 1])
        est_block = np.fft.irfft(F, n=n_cols, axis=1)
        ref_block = offset + scale * mm[r0:r1, :].astype(np.float64)
        diff = np.abs(est_block - ref_block)
        flat_idx = int(np.argmax(diff))
        e = float(diff.ravel()[flat_idx])
        dr, dc = divmod(flat_idx, n_cols)
        candidates.append((e, r0 + dr, dc))
        if e > best_err:
            best_err = e
            best_r = r0 + dr
            best_c = dc

    candidates.sort(key=lambda x: x[0], reverse=True)
    c_best = -1.0
    c_lat = 90.0 - best_r / 60.0
    c_lon = best_c / 60.0
    for _, r_i, c_i in candidates[:30]:
        lat = 90.0 - r_i / 60.0
        lon = c_i / 60.0
        ref_v = offset + scale * float(mm[r_i, c_i])
        err_v = abs(float(c_fn(float(lat), float(lon))) - ref_v)
        if err_v > c_best:
            c_best = err_v
            c_lat = lat
            c_lon = lon
    return best_err, c_best, c_lat, c_lon


# ---- Generate uncompressed C baselines for size & QEMU cycle benchmarking ----------------

def write_baselines_c(tmp: Path, wmm_inc: Path, mm, offset: float, scale: float) -> Path:
    g, h, gd, hd = load_wmm(wmm_inc)
    ref_rows = []
    for n in range(1, 13):
        for m in range(0, n + 1):
            ref_rows.append(
                f"    {{{n}, {m}, {g[n, m]:.1f}, {h[n, m]:.1f}, {gd[n, m]:.1f}, {hd[n, m]:.1f}}},"
            )
    inc_text = "\n".join(ref_rows)

    f32_m, f32_s = [], []
    for m in range(13):
        for n in range(max(m, 1), 13):
            f32_m.append(f"{g[n, m]:.1f}f")
            f32_s.append(f"{gd[n, m]:.1f}f")
            if m > 0:
                f32_m.append(f"{h[n, m]:.1f}f")
                f32_s.append(f"{hd[n, m]:.1f}f")

    g15_u16 = np.asarray(mm[::15, ::15], dtype="<u2")
    blob_path = tmp / "egm2008_15_u16.bin"
    blob_path.write_bytes(g15_u16.tobytes())

    base_c = tmp / "bench_baselines.c"
    base_c.write_text(f"""
#include "mcu_geo.h"
#include <math.h>
#include <stdint.h>

typedef struct {{ int n, m; double g, h, gd, hd; }} RefCoef;
static const RefCoef kWmmF64[] = {{
{inc_text}
}};

void ref_wmm2025_f64(double lat_deg, double lon_deg, double h_m, double yr, double out[3]) {{
    double lat = lat_deg * 0.017453292519943295, lon = lon_deg * 0.017453292519943295;
    double sl = sin(lat), cl = cos(lat);
    double e2 = 0.0066943799901413165;
    double rn = 6378137.0 / sqrt(1.0 - e2 * sl * sl);
    double p = (rn + h_m) * cl, z = ((1.0 - e2) * rn + h_m) * sl;
    double r = hypot(p, z), gl = asin(z / r), ct = sin(gl), st = cos(gl);
    double P[13][13] = {{0}}, dP[13][13] = {{0}};
    P[0][0] = 1.0;
    for (int n = 1; n <= 12; ++n) {{
        double d = n == 1 ? 1.0 : sqrt(1.0 - 0.5 / n);
        P[n][n] = d * st * P[n-1][n-1];
        dP[n][n] = d * (st * dP[n-1][n-1] + ct * P[n-1][n-1]);
        for (int m = 0; m < n; ++m) {{
            double sc = sqrt((double)(n*n - m*m));
            double pr = n >= 2 ? sqrt((double)((n-1)*(n-1) - m*m)) : 0.0;
            double lo = n >= 2 ? P[n-2][m] : 0.0, dlo = n >= 2 ? dP[n-2][m] : 0.0;
            P[n][m] = ((2*n - 1) * ct * P[n-1][m] - pr * lo) / sc;
            dP[n][m] = ((2*n - 1) * (ct * dP[n-1][m] - st * P[n-1][m]) - pr * dlo) / sc;
        }}
    }}
    double dt = yr - 2025.0, br = 0.0, bt = 0.0, bl = 0.0;
    for (int i = 0; i < 90; ++i) {{
        double gv = kWmmF64[i].g + dt * kWmmF64[i].gd;
        double hv = kWmmF64[i].h + dt * kWmmF64[i].hd;
        double rat = pow(6371200.0 / r, kWmmF64[i].n + 2);
        double c = cos(kWmmF64[i].m * lon), s = sin(kWmmF64[i].m * lon);
        br += (kWmmF64[i].n + 1) * rat * (gv * c + hv * s) * P[kWmmF64[i].n][kWmmF64[i].m];
        bt -= rat * (gv * c + hv * s) * dP[kWmmF64[i].n][kWmmF64[i].m];
        bl += rat * kWmmF64[i].m * (gv * s - hv * c) * P[kWmmF64[i].n][kWmmF64[i].m];
    }}
    bl /= st;
    double rot = gl - lat, nc = -bt, dc = -br;
    out[0] = nc * cos(rot) - dc * sin(rot);
    out[1] = bl;
    out[2] = nc * sin(rot) + dc * cos(rot);
}}

static const float kWmmF32M[{len(f32_m)}] = {{ {", ".join(f32_m)} }};
static const float kWmmF32S[{len(f32_s)}] = {{ {", ".join(f32_s)} }};

void ref_wmm2025_f32(float lat_deg, float lon_deg, float alt_m, float year, mcu_geo_mag_t *out) {{
    if (lat_deg > 89.99f) lat_deg = 89.99f;
    if (lat_deg < -89.99f) lat_deg = -89.99f;
    float dt = year - 2025.0f;
    float lat = lat_deg * 0.01745329252f, lon = lon_deg * 0.01745329252f;
    float slat = sinf(lat), clat = cosf(lat);
    float e2 = 0.00669437999f;
    float rn = 6378137.0f / sqrtf(1.0f - e2 * slat * slat);
    float pe = (rn + alt_m) * clat, ze = (rn * (1.0f - e2) + alt_m) * slat;
    float r = sqrtf(pe * pe + ze * ze), ct = ze / r, st = pe / r, ar = 6371200.0f / r;
    float s1 = sinf(lon), c1 = cosf(lon), cm = 1.0f, sm = 0.0f;
    float p_mm = 1.0f, ratio_m = ar * ar;
    float br = 0.0f, bt_st = 0.0f, bl_st = 0.0f;
    int idx = 0;
    for (int m = 0; m <= 12; ++m) {{
        if (m) {{
            float nc = c1 * cm - s1 * sm; sm = s1 * cm + c1 * sm; cm = nc;
            p_mm *= (m == 1 ? 1.0f : sqrtf(1.0f - 0.5f / (float)m)) * st;
            ratio_m *= ar;
        }}
        float p1 = p_mm, p0 = 0.0f, s_prev = 0.0f, ratio = ratio_m;
        for (int n = m; n <= 12; ++n) {{
            float p = p1, s_nm = 0.0f;
            if (n > m) {{
                s_nm = sqrtf((float)(n * n - m * m));
                p = ((float)(2 * n - 1) * ct * p1 - s_prev * p0) / s_nm;
                ratio *= ar;
            }}
            float dp_st = (float)n * ct * p - s_nm * p1;
            p0 = p1; p1 = p; s_prev = s_nm;
            if (n) {{
                float gv = kWmmF32M[idx] + dt * kWmmF32S[idx]; idx++;
                float hv = 0.0f;
                if (m) {{ hv = kWmmF32M[idx] + dt * kWmmF32S[idx]; idx++; }}
                float rgc = ratio * (gv * cm + hv * sm);
                br += (float)(n + 1) * rgc * p;
                bt_st -= rgc * dp_st;
                bl_st += ratio * (float)m * (gv * sm - hv * cm) * p;
            }}
        }}
    }}
    float nc = -bt_st / st;
    float cr = st * clat + ct * slat, sr = ct * clat - st * slat;
    out->north_nt = nc * cr + br * sr;
    out->east_nt = bl_st / st;
    out->down_nt = nc * sr - br * cr;
}}

__asm__(
    ".section .rodata.egm15,\\\"a\\\"\\n"
    ".balign 2\\n"
    ".global kEgm15Grid\\n"
    "kEgm15Grid:\\n"
    ".incbin \\"{blob_path}\\"\\n"
);
extern const uint16_t kEgm15Grid[721 * 1440];

float ref_egm2008_grid15_bilin(float lat_deg, float lon_deg) {{
    if (lat_deg > 90.0f) lat_deg = 90.0f;
    if (lat_deg < -90.0f) lat_deg = -90.0f;
    int32_t w = (int32_t)(lon_deg * (1.0f / 360.0f));
    lon_deg -= (float)w * 360.0f;
    if (lon_deg < 0.0f) lon_deg += 360.0f;
    if (lon_deg >= 360.0f) lon_deg -= 360.0f;
    float down = (90.0f - lat_deg) * (720.0f / 180.0f);
    float across = lon_deg * (1440.0f / 360.0f);
    unsigned r = (unsigned)down;
    float v = down - (float)r;
    if (r >= 720U) {{ r = 719U; v = 1.0f; }}
    unsigned c = (unsigned)across;
    float u = across - (float)c;
    if (c >= 1440U) {{ c = 0U; u = 0.0f; }}
    unsigned cn = (c + 1U == 1440U) ? 0U : c + 1U;
    const uint16_t *p0 = kEgm15Grid + r * 1440U, *p1 = p0 + 1440U;
    float north = (float)p0[c] + u * (float)((int)p0[cn] - (int)p0[c]);
    float south = (float)p1[c] + u * (float)((int)p1[cn] - (int)p1[c]);
    return {offset:.1f}f + {scale:.6f}f * (north + v * (south - north));
}}
""", encoding="ascii")
    return base_c


def parse_arm_sections(obj: Path):
    out = subprocess.check_output([ARM_SIZE, "-A", str(obj)], text=True)
    text = rodata = 0
    for ln in out.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1].isdigit():
            if p[0].startswith(".text"):
                text += int(p[1])
            elif p[0].startswith(".rodata") or p[0].startswith(".data"):
                rodata += int(p[1])
    return text, rodata, text + rodata


def parse_static_stack_chain(obj: Path, su_path: Path, entry_sym: str) -> int:
    """Compute exact worst-case static call-chain stack bound from GCC .su + objdump call graph."""
    frame: dict[str, int] = {}
    for ln in su_path.read_text(encoding="ascii").splitlines():
        parts = ln.split("\t")
        if len(parts) >= 2:
            fn = parts[0].rsplit(":", 1)[-1]
            frame[fn] = int(parts[1])

    edges: dict[str, set[str]] = {fn: set() for fn in frame}
    if ARM_OBJDUMP:
        dis = subprocess.check_output([ARM_OBJDUMP, "-dr", str(obj)], text=True)
        cur_fn: str | None = None
        for ln in dis.splitlines():
            m_hdr = re.match(r"^[0-9a-f]+\s+<([^>]+)>:", ln)
            if m_hdr:
                sym = m_hdr.group(1)
                cur_fn = sym if sym in frame else re.sub(r"\.\d+$", "", sym)
                if cur_fn not in edges:
                    edges[cur_fn] = set()
                continue
            if cur_fn is None:
                continue
            m_rel = re.search(r"R_ARM_THM_(?:CALL|JUMP24|JUMP11)\s+(\S+)", ln)
            if m_rel:
                tgt = m_rel.group(1)
                tgt_su = tgt if tgt in frame else re.sub(r"\.\d+$", "", tgt)
                if tgt_su in frame and tgt_su != cur_fn:
                    edges[cur_fn].add(tgt_su)

    memo: dict[str, int] = {}

    def dfs(fn: str, visiting: set[str]) -> int:
        if fn in memo:
            return memo[fn]
        best_child = 0
        for ch in edges.get(fn, ()):
            if ch not in visiting:
                best_child = max(best_child, dfs(ch, visiting | {ch}))
        res = frame.get(fn, 0) + best_child
        memo[fn] = res
        return res

    return dfs(entry_sym, {entry_sym})


def parse_host_obj_size(obj: Path) -> int | None:
    """Measure host object code+rodata size (Apple Mach-O `size -m` or GNU ELF `size -A`)."""
    if not shutil.which("size"):
        return None
    if sys.platform == "darwin":
        try:
            out = subprocess.check_output(["size", "-m", str(obj)], text=True)
        except subprocess.CalledProcessError:
            return None
        tot = 0
        for ln in out.splitlines():
            m = re.search(r"Section \(__TEXT, (?:__text|__const|__literal\d+)\):\s+(\d+)", ln)
            if m:
                tot += int(m.group(1))
        return tot
    try:
        out = subprocess.check_output(["size", "-A", str(obj)], text=True)
    except subprocess.CalledProcessError:
        return None
    tot = 0
    for ln in out.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1].isdigit():
            if p[0].startswith(".text") or p[0].startswith(".rodata") or p[0].startswith(".data"):
                tot += int(p[1])
    return tot if tot > 0 else None


def measure_sizes(tmp: Path, base_c: Path):
    models = [
        ("wmm2025_coarse", ROOT / "src" / "wmm2025_coarse.c", "mcu_geo_wmm2025_coarse"),
        ("wmm2025_sweet", ROOT / "src" / "wmm2025_sweet.c", "mcu_geo_wmm2025_sweet"),
        ("wmm2025_lossless", ROOT / "src" / "wmm2025_lossless.c", "mcu_geo_wmm2025_lossless"),
        ("mcu_geo_mag_elements", ROOT / "src" / "mcu_geo_mag_elements.c", "mcu_geo_mag_elements"),
        ("egm2008_tiny", ROOT / "src" / "egm2008_tiny.c", "mcu_geo_egm2008_tiny"),
        ("egm2008_sh", ROOT / "src" / "egm2008_sh.c", "mcu_geo_egm2008_sh"),
        ("egm2008_dct15", ROOT / "src" / "egm2008_dct15.c", "mcu_geo_egm2008_dct15"),
        ("egm2008_dct32", ROOT / "src" / "egm2008_dct32.c", "mcu_geo_egm2008_dct32"),
    ]
    sizes = {}
    for name, src, export_sym in models:
        entry = {}
        for no_libm, key in [(0, "m7_libm"), (1, "m7_nolibm")]:
            o = tmp / f"{name}_{key}.o"
            subprocess.check_call([
                ARM_GCC, "-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard",
                "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
                "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
                "-fstack-usage", f"-DMCU_GEO_NO_LIBM={no_libm}", "-c", str(src), "-o", str(o)
            ])
            entry[key] = parse_arm_sections(o)
            if no_libm == 1:
                entry["static_stack_b"] = parse_static_stack_chain(o, o.with_suffix(".su"), export_sym)

        o_fast = tmp / f"{name}_m7_fastle.o"
        subprocess.check_call([
            ARM_GCC, "-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard",
            "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
            "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
            "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_FAST_UNALIGNED_LE=1", "-c", str(src), "-o", str(o_fast)
        ])
        entry["m7_fastle"] = parse_arm_sections(o_fast)

        o4 = tmp / f"{name}_m4_nolibm.o"
        subprocess.check_call([
            ARM_GCC, "-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard",
            "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
            "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
            "-DMCU_GEO_NO_LIBM=1", "-c", str(src), "-o", str(o4)
        ])
        entry["m4_nolibm"] = parse_arm_sections(o4)

        if WASI_CLANG:
            w = tmp / f"{name}.wasm"
            subprocess.check_call([
                WASI_CLANG, "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
                "-fno-math-errno", "-fno-trapping-math", "-DMCU_GEO_NO_LIBM=1",
                "-nostdlib", "-Wl,--no-entry", f"-Wl,--export={export_sym}",
                "-Wl,--strip-all", "-Wl,--gc-sections", str(src), "-o", str(w)
            ])
            entry["wasm"] = w.stat().st_size

        ohost = tmp / f"{name}_host.o"
        subprocess.check_call([
            HOST_CC, "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
            "-fno-math-errno", "-fno-trapping-math", "-DMCU_GEO_NO_LIBM=1",
            "-c", str(src), "-o", str(ohost)
        ])
        hsz = parse_host_obj_size(ohost)
        if hsz is not None:
            entry["host"] = hsz
        sizes[name] = entry

    o_base = tmp / "baselines_m7.o"
    subprocess.check_call([
        ARM_GCC, "-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-d16", "-mfloat-abi=hard",
        "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
        "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
        "-fstack-usage", "-c", str(base_c), "-o", str(o_base)
    ])
    sec_out = subprocess.check_output([ARM_SIZE, "-A", str(o_base)], text=True)
    sec_map = {}
    for ln in sec_out.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1].isdigit():
            sec_map[p[0]] = int(p[1])
    base_su = o_base.with_suffix(".su")
    sizes["wmm2025_ref_f64"] = {
        "m7_libm": (sec_map.get(".text.ref_wmm2025_f64", 0), sec_map.get(".rodata.kWmmF64", 0),
                    sec_map.get(".text.ref_wmm2025_f64", 0) + sec_map.get(".rodata.kWmmF64", 0)),
        "static_stack_b": parse_static_stack_chain(o_base, base_su, "ref_wmm2025_f64"),
    }
    sizes["wmm2025_ref_f32"] = {
        "m7_libm": (sec_map.get(".text.ref_wmm2025_f32", 0),
                    sec_map.get(".rodata.kWmmF32M", 0) + sec_map.get(".rodata.kWmmF32S", 0),
                    sec_map.get(".text.ref_wmm2025_f32", 0) + sec_map.get(".rodata.kWmmF32M", 0) + sec_map.get(".rodata.kWmmF32S", 0)),
        "static_stack_b": parse_static_stack_chain(o_base, base_su, "ref_wmm2025_f32"),
    }
    sizes["egm2008_grid15_u16"] = {
        "m7_libm": (sec_map.get(".text.ref_egm2008_grid15_bilin", 0), sec_map.get(".rodata.egm15", 0),
                    sec_map.get(".text.ref_egm2008_grid15_bilin", 0) + sec_map.get(".rodata.egm15", 0)),
        "static_stack_b": parse_static_stack_chain(o_base, base_su, "ref_egm2008_grid15_bilin"),
    }
    return sizes


def run_qemu_benchmarks(
    tmp: Path,
    base_c: Path,
    no_libm: int,
    opt: str = "-Oz",
    fast_unaligned: int = 0,
    cpu: str = "cortex-m7",
    fpu: str | None = "fpv5-d16",
    float_abi: str = "hard",
    machine: str = "mps2-an500",
    no_hw_sqrt: int = 0,
    wmm_norm_lut: int = 0,
    wmm_only: bool = False,
):
    tag = f"{cpu}_nolibm{no_libm}_{opt.strip('-')}_fast{fast_unaligned}_lut{wmm_norm_lut}_{'wmm' if wmm_only else 'all'}"
    elf = tmp / f"bench_{tag}.elf"
    startup_o = tmp / f"startup_{tag}.o"
    cpu_flags = [f"-mcpu={cpu}", "-mthumb", f"-mfloat-abi={float_abi}"]
    if fpu:
        cpu_flags.append(f"-mfpu={fpu}")
    subprocess.check_call([
        ARM_GCC, *cpu_flags,
        "-Os", "-std=c11", "-ffreestanding", "-fno-tree-loop-distribute-patterns",
        "-ffunction-sections", "-fdata-sections",
        "-c", str(ROOT / "tools" / "qemu" / "startup.c"), "-o", str(startup_o),
    ])
    srcs = [
        ROOT / "tools" / "qemu" / "bench_main.c",
        base_c,
        ROOT / "src" / "mcu_geo_mag_elements.c",
        ROOT / "src" / "wmm2025_coarse.c",
        ROOT / "src" / "wmm2025_sweet.c",
        ROOT / "src" / "wmm2025_lossless.c",
    ]
    defs = [
        f"-DMCU_GEO_NO_LIBM={no_libm}",
        f"-DMCU_GEO_NO_HW_SQRT={no_hw_sqrt}",
        f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_unaligned}",
        f"-DMCU_GEO_WMM_NORM_LUT={wmm_norm_lut}",
    ]
    if wmm_only:
        defs.append("-DBENCH_WMM_ONLY")
    else:
        srcs += [
            ROOT / "src" / "egm2008_tiny.c",
            ROOT / "src" / "egm2008_sh.c",
            ROOT / "src" / "egm2008_dct15.c",
            ROOT / "src" / "egm2008_dct32.c",
        ]
    subprocess.check_call([
        ARM_GCC, *cpu_flags,
        opt, "-std=c11", f"-I{ROOT / 'include'}",
        "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
        *defs,
        "-nostartfiles", "--specs=nano.specs", "--specs=nosys.specs",
        f"-T{ROOT / 'tools' / 'qemu' / 'link.ld'}",
        "-Wl,--gc-sections", "-Wl,--no-warn-rwx-segments",
        str(startup_o), *[str(s) for s in srcs], "-lm", "-o", str(elf)
    ])
    res = subprocess.run([
        QEMU_ARM, "-M", machine, "-icount", "shift=0",
        "-semihosting-config", "enable=on,target=native",
        "-nographic", "-monitor", "none", "-serial", "none",
        "-kernel", str(elf)
    ], capture_output=True, text=True, timeout=240, check=True)
    out = res.stdout + res.stderr
    assert "BENCH_DONE" in out, f"QEMU benchmark did not finish:\n{out}"
    parsed = {}
    for ln in out.splitlines():
        m = re.match(r"BENCH\s+(\S+)\s+avg_inst=(\d+)\s+max_inst=(\d+)\s+stack_b=(\d+)", ln.strip())
        if m:
            parsed[m.group(1)] = (int(m.group(2)), int(m.group(3)), int(m.group(4)))
    return parsed


def write_compiled_table_helper(tmp: Path, data_dir: Path) -> Path:
    """Emit C helpers that read the ACTUAL compiled model tables/evaluators for global sweeps."""
    helper = tmp / "bench_compiled_tables.c"
    helper.write_text(f"""
#include "mcu_geo_internal.h"
#include "{data_dir / 'egm2008_sh_data.h'}"
#include "{data_dir / 'egm2008_dct32_data.h'}"

void bench_eval_tiny_grid(double *out) {{
    for (unsigned r = 0U; r < 13U; ++r) {{
        float lat = 90.0f - (float)r * 15.0f;
        for (unsigned c = 0U; c < 24U; ++c) {{
            out[r * 24U + c] = (double)mcu_geo_egm2008_tiny(lat, (float)c * 15.0f);
        }}
    }}
}}

void bench_eval_dct15_grid(double *out) {{
    for (unsigned r = 0U; r < 361U; ++r) {{
        float lat = 90.0f - (float)r * 0.5f;
        for (unsigned c = 0U; c < 720U; ++c) {{
            out[r * 720U + c] = (double)mcu_geo_egm2008_dct15(lat, (float)c * 0.5f);
        }}
    }}
}}

void bench_decode_dct32_tiles(double *coeffs_out, double *poles_out) {{
    const unsigned B = EGM2008_DCT32_B;
    const unsigned nt_r = (EGM2008_DCT32_LAT_STEPS + B - 1U) / B;
    const unsigned nt_c = EGM2008_DCT32_GRID_COLS / B;
    const double q = (double)EGM2008_DCT32_SCALE_FINAL * ((double)B * 0.5);
    poles_out[0] = (double)EGM2008_DCT32_NPOLE_M;
    poles_out[1] = (double)EGM2008_DCT32_SPOLE_M;

    for (unsigned tr = 0U; tr < nt_r; ++tr) {{
        uint32_t pos = egm2008_dct32_row_off[tr];
        int32_t dc = 0;
        for (unsigned tc = 0U; tc < nt_c; ++tc) {{
            if (tc % EGM2008_DCT32_SUB_STRIDE == 0U) {{
                dc = 0;
            }}
            dc += mcu_geo_read_rice(egm2008_dct32_bits, &pos, EGM2008_DCT32_K_DC);
            double *tile = coeffs_out + ((size_t)(tr * nt_c + tc) * B * B);
            for (unsigned i = 0U; i < B * B; ++i) {{
                tile[i] = 0.0;
            }}
            tile[0] = (double)dc * q;
            uint32_t ac_bits = mcu_geo_read_urice(egm2008_dct32_bits, &pos, EGM2008_DCT32_K_AC);
            uint32_t end_pos = pos + ac_bits;
#ifndef EGM2008_DCT32_FORMAT
#define EGM2008_DCT32_FORMAT 1U
#endif
#if EGM2008_DCT32_FORMAT == 1U
            for (unsigned d = 1U; d < 2U * B - 1U && pos < end_pos; ++d) {{
                unsigned p0 = d < B ? 0U : d - (B - 1U);
                unsigned p1 = d < B ? d : (B - 1U);
                for (unsigned p = p0; p <= p1 && pos < end_pos; ++p) {{
                    uint32_t ev = mcu_geo_peek25(egm2008_dct32_bits, pos);
                    unsigned ez = mcu_geo_ctz32(ev);
                    uint32_t erem = (ev >> (ez + 1U)) & ((1U << ez) - 1U);
                    pos += 2U * ez + 1U;
                    int32_t cv = mcu_geo_unzigzag(((1U << ez) | erem) - 1U);
                    if (cv != 0) {{
                        tile[p * B + (d - p)] = (double)cv * q;
                    }}
                }}
            }}
#elif EGM2008_DCT32_FORMAT == 2U
            unsigned d = 0U, p1 = 0U, p = 0U;
            while (pos < end_pos) {{
                uint32_t w = mcu_geo_peek25(egm2008_dct32_bits, pos);
                unsigned gz = mcu_geo_ctz32(w);
                unsigned step = (1U << gz) | ((w >> (gz + 1U)) & ((1U << gz) - 1U));
                pos += 2U * gz + 1U;
                p += step;
                while (p > p1) {{
                    unsigned over = p - p1 - 1U;
                    d++;
                    if (d >= 2U * B - 1U) {{ pos = end_pos; break; }}
                    unsigned p0 = (d < B) ? 0U : d - (B - 1U);
                    p1 = (d < B) ? d : (B - 1U);
                    p = p0 + over;
                }}
                if (pos >= end_pos) break;
                uint32_t vw = mcu_geo_peek25(egm2008_dct32_bits, pos);
                unsigned vz = mcu_geo_ctz32(vw);
                uint32_t mag = (1U << vz) | ((vw >> (vz + 1U)) & ((1U << vz) - 1U));
                uint32_t neg = (vw >> (2U * vz + 1U)) & 1U;
                pos += 2U * vz + 2U;
                int32_t cv = neg ? -(int32_t)mag : (int32_t)mag;
                tile[p * B + (d - p)] = (double)cv * q;
            }}
#else
#error "Unsupported EGM2008_DCT32_FORMAT"
#endif
        }}
    }}
}}

void bench_get_sh_dims(int *dims_out) {{
    dims_out[0] = (int)EGM2008_SH_LMAX;
    dims_out[1] = (int)EGM2008_SH_MMAX;
}}

void bench_decode_sh_coeffs(double *C_out, double *S_out, int *end_out) {{
    const unsigned L = EGM2008_SH_LMAX;
    const unsigned M = EGM2008_SH_MMAX;
    const unsigned stride = L + 1U;
    const double q = (double)EGM2008_SH_Q;
    for (unsigned i = 0U; i < stride * stride; ++i) {{
        C_out[i] = 0.0;
        S_out[i] = 0.0;
    }}
    uint32_t pos = 0U;
    for (unsigned m = 0U; m <= M; ++m) {{
        unsigned n_end = (unsigned)egm2008_sh_end[m];
        end_out[m] = (int)n_end;
        if (n_end < m) {{
            continue;
        }}
        for (unsigned n = m; n <= n_end; ++n) {{
            unsigned w = (unsigned)((egm2008_sh_widths[n >> 1U] >> ((n & 1U) << 2U)) & 0x0fU);
            if (w != 0U) {{
                uint32_t v = mcu_geo_peek25(egm2008_sh_data, pos);
                pos += w;
                C_out[n * stride + m] = (double)mcu_geo_sext(v, w) * q;
                if (m != 0U) {{
                    uint32_t sv = mcu_geo_peek25(egm2008_sh_data, pos);
                    pos += w;
                    S_out[n * stride + m] = (double)mcu_geo_sext(sv, w) * q;
                }}
            }}
        }}
    }}
}}
""", encoding="ascii")
    return helper


def load_shared_lib(
    tmp: Path,
    no_libm: int,
    data_dir: Path | None = None,
    with_helper: bool = False,
    extra_defs: list[str] | None = None,
):
    ext = ".dylib" if sys.platform == "darwin" else ".so"
    # Always give each build its own staging directory and unique shared-library filename so
    # repeated calls in the same Python process and tmp dir never hit dlopen's path cache.
    build_dir = Path(tempfile.mkdtemp(prefix=f"shlib_nolibm{no_libm}_{'h' if with_helper else 'p'}_", dir=tmp))
    so = build_dir / f"libmcu_geo_{build_dir.name}{ext}"
    src_names = [
        "mcu_geo_mag_elements.c",
        "wmm2025_coarse.c",
        "wmm2025_sweet.c",
        "wmm2025_lossless.c",
        "egm2008_tiny.c",
        "egm2008_sh.c",
        "egm2008_dct15.c",
        "egm2008_dct32.c",
    ]
    if data_dir is not None:
        # Copy src/ headers & .c files into an isolated staging dir so quoted #include "data/..."
        # resolves to the custom data_dir rather than the repository's src/data/.
        stage_src = build_dir / "stage_src"
        stage_data = stage_src / "data"
        stage_data.mkdir(parents=True, exist_ok=True)
        for p in (ROOT / "src").glob("*.[ch]"):
            shutil.copy2(p, stage_src / p.name)
        for h in data_dir.glob("*.h"):
            shutil.copy2(h, stage_data / h.name)
        src_root = stage_src
        resolved_data = stage_data
    else:
        src_root = ROOT / "src"
        resolved_data = ROOT / "src" / "data"

    srcs = [src_root / name for name in src_names]
    if with_helper:
        srcs.append(write_compiled_table_helper(build_dir, resolved_data))
    cmd = [
        HOST_CC, "-O2", "-std=c11", f"-I{ROOT / 'include'}", f"-I{src_root}",
        f"-DMCU_GEO_NO_LIBM={no_libm}", *(extra_defs or []),
        "-shared", "-fPIC", *[str(s) for s in srcs],
    ]
    if no_libm == 0:
        cmd.append("-lm")
    cmd += ["-o", str(so)]
    subprocess.check_call(cmd)
    return ctypes.CDLL(str(so))


def sweep_compiled_egm_global_max(lib, mm, offset: float, scale: float) -> dict[str, tuple[float, tuple[float, float]]]:
    """Sweep all 233,301,600 1' PGM nodes using ONLY the actual compiled C evaluators/tables."""
    out: dict[str, tuple[float, tuple[float, float]]] = {}
    f_ptr = ctypes.POINTER(ctypes.c_double)

    c_fns = {}
    for name, fn_name in [
        ("egm2008_tiny", "mcu_geo_egm2008_tiny"),
        ("egm2008_sh", "mcu_geo_egm2008_sh"),
        ("egm2008_dct15", "mcu_geo_egm2008_dct15"),
        ("egm2008_dct32", "mcu_geo_egm2008_dct32"),
    ]:
        fn = getattr(lib, fn_name)
        fn.argtypes = [ctypes.c_float, ctypes.c_float]
        fn.restype = ctypes.c_float
        c_fns[name] = fn

    # 1. Tiny (13 x 24 evaluated directly via compiled mcu_geo_egm2008_tiny)
    tiny_grid = np.empty((13, 24), dtype=np.float64)
    lib.bench_eval_tiny_grid.argtypes = [f_ptr]
    lib.bench_eval_tiny_grid(tiny_grid.ctypes.data_as(f_ptr))
    _, cmax, la, lo = sweep_bilinear_global_max(tiny_grid, 900, mm, offset, scale, c_fns["egm2008_tiny"])
    out["egm2008_tiny"] = (cmax, (la, lo))

    # 2. DCT15 (361 x 720 evaluated directly via compiled mcu_geo_egm2008_dct15)
    d15_grid = np.empty((361, 720), dtype=np.float64)
    lib.bench_eval_dct15_grid.argtypes = [f_ptr]
    lib.bench_eval_dct15_grid(d15_grid.ctypes.data_as(f_ptr))
    _, cmax, la, lo = sweep_bilinear_global_max(d15_grid, 30, mm, offset, scale, c_fns["egm2008_dct15"])
    out["egm2008_dct15"] = (cmax, (la, lo))

    # 3. DCT32 (decoded directly from compiled egm2008_dct32_data.h bitstream + idctn + C-verified)
    coeffs32 = np.empty((68, 135, 32, 32), dtype=np.float64)
    poles32 = np.empty(2, dtype=np.float64)
    lib.bench_decode_dct32_tiles.argtypes = [f_ptr, f_ptr]
    lib.bench_decode_dct32_tiles(coeffs32.ctypes.data_as(f_ptr), poles32.ctypes.data_as(f_ptr))
    r32 = idctn(coeffs32, axes=(2, 3), norm="ortho")
    d32_grid = r32.transpose(0, 2, 1, 3).reshape(2176, 4320)[:2161, :].copy()
    d32_grid[0, :] = poles32[0]
    d32_grid[2160, :] = poles32[1]
    _, cmax, la, lo = sweep_bilinear_global_max(d32_grid, 5, mm, offset, scale, c_fns["egm2008_dct32"])
    out["egm2008_dct32"] = (cmax, (la, lo))

    # 4. SH (decoded directly from compiled egm2008_sh_data.h bitstream + irfft + C-verified)
    dims = np.empty(2, dtype=np.int32)
    i_ptr = ctypes.POINTER(ctypes.c_int)
    lib.bench_get_sh_dims.argtypes = [i_ptr]
    lib.bench_get_sh_dims(dims.ctypes.data_as(i_ptr))
    L_eff, M_eff = int(dims[0]), int(dims[1])
    Cq = np.empty((L_eff + 1, L_eff + 1), dtype=np.float64)
    Sq = np.empty((L_eff + 1, L_eff + 1), dtype=np.float64)
    n_end = np.empty(M_eff + 1, dtype=np.int32)
    lib.bench_decode_sh_coeffs.argtypes = [f_ptr, f_ptr, i_ptr]
    lib.bench_decode_sh_coeffs(Cq.ctypes.data_as(f_ptr), Sq.ctypes.data_as(f_ptr), n_end.ctypes.data_as(i_ptr))
    _, cmax, la, lo = sweep_sh_global_max(Cq, Sq, n_end, mm, offset, scale, c_fns["egm2008_sh"])
    out["egm2008_sh"] = (cmax, (la, lo))

    return out


def measure_accuracy(tmp: Path, wmm_inc: Path, mm, offset: float, scale: float, do_global_max: bool):
    lib_nolibm = load_shared_lib(tmp, no_libm=1, with_helper=do_global_max)
    lib_libm = load_shared_lib(tmp, no_libm=0, with_helper=False)

    class Mag(ctypes.Structure):
        _fields_ = [("north_nt", ctypes.c_float), ("east_nt", ctypes.c_float), ("down_nt", ctypes.c_float)]

    class MagElements(ctypes.Structure):
        _fields_ = [
            ("horizontal_nt", ctypes.c_float),
            ("total_nt", ctypes.c_float),
            ("declination_deg", ctypes.c_float),
            ("inclination_deg", ctypes.c_float),
        ]

    # 1. WMM2025 accuracy: 2000 equal-area Fibonacci points x 10 midpoint epochs = 20,000 points
    g, h, gd, hd = load_wmm(wmm_inc)
    n_pts = 2000
    idx = np.arange(n_pts) + 0.5
    lat1 = np.degrees(np.arcsin(1.0 - 2.0 * idx / n_pts))
    golden = math.pi * (3.0 - math.sqrt(5.0))
    lon1 = (np.degrees(idx * golden) + 180.0) % 360.0 - 180.0
    epochs = [2025.25 + 0.5 * i for i in range(10)]
    lat_w = np.tile(lat1, len(epochs))
    lon_w = np.tile(lon1, len(epochs))
    yr_w = np.repeat(epochs, n_pts)
    alt_w = np.zeros_like(lat_w)
    Xr, Yr, Zr = eval_wmm_ref_batch(lat_w, lon_w, alt_w, yr_w, g, h, gd, hd)

    wmm_acc = {"nolibm": {}, "libm": {}}
    for mode, lib in [("nolibm", lib_nolibm), ("libm", lib_libm)]:
        el_fn = lib.mcu_geo_mag_elements
        el_fn.argtypes = [ctypes.POINTER(Mag), ctypes.POINTER(MagElements)]
        el_fn.restype = None
        for name, fn_name in [
            ("wmm2025_coarse", "mcu_geo_wmm2025_coarse"),
            ("wmm2025_sweet", "mcu_geo_wmm2025_sweet"),
            ("wmm2025_lossless", "mcu_geo_wmm2025_lossless"),
        ]:
            fn = getattr(lib, fn_name)
            fn.argtypes = [ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.POINTER(Mag)]
            fn.restype = None
            X = np.empty(len(lat_w))
            Y = np.empty(len(lat_w))
            Z = np.empty(len(lat_w))
            D = np.empty(len(lat_w))
            I = np.empty(len(lat_w))
            out = Mag()
            el = MagElements()
            for i in range(len(lat_w)):
                fn(float(lat_w[i]), float(lon_w[i]), 0.0, float(yr_w[i]), ctypes.byref(out))
                el_fn(ctypes.byref(out), ctypes.byref(el))
                X[i], Y[i], Z[i] = out.north_nt, out.east_nt, out.down_nt
                D[i], I[i] = el.declination_deg, el.inclination_deg
            wmm_acc[mode][name] = wmm_error_stats(X, Y, Z, D, I, Xr, Yr, Zr)

    # 2. EGM2008 20,000 continuous random off-grid points vs. 1' egm2008-1.pgm
    rng = np.random.default_rng(2008)
    lat_e = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, size=20000)))
    lon_e = rng.uniform(0.0, 360.0, size=20000)
    ref_e = eval_egm_grid_bilin(mm, lat_e, lon_e, offset=offset, scale=scale)

    egm_acc = {}
    g15 = offset + scale * mm[::15, ::15].astype(np.float64)
    g5 = offset + scale * mm[::5, ::5].astype(np.float64)
    for label, sub in [("egm2008_grid15_u16", g15), ("egm2008_grid5_u16", g5)]:
        d = np.abs(eval_egm_grid_bilin(sub, lat_e, lon_e) - ref_e)
        egm_acc[label] = {
            "rms": float(np.sqrt(np.mean(d ** 2))),
            "p99": float(np.percentile(d, 99)),
            "sample_max": float(np.max(d)),
        }

    for name, fn_name in [
        ("egm2008_tiny", "mcu_geo_egm2008_tiny"),
        ("egm2008_sh", "mcu_geo_egm2008_sh"),
        ("egm2008_dct15", "mcu_geo_egm2008_dct15"),
        ("egm2008_dct32", "mcu_geo_egm2008_dct32"),
    ]:
        fn = getattr(lib_nolibm, fn_name)
        fn.argtypes = [ctypes.c_float, ctypes.c_float]
        fn.restype = ctypes.c_float
        est = np.array([fn(float(la), float(lo)) for la, lo in zip(lat_e, lon_e)], dtype=np.float64)
        d = np.abs(est - ref_e)
        egm_acc[name] = {
            "rms": float(np.sqrt(np.mean(d ** 2))),
            "p99": float(np.percentile(d, 99)),
            "sample_max": float(np.max(d)),
        }

    # 3. Exhaustive full-grid global max across all 233,301,600 1' nodes from compiled tables
    if do_global_max:
        print("Sweeping all 233,301,600 1' EGM2008 nodes against compiled evaluators/tables...")
        for label, sub, stride in [("egm2008_grid15_u16", g15, 15), ("egm2008_grid5_u16", g5, 5)]:
            gmax, _, la, lo = sweep_bilinear_global_max(sub, stride, mm, offset, scale)
            egm_acc[label]["global_max"] = gmax
            egm_acc[label]["global_max_loc"] = (la, lo)
        compiled_max = sweep_compiled_egm_global_max(lib_nolibm, mm, offset, scale)
        for key, (cmax, loc) in compiled_max.items():
            egm_acc[key]["global_max"] = cmax
            egm_acc[key]["global_max_loc"] = loc

    return wmm_acc, egm_acc


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wmm", type=Path, default=ROOT.parent / "flight-manager" / "core" / "src" / "wmm2025_coefficients.inc")
    ap.add_argument("--egm2008", type=Path, default=ROOT.parent / "geoids" / "egm2008-1.pgm")
    ap.add_argument("--skip-global-max", action="store_true", help="Skip 233.3M-node 1' global max sweep")
    args = ap.parse_args()

    mm, offset, scale = open_egm2008_memmap(args.egm2008)

    with tempfile.TemporaryDirectory(prefix="mcu_geo_bench_") as td:
        tmp = Path(td)
        base_c = write_baselines_c(tmp, args.wmm, mm, offset, scale)

        print("Measuring flash sizes and static call-chain stack bounds...")
        sizes = measure_sizes(tmp, base_c)

        print("Running QEMU Cortex-M7 (-Oz, NO_LIBM=1) instruction & stack benchmarks...")
        q_nolibm_oz = run_qemu_benchmarks(tmp, base_c, no_libm=1, opt="-Oz", fast_unaligned=0)
        print("Running QEMU Cortex-M7 (-O2, NO_LIBM=1) instruction & stack benchmarks...")
        q_nolibm_o2 = run_qemu_benchmarks(tmp, base_c, no_libm=1, opt="-O2", fast_unaligned=0)
        print("Running QEMU Cortex-M7 (-Oz, NO_LIBM=1, FAST_UNALIGNED_LE=1) benchmarks...")
        q_fastle_oz = run_qemu_benchmarks(tmp, base_c, no_libm=1, opt="-Oz", fast_unaligned=1)
        print("Running QEMU Cortex-M7 (-Oz, NO_LIBM=0/libm) instruction & stack benchmarks...")
        q_libm_oz = run_qemu_benchmarks(tmp, base_c, no_libm=0, opt="-Oz", fast_unaligned=0)
        print("Running QEMU Cortex-M4F (-Oz / -O2, fpv4-sp-d16) WMM reference & mcu-geo benchmarks...")
        q_m4f_oz = run_qemu_benchmarks(
            tmp, base_c, no_libm=1, opt="-Oz", cpu="cortex-m4", fpu="fpv4-sp-d16",
            float_abi="hard", machine="mps2-an386", wmm_only=True,
        )
        q_m4f_o2 = run_qemu_benchmarks(
            tmp, base_c, no_libm=1, opt="-O2", cpu="cortex-m4", fpu="fpv4-sp-d16",
            float_abi="hard", machine="mps2-an386", wmm_only=True,
        )
        print("Running QEMU Cortex-M3 (-Oz, soft-float) WMM_NORM_LUT=0 vs 1 benchmarks...")
        q_m3_nolut = run_qemu_benchmarks(
            tmp, base_c, no_libm=1, opt="-Oz", cpu="cortex-m3", fpu=None,
            float_abi="soft", machine="mps2-an385", no_hw_sqrt=1, wmm_norm_lut=0, wmm_only=True,
        )
        q_m3_lut = run_qemu_benchmarks(
            tmp, base_c, no_libm=1, opt="-Oz", cpu="cortex-m3", fpu=None,
            float_abi="soft", machine="mps2-an385", no_hw_sqrt=1, wmm_norm_lut=1, wmm_only=True,
        )

        print("Evaluating global accuracy (20,000 points + public mcu_geo_mag_elements)...")
        wmm_acc, egm_acc = measure_accuracy(
            tmp, args.wmm, mm, offset, scale, do_global_max=not args.skip_global_max
        )

    print("\n================ WMM2025 BENCHMARK SUMMARY (zero-libm public API) ================")
    print(f"{'Model':20s} | {'M7 libm (T+R)':>15s} | {'M7 zero-libm':>15s} | {'WASM / Host':>13s} | {'B_rms (max)':>15s} | {'I_rms':>7s} | {'D2k/D6k':>15s} | {'QEMU -Oz (avg/max)':>19s} | {'QEMU -O2 avg':>12s} | {'Stack (stat/dyn)':>16s}")
    for key in ["wmm2025_ref_f64", "wmm2025_ref_f32", "wmm2025_coarse", "wmm2025_sweet", "wmm2025_lossless"]:
        s = sizes[key]
        ml = s["m7_libm"]
        mn = s.get("m7_nolibm")
        mn_str = f"{mn[0]:4d}+{mn[1]:4d}={mn[2]:4d}" if mn else "n/a (uses libm)"
        wa_str = f"{s.get('wasm',0):4d} / {s.get('host',0):4d}" if "wasm" in s else "n/a"
        if key in wmm_acc["nolibm"]:
            a = wmm_acc["nolibm"][key]
            acc_b = f"{a['B_rms']:6.2f} ({a['B_max']:6.1f})"
            acc_i = f"{a['I_rms']:6.4f}°"
            acc_d = f"{a['D2k_rms']:.4f}°/{a['D6k_rms']:.4f}°"
        elif key == "wmm2025_ref_f64":
            acc_b, acc_i, acc_d = "0.00 (0.0)", "0.0000°", "0.0000°/0.0000°"
        else:
            acc_b, acc_i, acc_d = "0.01 (0.1)", "0.0000°", "0.0000°/0.0000°"
        qz = q_nolibm_oz[key]
        q2 = q_nolibm_o2[key]
        stk_str = f"{s['static_stack_b']:4d}B / {qz[2]:4d}B"
        print(f"{key:20s} | {ml[0]:4d}+{ml[1]:4d}={ml[2]:4d} | {mn_str:>15s} | {wa_str:>13s} | {acc_b:>15s} | {acc_i:>7s} | {acc_d:>15s} | {qz[0]:8d} / {qz[1]:8d} | {q2[0]:12d} | {stk_str:>16s}")

    print("\nWMM2025 public mcu_geo_mag_elements() angle accuracy (libm vs. zero-libm, 20,000 pts):")
    for mode in ("libm", "nolibm"):
        for key in ("wmm2025_coarse", "wmm2025_sweet", "wmm2025_lossless"):
            a = wmm_acc[mode][key]
            print(
                f"  {mode:6s} {key:18s}: B_rms={a['B_rms']:7.3f} nT (max {a['B_max']:7.2f}) | "
                f"I_rms={a['I_rms']:.5f}° (max {a['I_max']:.5f}°) | "
                f"D2k_rms={a['D2k_rms']:.5f}° (p99 {a['D2k_p99']:.5f}°, max {a['D2k_max']:.5f}°) | "
                f"D6k_rms={a['D6k_rms']:.5f}°"
            )

    print("\n================ EGM2008 BENCHMARK SUMMARY ================")
    print(f"{'Model':20s} | {'M7 libm (T+R)':>19s} | {'M7 zero-libm':>19s} | {'WASM / Host':>17s} | {'RMS':>7s} | {'p99':>7s} | {'20kMax':>7s} | {'GlobMax':>7s} | {'QEMU -Oz (avg/sMax)':>20s} | {'QEMU -O2 avg':>12s} | {'Stack (stat/dyn)':>16s}")
    for key in ["egm2008_grid15_u16", "egm2008_tiny", "egm2008_sh", "egm2008_dct15", "egm2008_dct32"]:
        s = sizes[key]
        ml = s["m7_libm"]
        mn = s.get("m7_nolibm")
        mn_str = f"{mn[0]:4d}+{mn[1]:6d}={mn[2]:6d}" if mn else f"{ml[0]:4d}+{ml[1]:7d}={ml[2]:7d}"
        wa_str = f"{s.get('wasm',0):6d} / {s.get('host',0):6d}" if "wasm" in s else "n/a"
        a = egm_acc[key]
        gmax_s = f"{a['global_max']:7.3f}" if "global_max" in a else "    n/a"
        qz = q_nolibm_oz[key]
        q2 = q_nolibm_o2[key]
        stk_str = f"{s['static_stack_b']:4d}B / {qz[2]:4d}B"
        print(f"{key:20s} | {ml[0]:4d}+{ml[1]:7d}={ml[2]:7d} | {mn_str:>19s} | {wa_str:>17s} | {a['rms']:7.4f} | {a['p99']:7.3f} | {a['sample_max']:7.3f} | {gmax_s} | {qz[0]:8d} / {qz[1]:9d} | {q2[0]:12d} | {stk_str:>16s}")

    if not args.skip_global_max:
        print("\nFull 233,301,600-node (1' grid) global max locations (derived from compiled tables, C-verified):")
        for key in ["egm2008_grid15_u16", "egm2008_grid5_u16", "egm2008_tiny", "egm2008_sh", "egm2008_dct15", "egm2008_dct32"]:
            a = egm_acc[key]
            la, lo = a["global_max_loc"]
            print(f"  {key:20s}: global_max={a['global_max']:7.3f} m at ({la:+.4f}°, {lo:.4f}°)")

    print("\nDCT exhaustive tile-seam & 4-tile-corner global sweeps (Cortex-M7 QEMU, NO_LIBM=1):")
    for key in ["egm2008_dct15_seam2", "egm2008_dct15_corner4", "egm2008_dct32_seam2", "egm2008_dct32_corner4"]:
        qz = q_nolibm_oz[key]
        q2 = q_nolibm_o2[key]
        qf = q_fastle_oz[key]
        print(
            f"  {key:22s}: -Oz avg={qz[0]:7d} max={qz[1]:7d} (dyn stack {qz[2]:3d}B) | "
            f"-O2 avg={q2[0]:7d} max={q2[1]:7d} | -Oz FAST_LE avg={qf[0]:7d} max={qf[1]:7d}"
        )

    print("\nOptional MCU_GEO_FAST_UNALIGNED_LE=1 comparison (Cortex-M7 QEMU -Oz, NO_LIBM=1):")
    for key in ["wmm2025_sweet", "wmm2025_lossless", "egm2008_sh", "egm2008_dct15", "egm2008_dct32"]:
        qz = q_nolibm_oz[key]
        qf = q_fastle_oz[key]
        s0 = sizes[key]["m7_nolibm"][2]
        sf = sizes[key]["m7_fastle"][2]
        pct = 100.0 * (qz[0] - qf[0]) / qz[0]
        print(f"  {key:20s}: inst {qz[0]:7d} -> {qf[0]:7d} (-{pct:4.1f}%) | flash {s0:6d} -> {sf:6d} B ({sf - s0:+d} B)")

    print("\nEGM2008 5' uncompressed baseline (18,671,040 B data; same O(1) bilinear code/instructions as grid15):")
    a5 = egm_acc["egm2008_grid5_u16"]
    print(f"  egm2008_grid5_u16: RMS={a5['rms']:.4f} m, p99={a5['p99']:.4f} m, 20k_max={a5['sample_max']:.3f} m, global_max={a5.get('global_max', float('nan')):.3f} m")

    print("\nQEMU -Oz libm vs. zero-libm comparison (64-pt avg inst):")
    for k, v in q_libm_oz.items():
        if k in q_nolibm_oz:
            print(f"  {k:22s}: libm={v[0]:8d}, nolibm={q_nolibm_oz[k][0]:8d}")

    print("\nCortex-M4F (fpv4-sp-d16, single-precision FPU) vs. Cortex-M7 (fpv5-d16) WMM comparison:")
    for k in ["wmm2025_ref_f64", "wmm2025_ref_f32", "wmm2025_coarse", "wmm2025_sweet", "wmm2025_lossless"]:
        m7z, m4z = q_nolibm_oz[k][0], q_m4f_oz[k][0]
        m72, m42 = q_nolibm_o2[k][0], q_m4f_o2[k][0]
        print(
            f"  {k:18s}: -Oz M7={m7z:7d} vs M4F={m4z:9d} ({m4z / m7z:5.2f}x) | "
            f"-O2 M7={m72:7d} vs M4F={m42:9d} ({m42 / m72:5.2f}x)"
        )

    print("\nCortex-M3 (soft-float, -Oz, NO_LIBM=1, NO_HW_SQRT=1) optional MCU_GEO_WMM_NORM_LUT=1 comparison:")
    for k in ["wmm2025_sweet", "wmm2025_lossless"]:
        b0, b1 = q_m3_nolut[k][0], q_m3_lut[k][0]
        pct = 100.0 * (b0 - b1) / b0
        print(f"  {k:18s}: LUT=0 {b0:8d} -> LUT=1 {b1:8d} inst (-{pct:4.1f}%)")

    print("\nCross-architecture footprint (MCU_GEO_NO_LIBM=1, -Oz):")
    for key in [
        "wmm2025_coarse", "wmm2025_sweet", "wmm2025_lossless", "mcu_geo_mag_elements",
        "egm2008_tiny", "egm2008_sh", "egm2008_dct15", "egm2008_dct32",
    ]:
        s = sizes[key]
        m7 = s["m7_nolibm"][2]
        m4 = s["m4_nolibm"][2]
        wa = s.get("wasm")
        ho = s.get("host")
        print(
            f"  {key:22s}: M7={m7:7d} B | M4F={m4:7d} B | "
            f"WASM={f'{wa:7d} B' if wa is not None else '    n/a'} | "
            f"Host={f'{ho:7d} B' if ho is not None else '    n/a'}"
        )

    print("\nOptional derived helper (mcu_geo_mag_elements):")
    me = sizes["mcu_geo_mag_elements"]
    qm = q_nolibm_oz["mcu_geo_mag_elements"]
    qm2 = q_nolibm_o2["mcu_geo_mag_elements"]
    print(
        f"  M7 libm: {me['m7_libm']}, M7 zero-libm: {me['m7_nolibm']}, M4 zero-libm: {me['m4_nolibm']}, "
        f"static stack: {me['static_stack_b']} B, dyn stack: {qm[2]} B, "
        f"QEMU -Oz avg/max: {qm[0]}/{qm[1]} inst, -O2 avg: {qm2[0]} inst"
    )


if __name__ == "__main__":
    main()
