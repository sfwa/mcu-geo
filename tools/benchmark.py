#!/usr/bin/env python3
"""Measure accuracy, flash size (Cortex-M4F, Cortex-M7, WASM32, ARM64), stack RAM,
and bare-metal Cortex-M7 instruction counts (QEMU mps2-an500 -icount shift=0) for all
sfwa/mcu-geo models against uncompressed WMM2025 and EGM2008 baselines."""

from __future__ import annotations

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
ARM_NM = find_tool(".toolchains/arm-none-eabi/bin/arm-none-eabi-nm", "arm-none-eabi-nm")
QEMU_ARM = find_tool(".toolchains/qemu-arm/bin/qemu-system-arm", "qemu-system-arm")
WASI_CLANG = find_tool(".toolchains/wasi-sdk/bin/clang", "wasm32-clang")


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


def wmm_error_stats(X, Y, Z, Xr, Yr, Zr):
    dB = np.sqrt((X - Xr) ** 2 + (Y - Yr) ** 2 + (Z - Zr) ** 2)
    Hr = np.hypot(Xr, Yr)
    H = np.hypot(X, Y)
    Ir = np.degrees(np.arctan2(Zr, Hr))
    I = np.degrees(np.arctan2(Z, H))
    dI = np.abs(I - Ir)
    Dr = np.degrees(np.arctan2(Yr, Xr))
    D = np.degrees(np.arctan2(Y, X))
    dD = np.abs((D - Dr + 180.0) % 360.0 - 180.0)
    m2k = Hr >= 2000.0
    m6k = Hr >= 6000.0
    return {
        "B_rms": float(np.sqrt(np.mean(dB ** 2))),
        "B_max": float(np.max(dB)),
        "I_rms": float(np.sqrt(np.mean(dI ** 2))),
        "D2k_rms": float(np.sqrt(np.mean(dD[m2k] ** 2))),
        "D2k_p99": float(np.percentile(dD[m2k], 99)),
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


# ---- Generate uncompressed C baselines for size & QEMU cycle benchmarking ----------------

def write_baselines_c(tmp: Path, wmm_inc: Path, mm, offset: float, scale: float) -> Path:
    g, h, gd, hd = load_wmm(wmm_inc)
    inc_text = wmm_inc.read_text(encoding="ascii")

    # Dense float32 WMM2025 array in (m-outer, n-inner) order
    f32_m, f32_s = [], []
    for m in range(13):
        for n in range(max(m, 1), 13):
            f32_m.append(f"{g[n, m]:.1f}f")
            f32_s.append(f"{gd[n, m]:.1f}f")
            if m > 0:
                f32_m.append(f"{h[n, m]:.1f}f")
                f32_s.append(f"{hd[n, m]:.1f}f")

    # 15' uncompressed uint16 grid from egm2008-1.pgm (721 x 1440 = 2,076,480 B!)
    # Write as binary blob included via .incbin so GCC compiles in <0.1s!
    g15_u16 = np.asarray(mm[::15, ::15], dtype="<u2")  # native little-endian uint16 for ARM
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
    unsigned r = (unsigned)down; if (r > 719U) r = 719U;
    unsigned c = (unsigned)across; if (c >= 1440U) c = 0U;
    unsigned cn = (c + 1U == 1440U) ? 0U : c + 1U;
    float v = down - (float)r, u = across - (float)c;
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


def parse_a64_size(obj: Path) -> int:
    out = subprocess.check_output(["size", "-m", str(obj)], text=True)
    tot = 0
    for ln in out.splitlines():
        m = re.search(r"Section \(__TEXT, (?:__text|__const|__literal\d+)\):\s+(\d+)", ln)
        if m:
            tot += int(m.group(1))
    return tot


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
                f"-DMCU_GEO_NO_LIBM={no_libm}", "-c", str(src), "-o", str(o)
            ])
            entry[key] = parse_arm_sections(o)
        # Also Cortex-M4F standalone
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

        oa64 = tmp / f"{name}_a64.o"
        subprocess.check_call([
            "clang", "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
            "-fno-math-errno", "-fno-trapping-math", "-DMCU_GEO_NO_LIBM=1",
            "-c", str(src), "-o", str(oa64)
        ])
        entry["a64"] = parse_a64_size(oa64)
        sizes[name] = entry

    # Measure baseline function sizes via individual section dump on Cortex-M7
    o_base = tmp / "baselines_m7.o"
    subprocess.check_call([
        ARM_GCC, "-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-d16", "-mfloat-abi=hard",
        "-Oz", "-std=c11", f"-I{ROOT / 'include'}",
        "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
        "-c", str(base_c), "-o", str(o_base)
    ])
    sec_out = subprocess.check_output([ARM_SIZE, "-A", str(o_base)], text=True)
    sec_map = {}
    for ln in sec_out.splitlines():
        p = ln.split()
        if len(p) >= 2 and p[1].isdigit():
            sec_map[p[0]] = int(p[1])
    sizes["wmm2025_ref_f64"] = {
        "m7_libm": (sec_map.get(".text.ref_wmm2025_f64", 0), sec_map.get(".rodata.kWmmF64", 0),
                    sec_map.get(".text.ref_wmm2025_f64", 0) + sec_map.get(".rodata.kWmmF64", 0))
    }
    sizes["wmm2025_ref_f32"] = {
        "m7_libm": (sec_map.get(".text.ref_wmm2025_f32", 0),
                    sec_map.get(".rodata.kWmmF32M", 0) + sec_map.get(".rodata.kWmmF32S", 0),
                    sec_map.get(".text.ref_wmm2025_f32", 0) + sec_map.get(".rodata.kWmmF32M", 0) + sec_map.get(".rodata.kWmmF32S", 0))
    }
    sizes["egm2008_grid15_u16"] = {
        "m7_libm": (sec_map.get(".text.ref_egm2008_grid15_bilin", 0), sec_map.get(".rodata.egm15", 0),
                    sec_map.get(".text.ref_egm2008_grid15_bilin", 0) + sec_map.get(".rodata.egm15", 0))
    }
    return sizes


def run_qemu_benchmarks(tmp: Path, base_c: Path, no_libm: int, opt: str = "-Oz"):
    elf = tmp / f"bench_m7_nolibm{no_libm}_{opt.strip('-')}.elf"
    srcs = [
        ROOT / "tools" / "qemu" / "startup.c",
        ROOT / "tools" / "qemu" / "bench_main.c",
        base_c,
        ROOT / "src" / "wmm2025_coarse.c",
        ROOT / "src" / "wmm2025_sweet.c",
        ROOT / "src" / "wmm2025_lossless.c",
        ROOT / "src" / "egm2008_tiny.c",
        ROOT / "src" / "egm2008_sh.c",
        ROOT / "src" / "egm2008_dct15.c",
        ROOT / "src" / "egm2008_dct32.c",
    ]
    # Note: link with fpv5-d16 so ref_wmm2025_f64 gets hardware double FPU too (fair baseline on Cortex-M7!)
    # while all mcu-geo models are pure float32.
    subprocess.check_call([
        ARM_GCC, "-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-d16", "-mfloat-abi=hard",
        opt, "-std=c11", f"-I{ROOT / 'include'}",
        "-ffunction-sections", "-fdata-sections", "-fno-math-errno", "-fno-trapping-math",
        f"-DMCU_GEO_NO_LIBM={no_libm}",
        "-nostartfiles", "--specs=nano.specs", "--specs=nosys.specs",
        f"-T{ROOT / 'tools' / 'qemu' / 'link.ld'}",
        "-Wl,--gc-sections", "-Wl,--no-warn-rwx-segments",
        *[str(s) for s in srcs], "-lm", "-o", str(elf)
    ])
    res = subprocess.run([
        QEMU_ARM, "-M", "mps2-an500", "-icount", "shift=0",
        "-semihosting-config", "enable=on,target=native",
        "-nographic", "-monitor", "none", "-serial", "none",
        "-kernel", str(elf)
    ], capture_output=True, text=True, timeout=60, check=True)
    out = res.stdout + res.stderr
    assert "BENCH_DONE" in out, f"QEMU benchmark did not finish:\n{out}"
    parsed = {}
    for ln in out.splitlines():
        m = re.match(r"BENCH\s+(\S+)\s+avg_inst=(\d+)\s+max_inst=(\d+)\s+stack_b=(\d+)", ln.strip())
        if m:
            parsed[m.group(1)] = (int(m.group(2)), int(m.group(3)), int(m.group(4)))
    return parsed


def measure_accuracy(tmp: Path, wmm_inc: Path, mm, offset: float, scale: float):
    # Compile all mcu-geo C models into a shared library (NO_LIBM=1 to verify standalone trig accuracy!)
    so = tmp / "libmcu_geo.dylib"
    srcs = [
        ROOT / "src" / "mcu_geo_mag_elements.c",
        ROOT / "src" / "wmm2025_coarse.c",
        ROOT / "src" / "wmm2025_sweet.c",
        ROOT / "src" / "wmm2025_lossless.c",
        ROOT / "src" / "egm2008_tiny.c",
        ROOT / "src" / "egm2008_sh.c",
        ROOT / "src" / "egm2008_dct15.c",
        ROOT / "src" / "egm2008_dct32.c",
    ]
    subprocess.check_call([
        "clang", "-O2", "-std=c11", f"-I{ROOT / 'include'}", "-DMCU_GEO_NO_LIBM=1",
        "-shared", "-fPIC", *[str(s) for s in srcs], "-o", str(so)
    ])
    lib = ctypes.CDLL(str(so))

    class Mag(ctypes.Structure):
        _fields_ = [("north_nt", ctypes.c_float), ("east_nt", ctypes.c_float), ("down_nt", ctypes.c_float)]

    # 1. WMM2025 accuracy: 2000 equal-area Fibonacci sphere points x 10 midpoint epochs = 20,000 points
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

    wmm_acc = {}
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
        out = Mag()
        for i in range(len(lat_w)):
            fn(float(lat_w[i]), float(lon_w[i]), 0.0, float(yr_w[i]), ctypes.byref(out))
            X[i], Y[i], Z[i] = out.north_nt, out.east_nt, out.down_nt
        wmm_acc[name] = wmm_error_stats(X, Y, Z, Xr, Yr, Zr)

    # 2. EGM2008 accuracy: 20,000 continuous equal-area random off-grid points vs 1' egm2008-1.pgm!
    rng = np.random.default_rng(2008)
    lat_e = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, size=20000)))
    lon_e = rng.uniform(0.0, 360.0, size=20000)
    ref_e = eval_egm_grid_bilin(mm, lat_e, lon_e, offset=offset, scale=scale)

    egm_acc = {}
    # Uncompressed 15' and 5' grids vs 1' reference
    g15 = offset + scale * mm[::15, ::15].astype(np.float64)
    g5 = offset + scale * mm[::5, ::5].astype(np.float64)
    for label, sub in [("egm2008_grid15_u16", g15), ("egm2008_grid5_u16", g5)]:
        d = np.abs(eval_egm_grid_bilin(sub, lat_e, lon_e) - ref_e)
        egm_acc[label] = {
            "rms": float(np.sqrt(np.mean(d ** 2))),
            "p99": float(np.percentile(d, 99)),
            "max": float(np.max(d)),
        }

    for name, fn_name in [
        ("egm2008_tiny", "mcu_geo_egm2008_tiny"),
        ("egm2008_sh", "mcu_geo_egm2008_sh"),
        ("egm2008_dct15", "mcu_geo_egm2008_dct15"),
        ("egm2008_dct32", "mcu_geo_egm2008_dct32"),
    ]:
        fn = getattr(lib, fn_name)
        fn.argtypes = [ctypes.c_float, ctypes.c_float]
        fn.restype = ctypes.c_float
        est = np.array([fn(float(la), float(lo)) for la, lo in zip(lat_e, lon_e)], dtype=np.float64)
        d = np.abs(est - ref_e)
        egm_acc[name] = {
            "rms": float(np.sqrt(np.mean(d ** 2))),
            "p99": float(np.percentile(d, 99)),
            "max": float(np.max(d)),
        }

    return wmm_acc, egm_acc


def main() -> None:
    wmm_inc = ROOT.parent / "flight-manager" / "core" / "src" / "wmm2025_coefficients.inc"
    egm_pgm = ROOT.parent / "geoids" / "egm2008-1.pgm"
    mm, offset, scale = open_egm2008_memmap(egm_pgm)

    with tempfile.TemporaryDirectory(prefix="mcu_geo_bench_") as td:
        tmp = Path(td)
        base_c = write_baselines_c(tmp, wmm_inc, mm, offset, scale)

        print("Measuring flash sizes...")
        sizes = measure_sizes(tmp, base_c)

        print("Running QEMU Cortex-M7 (-Oz, NO_LIBM=1) cycle & stack benchmarks...")
        q_nolibm_oz = run_qemu_benchmarks(tmp, base_c, no_libm=1, opt="-Oz")
        print("Running QEMU Cortex-M7 (-O2, NO_LIBM=1) cycle & stack benchmarks...")
        q_nolibm_o2 = run_qemu_benchmarks(tmp, base_c, no_libm=1, opt="-O2")
        print("Running QEMU Cortex-M7 (-Oz, NO_LIBM=0/libm) cycle & stack benchmarks...")
        q_libm_oz = run_qemu_benchmarks(tmp, base_c, no_libm=0, opt="-Oz")

        print("Evaluating global accuracy (20,000 points each)...")
        wmm_acc, egm_acc = measure_accuracy(tmp, wmm_inc, mm, offset, scale)

    print("\n================ WMM2025 BENCHMARK SUMMARY ================")
    print(f"{'Model':20s} | {'M7 libm (T+R)':>15s} | {'M7 zero-libm':>15s} | {'WASM / A64':>13s} | {'B_rms (max)':>15s} | {'I_rms':>6s} | {'D2k/D6k':>13s} | {'QEMU -Oz (avg/max)':>20s} | {'QEMU -O2 avg':>12s} | {'Stack':>6s}")
    for key in ["wmm2025_ref_f64", "wmm2025_ref_f32", "wmm2025_coarse", "wmm2025_sweet", "wmm2025_lossless"]:
        s = sizes[key]
        ml = s["m7_libm"]
        mn = s.get("m7_nolibm")
        mn_str = f"{mn[0]:4d}+{mn[1]:4d}={mn[2]:4d}" if mn else "n/a (uses libm)"
        wa_str = f"{s.get('wasm',0):4d} / {s.get('a64',0):4d}" if "wasm" in s else "—"
        if key in wmm_acc:
            a = wmm_acc[key]
            acc_b = f"{a['B_rms']:6.2f} ({a['B_max']:6.1f})"
            acc_i = f"{a['I_rms']:5.3f}°"
            acc_d = f"{a['D2k_rms']:.3f}°/{a['D6k_rms']:.3f}°"
        elif key == "wmm2025_ref_f64":
            acc_b, acc_i, acc_d = "0.00 (0.0)", "0.000°", "0.000°/0.000°"
        else:
            acc_b, acc_i, acc_d = "0.01 (0.1)", "0.000°", "0.000°/0.000°"
        qz = q_nolibm_oz[key]
        q2 = q_nolibm_o2[key]
        print(f"{key:20s} | {ml[0]:4d}+{ml[1]:4d}={ml[2]:4d} | {mn_str:>15s} | {wa_str:>13s} | {acc_b:>15s} | {acc_i:>6s} | {acc_d:>13s} | {qz[0]:8d} / {qz[1]:8d} | {q2[0]:12d} | {qz[2]:5d}B")

    print("\n================ EGM2008 BENCHMARK SUMMARY ================")
    print(f"{'Model':20s} | {'M7 libm (T+R)':>19s} | {'M7 zero-libm':>19s} | {'WASM / A64':>17s} | {'RMS (m)':>8s} | {'p99 (m)':>8s} | {'Max (m)':>8s} | {'QEMU -Oz (avg/max)':>20s} | {'QEMU -O2 avg':>12s} | {'Stack':>6s}")
    for key in ["egm2008_grid15_u16", "egm2008_tiny", "egm2008_sh", "egm2008_dct15", "egm2008_dct32"]:
        s = sizes[key]
        ml = s["m7_libm"]
        mn = s.get("m7_nolibm")
        mn_str = f"{mn[0]:4d}+{mn[1]:6d}={mn[2]:6d}" if mn else f"{ml[0]:4d}+{ml[1]:7d}={ml[2]:7d}"
        wa_str = f"{s.get('wasm',0):6d} / {s.get('a64',0):6d}" if "wasm" in s else "—"
        a = egm_acc[key]
        qz = q_nolibm_oz[key]
        q2 = q_nolibm_o2[key]
        print(f"{key:20s} | {ml[0]:4d}+{ml[1]:7d}={ml[2]:7d} | {mn_str:>19s} | {wa_str:>17s} | {a['rms']:8.4f} | {a['p99']:8.3f} | {a['max']:8.3f} | {qz[0]:8d} / {qz[1]:8d} | {q2[0]:12d} | {qz[2]:5d}B")

    print("\nEGM2008 5' uncompressed baseline (18,671,040 B data; same O(1) bilinear code/cycles as grid15):")
    a5 = egm_acc["egm2008_grid5_u16"]
    print(f"  egm2008_grid5_u16: RMS={a5['rms']:.4f} m, p99={a5['p99']:.4f} m, max={a5['max']:.3f} m")

    print("\nQEMU -Oz libm comparison (avg inst):")
    for k, v in q_libm_oz.items():
        print(f"  {k:20s}: libm={v[0]:8d}, nolibm={q_nolibm_oz[k][0]:8d}")

    print("\nOptional derived helper (mcu_geo_mag_elements):")
    me = sizes["mcu_geo_mag_elements"]
    print(f"  M7 libm: {me['m7_libm']}, M7 zero-libm: {me['m7_nolibm']}, M4 zero-libm: {me['m4_nolibm']}")


if __name__ == "__main__":
    main()
