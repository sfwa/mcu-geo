#!/usr/bin/env python3
"""Generate packed C data headers for all sfwa/mcu-geo WMM2025 and EGM2008 models.

Usage:
    python3 tools/generate_tables.py \
        --wmm ../flight-manager/core/src/wmm2025_coefficients.inc \
        --egm2008 ../geoids/egm2008-1.pgm

Supports either NOAA's WMM.COF text format or C brace-initializer rows
({n, m, g, h, g_rate, h_rate}) for WMM2025, and GeographicLib's 16-bit PGM
format (egm2008-1.pgm) for EGM2008.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import time
from pathlib import Path

import numpy as np
from scipy.fft import dctn

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "src" / "data"


# ---- WMM2025 loader -----------------------------------------------------------------------

_NUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_WS_RE = re.compile(r"\s*")
_WMM_C_ROW_SCAN_RE = re.compile(
    rf"\{{\s*(\d+)\s*,\s*(\d+)\s*,"
    rf"\s*({_NUM})[fF]?\s*,"
    rf"\s*({_NUM})[fF]?\s*,"
    rf"\s*({_NUM})[fF]?\s*,"
    rf"\s*({_NUM})[fF]?\s*\}}\s*,?"
)
_WMM_COF_SENTINEL_RE = re.compile(r"^9{10,}$")


def load_wmm(path: Path):
    text = path.read_text(encoding="ascii")
    # Strip C block comments and // line comments for C initializer detection/parsing.
    no_block = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    c_text = "\n".join(line.split("//", 1)[0] for line in no_block.splitlines())

    g = np.zeros((13, 13), dtype=np.float64)
    h = np.zeros((13, 13), dtype=np.float64)
    gd = np.zeros((13, 13), dtype=np.float64)
    hd = np.zeros((13, 13), dtype=np.float64)
    expected = {(n, m) for n in range(1, 13) for m in range(0, n + 1)}
    seen: set[tuple[int, int]] = set()

    def record(n: int, m: int, gv: float, hv: float, gdv: float, hdv: float) -> None:
        if (n, m) not in expected:
            raise ValueError(f"Out-of-range WMM2025 degree/order ({n}, {m}) in {path}")
        if (n, m) in seen:
            raise ValueError(f"Duplicate WMM2025 coefficient ({n}, {m}) in {path}")
        if not all(math.isfinite(x) for x in (gv, hv, gdv, hdv)):
            raise ValueError(f"Non-finite WMM2025 coefficient at ({n}, {m}) in {path}")
        seen.add((n, m))
        g[n, m], h[n, m], gd[n, m], hd[n, m] = gv, hv, gdv, hdv

    if "{" in c_text:
        # C brace-initializer format ({n, m, g, h, gd, hd}); independent of line breaks.
        pos = 0
        n_text = len(c_text)
        while pos < n_text:
            ws = _WS_RE.match(c_text, pos)
            if ws:
                pos = ws.end()
                if pos >= n_text:
                    break
            m_row = _WMM_C_ROW_SCAN_RE.match(c_text, pos)
            if not m_row:
                snippet = c_text[pos : pos + 60].splitlines()[0]
                raise ValueError(f"Malformed WMM2025 C initializer near {snippet!r} in {path}")
            n_s, m_s, gv, hv, gdv, hdv = m_row.groups()
            record(int(n_s), int(m_s), float(gv), float(hv), float(gdv), float(hdv))
            pos = m_row.end()
    else:
        # Standard NOAA WMM.COF format: header line followed by n m g h gd hd rows and 999... sentinel
        raw_lines = [line.strip() for line in text.splitlines() if line.strip()]
        if not raw_lines:
            raise ValueError(f"Empty WMM.COF file: {path}")
        hdr = raw_lines[0].split()
        if len(hdr) < 2:
            raise ValueError(f"Malformed WMM.COF header in {path}: {raw_lines[0]!r}")
        try:
            epoch = float(hdr[0])
        except ValueError as exc:
            raise ValueError(f"Invalid WMM.COF epoch in {path}: {hdr[0]!r}") from exc
        model_norm = hdr[1].upper().replace("-", "")
        if abs(epoch - 2025.0) > 1e-6 or model_norm != "WMM2025":
            raise ValueError(
                f"Expected WMM-2025 epoch 2025.0 in {path}, got model={hdr[1]!r} epoch={hdr[0]!r}"
            )
        for line in raw_lines[1:]:
            if _WMM_COF_SENTINEL_RE.match(line):
                break
            parts = line.split()
            if len(parts) != 6:
                raise ValueError(f"Malformed WMM.COF row in {path}: {line!r}")
            try:
                n, m = int(parts[0]), int(parts[1])
                gv, hv, gdv, hdv = (float(p) for p in parts[2:6])
            except ValueError as exc:
                raise ValueError(f"Invalid numeric WMM.COF row in {path}: {line!r}") from exc
            record(n, m, gv, hv, gdv, hdv)

    missing = sorted(expected - seen)
    if missing:
        raise ValueError(
            f"Incomplete WMM2025 coefficients in {path}: missing {len(missing)} pair(s), "
            f"first missing {missing[:5]}"
        )
    return g, h, gd, hd


# ---- EGM2008 PGM loader -------------------------------------------------------------------

def open_egm2008_memmap(path: Path):
    with open(path, "rb") as f:
        hdr = f.read(1024)
    if hdr[:2] != b"P5":
        raise ValueError(f"{path} is not a binary P5 PGM file")
    at = 2
    offset = scale = None
    nums = []
    while len(nums) < 3:
        while hdr[at] in b" \t\r\n":
            at += 1
        if hdr[at] == ord("#"):
            end = hdr.index(b"\n", at)
            line = hdr[at + 1 : end].decode("ascii").strip()
            if line.startswith("Offset "):
                offset = float(line.split()[1])
            elif line.startswith("Scale "):
                scale = float(line.split()[1])
            at = end + 1
            continue
        end = at
        while hdr[end] not in b" \t\r\n":
            end += 1
        nums.append(int(hdr[at:end]))
        at = end
    at += 1  # single whitespace after maxval
    cols, rows, maxval = nums
    if maxval != 65535 or offset is None or scale is None:
        raise ValueError(f"Unsupported PGM header in {path}")
    mm = np.memmap(path, dtype=">u2", mode="r", offset=at, shape=(rows, cols))
    return mm, offset, scale


# ---- Formatting & bitstream utilities -----------------------------------------------------

class BitWriter:
    def __init__(self):
        self.bits: list[int] = []

    def __len__(self) -> int:
        return len(self.bits)

    def push_bit(self, b: int) -> None:
        self.bits.append(b & 1)

    def push_ubits(self, val: int, w: int) -> None:
        for i in range(w):
            self.bits.append((val >> i) & 1)

    def push_sbits(self, val: int, w: int) -> None:
        lo = -(1 << (w - 1))
        hi = (1 << (w - 1)) - 1
        if not (lo <= val <= hi):
            raise ValueError(f"Value {val} does not fit in signed {w}-bit integer [{lo}, {hi}]")
        u = val & ((1 << w) - 1)
        self.push_ubits(u, w)

    def push_rice(self, sval: int, k: int) -> None:
        u = (sval << 1) if sval >= 0 else ((-sval << 1) - 1)
        qv = u >> k
        for _ in range(qv):
            self.bits.append(1)
        self.bits.append(0)
        self.push_ubits(u, k)

    def push_eg0(self, sval: int) -> None:
        u = (sval << 1) if sval >= 0 else ((-sval << 1) - 1)
        x = u + 1
        z = x.bit_length() - 1
        if z > 11:
            raise ValueError(
                f"Exp-Golomb-0 prefix length z={z} exceeds guaranteed 25-bit peek window (val={sval})"
            )
        rem = x - (1 << z)
        for _ in range(z):
            self.bits.append(0)
        self.bits.append(1)
        self.push_ubits(rem, z)

    def to_bytes_padded(self, guard_bytes: int = 3) -> bytes:
        nbytes = (len(self.bits) + 7) // 8
        out = bytearray(nbytes + guard_bytes)
        for i, bit in enumerate(self.bits):
            if bit:
                out[i >> 3] |= 1 << (i & 7)
        return bytes(out)


def bits_needed_signed(vals) -> int:
    if len(vals) == 0 or all(v == 0 for v in vals):
        return 0
    lo, hi = int(min(vals)), int(max(vals))
    b = 1
    while not (-(1 << (b - 1)) <= lo and hi < (1 << (b - 1))):
        b += 1
    return b


def fmt_c_array(values, per_line: int = 16, hex_fmt: bool = False) -> str:
    lines = []
    for i in range(0, len(values), per_line):
        chunk = values[i : i + per_line]
        if hex_fmt:
            s = ", ".join(f"0x{int(v):02x}U" for v in chunk)
        else:
            s = ", ".join(str(int(v)) for v in chunk)
        lines.append("    " + s + ",")
    return "\n".join(lines)


def render_header(guard: str, comment: str, body: str) -> str:
    content = (
        f"/*\n * {comment}\n * Auto-generated by tools/generate_tables.py -- do not edit by hand.\n */\n"
        f"#ifndef {guard}\n#define {guard}\n\n#include <stdint.h>\n\n{body}\n#endif /* {guard} */\n"
    )
    # Validate pure ASCII upfront before staging/publishing
    content.encode("ascii")
    return content


def commit_staged_headers(out_dir: Path, staged: list[tuple[str, str]]) -> None:
    """Write all generated headers to temporary files first, then atomically replace."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    tmp_pairs: list[tuple[Path, Path]] = []
    try:
        for filename, content in staged:
            dst = out_dir / filename
            tmp = out_dir / f".{filename}.tmp.{pid}"
            tmp.write_text(content, encoding="ascii")
            tmp_pairs.append((tmp, dst))
        for tmp, dst in tmp_pairs:
            os.replace(tmp, dst)
    except Exception:
        for tmp, _ in tmp_pairs:
            try:
                if tmp.exists():
                    tmp.unlink()
            except OSError:
                pass
        raise


# ---- WMM2025 generators -------------------------------------------------------------------

def generate_wmm_coarse(g, h, gd, hd) -> tuple[str, str]:
    N = 5
    g27 = g + 2.5 * gd
    h27 = h + 2.5 * hd
    g10_off = float(g27[1, 0])
    g_mod = g27.copy()
    g_mod[1, 0] = 0.0

    exps = []
    for n in range(1, N + 1):
        vals = [g_mod[n, m] for m in range(n + 1)] + [h27[n, m] for m in range(1, n + 1)]
        best_e, best_k = 1e99, 0
        for k in range(-8, 12):
            step = 2.0 ** k
            e = sum((max(-128, min(127, int(round(v / step)))) * step - v) ** 2 for v in vals)
            if e < best_e:
                best_e, best_k = e, k
        exps.append(127 + best_k)

    m8 = []
    for m in range(N + 1):
        for n in range(max(m, 1), N + 1):
            step = 2.0 ** (exps[n - 1] - 127)
            m8.append(max(-128, min(127, int(round(g_mod[n, m] / step)))))
            if m > 0:
                m8.append(max(-128, min(127, int(round(h27[n, m] / step)))))

    body = (
        f"#define WMM2025_COARSE_NMAX       {N}U\n"
        f"#define WMM2025_COARSE_G10_OFFSET ({g10_off:.1f}f)\n\n"
        f"static const int8_t wmm2025_coarse_m8[{len(m8)}] = {{\n{fmt_c_array(m8, 12)}\n}};\n\n"
        f"static const uint8_t wmm2025_coarse_exp[{len(exps)}] = {{\n{fmt_c_array(exps, 12)}\n}};\n"
    )
    content = render_header(
        "MCU_GEO_WMM2025_COARSE_DATA_H",
        "WMM2025 coarse spherical (N=5, centred 2027.5, int8 + g10 offset).",
        body,
    )
    print(f"  wmm2025_coarse_data.h: {len(m8) + len(exps)} B data")
    return "wmm2025_coarse_data.h", content


def generate_wmm_bitpack(
    filename: str, guard: str, prefix: str, comment: str, g, h, gd, hd, N: int, Nsv: int, qm: float, qs: float, ref_yr: float
) -> tuple[str, str]:
    if not (math.isfinite(qm) and qm > 0.0 and math.isfinite(qs) and qs > 0.0):
        raise ValueError(f"{filename}: quantization steps must be positive and finite (qm={qm}, qs={qs})")
    gm0 = g if ref_yr == 2025.0 else g + 2.5 * gd
    hm0 = h if ref_yr == 2025.0 else h + 2.5 * hd

    bm, bs = [], []
    for n in range(1, N + 1):
        m_ints = [int(round(gm0[n, m] / qm)) for m in range(n + 1)] + [
            int(round(hm0[n, m] / qm)) for m in range(1, n + 1)
        ]
        bm.append(bits_needed_signed(m_ints))
        if n <= Nsv:
            s_ints = [int(round(gd[n, m] / qs)) for m in range(n + 1)] + [
                int(round(hd[n, m] / qs)) for m in range(1, n + 1)
            ]
            bs.append(bits_needed_signed(s_ints))
        else:
            bs.append(0)

    bw = BitWriter()
    for m in range(N + 1):
        for n in range(max(m, 1), N + 1):
            wm, ws = bm[n - 1], bs[n - 1]
            bw.push_sbits(int(round(gm0[n, m] / qm)), wm)
            if ws > 0:
                bw.push_sbits(int(round(gd[n, m] / qs)), ws)
            if m > 0:
                bw.push_sbits(int(round(hm0[n, m] / qm)), wm)
                if ws > 0:
                    bw.push_sbits(int(round(hd[n, m] / qs)), ws)

    raw = bw.to_bytes_padded(guard_bytes=3)
    base_m = max(0, max(bm) - 15)
    if not all(0 <= b - base_m <= 15 for b in bm) or not all(0 <= b <= 15 for b in bs):
        raise ValueError(f"{filename}: bit widths exceed 4-bit nibble metadata (bm={bm}, bs={bs})")
    meta = [((bm[i] - base_m) << 4) | bs[i] for i in range(N)]

    P = prefix.upper()
    p = prefix.lower()
    body = (
        f"#define {P}_NMAX     {N}U\n"
        f"#define {P}_BASE_M   {base_m}U\n"
        f"#define {P}_Q_MAIN   ({qm:.9e}f)\n"
        f"#define {P}_REF_YEAR ({ref_yr:.1f}f)\n"
        f"#define {P}_SV_RATIO ({qs / qm:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(raw) - 3} payload bytes + 3 zero guard bytes). */\n"
        f"static const uint8_t {p}_data[{len(raw)}] = {{\n{fmt_c_array(raw, 16, hex_fmt=True)}\n}};\n\n"
        f"static const uint8_t {p}_meta[{len(meta)}] = {{\n{fmt_c_array(meta, 16, hex_fmt=True)}\n}};\n"
    )
    content = render_header(guard, comment, body)
    print(f"  {filename}: {len(raw)} B payload (+3 guard) + {len(meta)} B meta = {len(raw) + len(meta)} B")
    return filename, content


# ---- EGM2008 generators -------------------------------------------------------------------

def fit_egm2008_tiny_grid(g5: np.ndarray) -> np.ndarray:
    """Area-weighted (cos lat) least-squares bilinear fit onto the 13x24 grid with fixed poles."""
    rows, cols = g5.shape
    if (rows, cols) != (2161, 4320):
        raise ValueError(f"Expected 5' grid shape (2161, 4320), got {g5.shape}")
    npole = float(g5[0, 0])
    spole = float(g5[2160, 0])

    # Fine interior rows 1..2159 (poles have zero area weight and are held exact)
    r_idx = np.arange(1, rows - 1, dtype=np.float64)
    w_lat = np.cos(np.deg2rad(90.0 - r_idx / 12.0))
    down = r_idx / 180.0
    ri = np.minimum(np.floor(down).astype(np.int32), 11)
    v = down - ri
    A_lat = np.zeros((len(r_idx), 13), dtype=np.float64)
    row_range = np.arange(len(r_idx))
    A_lat[row_range, ri] = 1.0 - v
    A_lat[row_range, ri + 1] = v

    # Fine columns 0..4319 (cyclic modulo 24)
    c_idx = np.arange(cols, dtype=np.float64)
    across = c_idx / 180.0
    ci = np.floor(across).astype(np.int32) % 24
    u = across - np.floor(across)
    A_lon = np.zeros((cols, 24), dtype=np.float64)
    col_range = np.arange(cols)
    A_lon[col_range, ci] = 1.0 - u
    A_lon[col_range, (ci + 1) % 24] = u

    # Subtract fixed pole contributions and solve separable weighted normal equations
    R = g5[1:-1, :] - A_lat[:, 0:1] * npole - A_lat[:, 12:13] * spole
    A_i = A_lat[:, 1:12]  # (2159, 11)
    M_lat = A_i.T @ (w_lat[:, None] * A_i)  # (11, 11)
    M_lon = A_lon.T @ A_lon  # (24, 24)
    RHS = (A_i.T * w_lat[None, :]) @ R @ A_lon  # (11, 24)
    X_int = np.linalg.solve(M_lon.T, np.linalg.solve(M_lat, RHS).T).T

    sub = np.empty((13, 24), dtype=np.float64)
    sub[0, :] = npole
    sub[1:12, :] = X_int
    sub[12, :] = spole
    return sub


def generate_egm2008_tiny(g5: np.ndarray, mode: str = "sampled") -> tuple[str, str]:
    if mode == "sampled":
        # Direct 15 deg x 15 deg node sampling from 5' grid (stride 180 = 15 * 12) -> 13 x 24
        sub = g5[::180, ::180]
        comment = "EGM2008 15 deg x 15 deg uint8 bilinear grid."
    elif mode == "fitted":
        sub = fit_egm2008_tiny_grid(g5)
        comment = "EGM2008 15 deg x 15 deg uint8 bilinear grid (latitude-weighted least-squares fit, fixed poles)."
    else:
        raise ValueError(f"Unsupported tiny mode: {mode!r} (expected 'sampled' or 'fitted')")

    sr, sc = sub.shape
    if (sr, sc) != (13, 24):
        raise ValueError(f"Expected tiny grid shape (13, 24), got {(sr, sc)}")
    offset = -108.0
    scale = 0.76
    q = np.clip(np.rint((sub - offset) / scale), 0, 255).astype(np.uint8).ravel()
    body = (
        f"#define EGM2008_TINY_ROWS   {sr}U\n"
        f"#define EGM2008_TINY_COLS   {sc}U\n"
        f"#define EGM2008_TINY_OFFSET ({offset:.1f}f)\n"
        f"#define EGM2008_TINY_SCALE  ({scale:.4f}f)\n\n"
        f"static const uint8_t egm2008_tiny_grid[{len(q)}] = {{\n{fmt_c_array(q, 16)}\n}};\n"
    )
    content = render_header("MCU_GEO_EGM2008_TINY_DATA_H", comment, body)
    print(f"  egm2008_tiny_data.h ({mode}): {len(q)} B data")
    return "egm2008_tiny_data.h", content


def compute_sht_egm2008(g5: np.ndarray, L_max: int = 100):
    """Exact 4pi-normalized spherical harmonic transform on the 5' (2161x4320) grid."""
    rows, cols = g5.shape
    M = rows - 1  # 2160
    F = np.fft.rfft(g5, axis=1) / cols
    A = np.zeros((rows, L_max + 1), dtype=np.float64)
    B = np.zeros((rows, L_max + 1), dtype=np.float64)
    A[:, 0] = F[:, 0].real
    A[:, 1 : L_max + 1] = 2.0 * F[:, 1 : L_max + 1].real
    B[:, 1 : L_max + 1] = -2.0 * F[:, 1 : L_max + 1].imag

    theta = np.linspace(0.0, np.pi, rows)
    k = np.arange(0, M + 1, 2)
    c_k = np.full(len(k), 2.0, dtype=np.float64)
    c_k[0] = 1.0
    c_k[-1] = 1.0
    rhs = c_k * (2.0 / (1.0 - k * k))
    w = (np.cos(np.outer(theta, k)) @ rhs) / M
    w[0] *= 0.5
    w[-1] *= 0.5
    if abs(float(np.sum(w)) - 2.0) >= 1e-12:
        raise ValueError(f"Clenshaw-Curtis quadrature weight sum error: {float(np.sum(w))}")

    x = np.cos(theta)
    s = np.sin(theta)
    C = np.zeros((L_max + 1, L_max + 1), dtype=np.float64)
    S = np.zeros((L_max + 1, L_max + 1), dtype=np.float64)

    p_mm = np.ones(rows, dtype=np.float64)
    for m in range(L_max + 1):
        if m == 1:
            p_mm = math.sqrt(3.0) * s
        elif m >= 2:
            p_mm = math.sqrt((2.0 * m + 1.0) / (2.0 * m)) * s * p_mm
        norm = 0.5 if m == 0 else 0.25
        wa = w * A[:, m] * norm
        wb = w * B[:, m] * norm

        p0 = np.zeros(rows, dtype=np.float64)
        p1 = p_mm.copy()
        C[m, m] = np.dot(wa, p1)
        if m > 0:
            S[m, m] = np.dot(wb, p1)

        for n in range(m + 1, L_max + 1):
            denom = (n - m) * (n + m)
            a_nm = math.sqrt((2.0 * n + 1.0) * (2.0 * n - 1.0) / denom)
            if n == m + 1:
                p = a_nm * x * p1
            else:
                b_nm = math.sqrt(
                    (2.0 * n + 1.0) * (n - m - 1.0) * (n + m - 1.0) / ((2.0 * n - 3.0) * denom)
                )
                p = a_nm * x * p1 - b_nm * p0
            C[n, m] = np.dot(wa, p)
            if m > 0:
                S[n, m] = np.dot(wb, p)
            p0 = p1
            p1 = p
    return C, S


def generate_egm2008_sh(g5: np.ndarray, q: float = 0.0625) -> tuple[str, str]:
    if not (math.isfinite(q) and q > 0.0):
        raise ValueError(f"egm2008_sh_data.h: quantization step must be positive and finite (q={q})")
    C, S = compute_sht_egm2008(g5, L_max=110)
    widths = []
    L_eff = 0
    for n in range(C.shape[0]):
        vals = np.concatenate([C[n, : n + 1], S[n, 1 : n + 1]])
        qi = np.rint(vals / q).astype(np.int64)
        mse_q = float(np.sum((qi * q - vals) ** 2))
        mse_0 = float(np.sum(vals ** 2))
        if mse_q < mse_0 and np.any(qi != 0):
            b = bits_needed_signed(qi)
            if b > 15:
                raise ValueError(f"egm2008_sh_data.h: degree {n} requires {b} bits (> 15 nibble max)")
            widths.append(b)
            L_eff = n
        else:
            widths.append(0)
    widths = widths[: L_eff + 1]

    # Per-order last nonzero quantized degree: trims trailing zero tail from both flash and loops.
    n_end = []
    M_eff = 0
    for m in range(L_eff + 1):
        last_n = -1
        for n in range(m, L_eff + 1):
            if widths[n] > 0:
                cq = int(round(C[n, m] / q))
                sq = int(round(S[n, m] / q)) if m > 0 else 0
                if cq != 0 or sq != 0:
                    last_n = n
        if last_n >= m:
            n_end.append(last_n)
            M_eff = m
        else:
            n_end.append(0)
    if not (n_end and n_end[0] >= 0 and all(0 <= x <= 255 for x in n_end)):
        raise ValueError(f"egm2008_sh_data.h: invalid per-order end table (L_eff={L_eff})")
    n_end = n_end[: M_eff + 1]

    bw = BitWriter()
    steps = 0
    for m in range(M_eff + 1):
        if n_end[m] < m:
            continue
        for n in range(m, n_end[m] + 1):
            steps += 1
            w = widths[n]
            if w > 0:
                bw.push_sbits(int(round(C[n, m] / q)), w)
                if m > 0:
                    bw.push_sbits(int(round(S[n, m] / q)), w)

    raw = bw.to_bytes_padded(guard_bytes=3)
    w_nib = []
    for i in range(0, len(widths), 2):
        lo = widths[i]
        hi = widths[i + 1] if i + 1 < len(widths) else 0
        w_nib.append((hi << 4) | lo)

    body = (
        f"#define EGM2008_SH_LMAX {L_eff}U\n"
        f"#define EGM2008_SH_MMAX {M_eff}U\n"
        f"#define EGM2008_SH_Q    ({q:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(raw) - 3} payload bytes + 3 zero guard bytes), {steps} steps. */\n"
        f"static const uint8_t egm2008_sh_data[{len(raw)}] = {{\n{fmt_c_array(raw, 16, hex_fmt=True)}\n}};\n\n"
        f"static const uint8_t egm2008_sh_widths[{len(w_nib)}] = {{\n{fmt_c_array(w_nib, 16, hex_fmt=True)}\n}};\n\n"
        f"static const uint8_t egm2008_sh_end[{len(n_end)}] = {{\n{fmt_c_array(n_end, 16)}\n}};\n"
    )
    content = render_header(
        "MCU_GEO_EGM2008_SH_DATA_H",
        f"EGM2008 bit-packed geodetic spherical harmonics (L={L_eff}, M={M_eff}, q={q} m).",
        body,
    )
    print(
        f"  egm2008_sh_data.h (L={L_eff}, M={M_eff}, {steps} steps): "
        f"{len(raw)} B payload (+3 guard) + {len(w_nib)} B widths + {len(n_end)} B end = "
        f"{len(raw) + len(w_nib) + len(n_end)} B"
    )
    return "egm2008_sh_data.h", content


def generate_egm2008_dct(
    filename: str,
    guard: str,
    prefix: str,
    comment: str,
    grid_tiles: np.ndarray,
    lat_steps: int,
    B: int,
    q: float,
    sub_stride: int,
    lnz_bits: int,
    npole_m: float,
    spole_m: float,
) -> tuple[str, str]:
    if not (math.isfinite(q) and q > 0.0):
        raise ValueError(f"{filename}: quantization step must be positive and finite (q={q})")
    sr, sc = grid_tiles.shape
    if sr % B != 0 or sc % B != 0:
        raise ValueError(f"{filename}: grid shape {(sr, sc)} is not divisible by tile size B={B}")
    nt_r, nt_c = sr // B, sc // B
    if nt_c % sub_stride != 0:
        raise ValueError(f"{filename}: tile columns {nt_c} not divisible by sub_stride={sub_stride}")
    sub_count = nt_c // sub_stride

    tiles = grid_tiles.reshape(nt_r, B, nt_c, B).transpose(0, 2, 1, 3)
    coeffs = dctn(tiles, axes=(2, 3), norm="ortho")

    scan = []
    for d in range(2 * B - 1):
        for p in range(max(0, d - B + 1), min(B - 1, d) + 1):
            scan.append((p, d - p))
    sr_i = np.array([x[0] for x in scan])
    sc_i = np.array([x[1] for x in scan])
    cq = np.rint(coeffs[:, :, sr_i, sc_i] / q).astype(np.int32)

    # Optimal Rice k for DC deltas (reset at each sub-row checkpoint)
    dc = cq[:, :, 0]
    dc_res = np.empty_like(dc)
    for tc in range(nt_c):
        dc_res[:, tc] = dc[:, tc] if tc % sub_stride == 0 else dc[:, tc] - dc[:, tc - 1]
    dc_zz = np.where(dc_res >= 0, dc_res * 2, -dc_res * 2 - 1)
    k_dc = min(range(14), key=lambda k: int(np.sum((dc_zz >> k) + 1 + k)))

    bw = BitWriter()
    row_off: list[int] = []
    sub_off: list[int] = []
    ac = cq[:, :, 1:]

    for tr in range(nt_r):
        r0 = len(bw)
        if r0 > 0xFFFFFFFF:
            raise ValueError(f"{filename}: row bit offset {r0} exceeds uint32_t max at row {tr}")
        row_off.append(r0)
        prev_dc = 0
        for tc in range(nt_c):
            if tc % sub_stride == 0:
                prev_dc = 0
                if tc > 0:
                    rel = len(bw) - r0
                    if rel > 65535:
                        raise ValueError(
                            f"{filename}: sub-row checkpoint offset {rel} exceeds uint16_t max (65535) "
                            f"at tile ({tr}, {tc}) for q={q}; increase q or switch index width"
                        )
                    sub_off.append(rel)
            cur_dc = int(cq[tr, tc, 0])
            bw.push_rice(cur_dc - prev_dc, k_dc)
            prev_dc = cur_dc
            row_ac = ac[tr, tc]
            nz = np.nonzero(row_ac)[0]
            if len(nz) == 0:
                bw.push_bit(0)
            else:
                lnz = int(nz[-1]) + 1
                if lnz >= (1 << lnz_bits):
                    raise ValueError(
                        f"{filename}: last nonzero AC index {lnz} exceeds {lnz_bits}-bit field at tile ({tr}, {tc})"
                    )
                bw.push_bit(1)
                bw.push_ubits(lnz, lnz_bits)
                for j in range(lnz):
                    bw.push_eg0(int(row_ac[j]))

    raw = bw.to_bytes_padded(guard_bytes=3)
    scale_final = q * (2.0 / B)
    P = prefix.upper()
    p = prefix.lower()
    body = (
        f"#define {P}_B           {B}U\n"
        f"#define {P}_LAT_STEPS   {lat_steps}U\n"
        f"#define {P}_GRID_COLS   {sc}U\n"
        f"#define {P}_SUB_STRIDE  {sub_stride}U\n"
        f"#define {P}_SUB_COUNT   {sub_count}U\n"
        f"#define {P}_K_DC        {k_dc}U\n"
        f"#define {P}_LNZ_BITS    {lnz_bits}U\n"
        f"#define {P}_NPOLE_M     ({npole_m:.4f}f)\n"
        f"#define {P}_SPOLE_M     ({spole_m:.4f}f)\n"
        f"#define {P}_SCALE_FINAL ({scale_final:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(raw) - 3} payload bytes + 3 zero guard bytes). */\n"
        f"static const uint8_t {p}_bits[{len(raw)}] = {{\n{fmt_c_array(raw, 16, hex_fmt=True)}\n}};\n\n"
        f"static const uint32_t {p}_row_off[{len(row_off)}] = {{\n{fmt_c_array(row_off, 10)}\n}};\n\n"
        f"static const uint16_t {p}_sub_off[{len(sub_off)}] = {{\n{fmt_c_array(sub_off, 12)}\n}};\n"
    )
    content = render_header(guard, comment, body)
    idx_b = len(row_off) * 4 + len(sub_off) * 2
    print(f"  {filename}: {len(raw)} B payload (+3 guard) + {idx_b} B index = {len(raw) + idx_b} B")
    return filename, content


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wmm", type=Path, default=ROOT.parent / "flight-manager" / "core" / "src" / "wmm2025_coefficients.inc")
    ap.add_argument("--egm2008", type=Path, default=ROOT.parent / "geoids" / "egm2008-1.pgm")
    ap.add_argument("--out-dir", type=Path, default=DATA_DIR, help="Output directory for generated C headers")
    ap.add_argument("--tiny-mode", choices=("sampled", "fitted"), default="sampled",
                    help="15 deg tiny grid generation mode: exact 15 deg node sampling or weighted least-squares fit")
    ap.add_argument("--dct15-q", type=float, default=4.0)
    ap.add_argument("--dct32-q", type=float, default=1.5)
    args = ap.parse_args()

    if not (math.isfinite(args.dct15_q) and args.dct15_q > 0.0):
        raise ValueError(f"--dct15-q must be positive and finite, got {args.dct15_q}")
    if not (math.isfinite(args.dct32_q) and args.dct32_q > 0.0):
        raise ValueError(f"--dct32-q must be positive and finite, got {args.dct32_q}")

    t0 = time.time()
    staged: list[tuple[str, str]] = []

    print("Generating WMM2025 tables...")
    g, h, gd, hd = load_wmm(args.wmm)
    staged.append(generate_wmm_coarse(g, h, gd, hd))
    staged.append(
        generate_wmm_bitpack(
            "wmm2025_sweet_data.h",
            "MCU_GEO_WMM2025_SWEET_DATA_H",
            "wmm2025_sweet",
            "WMM2025 bit-packed sweet spot (N=10, N_sv=4, q=8/3, centred 2027.5).",
            g, h, gd, hd, N=10, Nsv=4, qm=8.0, qs=3.0, ref_yr=2027.5,
        )
    )
    staged.append(
        generate_wmm_bitpack(
            "wmm2025_lossless_data.h",
            "MCU_GEO_WMM2025_LOSSLESS_DATA_H",
            "wmm2025_lossless",
            "WMM2025 lossless bit-packed (N=12, N_sv=12, exact 0.1 nT / 0.1 nT/yr, epoch 2025.0).",
            g, h, gd, hd, N=12, Nsv=12, qm=0.1, qs=0.1, ref_yr=2025.0,
        )
    )

    print("Loading EGM2008 5' subgrid from egm2008-1.pgm...")
    mm, offset, scale = open_egm2008_memmap(args.egm2008)
    g5 = offset + scale * mm[::5, ::5].astype(np.float64)  # (2161, 4320)

    print("Generating EGM2008 tables...")
    staged.append(generate_egm2008_tiny(g5, mode=args.tiny_mode))
    staged.append(generate_egm2008_sh(g5, q=0.0625))

    npole_m = float(g5[0, 0])
    spole_m = float(g5[2160, 0])
    if float(np.ptp(g5[0, :])) >= 1e-6 or float(np.ptp(g5[2160, :])) >= 1e-6:
        raise ValueError("EGM2008 pole rows are not constant across longitude")

    g30 = g5[:2160:6, ::6]  # (360, 720)
    staged.append(
        generate_egm2008_dct(
            "egm2008_dct15_data.h",
            "MCU_GEO_EGM2008_DCT15_DATA_H",
            "egm2008_dct15",
            f"EGM2008 15x15 2D-DCT on 30' grid (q={args.dct15_q} m).",
            g30, lat_steps=360, B=15, q=args.dct15_q, sub_stride=8, lnz_bits=8,
            npole_m=npole_m, spole_m=spole_m,
        )
    )

    g5_pad = np.empty((2176, 4320), dtype=np.float64)
    g5_pad[:2161, :] = g5
    for k in range(1, 16):
        g5_pad[2160 + k, :] = np.roll(g5[2160 - k, :], 2160)
    staged.append(
        generate_egm2008_dct(
            "egm2008_dct32_data.h",
            "MCU_GEO_EGM2008_DCT32_DATA_H",
            "egm2008_dct32",
            f"EGM2008 32x32 2D-DCT on 5' grid (q={args.dct32_q} m).",
            g5_pad, lat_steps=2160, B=32, q=args.dct32_q, sub_stride=9, lnz_bits=10,
            npole_m=npole_m, spole_m=spole_m,
        )
    )

    commit_staged_headers(args.out_dir, staged)
    print(f"All {len(staged)} tables staged and written to {args.out_dir} in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
