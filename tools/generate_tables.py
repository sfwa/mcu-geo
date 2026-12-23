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
import ctypes
import errno
import hashlib
import math
import os
import re
import secrets
import shutil
import sys
import tempfile
import time
from pathlib import Path

try:
    import fcntl
except ImportError:  # pragma: no cover (non-POSIX)
    fcntl = None  # type: ignore[assignment]

import numpy as np
from scipy.fft import dctn, idctn

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "src" / "data"


# ---- Numeric validation -------------------------------------------------------------------

def validate_f32_positive(val: float, label: str) -> float:
    """Require a positive finite float64 that also stays positive and finite as IEEE-754 float32."""
    if not (math.isfinite(val) and val > 0.0):
        raise ValueError(f"{label} must be positive and finite, got {val}")
    with np.errstate(over="ignore", under="ignore"):
        f32 = float(np.float32(val))
    if not (math.isfinite(f32) and f32 > 0.0):
        raise ValueError(
            f"{label}={val} is outside the positive finite IEEE-754 float32 range (narrowed to {f32})"
        )
    return val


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

    def push_offset_bits(self, val: int, w: int) -> None:
        """Push val as a w-bit offset-binary field (val + 2^(w-1)); w == 0 encodes only 0."""
        bias = (1 << w) >> 1
        if not (0 <= val + bias < (1 << w)):
            raise ValueError(f"Value {val} does not fit in a {w}-bit offset-binary field")
        self.push_ubits(val + bias, w)

    def push_urice(self, uval: int, k: int) -> None:
        if uval < 0 or uval > 0xFFFFFFFF:
            raise ValueError(f"Unsigned Rice value {uval} out of uint32_t range")
        qv = uval >> k
        for _ in range(qv):
            self.bits.append(1)
        self.bits.append(0)
        self.push_ubits(uval, k)

    def push_rice(self, sval: int, k: int) -> None:
        u = (sval << 1) if sval >= 0 else ((-sval << 1) - 1)
        self.push_urice(u, k)

    def push_ueg0(self, uval: int) -> None:
        if uval < 0:
            raise ValueError(f"Unsigned Exp-Golomb-0 value must be >= 0, got {uval}")
        x = uval + 1
        z = x.bit_length() - 1
        if z > 11:
            raise ValueError(
                f"Unsigned Exp-Golomb-0 prefix length z={z} exceeds guaranteed 25-bit peek window (uval={uval})"
            )
        rem = x - (1 << z)
        for _ in range(z):
            self.bits.append(0)
        self.bits.append(1)
        self.push_ubits(rem, z)

    def push_eg0(self, sval: int) -> None:
        u = (sval << 1) if sval >= 0 else ((-sval << 1) - 1)
        self.push_ueg0(u)

    def push_nz_magsign(self, sval: int) -> None:
        if sval == 0:
            raise ValueError("Sparse nonzero value encoder received 0")
        mag = abs(sval)
        z = mag.bit_length() - 1
        if z > 11:
            raise ValueError(
                f"Sparse nonzero magnitude prefix z={z} exceeds guaranteed 25-bit peek window (val={sval})"
            )
        self.push_ueg0(mag - 1)
        self.push_bit(1 if sval < 0 else 0)

    def to_u32_words_padded(self, guard_words: int = 1) -> list[int]:
        nwords = (len(self.bits) + 31) // 32
        words = [0] * (nwords + guard_words)
        for i, bit in enumerate(self.bits):
            if bit:
                words[i >> 5] |= 1 << (i & 31)
        return words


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


def fmt_u32_array(values, per_line: int = 8) -> str:
    lines = []
    for i in range(0, len(values), per_line):
        chunk = values[i : i + per_line]
        s = ", ".join(f"0x{int(v):08x}U" for v in chunk)
        lines.append("    " + s + ",")
    return "\n".join(lines)


def render_header(guard: str, comment: str, body: str) -> str:
    content = (
        f"/*\n * {comment}\n * Auto-generated by tools/generate_tables.py -- do not edit by hand.\n */\n"
        f"#ifndef {guard}\n#define {guard}\n\n#include <stdint.h>\n\n{body}\n#endif /* {guard} */\n"
    )
    content.encode("ascii")
    return content


def _atomic_swap_dirs(path_a: Path, path_b: Path) -> bool:
    """Atomically exchange two directories on the same filesystem via OS kernel syscall.
    Returns True if swapped, False if the platform/filesystem does not support atomic exchange."""
    ba = os.fsencode(path_a)
    bb = os.fsencode(path_b)
    if sys.platform == "darwin":
        libc = ctypes.CDLL(None, use_errno=True)
        libc.renamex_np.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint]
        libc.renamex_np.restype = ctypes.c_int
        rc = libc.renamex_np(ba, bb, ctypes.c_uint(0x2))  # RENAME_SWAP
        if rc == 0:
            return True
        err = ctypes.get_errno()
        if err in (errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOSYS, errno.EINVAL):
            return False
        raise OSError(err, os.strerror(err), str(path_a), None, str(path_b))
    if sys.platform.startswith("linux"):
        libc = ctypes.CDLL(None, use_errno=True)
        fn = getattr(libc, "renameat2", None)
        if fn is None:
            return False
        fn.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
        fn.restype = ctypes.c_int
        AT_FDCWD = -100
        RENAME_EXCHANGE = 2
        rc = fn(AT_FDCWD, ba, AT_FDCWD, bb, ctypes.c_uint(RENAME_EXCHANGE))
        if rc == 0:
            return True
        err = ctypes.get_errno()
        if err in (errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOSYS, errno.EINVAL):
            return False
        raise OSError(err, os.strerror(err), str(path_a), None, str(path_b))
    return False


def _validate_managed_dir(target: Path, expected_names: set[str], label: str) -> None:
    """Reject destinations containing files or directories not managed by this generator."""
    if not target.is_dir():
        raise ValueError(f"Refusing to overwrite {label}: path exists and is not a directory")
    unexpected: list[str] = []
    for entry in target.iterdir():
        if entry.name not in expected_names or entry.is_symlink() or not entry.is_file():
            unexpected.append(entry.name)
    if unexpected:
        raise ValueError(
            f"Refusing to overwrite {label}: contains unrecognized entries {sorted(unexpected)}"
        )


def _acquire_publish_lock(parent: Path, name: str) -> int | None:
    """Acquire a process-lifetime kernel flock keyed by (uid, dev, ino, name) in tempdir.
    Never unlinked, so concurrent writers lock the same inode and SIGKILL releases immediately."""
    if fcntl is None:
        return None
    st = os.stat(parent)
    uid = os.getuid() if hasattr(os, "getuid") else 0
    key = hashlib.sha256(f"{uid}:{st.st_dev}:{st.st_ino}:{name}".encode("utf-8")).hexdigest()[:24]
    lock_path = Path(tempfile.gettempdir()) / f"mcu-geo-pub-{uid}-{key}.lock"
    fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
    except Exception:
        os.close(fd)
        raise
    return fd


def commit_staged_headers(out_dir: Path, staged: list[tuple[str, str]]) -> None:
    """Publish a complete generation directory safely and atomically under a process-lifetime lock.

    - Rejects existing destinations containing unrecognized files or subdirectories (preserving
      caller-owned files untouched).
    - Uses single-syscall atomic symlink replacement when out_dir is a symlink (works on all POSIX
      filesystems), single atomic rename when out_dir is new, or kernel directory exchange
      (renamex_np/renameat2) for existing regular directories.
    - On filesystems lacking native directory exchange, updates each header in place via atomic
      per-file os.replace inside the lock so out_dir is never removed or left absent (for
      single-syscall cross-file switching on such filesystems, point out_dir at a symlink).
    """
    out_abs = Path(os.path.abspath(out_dir))
    if out_abs == out_abs.parent:
        raise ValueError("Refusing to publish generated headers to filesystem root")
    out_abs.parent.mkdir(parents=True, exist_ok=True)
    parent = out_abs.parent.resolve()
    out_dir = parent / out_abs.name
    expected_names = {fn for fn, _ in staged}

    nonce = f"{os.getpid()}.{secrets.token_hex(6)}"
    stage_dir = parent / f".{out_dir.name}.stage.{nonce}"
    stage_dir.mkdir(mode=0o755)
    swapped = False
    lock_fd: int | None = None
    try:
        for filename, content in staged:
            dst = stage_dir / filename
            with open(dst, "w", encoding="ascii") as f:
                f.write(content)
                f.flush()

        lock_fd = _acquire_publish_lock(parent, out_dir.name)

        # Case 1: out_dir is a symlink -> single atomic pointer switch (zero visibility gap).
        if out_dir.is_symlink():
            if out_dir.exists():
                _validate_managed_dir(out_dir, expected_names, str(out_dir))
            old_target = out_dir.resolve()
            gen_dir = parent / f".{out_dir.name}.gen.{nonce}"
            os.rename(stage_dir, gen_dir)
            stage_dir = gen_dir
            tmp_link = parent / f".{out_dir.name}.link.{nonce}"
            os.symlink(gen_dir.name, tmp_link)
            try:
                os.replace(tmp_link, out_dir)
            except Exception:
                try:
                    os.unlink(tmp_link)
                except OSError:
                    pass
                raise
            swapped = True
            if (
                old_target.exists()
                and old_target.parent == parent
                and old_target.name.startswith(f".{out_dir.name}.gen.")
            ):
                shutil.rmtree(old_target, ignore_errors=True)
            return

        # Case 2: out_dir does not exist yet -> single atomic directory rename.
        if not out_dir.exists():
            os.rename(stage_dir, out_dir)
            swapped = True
            return

        # Case 3/4: out_dir already exists -> verify it contains only managed header files.
        _validate_managed_dir(out_dir, expected_names, str(out_dir))

        # Case 3: Native kernel directory swap (macOS RENAME_SWAP / Linux RENAME_EXCHANGE).
        if _atomic_swap_dirs(stage_dir, out_dir):
            swapped = True
            shutil.rmtree(stage_dir, ignore_errors=True)
            return

        # Case 4: Filesystem without native directory exchange -> serialized atomic per-file
        # replacement in place so out_dir is never absent and no hidden backup is left behind.
        for filename, _ in staged:
            os.replace(stage_dir / filename, out_dir / filename)
        swapped = True
        shutil.rmtree(stage_dir, ignore_errors=True)
    finally:
        if lock_fd is not None:
            try:
                os.close(lock_fd)
            except OSError:
                pass
        if not swapped and stage_dir.exists():
            shutil.rmtree(stage_dir, ignore_errors=True)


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
    validate_f32_positive(qm, f"{filename} qm")
    validate_f32_positive(qs, f"{filename} qs")
    validate_f32_positive(qs / qm, f"{filename} qs/qm")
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

    if any(b < 1 or b > 24 for b in bm) or any(b < 0 or b > 15 for b in bs):
        raise ValueError(f"{filename}: bit widths out of reader range (bm={bm}, bs={bs})")
    if any(a + b > 32 for a, b in zip(bm, bs)):
        raise ValueError(f"{filename}: (main, SV) pair exceeds the 32-bit peek (bm={bm}, bs={bs})")
    base_m = max(0, max(bm) - 15)
    if not all(0 <= b - base_m <= 15 for b in bm):
        raise ValueError(f"{filename}: bit widths exceed 4-bit nibble metadata (bm={bm}, bs={bs})")
    # Degree 0 is a zero coefficient of the minimum width, so the evaluator needs no n == 0 case.
    bm = [base_m] + bm
    bs = [0] + bs

    # Order-major (g_main, g_sv, h_main, h_sv) offset-binary fields; h only for m >= 1.
    bw = BitWriter()
    single_peek = True
    for m in range(N + 1):
        for n in range(m, N + 1):
            wm, ws = bm[n], bs[n]
            start = len(bw)
            for main, sv in ((gm0, gd), (hm0, hd))[: 2 if m > 0 else 1]:
                bw.push_offset_bits(int(round(main[n, m] / qm)) if n > 0 else 0, wm)
                bw.push_offset_bits(int(round(sv[n, m] / qs)) if ws > 0 else 0, ws)
            if any(bw.bits[start + 32 :]):
                single_peek = False

    words = bw.to_u32_words_padded(guard_words=1)
    meta = [((bm[n] - base_m) << 4) | bs[n] for n in range(N + 1)]

    P = prefix.upper()
    p = prefix.lower()
    body = (
        f"#define {P}_NMAX        {N}U\n"
        f"#define {P}_BASE_M      {base_m}U\n"
        f"/* 1 if every order m >= 1 (g, h) quad decodes from one 32-bit peek. */\n"
        f"#define {P}_SINGLE_PEEK {int(single_peek)}\n"
        f"#define {P}_Q_MAIN      ({qm:.9e}f)\n"
        f"#define {P}_REF_YEAR    ({ref_yr:.1f}f)\n"
        f"#define {P}_SV_RATIO    ({qs / qm:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(words) - 1} u32 words + 1 zero guard word). */\n"
        f"static const uint32_t {p}_data[{len(words)}] = {{\n{fmt_u32_array(words, 8)}\n}};\n\n"
        f"/* Degrees 0..{N}: (main width - BASE_M) << 4 | secular-variation width. */\n"
        f"static const uint8_t {p}_meta[{len(meta)}] = {{\n{fmt_c_array(meta, 16, hex_fmt=True)}\n}};\n"
    )
    content = render_header(guard, comment, body)
    print(f"  {filename}: {len(words) * 4} B payload (+1 guard u32) + {len(meta)} B meta = {len(words) * 4 + len(meta)} B")
    return filename, content


# ---- EGM2008 generators -------------------------------------------------------------------

def fit_bilinear_grid(g5: np.ndarray, stride: int) -> np.ndarray:
    """Area-weighted (cos lat) least-squares bilinear fit onto a coarse (2160/stride+1, 4320/stride)
    grid with fixed exact north and south poles."""
    rows, cols = g5.shape
    if (rows, cols) != (2161, 4320):
        raise ValueError(f"Expected 5' grid shape (2161, 4320), got {g5.shape}")
    if 2160 % stride != 0 or 4320 % stride != 0:
        raise ValueError(f"Stride {stride} does not divide (2160, 4320)")
    nr_c = 2160 // stride + 1
    nc_c = 4320 // stride
    npole = float(g5[0, 0])
    spole = float(g5[2160, 0])

    r_idx = np.arange(1, rows - 1, dtype=np.float64)
    w_lat = np.cos(np.deg2rad(90.0 - r_idx / 12.0))
    down = r_idx / float(stride)
    ri = np.minimum(np.floor(down).astype(np.int32), nr_c - 2)
    v = down - ri

    # Assemble tridiagonal M_lat = A_i^T diag(w) A_i and RHS_lat = A_i^T diag(w) (Y - Y_poles)
    # without materializing dense (2159 x 361) matrices.
    n_int = nr_c - 2
    M_lat = np.zeros((n_int, n_int), dtype=np.float64)
    R_rows = g5[1:-1, :].copy()
    mask_n = ri == 0
    if np.any(mask_n):
        R_rows[mask_n, :] -= (1.0 - v[mask_n, None]) * npole
    mask_s = ri == (nr_c - 2)
    if np.any(mask_s):
        R_rows[mask_s, :] -= v[mask_s, None] * spole

    R_lat = np.zeros((n_int, cols), dtype=np.float64)
    w0 = 1.0 - v
    w1 = v
    for k in range(len(r_idx)):
        wk = w_lat[k]
        i0 = int(ri[k]) - 1  # interior index in 0..n_int-1 (or -1 if north pole)
        i1 = int(ri[k])      # interior index in 0..n_int-1 (or n_int if south pole)
        a0, a1 = float(w0[k]), float(w1[k])
        if i0 >= 0:
            M_lat[i0, i0] += wk * a0 * a0
            R_lat[i0, :] += (wk * a0) * R_rows[k, :]
        if i1 < n_int:
            M_lat[i1, i1] += wk * a1 * a1
            R_lat[i1, :] += (wk * a1) * R_rows[k, :]
        if i0 >= 0 and i1 < n_int:
            cross = wk * a0 * a1
            M_lat[i0, i1] += cross
            M_lat[i1, i0] += cross

    # Cyclic tridiagonal M_lon = A_lon^T A_lon and RHS = R_lat @ A_lon
    c_idx = np.arange(cols, dtype=np.int32)
    ci = c_idx // stride
    cn = (ci + 1) % nc_c
    u = (c_idx - ci * stride).astype(np.float64) / float(stride)
    u0 = 1.0 - u

    M_lon = np.zeros((nc_c, nc_c), dtype=np.float64)
    RHS = np.zeros((n_int, nc_c), dtype=np.float64)
    for j in range(nc_c):
        sl = slice(j * stride, (j + 1) * stride)
        uu0 = u0[sl]
        uu1 = u[sl]
        jn = (j + 1) % nc_c
        M_lon[j, j] += float(np.dot(uu0, uu0))
        M_lon[jn, jn] += float(np.dot(uu1, uu1))
        cross = float(np.dot(uu0, uu1))
        M_lon[j, jn] += cross
        M_lon[jn, j] += cross
        blk = R_lat[:, sl]
        RHS[:, j] += blk @ uu0
        RHS[:, jn] += blk @ uu1

    X_int = np.linalg.solve(M_lon.T, np.linalg.solve(M_lat, RHS).T).T

    sub = np.empty((nr_c, nc_c), dtype=np.float64)
    sub[0, :] = npole
    sub[1:-1, :] = X_int
    sub[-1, :] = spole
    return sub


def fit_egm2008_tiny_grid(g5: np.ndarray) -> np.ndarray:
    """Area-weighted (cos lat) least-squares bilinear fit onto the 13x24 grid with fixed poles."""
    return fit_bilinear_grid(g5, stride=180)


def fit_egm2008_dct15_grid(g5: np.ndarray) -> np.ndarray:
    """Area-weighted (cos lat) least-squares bilinear fit onto the 360x720 30' lattice."""
    return fit_bilinear_grid(g5, stride=6)[:360, :]


def generate_egm2008_tiny(g5: np.ndarray, mode: str = "sampled") -> tuple[str, str]:
    if mode == "sampled":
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


def _ueg0_bit_len(uval: int) -> int:
    if uval < 0:
        raise ValueError(f"Unsigned Exp-Golomb-0 value must be >= 0, got {uval}")
    z = (uval + 1).bit_length() - 1
    if z > 11:
        raise ValueError(
            f"Unsigned Exp-Golomb-0 prefix length z={z} exceeds guaranteed 25-bit peek window (uval={uval})"
        )
    return 2 * z + 1


def _eg0_bit_len(sval: int) -> int:
    u = (sval << 1) if sval >= 0 else ((-sval << 1) - 1)
    return _ueg0_bit_len(u)


def _nz_magsign_bit_len(sval: int) -> int:
    if sval == 0:
        raise ValueError("Sparse nonzero value encoder received 0")
    return _ueg0_bit_len(abs(sval) - 1) + 1


def rdo_sparse_levels(x: np.ndarray, lam: float) -> np.ndarray:
    """Rate-distortion-optimal integer levels for coefficients x (in units of q, in scan order).

    Minimizes sum((x - v)^2) + lam * bits(v) exactly by dynamic programming over the last nonzero
    position, where each nonzero level costs one sparse entry: Exp-Golomb-0 zero run, Exp-Golomb-0
    (|v| - 1) and a sign bit.  lam == 0 reduces to plain rounding.
    """
    a = np.abs(np.asarray(x, dtype=np.float64))
    out = np.zeros(len(a), dtype=np.int64)
    pos = np.flatnonzero(a > 0.5)
    if len(pos) == 0:
        return out
    if lam == 0.0:
        out[pos] = np.rint(a[pos]).astype(np.int64)
        return np.where(x < 0.0, -out, out)

    def cost_of(level: np.ndarray) -> np.ndarray:
        bits = np.array([_nz_magsign_bit_len(int(v)) for v in level], dtype=np.float64)
        return (a[pos] - level) ** 2 - a[pos] ** 2 + lam * bits

    hi = np.maximum(np.rint(a[pos]), 1.0)
    lo = np.maximum(hi - 1.0, 1.0)
    c_hi, c_lo = cost_of(hi), cost_of(lo)
    level = np.where(c_lo < c_hi, lo, hi).astype(np.int64)
    own = np.minimum(c_lo, c_hi)
    run_bits = np.full(len(a), np.inf)  # runs beyond the coder's prefix limit are never chosen
    for r in range(min(len(a), 4095)):
        run_bits[r] = lam * _ueg0_bit_len(r)

    idx = np.concatenate([[-1], pos])  # state 0: no nonzero level so far
    best = np.zeros(len(idx))
    prev = np.zeros(len(idx), dtype=np.int64)
    for t in range(1, len(idx)):
        c = best[:t] + run_bits[idx[t] - idx[:t] - 1]
        j = int(np.argmin(c))
        prev[t] = j
        best[t] = c[j] + own[t - 1]
    t = int(np.argmin(best))
    while t > 0:
        out[idx[t]] = level[t - 1]
        t = int(prev[t])
    return np.where(x < 0.0, -out, out)


def generate_egm2008_sh(
    g5: np.ndarray, q: float = 0.04, n_max: int = 70, rdo_lambda: float = 0.18
) -> tuple[str, str]:
    validate_f32_positive(q, "egm2008_sh_data.h q")
    C, S = compute_sht_egm2008(g5, L_max=n_max)

    # Order-major (cos, sin) slots for n = m..n_max; the sine slots of m = 0 are structural zeros.
    slots = np.array([v for m in range(n_max + 1) for n in range(m, n_max + 1)
                      for v in (C[n, m], S[n, m] if m > 0 else 0.0)], dtype=np.float64)
    if not np.all(np.isfinite(slots / q)) or float(np.max(np.abs(slots / q))) > 4095.0:
        raise ValueError(f"egm2008_sh_data.h: coefficients exceed the sparse magnitude range for q={q}")
    lev = rdo_sparse_levels(slots / q, rdo_lambda)
    nz = np.flatnonzero(lev)
    if len(nz) == 0:
        raise ValueError(f"egm2008_sh_data.h: no nonzero coefficient for q={q}")

    ends = np.cumsum([2 * (n_max - m + 1) for m in range(n_max + 1)])  # one past each order's slots
    m_max = int(np.searchsorted(ends, nz[-1], side="right"))
    bw = BitWriter()
    max_entry_bits = 0
    prev = -1
    # The end marker is a level-1 entry in the first slot past order m_max.
    for i, v in [(int(i), int(lev[i])) for i in nz] + [(int(ends[m_max]), 1)]:
        start = len(bw)
        bw.push_ueg0(i - prev - 1)
        bw.push_nz_magsign(v)
        max_entry_bits = max(max_entry_bits, len(bw) - start)
        prev = i
    if max_entry_bits > 32:
        raise ValueError(f"egm2008_sh_data.h: {max_entry_bits}-bit entry exceeds the 32-bit peek for q={q}")

    words = bw.to_u32_words_padded(guard_words=1)
    body = (
        f"#define EGM2008_SH_NMAX           {n_max}U\n"
        f"#define EGM2008_SH_MMAX           {m_max}U\n"
        f"#define EGM2008_SH_MAX_ENTRY_BITS {max_entry_bits}U\n"
        f"#define EGM2008_SH_Q              ({q:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(words) - 1} u32 words + 1 zero guard word), {len(nz)} nonzero coefficients. */\n"
        f"static const uint32_t egm2008_sh_data[{len(words)}] = {{\n{fmt_u32_array(words, 8)}\n}};\n"
    )
    content = render_header(
        "MCU_GEO_EGM2008_SH_DATA_H",
        f"EGM2008 sparse geodetic spherical harmonics (N={n_max}, M={m_max}, q={q} m, RDO lambda={rdo_lambda}).",
        body,
    )
    print(
        f"  egm2008_sh_data.h (N={n_max}, M={m_max}, {len(nz)} nonzero): "
        f"{len(words) * 4} B payload (+1 guard u32)"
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
    npole_m: float,
    spole_m: float,
    dct_format: str = "sparse",
    rdo_lambda: float = 0.0,
    rdo_peak_m: float = float("inf"),
) -> tuple[str, str]:
    if dct_format not in ("dense", "sparse"):
        raise ValueError(f"{filename}: unsupported dct_format={dct_format!r} (expected 'dense' or 'sparse')")
    fmt_ver = 1 if dct_format == "dense" else 2
    validate_f32_positive(q, f"{filename} q")
    scale_final = q * (2.0 / B)
    validate_f32_positive(scale_final, f"{filename} scale_final")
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
    with np.errstate(over="ignore", invalid="ignore"):
        cq_f = np.rint(coeffs[:, :, sr_i, sc_i] / q)
    if not np.all(np.isfinite(cq_f)):
        raise ValueError(f"{filename}: quantized DCT coefficients are non-finite for q={q}")
    if float(np.min(cq_f)) < -2147483648.0 or float(np.max(cq_f)) > 2147483647.0:
        raise ValueError(f"{filename}: quantized DCT coefficients exceed signed 32-bit range for q={q}")
    cq = cq_f.astype(np.int64)
    if rdo_lambda > 0.0:
        # Rate-distortion-optimal AC levels; back lambda off wherever a grid node of the tile would
        # miss its height by more than rdo_peak_m.
        lam = np.full((nt_r, nt_c), rdo_lambda)
        todo = np.ones((nt_r, nt_c), dtype=bool)
        for attempt in range(8):
            for tr, tc in np.argwhere(todo):
                cq[tr, tc, 1:] = rdo_sparse_levels(coeffs[tr, tc, sr_i[1:], sc_i[1:]] / q, float(lam[tr, tc]))
            rec = np.zeros_like(coeffs)
            rec[:, :, sr_i, sc_i] = cq * q
            peak = np.max(np.abs(idctn(rec - coeffs, axes=(2, 3), norm="ortho")), axis=(2, 3))
            todo = (peak > rdo_peak_m) & (lam > 0.0)
            if not np.any(todo):
                break
            lam[todo] = lam[todo] * 0.5 if attempt < 6 else 0.0

    # Optimal Rice k for DC deltas (reset at each sub-row checkpoint)
    dc = cq[:, :, 0]
    dc_res = np.empty_like(dc)
    for tc in range(nt_c):
        dc_res[:, tc] = dc[:, tc] if tc % sub_stride == 0 else dc[:, tc] - dc[:, tc - 1]
    if int(np.min(dc_res)) < -1073741823 or int(np.max(dc_res)) > 1073741823:
        raise ValueError(f"{filename}: DC delta exceeds zigzag uint32_t range for q={q}")
    dc_zz = np.where(dc_res >= 0, dc_res * 2, -dc_res * 2 - 1)
    k_dc = min(range(14), key=lambda k: int(np.sum((dc_zz >> k) + 1 + k)))

    # Precompute exact AC payload bit length per tile and optimal unsigned-Rice parameter k_ac
    ac = cq[:, :, 1:]
    ac_lens = np.zeros((nt_r, nt_c), dtype=np.int64)
    ac_lnz = np.zeros((nt_r, nt_c), dtype=np.int32)
    max_entry_bits = 0
    for tr in range(nt_r):
        for tc in range(nt_c):
            row_ac = ac[tr, tc]
            nz = np.nonzero(row_ac)[0]
            if len(nz) > 0:
                if fmt_ver == 1:
                    lnz = int(nz[-1]) + 1
                    ac_lnz[tr, tc] = lnz
                    ac_lens[tr, tc] = sum(_eg0_bit_len(int(row_ac[j])) for j in range(lnz))
                else:
                    prev = -1
                    bits_ac = 0
                    for idx in nz:
                        ii = int(idx)
                        eb = _ueg0_bit_len(ii - prev - 1) + _nz_magsign_bit_len(int(row_ac[ii]))
                        if eb > max_entry_bits:
                            max_entry_bits = eb
                        bits_ac += eb
                        prev = ii
                    ac_lnz[tr, tc] = len(nz)
                    ac_lens[tr, tc] = bits_ac
    k_ac = min(range(14), key=lambda k: int(np.sum((ac_lens >> k) + 1 + k)))
    if max_entry_bits > 32:
        raise ValueError(f"{filename}: {max_entry_bits}-bit sparse entry exceeds the 32-bit peek for q={q}")

    # Table facts the evaluator specializes on: highest basis index used, lower-triangle occupancy.
    used = np.flatnonzero(np.any(cq != 0, axis=(0, 1)))
    n_basis = 1 + int(max(np.max(sr_i[used], initial=0), np.max(sc_i[used], initial=0)))
    upper_tri = int(np.max(sr_i[used] + sc_i[used], initial=0) < B)

    bw = BitWriter()
    row_off: list[int] = []
    sub_off: list[int] = []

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
            ac_bits = int(ac_lens[tr, tc])
            bw.push_urice(ac_bits, k_ac)
            lnz = int(ac_lnz[tr, tc])
            if lnz > 0:
                ac_start = len(bw)
                row_ac = ac[tr, tc]
                if fmt_ver == 1:
                    for j in range(lnz):
                        bw.push_eg0(int(row_ac[j]))
                else:
                    prev = -1
                    for idx in np.nonzero(row_ac)[0]:
                        ii = int(idx)
                        bw.push_ueg0(ii - prev - 1)
                        bw.push_nz_magsign(int(row_ac[ii]))
                        prev = ii
                if len(bw) - ac_start != ac_bits:
                    raise ValueError(f"{filename}: internal AC bit length mismatch at tile ({tr}, {tc})")

    words = bw.to_u32_words_padded(guard_words=1)
    P = prefix.upper()
    p = prefix.lower()
    entry_bits_macro = (
        f"#define {P}_MAX_ENTRY_BITS {max_entry_bits}U\n" if fmt_ver == 2 else ""
    )
    body = (
        f"#define {P}_FORMAT         {fmt_ver}U\n"
        f"{entry_bits_macro}"
        f"#define {P}_B              {B}U\n"
        f"/* Highest basis index used by any coefficient, plus one. */\n"
        f"#define {P}_N_BASIS        {n_basis}U\n"
        f"/* 1 if every coefficient lies on an anti-diagonal below {P}_B. */\n"
        f"#define {P}_UPPER_TRI_ONLY {upper_tri}\n"
        f"#define {P}_LAT_STEPS   {lat_steps}U\n"
        f"#define {P}_GRID_COLS   {sc}U\n"
        f"#define {P}_SUB_STRIDE  {sub_stride}U\n"
        f"#define {P}_SUB_COUNT   {sub_count}U\n"
        f"#define {P}_K_DC        {k_dc}U\n"
        f"#define {P}_K_AC        {k_ac}U\n"
        f"#define {P}_NPOLE_M     ({npole_m:.4f}f)\n"
        f"#define {P}_SPOLE_M     ({spole_m:.4f}f)\n"
        f"#define {P}_SCALE_FINAL ({scale_final:.9e}f)\n\n"
        f"/* {len(bw)} packed bits ({len(words) - 1} u32 words + 1 zero guard word, format v{fmt_ver} {dct_format}). */\n"
        f"static const uint32_t {p}_bits[{len(words)}] = {{\n{fmt_u32_array(words, 8)}\n}};\n\n"
        f"static const uint32_t {p}_row_off[{len(row_off)}] = {{\n{fmt_c_array(row_off, 10)}\n}};\n\n"
        f"static const uint16_t {p}_sub_off[{len(sub_off)}] = {{\n{fmt_c_array(sub_off, 12)}\n}};\n"
    )
    content = render_header(guard, comment, body)
    idx_b = len(row_off) * 4 + len(sub_off) * 2
    print(
        f"  {filename} (fmt={dct_format}, k_dc={k_dc}, k_ac={k_ac}): "
        f"{len(words) * 4} B payload (+1 guard u32) + {idx_b} B index = {len(words) * 4 + idx_b} B"
    )
    return filename, content


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wmm", type=Path, default=ROOT.parent / "flight-manager" / "core" / "src" / "wmm2025_coefficients.inc")
    ap.add_argument("--egm2008", type=Path, default=ROOT.parent / "geoids" / "egm2008-1.pgm")
    ap.add_argument("--out-dir", type=Path, default=DATA_DIR,
                    help="Output directory for generated C headers (use a symlink on filesystems without RENAME_EXCHANGE for single-syscall switching)")
    # The default steps keep every sweet-spot (g, h) quad within one 32-bit peek, have a ratio (0.75)
    # that fits a vmov.f32 immediate, and give a low worst-case declination error next to the 2000 nT
    # blackout zones as well as a low RMS error.
    ap.add_argument("--wmm-sweet-qm", type=float, default=3.64,
                    help="WMM2025 sweet-spot main-field quantization step in nT (default 3.64)")
    ap.add_argument("--wmm-sweet-qs", type=float, default=2.73,
                    help="WMM2025 sweet-spot secular-variation quantization step in nT/yr (default 2.73)")
    ap.add_argument("--tiny-mode", choices=("sampled", "fitted"), default="sampled",
                    help="15 deg tiny grid mode: exact 15 deg node sampling or weighted least-squares fit")
    ap.add_argument("--dct15-mode", choices=("sampled", "fitted"), default="sampled",
                    help="30' DCT15 lattice mode: direct 30' sampling or weighted least-squares fit")
    ap.add_argument("--dct-format", choices=("sparse", "dense"), default="sparse",
                    help="DCT AC bitstream encoding: v2 sparse gap+magnitude-sign (default) or v1 dense EG0")
    ap.add_argument("--dct15-q", type=float, default=3.15, help="30' DCT15 quantization step in m (default 3.15)")
    ap.add_argument("--dct32-q", type=float, default=1.2, help="5' DCT32 quantization step in m (default 1.2)")
    ap.add_argument("--rdo", action=argparse.BooleanOptionalAction, default=True,
                    help="Rate-distortion-optimized EGM2008 DCT coefficient levels (default on; "
                         "--no-rdo rounds every coefficient to the nearest level)")
    args = ap.parse_args()

    validate_f32_positive(args.wmm_sweet_qm, "--wmm-sweet-qm")
    validate_f32_positive(args.wmm_sweet_qs, "--wmm-sweet-qs")
    validate_f32_positive(args.dct15_q, "--dct15-q")
    validate_f32_positive(args.dct32_q, "--dct32-q")

    t0 = time.time()
    staged: list[tuple[str, str]] = []

    print("Generating WMM2025 tables...")
    g, h, gd, hd = load_wmm(args.wmm)
    staged.append(generate_wmm_coarse(g, h, gd, hd))
    sweet_q_desc = f"q={args.wmm_sweet_qm:g}/{args.wmm_sweet_qs:g}"
    staged.append(
        generate_wmm_bitpack(
            "wmm2025_sweet_data.h",
            "MCU_GEO_WMM2025_SWEET_DATA_H",
            "wmm2025_sweet",
            f"WMM2025 bit-packed sweet spot (N=10, N_sv=5, {sweet_q_desc}, centred 2027.5).",
            g, h, gd, hd, N=10, Nsv=5, qm=args.wmm_sweet_qm, qs=args.wmm_sweet_qs, ref_yr=2027.5,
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
    staged.append(generate_egm2008_sh(g5))

    npole_m = float(g5[0, 0])
    spole_m = float(g5[2160, 0])
    if float(np.ptp(g5[0, :])) >= 1e-6 or float(np.ptp(g5[2160, :])) >= 1e-6:
        raise ValueError("EGM2008 pole rows are not constant across longitude")

    g30 = g5[:2160:6, ::6] if args.dct15_mode == "sampled" else fit_egm2008_dct15_grid(g5)
    dct15_desc = (
        f"EGM2008 15x15 2D-DCT on 30' grid (q={args.dct15_q} m)."
        if args.dct15_mode == "sampled"
        else f"EGM2008 15x15 2D-DCT on fitted 30' grid (q={args.dct15_q} m)."
    )
    staged.append(
        generate_egm2008_dct(
            "egm2008_dct15_data.h",
            "MCU_GEO_EGM2008_DCT15_DATA_H",
            "egm2008_dct15",
            dct15_desc,
            g30, lat_steps=360, B=15, q=args.dct15_q, sub_stride=8,
            npole_m=npole_m, spole_m=spole_m, dct_format=args.dct_format,
            rdo_lambda=0.13 if args.rdo else 0.0, rdo_peak_m=3.0,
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
            g5_pad, lat_steps=2160, B=32, q=args.dct32_q, sub_stride=9,
            npole_m=npole_m, spole_m=spole_m, dct_format=args.dct_format,
            rdo_lambda=0.11 if args.rdo else 0.0, rdo_peak_m=1.15,
        )
    )

    commit_staged_headers(args.out_dir, staged)
    print(f"All {len(staged)} tables atomically published to {args.out_dir} in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
