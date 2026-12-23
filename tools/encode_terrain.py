#!/usr/bin/env python3
"""Desktop encoder for sfwa/mcu-geo compressed WGS84 HAE terrain tiles (MGT1 format).

Supports Mapzen Terrarium RGB elevation PNGs (local cache or on-demand download from AWS
Public Datasets), pre-stitched HAE .npz grids, and SRTM/Skadi/Copernicus .hgt / .hgt.gz tiles.

Safety and datum invariants:
  - Source vertical datum is explicit (--source-datum {egm96,egm2008,wgs84}): e.g. egm96 for
    SRTM / Mapzen Skadi / Mapzen Terrarium, egm2008 for Copernicus GLO-30, wgs84 for HAE grids.
  - Every valid source post/pixel is converted to WGS84 HAE (MSL + N) BEFORE taking the
    conservative maximum over cell corners / overlapping pixels / area-max pooling / ceil quant.
  - Below-sea-level land is preserved by default (no silent negative clamping); use --water-mask
    for sea-surface clamping without altering below-sea-level land, or explicit --clamp-negative-msl.
  - Void posts (<= -32760 in .hgt) fail loudly by default (--void-policy error); use explicit
    --void-policy fill-hgt --void-fill-hgt <path> or --void-policy fill-value --void-fill-m <m>.
  - Terrarium ingestion computes overlap from pixel edges (never centers), splits antimeridian-
    crossing requests cleanly, and rejects latitudes beyond Web Mercator coverage (+/-85.0511 deg).

Supported tile profiles (B=30 default, q=2 m or q=8 m conservative ceil quantization):
  - 1.0 deg x 1.0 deg @ 300 m (10",  360 x  360 cells, 10x10 area-max TAWS tile, standalone)
  - 1.0 deg x 1.0 deg @ 30 m  (1",  3600 x 3600 cells, standalone or residual over --base-tile)
  - 0.1 deg x 0.1 deg @ 30 m  (1",   360 x  360 cells, standalone or residual over --base-tile)
"""

from __future__ import annotations

import argparse
import concurrent.futures
import ctypes
import gzip
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import urllib.request
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent

TERRAIN_MAGIC = 0x3154474D  # "MGT1" little-endian
HEADER_WORDS = 12
MAX_BLOCK_SIZE = 30
MAX_K = 13
MAX_SPARSE_MAG = 4095
MAX_URICE = 0x001FFFFF

FLAG_HAS_BMAX = 0x01
FLAG_CEIL_QUANT = 0x02
FLAG_MAX_POOLED = 0x04
FLAG_HAS_BASE = 0x08

# Source DEM dataset identifiers (header word 10 bits 0..7), matching include/mcu_geo.h
SRC_UNKNOWN = 0
SRC_SRTM_V3 = 1
SRC_MAPZEN_SKADI = 2
SRC_MAPZEN_TERRARIUM = 3
SRC_COPERNICUS_GLO30 = 4
SRC_COPERNICUS_GLO90 = 5
SRC_USGS_3DEP = 6

SOURCE_MODEL_IDS: dict[str, int] = {
    "unknown": SRC_UNKNOWN,
    "srtm-v3": SRC_SRTM_V3,
    "mapzen-skadi": SRC_MAPZEN_SKADI,
    "mapzen-terrarium": SRC_MAPZEN_TERRARIUM,
    "copernicus-glo30": SRC_COPERNICUS_GLO30,
    "copernicus-glo90": SRC_COPERNICUS_GLO90,
    "usgs-3dep": SRC_USGS_3DEP,
}

# Vertical datum / geoid model identifiers (header word 10 bits 8..15), matching include/mcu_geo.h
GEOID_UNKNOWN = 0
GEOID_WGS84_NATIVE = 1
GEOID_EGM96_5 = 2
GEOID_EGM96_15 = 3
GEOID_EGM2008_1 = 4
GEOID_EGM2008_5 = 5
GEOID_EGM2008_DCT32 = 6
GEOID_EGM96_OTHER = 7
GEOID_EGM2008_OTHER = 8

MODE_DPCM_MED = 0
MODE_DPCM_SLOPE = 1
MODE_SPARSE_FIX = 2
MODE_DCT_GUARD = 3

TERRARIUM_URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
WEBMERC_MAX_LAT = math.degrees(math.atan(math.sinh(math.pi)))  # 85.05112877980659 deg

# Exact profile table: (tile_deg_str, posting) -> (span_e7, grid_n, pool_factor)
PROFILES: dict[tuple[str, str], tuple[int, int, int]] = {
    ("1.0", "300m"): (10_000_000, 360, 10),
    ("1.0", "30m"): (10_000_000, 3600, 1),
    ("0.1", "30m"): (1_000_000, 360, 1),
}

# Exact float32 cosine seeds matching terrain_cos1_15 / terrain_cos1_30 in src/terrain.c
_COS1_15 = np.array(
    [
        0.994521916,
        0.95105654,
        0.866025388,
        0.74314481,
        0.587785244,
        0.406736642,
        0.207911685,
    ],
    dtype=np.float32,
)
_COS1_30 = np.array(
    [
        0.99862951,
        0.987688363,
        0.965925813,
        0.933580399,
        0.891006529,
        0.838670552,
        0.777145982,
        0.707106769,
        0.629320383,
        0.544639051,
        0.453990489,
        0.35836795,
        0.258819044,
        0.156434461,
        0.0523359552,
    ],
    dtype=np.float32,
)
_INV_SQRT2_F32 = np.float32(0.707106769)
_INV_16384_F32 = np.float32(6.103515625e-5)


@dataclass
class EncodeStats:
    rows: int
    cols: int
    block_size: int
    sub_stride: int
    q_step_mm: int
    q_dct_mm: int
    flags: int
    k_dc: int
    k_ac: int
    k_max: int
    tile_min_q: int
    tile_max_q: int
    header_bytes: int
    index_bytes: int
    payload_bytes: int
    total_bytes: int
    n_const: int
    n_med: int
    n_slope: int
    n_sparse_fix: int
    n_dct_guard: int
    bit_words: int
    source_model: int = SRC_UNKNOWN
    geoid_model: int = GEOID_UNKNOWN
    source_version: int = 0
    crc32: int = 0


def compute_mgt1_crc32(header_prefix_44: bytes, payload_bytes: bytes) -> int:
    """Compute IEEE 802.3 CRC-32 over header words 0..10 (44 B) + checkpoints + bitstream."""
    crc = zlib.crc32(header_prefix_44)
    return zlib.crc32(payload_bytes, crc) & 0xFFFFFFFF


def infer_geoid_model(
    source_datum: str, pgm_path: Path | None = None, use_egm2008_builtin: bool = False
) -> int:
    """Infer MCU_GEO_TERRAIN_GEOID_* enum from datum and geoid source."""
    if source_datum == "wgs84":
        return GEOID_WGS84_NATIVE
    if use_egm2008_builtin:
        return GEOID_EGM2008_DCT32
    name = pgm_path.name.lower() if pgm_path is not None else ""
    if source_datum == "egm96":
        if "egm96-5" in name:
            return GEOID_EGM96_5
        if "egm96-15" in name:
            return GEOID_EGM96_15
        return GEOID_EGM96_OTHER
    if source_datum == "egm2008":
        if "egm2008-1" in name:
            return GEOID_EGM2008_1
        if "egm2008-5" in name:
            return GEOID_EGM2008_5
        return GEOID_EGM2008_OTHER
    return GEOID_UNKNOWN


def parse_hgt_filename_coords(path: Path) -> tuple[int, int] | None:
    """Parse SW corner (lat_s, lon_w) from standard SRTM/Skadi/Copernicus HGT filenames."""
    name = path.name
    m = re.search(
        r"(?<![A-Za-z0-9])([NS])(\d{2})(?:_00_)?([EW])(\d{3})(?:_00)?(?![0-9])",
        name,
        re.IGNORECASE,
    )
    if not m:
        return None
    ns, lat_d, ew, lon_d = m.group(1).upper(), int(m.group(2)), m.group(3).upper(), int(m.group(4))
    lat_s = -lat_d if ns == "S" else lat_d
    lon_w = -lon_d if ew == "W" else lon_d
    if lat_s < -90 or lat_s >= 90 or lon_w < -180 or lon_w >= 180:
        return None
    return lat_s, lon_w


def validate_hgt_coords(
    path: Path, lat_s: float, lat_n: float, lon_w: float, lon_e: float
) -> None:
    """Raise ValueError if an HGT filename implies coordinates conflicting with [lat_s..lat_n]x[lon_w..lon_e]."""
    coords = parse_hgt_filename_coords(path)
    if coords is None:
        return
    f_lat, f_lon = coords
    lat_s_e7 = int(round(lat_s * 1e7))
    lat_n_e7 = int(round(lat_n * 1e7))
    lon_w_e7 = int(round(lon_w * 1e7))
    lon_e_e7 = int(round(lon_e * 1e7))
    f_lat_e7 = f_lat * 10_000_000
    f_lon_e7 = f_lon * 10_000_000
    if (
        lat_s_e7 < f_lat_e7
        or lat_n_e7 > f_lat_e7 + 10_000_000
        or lon_w_e7 < f_lon_e7
        or lon_e_e7 > f_lon_e7 + 10_000_000
    ):
        raise ValueError(
            f"HGT filename {path.name!r} implies 1 deg footprint "
            f"[{f_lat}..{f_lat + 1}N, {f_lon}..{f_lon + 1}E], which does not contain "
            f"requested tile [{lat_s:g}..{lat_n:g}N, {lon_w:g}..{lon_e:g}E] "
            f"(pass --allow-hgt-coord-mismatch to override)"
        )


def compute_aligned_subgrid_slice(
    src_lat_s_e7: int,
    src_lon_w_e7: int,
    src_span_lat_e7: int,
    src_span_lon_e7: int,
    src_rows: int,
    src_cols: int,
    req_lat_s_e7: int,
    req_lat_n_e7: int,
    req_lon_w_e7: int,
    req_lon_e_e7: int,
    source_label: str,
) -> tuple[int, int, int, int]:
    """Return exact (r0, r1, c0, c1) cell indices for an aligned sub-grid slice.

    Raises ValueError if the requested bounds fall outside the source footprint or do not
    align exactly to source cell/post boundaries (preventing silent footprint shift).
    """
    if src_span_lat_e7 <= 0 or src_span_lon_e7 <= 0 or src_rows <= 0 or src_cols <= 0:
        raise ValueError(f"Invalid source grid metadata for {source_label}")
    if req_lat_n_e7 <= req_lat_s_e7 or req_lon_e_e7 <= req_lon_w_e7:
        raise ValueError(f"Invalid requested bounds for {source_label}")
    src_lat_n_e7 = src_lat_s_e7 + src_span_lat_e7
    src_lon_e_e7 = src_lon_w_e7 + src_span_lon_e7
    if (
        req_lat_s_e7 < src_lat_s_e7
        or req_lat_n_e7 > src_lat_n_e7
        or req_lon_w_e7 < src_lon_w_e7
        or req_lon_e_e7 > src_lon_e_e7
    ):
        raise ValueError(
            f"Requested tile [{req_lat_s_e7 * 1e-7:g}, {req_lat_n_e7 * 1e-7:g}]x"
            f"[{req_lon_w_e7 * 1e-7:g}, {req_lon_e_e7 * 1e-7:g}] lies outside {source_label}"
        )
    r0_num = (src_lat_n_e7 - req_lat_n_e7) * src_rows
    r1_num = (src_lat_n_e7 - req_lat_s_e7) * src_rows
    c0_num = (req_lon_w_e7 - src_lon_w_e7) * src_cols
    c1_num = (req_lon_e_e7 - src_lon_w_e7) * src_cols
    if (
        r0_num % src_span_lat_e7 != 0
        or r1_num % src_span_lat_e7 != 0
        or c0_num % src_span_lon_e7 != 0
        or c1_num % src_span_lon_e7 != 0
    ):
        raise ValueError(
            f"Requested tile [{req_lat_s_e7 * 1e-7:g}, {req_lat_n_e7 * 1e-7:g}]x"
            f"[{req_lon_w_e7 * 1e-7:g}, {req_lon_e_e7 * 1e-7:g}] is not aligned to "
            f"{source_label}'s {src_rows}x{src_cols} source grid"
        )
    r0 = r0_num // src_span_lat_e7
    r1 = r1_num // src_span_lat_e7
    c0 = c0_num // src_span_lon_e7
    c1 = c1_num // src_span_lon_e7
    if r0 < 0 or c0 < 0 or r1 <= r0 or c1 <= c0 or r1 > src_rows or c1 > src_cols:
        raise ValueError(
            f"Requested tile [{req_lat_s_e7 * 1e-7:g}, {req_lat_n_e7 * 1e-7:g}]x"
            f"[{req_lon_w_e7 * 1e-7:g}, {req_lon_e_e7 * 1e-7:g}] lies outside {source_label}"
        )
    return r0, r1, c0, c1


def load_npz_hae_grid(
    path: Path,
    lat_s_e7: int,
    lon_w_e7: int,
    span_e7: int,
    source_model_override: int | None = None,
) -> tuple[np.ndarray, int, int]:
    """Load and optionally slice a pre-stitched HAE .npz grid with exact alignment validation."""
    npz = np.load(path)
    if "hae_30m" not in npz:
        raise ValueError(f"{path} missing required key 'hae_30m'")
    hae_src = npz["hae_30m"].astype(np.float64)
    src_lat_s_e7 = (
        int(round(float(npz["lat_south"]) * 1e7))
        if "lat_south" in npz
        else (lat_s_e7 // 10_000_000) * 10_000_000
    )
    src_lon_w_e7 = (
        int(round(float(npz["lon_west"]) * 1e7))
        if "lon_west" in npz
        else (lon_w_e7 // 10_000_000) * 10_000_000
    )
    src_span_e7 = int(round(float(npz["span_deg"]) * 1e7)) if "span_deg" in npz else 10_000_000
    source_model_id = (
        source_model_override
        if source_model_override is not None
        else (int(npz["source_model"]) if "source_model" in npz else SRC_UNKNOWN)
    )
    geoid_model_id = int(npz["geoid_model"]) if "geoid_model" in npz else GEOID_UNKNOWN
    src_n = hae_src.shape[0]
    if hae_src.shape != (src_n, src_n):
        raise ValueError(f"Expected square hae_30m grid in {path}, got {hae_src.shape}")
    if span_e7 == src_span_e7 and lat_s_e7 == src_lat_s_e7 and lon_w_e7 == src_lon_w_e7:
        return hae_src, source_model_id, geoid_model_id
    r0, r1, c0, c1 = compute_aligned_subgrid_slice(
        src_lat_s_e7, src_lon_w_e7, src_span_e7, src_span_e7, src_n, src_n,
        lat_s_e7, lat_s_e7 + span_e7, lon_w_e7, lon_w_e7 + span_e7, str(path),
    )
    return hae_src[r0:r1, c0:c1], source_model_id, geoid_model_id


# ---- Bitstream writer & standalone reader (LSB-first uint32_t words) -------------------------


class BitWriter:
    """Fast LSB-first bitstream writer emitting little-endian uint32_t words."""

    __slots__ = ("words", "acc", "nbits")

    def __init__(self) -> None:
        self.words: list[int] = []
        self.acc: int = 0
        self.nbits: int = 0

    def bit_pos(self) -> int:
        return (len(self.words) << 5) + self.nbits

    def write_bits(self, val: int, width: int) -> None:
        self.acc |= (val & ((1 << width) - 1)) << self.nbits
        self.nbits += width
        while self.nbits >= 32:
            self.words.append(self.acc & 0xFFFFFFFF)
            self.acc >>= 32
            self.nbits -= 32

    def write_urice(self, u: int, k: int) -> None:
        if u < 0 or u > MAX_URICE:
            raise ValueError(f"Unsigned Rice value out of range [0, {MAX_URICE}]: {u}")
        q = u >> k
        while q >= 30:
            self.write_bits(0x3FFFFFFF, 30)
            q -= 30
        if q:
            self.write_bits((1 << q) - 1, q)
        if k:
            self.write_bits((u & ((1 << k) - 1)) << 1, k + 1)
        else:
            self.write_bits(0, 1)

    def write_rice(self, v: int, k: int) -> None:
        u = (v << 1) if v >= 0 else ((-v << 1) - 1)
        self.write_urice(u, k)

    def write_ueg0(self, u: int) -> None:
        vp = u + 1
        z = vp.bit_length() - 1
        if z > 11:
            raise ValueError(f"ueg0 value {u} exceeds decoder bound (z={z} > 11)")
        if z == 0:
            self.write_bits(1, 1)
        else:
            rem = vp - (1 << z)
            self.write_bits((1 << z) | (rem << (z + 1)), 2 * z + 1)

    def finish_words(self) -> list[int]:
        if self.nbits:
            self.words.append(self.acc & 0xFFFFFFFF)
            self.acc = 0
            self.nbits = 0
        if not self.words:
            self.words.append(0)
        self.words.append(0)  # Mandatory trailing zero guard word.
        return self.words


class _BitReader:
    """Minimal pure-Python LSB-first bitstream reader for decoding standalone MGT1 base tiles."""

    __slots__ = ("words", "pos")

    def __init__(self, words: list[int], pos: int = 0) -> None:
        self.words = words
        self.pos = pos

    def peek32(self) -> int:
        wi = self.pos >> 5
        sh = self.pos & 31
        lo = self.words[wi]
        hi = self.words[wi + 1]
        return ((lo >> sh) | ((hi << (32 - sh)) if sh else 0)) & 0xFFFFFFFF

    def read_bits(self, width: int) -> int:
        v = self.peek32() & ((1 << width) - 1)
        self.pos += width
        return v

    def read_urice(self, k: int) -> int:
        q = 0
        while True:
            w = self.peek32()
            inv = (~w) & 0xFFFFFFFF
            if inv:
                z = (inv & -inv).bit_length() - 1
                q += z
                self.pos += z + 1
                rem = self.read_bits(k) if k else 0
                return (q << k) | rem
            q += 32
            self.pos += 32

    def read_rice(self, k: int) -> int:
        u = self.read_urice(k)
        return -(u >> 1) - 1 if (u & 1) else (u >> 1)

    def read_ueg0(self) -> int:
        w = self.peek32()
        z = (w & -w).bit_length() - 1
        rem = (w >> (z + 1)) & ((1 << z) - 1)
        self.pos += 2 * z + 1
        return ((1 << z) | rem) - 1


def _med_scalar(w: int, n: int, nw: int) -> int:
    mn = w if w < n else n
    mx = n if w < n else w
    if nw >= mx:
        return mn
    if nw <= mn:
        return mx
    return w + n - nw


def _round_div4(num: int) -> int:
    return ((num + 2) >> 2) if num >= 0 else -((-num + 2) >> 2)


def _slope_scalar(blk: list[list[int]], y: int, x: int, b: int) -> int:
    if y == 0:
        return blk[0][0] if x == 1 else (2 * blk[0][x - 1] - blk[0][x - 2])
    if x == 0:
        return blk[0][0] if y == 1 else (2 * blk[y - 1][0] - blk[y - 2][0])
    w = blk[y][x - 1]
    n = blk[y - 1][x]
    nw = blk[y - 1][x - 1]
    nn = blk[y - 2][x] if y >= 2 else (n + nw - w)
    if x >= 2 and x + 1 < b:
        ww = blk[y][x - 2]
        ne = blk[y - 1][x + 1]
    elif x == 1 and x + 1 < b:
        ne = blk[y - 1][x + 1]
        ww = w - (ne - n)
    elif x >= 2:
        ww = blk[y][x - 2]
        ne = n + (w - ww)
    else:
        return w + n - nw
    return w + _round_div4(2 * n - nw - nn - ww + ne)


def decode_standalone_mgt_tile(blob: bytes) -> tuple[dict[str, int], np.ndarray]:
    """Decode a standalone DPCM MGT1 tile (e.g. 300 m TAWS base) into (header_meta, int16 grid)."""
    if len(blob) < HEADER_WORDS * 4 or (len(blob) & 3) != 0:
        raise ValueError("Invalid MGT1 base tile size")
    (
        magic,
        lat_s_e7,
        lon_w_e7,
        span_e7,
        rc_word,
        cfg,
        minmax,
        q_step_mm,
        bit_words,
        q_dct_mm,
        provenance,
        crc32_hdr,
    ) = struct.unpack_from("<IiiIIIIIIIII", blob, 0)
    if magic != TERRAIN_MAGIC:
        raise ValueError(f"Bad MGT1 magic: 0x{magic:08x}")
    cols = rc_word & 0xFFFF
    rows = rc_word >> 16
    b = cfg & 0xFF
    sub_stride = (cfg >> 8) & 0xFF
    k_dc = (cfg >> 16) & 0x0F
    k_ac = (cfg >> 20) & 0x0F
    k_max = (cfg >> 24) & 0x0F
    flags = (cfg >> 28) & 0x0F
    if (flags & FLAG_HAS_BASE) != 0 or q_dct_mm != 0:
        raise ValueError("Base tile must be a standalone DPCM tile (HAS_BASE=0, q_dct_mm=0)")
    nt_r = rows // b
    nt_c = cols // b
    sub_count = (nt_c + sub_stride - 1) // sub_stride
    chk_words = nt_r * sub_count
    tile_bytes = (HEADER_WORDS + chk_words + bit_words) * 4
    if len(blob) < tile_bytes:
        raise ValueError(f"Truncated MGT1 base tile: {len(blob)} < {tile_bytes} B")
    expected_crc = compute_mgt1_crc32(blob[:44], blob[48:tile_bytes])
    if crc32_hdr != expected_crc:
        raise ValueError(
            f"MGT1 base tile CRC32 mismatch: header=0x{crc32_hdr:08x}, computed=0x{expected_crc:08x}"
        )
    chk_off = list(struct.unpack_from(f"<{chk_words}I", blob, HEADER_WORDS * 4))
    bits = list(struct.unpack_from(f"<{bit_words}I", blob, (HEADER_WORDS + chk_words) * 4))

    q_grid = np.empty((rows, cols), dtype=np.int16)
    has_bmax = (flags & FLAG_HAS_BMAX) != 0

    for tr in range(nt_r):
        br = _BitReader(bits, chk_off[tr * sub_count])
        dc = 0
        for tc in range(nt_c):
            if tc % sub_stride == 0:
                br.pos = chk_off[tr * sub_count + (tc // sub_stride)]
                dc = 0
            dc += br.read_rice(k_dc)
            if has_bmax:
                br.read_urice(k_max)
            ac_bits = br.read_urice(k_ac)
            end_pos = br.pos + ac_bits
            if ac_bits == 0:
                q_grid[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b] = dc
                continue
            mode = br.read_bits(2)
            if mode not in (MODE_DPCM_MED, MODE_DPCM_SLOPE):
                raise ValueError(f"Unsupported non-DPCM block mode {mode} in standalone base tile")
            is_slope = mode == MODE_DPCM_SLOPE
            is_rice = br.read_bits(1) != 0
            errs = [0] * (b * b)
            if is_rice:
                k = br.read_bits(4)
                for i in range(1, b * b):
                    errs[i] = br.read_rice(k)
            else:
                idx = 0
                while br.pos < end_pos:
                    gap = br.read_ueg0()
                    idx += gap + 1
                    mag = br.read_ueg0() + 1
                    neg = br.read_bits(1)
                    errs[idx] = -mag if neg else mag
            if br.pos != end_pos:
                raise ValueError(f"Bitstream length mismatch in base block ({tr}, {tc})")
            blk = [[0] * b for _ in range(b)]
            blk[0][0] = dc
            idx = 1
            for y in range(b):
                for x in range(b):
                    if y == 0 and x == 0:
                        continue
                    if is_slope:
                        pred = _slope_scalar(blk, y, x, b)
                    elif y == 0:
                        pred = blk[0][x - 1]
                    elif x == 0:
                        pred = blk[y - 1][0]
                    else:
                        pred = _med_scalar(blk[y][x - 1], blk[y - 1][x], blk[y - 1][x - 1])
                    blk[y][x] = pred + errs[idx]
                    idx += 1
            q_grid[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b] = np.asarray(blk, dtype=np.int16)

    meta = {
        "lat_south_e7": lat_s_e7,
        "lat_north_e7": lat_s_e7 + span_e7,
        "lon_west_e7": lon_w_e7,
        "lon_west_u": lon_w_e7 if lon_w_e7 >= 0 else lon_w_e7 + 3_600_000_000,
        "span_e7": span_e7,
        "rows": rows,
        "cols": cols,
        "q_step_mm": q_step_mm,
        "flags": flags,
        "tile_min_q": struct.unpack("<h", struct.pack("<H", minmax & 0xFFFF))[0],
        "tile_max_q": struct.unpack("<h", struct.pack("<H", minmax >> 16))[0],
        "source_model": provenance & 0xFF,
        "geoid_model": (provenance >> 8) & 0xFF,
        "source_version": (provenance >> 16) & 0xFFFF,
        "crc32": crc32_hdr,
    }
    return meta, q_grid


def compute_base_pred_surface(
    base_meta: dict[str, int],
    base_q: np.ndarray,
    lat_south_e7: int,
    lon_west_e7: int,
    span_e7: int,
    rows: int,
    cols: int,
) -> np.ndarray:
    """Compute bilinear base surface matching terrain_base_pred_m() in src/terrain.c bit-for-bit."""
    lat_north_e7 = lat_south_e7 + span_e7
    if lat_south_e7 < base_meta["lat_south_e7"] or lat_north_e7 > base_meta["lat_north_e7"]:
        raise ValueError("Residual tile latitude footprint lies outside base tile")
    lon_w_u = lon_west_e7 if lon_west_e7 >= 0 else lon_west_e7 + 3_600_000_000
    base_lon_u = base_meta["lon_west_u"]
    dlon_w = (lon_w_u - base_lon_u) % 3_600_000_000
    if dlon_w > base_meta["span_e7"] or span_e7 > base_meta["span_e7"] - dlon_w:
        raise ValueError("Residual tile longitude footprint lies outside base tile")

    f32 = np.float32
    base_rows = base_meta["rows"]
    base_cols = base_meta["cols"]
    base_span = base_meta["span_e7"]
    dlat_n = base_meta["lat_north_e7"] - lat_north_e7

    span_ratio = f32(f32(span_e7) / f32(base_span))
    r_scale = f32(f32(f32(base_rows) * span_ratio) / f32(rows))
    c_scale = f32(f32(f32(base_cols) * span_ratio) / f32(cols))
    r_start = f32(f32(f32(dlat_n) * f32(base_rows)) / f32(base_span))
    c_start = f32(f32(f32(dlon_w) * f32(base_cols)) / f32(base_span))
    r_off = f32(f32(r_start + f32(f32(0.5) * r_scale)) - f32(0.5))
    c_off = f32(f32(c_start + f32(f32(0.5) * c_scale)) - f32(0.5))

    r_idx = np.arange(rows, dtype=np.float32)
    c_idx = np.arange(cols, dtype=np.float32)
    fy = np.clip(r_idx * r_scale + r_off, f32(0.0), f32(base_rows - 1))
    fx = np.clip(c_idx * c_scale + c_off, f32(0.0), f32(base_cols - 1))
    r0 = fy.astype(np.int32)
    c0 = fx.astype(np.int32)
    r1 = np.minimum(r0 + 1, base_rows - 1)
    c1 = np.minimum(c0 + 1, base_cols - 1)
    vi = np.minimum(((fy - r0.astype(np.float32)) * f32(128.0) + f32(0.5)).astype(np.int32), 128)
    ui = np.minimum(((fx - c0.astype(np.float32)) * f32(128.0) + f32(0.5)).astype(np.int32), 128)

    q00 = base_q[np.ix_(r0, c0)].astype(np.int32)
    q01 = base_q[np.ix_(r0, c1)].astype(np.int32)
    q10 = base_q[np.ix_(r1, c0)].astype(np.int32)
    q11 = base_q[np.ix_(r1, c1)].astype(np.int32)

    u2 = ui[None, :]
    v2 = vi[:, None]
    r0d = (q01 - q00) * u2
    r1d = (q10 - q00) * (128 - u2) + (q11 - q00) * u2
    num = r0d * (128 - v2) + r1d * v2
    base_q_step_m = f32(f32(base_meta["q_step_mm"]) / f32(1000.0))
    return (q00.astype(np.float32) + num.astype(np.float32) * _INV_16384_F32) * base_q_step_m


# ---- Pure-stdlib + NumPy PNG decoder (with Pillow fast path when available) ------------------


def _decode_png_rgb_stdlib(data: bytes) -> np.ndarray:
    """Decode an 8-bit RGB/RGBA PNG into an (H, W, 3) uint8 array without external image libs."""
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("Invalid PNG signature")
    pos = 8
    width = height = bit_depth = color_type = 0
    idat_parts: list[bytes] = []
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR":
            width, height, bit_depth, color_type, comp, filt, interlace = struct.unpack(
                ">IIBBBBB", chunk
            )
            if bit_depth != 8 or color_type not in (2, 6) or comp != 0 or filt != 0 or interlace != 0:
                raise ValueError(
                    f"Unsupported PNG format (depth={bit_depth}, color={color_type}, interlace={interlace})"
                )
        elif ctype == b"IDAT":
            idat_parts.append(chunk)
        elif ctype == b"IEND":
            break
    if width <= 0 or height <= 0:
        raise ValueError("PNG missing IHDR")
    bpp = 3 if color_type == 2 else 4
    stride = width * bpp
    raw = zlib.decompress(b"".join(idat_parts))
    if len(raw) != height * (stride + 1):
        raise ValueError(f"Unexpected decompressed PNG size: {len(raw)}")

    out = np.empty((height, stride), dtype=np.uint8)
    prev = np.zeros(stride, dtype=np.int32)
    raw_u8 = np.frombuffer(raw, dtype=np.uint8).reshape(height, stride + 1)

    for y in range(height):
        ft = int(raw_u8[y, 0])
        row = raw_u8[y, 1:].astype(np.int32)
        if ft == 0:
            cur = row
        elif ft == 1:
            cur = row.copy()
            for c in range(bpp):
                cur[c::bpp] = np.cumsum(cur[c::bpp]) & 0xFF
        elif ft == 2:
            cur = (row + prev) & 0xFF
        elif ft == 3:
            cur = row.copy()
            p_row = prev
            for i in range(stride):
                a = int(cur[i - bpp]) if i >= bpp else 0
                cur[i] = (int(cur[i]) + ((a + int(p_row[i])) >> 1)) & 0xFF
        elif ft == 4:
            cur = row.copy()
            p_row = prev
            for i in range(stride):
                a = int(cur[i - bpp]) if i >= bpp else 0
                b = int(p_row[i])
                c = int(p_row[i - bpp]) if i >= bpp else 0
                p = a + b - c
                pa = abs(p - a)
                pb = abs(p - b)
                pc = abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                cur[i] = (int(cur[i]) + pr) & 0xFF
        else:
            raise ValueError(f"Unsupported PNG filter type {ft}")
        out[y] = cur.astype(np.uint8)
        prev = cur

    rgb = out.reshape(height, width, bpp)
    return rgb[:, :, :3]


def decode_png_rgb(path: Path) -> np.ndarray:
    try:
        from PIL import Image  # type: ignore[import-not-found]

        with Image.open(path) as img:
            return np.asarray(img.convert("RGB"), dtype=np.uint8)
    except ImportError:
        return _decode_png_rgb_stdlib(path.read_bytes())


# ---- Geoid undulation (explicit EGM96 / EGM2008 / WGS84 HAE datum handling) ------------------


def _read_geoid_pgm(path: Path) -> tuple[np.ndarray, float, float, str]:
    """Load a GeographicLib binary P5 PGM geoid file and return (u16_grid, offset, scale, desc)."""
    offset = 0.0
    scale = 1.0
    desc = ""
    with path.open("rb") as f:
        magic = f.readline().strip()
        if magic != b"P5":
            raise ValueError(f"{path}: expected P5 PGM magic, got {magic!r}")
        tokens: list[bytes] = []
        while len(tokens) < 3:
            line = f.readline()
            if not line:
                raise ValueError(f"{path}: truncated PGM header")
            if line.startswith(b"#"):
                text = line.decode("ascii", errors="ignore").strip()
                parts = text.split()
                if len(parts) >= 3 and parts[1] == "Offset":
                    offset = float(parts[2])
                elif len(parts) >= 3 and parts[1] == "Scale":
                    scale = float(parts[2])
                elif len(parts) >= 3 and parts[1] == "Description":
                    desc = " ".join(parts[2:])
            else:
                tokens.extend(line.split())
        w, h, maxval = int(tokens[0]), int(tokens[1]), int(tokens[2])
        if maxval != 65535:
            raise ValueError(f"{path}: expected 16-bit PGM (maxval=65535), got {maxval}")
        data = np.frombuffer(f.read(w * h * 2), dtype=">u2").reshape(h, w)
    return data, offset, scale, desc


def find_default_geoid_pgm(source_datum: str) -> Path | None:
    if source_datum == "egm96":
        names = ("egm96-5.pgm", "egm96-15.pgm")
        roots = (
            ROOT.parent / "geoids",
            ROOT / "geoids",
            ROOT.parent / "flight-manager" / "third_party" / "egm96",
            ROOT.parent / "flight-manager-spline" / "third_party" / "egm96",
            Path("/usr/share/GeographicLib/geoids"),
            Path("/usr/local/share/GeographicLib/geoids"),
        )
    elif source_datum == "egm2008":
        names = ("egm2008-1.pgm", "egm2008-5.pgm")
        roots = (
            ROOT.parent / "geoids",
            ROOT / "geoids",
            Path("/usr/share/GeographicLib/geoids"),
            Path("/usr/local/share/GeographicLib/geoids"),
        )
    else:
        return None
    for root in roots:
        for name in names:
            cand = root / name
            if cand.exists():
                return cand
    return None


def find_default_egm2008_pgm() -> Path | None:
    return find_default_geoid_pgm("egm2008")


def evaluate_geoid_grid(
    lat_coords: np.ndarray,
    lon_coords: np.ndarray,
    source_datum: str,
    pgm_path: Path | None = None,
    use_egm2008_builtin: bool = False,
) -> np.ndarray:
    """Evaluate geoid undulation N (metres, float64) on the 2D mesh (lat_coords, lon_coords)."""
    if source_datum == "wgs84":
        return np.zeros((len(lat_coords), len(lon_coords)), dtype=np.float64)
    if source_datum not in ("egm96", "egm2008"):
        raise ValueError(f"Unsupported source_datum={source_datum!r} (expected egm96, egm2008, wgs84)")
    if source_datum == "egm96" and use_egm2008_builtin:
        raise ValueError("--egm2008-builtin cannot be used with --source-datum egm96")

    if pgm_path is not None and not use_egm2008_builtin:
        data, offset, scale, desc = _read_geoid_pgm(pgm_path)
        desc_u = desc.upper()
        if source_datum == "egm96" and "EGM2008" in desc_u:
            raise ValueError(
                f"Datum mismatch: --source-datum egm96 requested, but {pgm_path} header is {desc!r}"
            )
        if source_datum == "egm2008" and "EGM96" in desc_u:
            raise ValueError(
                f"Datum mismatch: --source-datum egm2008 requested, but {pgm_path} header is {desc!r}"
            )
        h, w = data.shape
        # Row 0 = +90 deg, Row h-1 = -90 deg; Col 0 = 0 deg, wraps modulo 360 deg.
        fy = np.clip((90.0 - lat_coords) * ((h - 1) / 180.0), 0.0, float(h - 1))
        fx = (lon_coords % 360.0) * (w / 360.0)
        r0 = np.clip(np.floor(fy).astype(np.int32), 0, h - 2)
        v = (fy - r0)[:, None]
        c0 = np.floor(fx).astype(np.int32) % w
        c1 = (c0 + 1) % w
        u = (fx - np.floor(fx))[None, :]

        z00 = data[np.ix_(r0, c0)].astype(np.float64)
        z01 = data[np.ix_(r0, c1)].astype(np.float64)
        z10 = data[np.ix_(r0 + 1, c0)].astype(np.float64)
        z11 = data[np.ix_(r0 + 1, c1)].astype(np.float64)
        raw = (1.0 - v) * ((1.0 - u) * z00 + u * z01) + v * ((1.0 - u) * z10 + u * z11)
        return offset + scale * raw

    if source_datum == "egm96":
        raise FileNotFoundError(
            "No EGM96 geoid PGM found for --source-datum egm96 "
            "(supply --geoid-pgm path/to/egm96-5.pgm or egm96-15.pgm)"
        )

    # Built-in fallback (only for --source-datum egm2008): compile mcu-geo's mcu_geo_egm2008_dct32
    cc = shutil.which(os.environ.get("CC", "cc")) or shutil.which("gcc") or shutil.which("clang")
    if cc is None:
        raise RuntimeError(
            "No --geoid-pgm supplied and no C compiler found for built-in EGM2008 fallback"
        )
    with tempfile.TemporaryDirectory(prefix="mcu_geo_egm_") as td:
        so = Path(td) / "libegm.so"
        subprocess.check_call([
            cc, "-O2", "-shared", "-fPIC", "-DMCU_GEO_NO_LIBM=1",
            f"-I{ROOT / 'include'}", str(ROOT / "src" / "egm2008_dct32.c"), "-o", str(so),
        ])
        lib = ctypes.CDLL(str(so))
        fn = lib.mcu_geo_egm2008_dct32
        fn.argtypes = [ctypes.c_float, ctypes.c_float]
        fn.restype = ctypes.c_float

        ny_c = max(2, min(len(lat_coords), 65))
        nx_c = max(2, min(len(lon_coords), 65))
        lat_c = np.linspace(lat_coords[0], lat_coords[-1], ny_c)
        lon_c = np.linspace(lon_coords[0], lon_coords[-1], nx_c)
        coarse = np.empty((ny_c, nx_c), dtype=np.float64)
        for i, la in enumerate(lat_c):
            for j, lo in enumerate(lon_c):
                coarse[i, j] = float(fn(float(la), float(lo)))

        ty = np.linspace(0.0, ny_c - 1, len(lat_coords))
        tx = np.linspace(0.0, nx_c - 1, len(lon_coords))
        r0 = np.clip(np.floor(ty).astype(np.int32), 0, ny_c - 2)
        c0 = np.clip(np.floor(tx).astype(np.int32), 0, nx_c - 2)
        v = (ty - r0)[:, None]
        u = (tx - c0)[None, :]
        return (
            (1.0 - v) * ((1.0 - u) * coarse[np.ix_(r0, c0)] + u * coarse[np.ix_(r0, c0 + 1)])
            + v * ((1.0 - u) * coarse[np.ix_(r0 + 1, c0)] + u * coarse[np.ix_(r0 + 1, c0 + 1)])
        )


def evaluate_egm2008_grid(
    lat_centers: np.ndarray,
    lon_centers: np.ndarray,
    pgm_path: Path | None,
) -> np.ndarray:
    """Backward-compatible wrapper evaluating EGM2008 geoid undulation N (metres, float32)."""
    return evaluate_geoid_grid(
        lat_centers, lon_centers, source_datum="egm2008", pgm_path=pgm_path,
        use_egm2008_builtin=(pgm_path is None),
    ).astype(np.float32)


# ---- Void & water-mask helpers (explicit separation of voids vs below-sea-level land) --------


def load_water_mask(path: Path, expected_shape: tuple[int, int]) -> np.ndarray:
    """Load a boolean water mask (nonzero = water) from .npy, .npz, PNG, or PGM."""
    suf = path.suffix.lower()
    if suf == ".npy":
        arr = np.load(path)
    elif suf == ".npz":
        z = np.load(path)
        key = "water_mask" if "water_mask" in z else next(iter(z.files))
        arr = z[key]
    elif suf == ".png":
        rgb = decode_png_rgb(path)
        arr = rgb.max(axis=2)
    else:
        with path.open("rb") as f:
            magic = f.readline().strip()
            if magic != b"P5":
                raise ValueError(f"Unsupported water mask format {path} (expected .npy/.npz/.png/P5 PGM)")
            tokens: list[bytes] = []
            while len(tokens) < 3:
                line = f.readline()
                if not line:
                    raise ValueError(f"Truncated PGM water mask: {path}")
                if not line.startswith(b"#"):
                    tokens.extend(line.split())
            w, h, maxval = int(tokens[0]), int(tokens[1]), int(tokens[2])
            dtype = np.uint8 if maxval <= 255 else ">u2"
            arr = np.frombuffer(f.read(w * h * (1 if maxval <= 255 else 2)), dtype=dtype).reshape(h, w)
    if arr.shape != expected_shape:
        raise ValueError(f"Water mask {path} shape {arr.shape} does not match expected {expected_shape}")
    return arr != 0


def apply_water_policy(
    msl: np.ndarray,
    water_mask: np.ndarray | None = None,
    clamp_negative_msl: bool = False,
) -> np.ndarray:
    """Apply explicit sea-surface clamping without silently erasing below-sea-level land."""
    if water_mask is not None:
        if water_mask.shape != msl.shape:
            raise ValueError(f"Water mask shape {water_mask.shape} != elevation shape {msl.shape}")
        return np.where(water_mask, np.maximum(msl, 0.0), msl)
    if clamp_negative_msl:
        return np.maximum(msl, 0.0)
    return msl


def load_srtm_hgt_posts(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Load raw SRTM/Skadi/Copernicus .hgt or .hgt.gz posts -> (msl_f64, void_mask_bool).

    Preserves all negative elevations and returns void posts (<= -32760) explicitly in void_mask
    without silently turning voids into 0 m or pooling before datum conversion.
    """
    raw_bytes = path.read_bytes()
    if raw_bytes[:2] == b"\x1f\x8b":
        raw_bytes = gzip.decompress(raw_bytes)
    raw = np.frombuffer(raw_bytes, dtype=">i2")
    side = int(round(math.sqrt(raw.size)))
    if side * side != raw.size or side not in (1201, 3601):
        raise ValueError(f"Unsupported .hgt dimensions ({raw.size} samples) in {path}")
    arr = raw.reshape(side, side)
    void_mask = arr <= -32760
    return arr.astype(np.float64), void_mask


def apply_void_policy(
    msl_posts: np.ndarray,
    void_mask: np.ndarray,
    void_policy: str = "error",
    void_fill_hgt: Path | None = None,
    void_fill_m: float | None = None,
    slice_bounds: tuple[int, int, int, int] | None = None,
    source_label: str = "HGT",
) -> np.ndarray:
    """Resolve void posts explicitly according to void_policy ({error, fill-hgt, fill-value})."""
    n_void = int(void_mask.sum())
    if n_void == 0:
        return msl_posts
    if void_policy == "error":
        first = tuple(int(v) for v in np.argwhere(void_mask)[0])
        raise ValueError(
            f"{source_label} contains {n_void} void post(s) (first at post {first}); "
            f"supply --void-policy fill-hgt --void-fill-hgt <path> or "
            f"--void-policy fill-value --void-fill-m <metres>"
        )
    out = msl_posts.copy()
    if void_policy == "fill-hgt":
        if void_fill_hgt is None:
            raise ValueError("--void-policy fill-hgt requires --void-fill-hgt <path>")
        fill_posts, fill_voids = load_srtm_hgt_posts(void_fill_hgt)
        if slice_bounds is not None:
            r0, r1, c0, c1 = slice_bounds
            fill_posts = fill_posts[r0:r1, c0:c1]
            fill_voids = fill_voids[r0:r1, c0:c1]
        if fill_posts.shape != out.shape:
            raise ValueError(
                f"Void fill HGT {void_fill_hgt} shape {fill_posts.shape} != primary {out.shape}"
            )
        remaining = void_mask & fill_voids
        if np.any(remaining):
            raise ValueError(
                f"{int(remaining.sum())} void post(s) remain unfilled even after applying {void_fill_hgt}"
            )
        out[void_mask] = fill_posts[void_mask]
        print(f"Filled {n_void} void post(s) in {source_label} from {void_fill_hgt}")
        return out
    if void_policy == "fill-value":
        if void_fill_m is None or not math.isfinite(void_fill_m):
            raise ValueError("--void-policy fill-value requires finite --void-fill-m <metres>")
        out[void_mask] = float(void_fill_m)
        print(f"Filled {n_void} void post(s) in {source_label} with explicit {void_fill_m:.2f} m MSL")
        return out
    raise ValueError(f"Unsupported void_policy={void_policy!r}")


def load_hgt_cell_max_hae(
    path: Path,
    lat_s: float,
    lat_n: float,
    lon_w: float,
    lon_e: float,
    source_datum: str,
    pgm_path: Path | None = None,
    use_egm2008_builtin: bool = False,
    slice_subtile: bool = False,
    void_policy: str = "error",
    void_fill_hgt: Path | None = None,
    void_fill_m: float | None = None,
    water_mask: np.ndarray | None = None,
    clamp_negative_msl: bool = False,
    allow_coord_mismatch: bool = False,
) -> np.ndarray:
    """Load .hgt/.hgt.gz, convert EACH valid post to WGS84 HAE, then take 4-corner cell max."""
    if not allow_coord_mismatch:
        validate_hgt_coords(path, lat_s, lat_n, lon_w, lon_e)
        if void_fill_hgt is not None:
            validate_hgt_coords(void_fill_hgt, lat_s, lat_n, lon_w, lon_e)
    msl_posts, void_mask = load_srtm_hgt_posts(path)
    full_cells = msl_posts.shape[0] - 1
    slice_bounds: tuple[int, int, int, int] | None = None

    lat_s_e7 = int(round(lat_s * 1e7))
    lat_n_e7 = int(round(lat_n * 1e7))
    lon_w_e7 = int(round(lon_w * 1e7))
    lon_e_e7 = int(round(lon_e * 1e7))
    if slice_subtile:
        f_coords = None if allow_coord_mismatch else parse_hgt_filename_coords(path)
        if f_coords is not None:
            base_lat_s_e7 = f_coords[0] * 10_000_000
            base_lon_w_e7 = f_coords[1] * 10_000_000
        else:
            base_lat_s_e7 = (lat_s_e7 // 10_000_000) * 10_000_000
            base_lon_w_e7 = (lon_w_e7 // 10_000_000) * 10_000_000
        r0, r1, c0, c1 = compute_aligned_subgrid_slice(
            base_lat_s_e7, base_lon_w_e7, 10_000_000, 10_000_000, full_cells, full_cells,
            lat_s_e7, lat_n_e7, lon_w_e7, lon_e_e7, str(path),
        )
        slice_bounds = (r0, r1 + 1, c0, c1 + 1)
        msl_posts = msl_posts[r0 : r1 + 1, c0 : c1 + 1]
        void_mask = void_mask[r0 : r1 + 1, c0 : c1 + 1]
    elif lat_n_e7 - lat_s_e7 != 10_000_000 or lon_e_e7 - lon_w_e7 != 10_000_000:
        raise ValueError(
            f"Full HGT tile requires 1.0 deg x 1.0 deg bounds (got "
            f"{(lat_n_e7 - lat_s_e7) * 1e-7:g} x {(lon_e_e7 - lon_w_e7) * 1e-7:g} deg); "
            f"pass slice_subtile=True for aligned sub-tiles"
        )

    msl_posts = apply_void_policy(
        msl_posts, void_mask, void_policy=void_policy, void_fill_hgt=void_fill_hgt,
        void_fill_m=void_fill_m, slice_bounds=slice_bounds, source_label=str(path),
    )

    n_cells = msl_posts.shape[0] - 1
    if water_mask is not None and water_mask.shape == (n_cells, n_cells):
        # Cell-resolution water mask: a post is water only if every incident cell is water,
        # so below-sea-level land posts adjacent to water are never altered.
        post_water = np.ones(msl_posts.shape, dtype=bool)
        post_water[:-1, :-1] &= water_mask
        post_water[:-1, 1:] &= water_mask
        post_water[1:, :-1] &= water_mask
        post_water[1:, 1:] &= water_mask
        msl_posts = apply_water_policy(msl_posts, water_mask=post_water, clamp_negative_msl=False)
    else:
        msl_posts = apply_water_policy(
            msl_posts, water_mask=water_mask, clamp_negative_msl=clamp_negative_msl
        )

    # Convert EVERY individual post to ellipsoidal height BEFORE taking 4-corner maximum!
    post_lats = lat_n - np.arange(n_cells + 1, dtype=np.float64) * ((lat_n - lat_s) / n_cells)
    post_lons = lon_w + np.arange(n_cells + 1, dtype=np.float64) * ((lon_e - lon_w) / n_cells)
    geoid_posts = evaluate_geoid_grid(
        post_lats, post_lons, source_datum=source_datum, pgm_path=pgm_path,
        use_egm2008_builtin=use_egm2008_builtin,
    )
    hae_posts = msl_posts + geoid_posts

    return np.maximum(
        np.maximum(hae_posts[:-1, :-1], hae_posts[:-1, 1:]),
        np.maximum(hae_posts[1:, :-1], hae_posts[1:, 1:]),
    )


# ---- Mapzen Terrarium fetching & edge-overlap stitching (antimeridian + Mercator safe) -------


def _validate_webmerc_lat_range(lat_s: float, lat_n: float) -> None:
    if not (math.isfinite(lat_s) and math.isfinite(lat_n)) or lat_s >= lat_n:
        raise ValueError(f"Invalid latitude range [{lat_s}, {lat_n}]")
    if lat_s < -WEBMERC_MAX_LAT or lat_n > WEBMERC_MAX_LAT:
        raise ValueError(
            f"Requested latitude range [{lat_s:.6f}, {lat_n:.6f}] exceeds Web Mercator "
            f"coverage (+/-{WEBMERC_MAX_LAT:.6f} deg); use --hgt or --npz for polar tiles"
        )


def split_antimeridian_lon_ranges(lon_w: float, lon_e: float) -> list[tuple[float, float]]:
    """Split a longitude span into 1 or 2 continuous ranges within [-180, +180]."""
    span = lon_e - lon_w
    if not (math.isfinite(lon_w) and math.isfinite(lon_e)) or span <= 0.0 or span > 360.0 + 1e-9:
        raise ValueError(f"Invalid longitude range [{lon_w}, {lon_e}]")
    w = ((lon_w + 180.0) % 360.0) - 180.0
    if w + span <= 180.0 + 1e-12:
        return [(w, min(180.0, w + span))]
    overflow = (w + span) - 180.0
    return [(w, 180.0), (-180.0, -180.0 + overflow)]


def _webmerc_y_norm(lat_deg: float) -> float:
    lat_r = math.radians(lat_deg)
    return (1.0 - math.asinh(math.tan(lat_r)) / math.pi) * 0.5


def terrarium_tile_bounds(
    lat_s: float, lat_n: float, lon_w: float, lon_e: float, zoom: int
) -> list[tuple[int, int, int, int]]:
    """Return list of (x0, x1, y0, y1) Web Mercator tile index bounds covering the request.

    Rejects latitudes beyond +/-WEBMERC_MAX_LAT and splits antimeridian-crossing spans.
    """
    _validate_webmerc_lat_range(lat_s, lat_n)
    n = 1 << zoom
    eps = 1e-12
    y0 = max(0, min(n - 1, int(math.floor(_webmerc_y_norm(lat_n) * n + eps))))
    y1 = max(0, min(n - 1, int(math.ceil(_webmerc_y_norm(lat_s) * n - eps)) - 1))
    if y1 < y0:
        y1 = y0

    segs: list[tuple[int, int, int, int]] = []
    for seg_w, seg_e in split_antimeridian_lon_ranges(lon_w, lon_e):
        x0 = max(0, min(n - 1, int(math.floor(((seg_w + 180.0) / 360.0) * n + eps))))
        x1 = max(0, min(n - 1, int(math.ceil(((seg_e + 180.0) / 360.0) * n - eps)) - 1))
        if x1 < x0:
            x1 = x0
        segs.append((x0, x1, y0, y1))
    return segs


def fetch_terrarium_tiles(
    cache_dir: Path, lat_s: float, lat_n: float, lon_w: float, lon_e: float, zoom: int, workers: int = 8
) -> list[tuple[int, int, Path]]:
    jobs: list[tuple[int, int, Path]] = []
    missing: list[tuple[int, int, Path]] = []
    for x0, x1, y0, y1 in terrarium_tile_bounds(lat_s, lat_n, lon_w, lon_e, zoom):
        for x in range(x0, x1 + 1):
            for y in range(y0, y1 + 1):
                p = cache_dir / str(zoom) / str(x) / f"{y}.png"
                jobs.append((x, y, p))
                if not p.exists():
                    missing.append((x, y, p))

    if missing:
        print(f"Fetching {len(missing)}/{len(jobs)} Mapzen Terrarium z={zoom} PNG tiles into {cache_dir}...")

        def _download(item: tuple[int, int, Path]) -> None:
            x, y, dst = item
            dst.parent.mkdir(parents=True, exist_ok=True)
            url = TERRARIUM_URL.format(z=zoom, x=x, y=y)
            req = urllib.request.Request(url, headers={"User-Agent": "sfwa-mcu-geo/0.1"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                body = resp.read()
            if body[:8] != b"\x89PNG\r\n\x1a\n":
                raise ValueError(f"Non-PNG response from {url}")
            tmp = dst.with_suffix(f".png.tmp.{os.getpid()}")
            tmp.write_bytes(body)
            os.replace(tmp, dst)

        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
            list(ex.map(_download, missing))

    return jobs


def stitch_terrarium_hae_max(
    cache_dir: Path,
    lat_s: float,
    lat_n: float,
    lon_w: float,
    lon_e: float,
    rows: int,
    cols: int,
    source_datum: str = "egm96",
    pgm_path: Path | None = None,
    use_egm2008_builtin: bool = False,
    zoom: int = 13,
    water_mask: np.ndarray | None = None,
    clamp_negative_msl: bool = False,
) -> np.ndarray:
    """Stitch Terrarium PNGs, convert each pixel to WGS84 HAE, and area-max by pixel EDGES.

    - Rejects requests beyond Web Mercator latitude bounds (+/-85.0511 deg).
    - Splits antimeridian-crossing requests seamlessly across +/-180 deg.
    - Computes exact edge-to-edge overlap so peak pixels overlapping cell edges are never missed.
    - Applies explicit source_datum geoid conversion BEFORE taking cell maxima.
    """
    segs = terrarium_tile_bounds(lat_s, lat_n, lon_w, lon_e, zoom)
    n_world = float(1 << zoom) * 256.0
    y0, y1 = segs[0][2], segs[0][3]
    ny = y1 - y0 + 1

    # Stitch 1 or 2 longitude segments side-by-side in continuous unwrapped longitude [lon_w_norm, ...]
    lon_w_norm = ((lon_w + 180.0) % 360.0) - 180.0
    lon_e_unwrapped = lon_w_norm + (lon_e - lon_w)
    mosaic_parts: list[np.ndarray] = []
    lon_edge_parts: list[np.ndarray] = []

    for seg_idx, (x0, x1, sy0, sy1) in enumerate(segs):
        assert sy0 == y0 and sy1 == y1
        nx = x1 - x0 + 1
        part = np.empty((ny * 256, nx * 256), dtype=np.float64)
        for ix, x in enumerate(range(x0, x1 + 1)):
            for iy, y in enumerate(range(y0, y1 + 1)):
                p = cache_dir / str(zoom) / str(x) / f"{y}.png"
                if not p.exists():
                    raise FileNotFoundError(
                        f"Missing Terrarium tile {p} (pass --fetch-terrarium to download)"
                    )
                rgb = decode_png_rgb(p).astype(np.float64)
                elev = (rgb[:, :, 0] * 256.0 + rgb[:, :, 1] + rgb[:, :, 2] * (1.0 / 256.0)) - 32768.0
                part[iy * 256 : (iy + 1) * 256, ix * 256 : (ix + 1) * 256] = elev
        px_x_edges = np.arange(x0 * 256, (x1 + 1) * 256 + 1, dtype=np.float64)
        seg_lon_edges = (px_x_edges / n_world) * 360.0 - 180.0 + (360.0 if seg_idx > 0 else 0.0)
        mosaic_parts.append(part)
        lon_edge_parts.append(seg_lon_edges if seg_idx == 0 else seg_lon_edges[1:])

    mosaic_msl = np.concatenate(mosaic_parts, axis=1)
    lon_edges = np.concatenate(lon_edge_parts)
    if clamp_negative_msl:
        np.maximum(mosaic_msl, 0.0, out=mosaic_msl)

    px_y_edges = np.arange(y0 * 256, (y1 + 1) * 256 + 1, dtype=np.float64)
    lat_edges_desc = np.degrees(np.arctan(np.sinh(np.pi * (1.0 - 2.0 * px_y_edges / n_world))))
    lat_edges_asc = lat_edges_desc[::-1]
    mosaic_asc = mosaic_msl[::-1, :]

    # Convert EVERY source pixel from MSL to WGS84 HAE BEFORE pooling, taking the conservative
    # maximum of the geoid undulation across each source pixel's 4 edge corners.
    geoid_corners = evaluate_geoid_grid(
        lat_edges_asc, lon_edges, source_datum=source_datum, pgm_path=pgm_path,
        use_egm2008_builtin=use_egm2008_builtin,
    )
    geoid_px_max = np.maximum(
        np.maximum(geoid_corners[:-1, :-1], geoid_corners[:-1, 1:]),
        np.maximum(geoid_corners[1:, :-1], geoid_corners[1:, 1:]),
    )
    mosaic_hae = mosaic_asc + geoid_px_max

    # Exact output cell edges in geographic degrees
    dlat = (lat_n - lat_s) / float(rows)
    dlon = (lon_e_unwrapped - lon_w_norm) / float(cols)
    cell_r_edges = lat_n - np.arange(rows + 1, dtype=np.float64) * dlat
    cell_c_edges = lon_w_norm + np.arange(cols + 1, dtype=np.float64) * dlon

    # Exact edge-to-edge overlap: pixel k covers [edge[k], edge[k+1]]; overlaps [lo, hi] iff
    # edge[k+1] > lo and edge[k] < hi.
    c_lo = np.searchsorted(lon_edges[1:], cell_c_edges[:-1], side="right")
    c_hi = np.searchsorted(lon_edges[:-1], cell_c_edges[1:], side="left")
    r_lo = np.searchsorted(lat_edges_asc[1:], cell_r_edges[1:], side="right")
    r_hi = np.searchsorted(lat_edges_asc[:-1], cell_r_edges[:-1], side="left")

    if np.any(r_hi <= r_lo) or np.any(c_hi <= c_lo):
        raise RuntimeError(
            "Terrarium source mosaic does not cover all requested output cells "
            "(refusing to silently repeat edge elevations)"
        )

    h_max = np.empty((mosaic_hae.shape[0], cols), dtype=np.float64)
    for c in range(cols):
        h_max[:, c] = mosaic_hae[:, c_lo[c] : c_hi[c]].max(axis=1)

    grid_hae = np.empty((rows, cols), dtype=np.float64)
    for r in range(rows):
        grid_hae[r, :] = h_max[r_lo[r] : r_hi[r], :].max(axis=0)

    if water_mask is not None:
        if water_mask.shape != (rows, cols):
            raise ValueError(f"Water mask shape {water_mask.shape} != Terrarium grid {(rows, cols)}")
        # Sea surface is 0 m MSL => HAE >= max geoid undulation across each masked water cell.
        gh_max = np.empty((geoid_px_max.shape[0], cols), dtype=np.float64)
        for c in range(cols):
            gh_max[:, c] = geoid_px_max[:, c_lo[c] : c_hi[c]].max(axis=1)
        g_cell_max = np.empty((rows, cols), dtype=np.float64)
        for r in range(rows):
            g_cell_max[r, :] = gh_max[r_lo[r] : r_hi[r], :].max(axis=0)
        grid_hae = np.where(water_mask, np.maximum(grid_hae, g_cell_max), grid_hae)

    return grid_hae


# ---- Core MGT1 v2 encoder (MED + Slope + SPARSE_FIX + DCT_GUARD) -----------------------------


def _med_residuals_blocks(blocks: np.ndarray, has_base: bool) -> np.ndarray:
    """Compute exact integer MED-DPCM residuals for blocks of shape (N, B, B) -> int32 (N, B, B)."""
    blk = blocks.astype(np.int32)
    res = np.zeros_like(blk, dtype=np.int32)
    if has_base:
        res[:, 0, 0] = blk[:, 0, 0]
    if blk.shape[2] > 1:
        res[:, 0, 1:] = blk[:, 0, 1:] - blk[:, 0, :-1]
    if blk.shape[1] > 1:
        res[:, 1:, 0] = blk[:, 1:, 0] - blk[:, :-1, 0]
    if blk.shape[1] > 1 and blk.shape[2] > 1:
        w = blk[:, 1:, :-1]
        n = blk[:, :-1, 1:]
        nw = blk[:, :-1, :-1]
        mn = np.minimum(w, n)
        mx = np.maximum(w, n)
        pred = np.where(nw >= mx, mn, np.where(nw <= mn, mx, w + n - nw))
        res[:, 1:, 1:] = blk[:, 1:, 1:] - pred
    return res


def _slope_residuals_blocks(blocks: np.ndarray, has_base: bool) -> np.ndarray:
    """Compute exact integer 6-neighbor slope residuals matching terrain_slope_pred() bit-for-bit."""
    blk = blocks.astype(np.int32)
    b = blk.shape[1]
    res = np.zeros_like(blk, dtype=np.int32)
    if has_base:
        res[:, 0, 0] = blk[:, 0, 0]
    if b > 1:
        res[:, 0, 1] = blk[:, 0, 1] - blk[:, 0, 0]
        res[:, 1, 0] = blk[:, 1, 0] - blk[:, 0, 0]
    if b > 2:
        res[:, 0, 2:] = blk[:, 0, 2:] - (2 * blk[:, 0, 1:-1] - blk[:, 0, :-2])
        res[:, 2:, 0] = blk[:, 2:, 0] - (2 * blk[:, 1:-1, 0] - blk[:, :-2, 0])
    if b == 2:
        res[:, 1, 1] = blk[:, 1, 1] - (blk[:, 1, 0] + blk[:, 0, 1] - blk[:, 0, 0])
    elif b > 2:
        w = blk[:, 1:, :-1]
        n = blk[:, :-1, 1:]
        nw = blk[:, :-1, :-1]
        nn = np.empty_like(n)
        nn[:, 0, :] = n[:, 0, :] + nw[:, 0, :] - w[:, 0, :]
        nn[:, 1:, :] = blk[:, :-2, 1:]

        ww = np.empty_like(w)
        ne = np.empty_like(n)
        ne[:, :, :-1] = blk[:, :-1, 2:]
        ww[:, :, 0] = w[:, :, 0] - (ne[:, :, 0] - n[:, :, 0])
        ww[:, :, 1:] = blk[:, 1:, :-2]
        ne[:, :, -1] = n[:, :, -1] + (w[:, :, -1] - ww[:, :, -1])

        num = 2 * n - nw - nn - ww + ne
        corr = np.where(num >= 0, (num + 2) >> 2, -((-num + 2) >> 2))
        res[:, 1:, 1:] = blk[:, 1:, 1:] - (w + corr)
    return res


def _build_dct_basis_f32(b: int) -> np.ndarray:
    """Build exact float32 Chebyshev DCT-II basis T[k, i] matching terrain_fill_cos_n()."""
    if b not in (15, 30):
        raise ValueError(f"DCT basis only defined for B in (15, 30), got {b}")
    t = np.empty((b, b), dtype=np.float32)
    f32 = np.float32
    two = f32(2.0)
    for i in range(b):
        if b == 30:
            c1 = _COS1_30[i] if i < 15 else f32(-_COS1_30[29 - i])
        else:
            if i < 7:
                c1 = _COS1_15[i]
            elif i == 7:
                c1 = f32(0.0)
            else:
                c1 = f32(-_COS1_15[14 - i])
        two_c1 = f32(two * c1)
        prev = f32(1.0)
        cur = c1
        t[0, i] = _INV_SQRT2_F32
        t[1, i] = c1
        for k in range(2, b):
            nxt = f32(f32(two_c1 * cur) - prev)
            prev = cur
            cur = nxt
            t[k, i] = cur
    return t


def _antidiag_order(b: int) -> tuple[np.ndarray, np.ndarray]:
    vs: list[int] = []
    us: list[int] = []
    for d in range(2 * b - 1):
        v0 = 0 if d < b else d - (b - 1)
        v1 = d if d < b else b - 1
        for v in range(v0, v1 + 1):
            vs.append(v)
            us.append(d - v)
    return np.asarray(vs, dtype=np.int32), np.asarray(us, dtype=np.int32)


def _best_urice_k(vals: np.ndarray) -> int:
    if vals.size == 0:
        return 0
    v = vals.astype(np.int64)
    best_k = 0
    best_bits = int((v + 1).sum())
    for k in range(1, MAX_K + 1):
        bits = int(((v >> k) + (1 + k)).sum())
        if bits < best_bits:
            best_bits = bits
            best_k = k
    return best_k


def _ueg0_bits_arr(u: np.ndarray) -> np.ndarray:
    vp = u.astype(np.int64) + 1
    z = np.floor(np.log2(vp)).astype(np.int64)
    return 2 * z + 1


def _urice_bitlen(u: int, k: int) -> int:
    return (u >> k) + 1 + k


def _sparse_encode_stream(vec: np.ndarray) -> tuple[int, np.ndarray, np.ndarray] | None:
    """Compute exact sparse bit length and (gaps, vals) for 1D int32 vector; None if |v| > 4095."""
    nz_pos = np.flatnonzero(vec)
    if nz_pos.size == 0:
        return 0, np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32)
    vals = vec[nz_pos]
    av = np.abs(vals)
    if int(av.max()) > MAX_SPARSE_MAG:
        return None
    gaps = np.empty_like(nz_pos)
    gaps[0] = nz_pos[0]
    if nz_pos.size > 1:
        gaps[1:] = np.diff(nz_pos) - 1
    bits = int(_ueg0_bits_arr(gaps).sum() + _ueg0_bits_arr(av - 1).sum() + vals.size)
    return bits, gaps.astype(np.int32), vals.astype(np.int32)


def _eval_dpcm_costs(
    res_flat: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[int, tuple[np.ndarray, np.ndarray]]]:
    """Evaluate best DPCM (SPARSE vs RICE) bit length per block (includes 2-bit mode + 1-bit enc)."""
    n_blocks, n_res = res_flat.shape
    if n_res == 0:
        return (
            np.zeros(n_blocks, dtype=np.int64),
            np.zeros(n_blocks, dtype=np.int8),
            np.zeros(n_blocks, dtype=np.int32),
            {},
        )
    res_zz = np.where(res_flat >= 0, res_flat << 1, (-res_flat << 1) - 1).astype(np.int64)
    if int(res_zz.max()) > MAX_URICE:
        raise ValueError(f"DPCM residual zigzag {int(res_zz.max())} exceeds MAX_URICE={MAX_URICE}")

    best_rice_bits = np.full(n_blocks, 1 << 60, dtype=np.int64)
    best_rice_k = np.zeros(n_blocks, dtype=np.int32)
    for k in range(MAX_K + 1):
        cost = 7 + ((res_zz >> k) + (1 + k)).sum(axis=1)
        better = cost < best_rice_bits
        best_rice_bits = np.where(better, cost, best_rice_bits)
        best_rice_k = np.where(better, k, best_rice_k)

    is_zero = np.all(res_flat == 0, axis=1)
    max_abs = np.abs(res_flat).max(axis=1)
    nnz = np.count_nonzero(res_flat, axis=1)

    best_bits = best_rice_bits.copy()
    enc_type = np.ones(n_blocks, dtype=np.int8)
    best_bits[is_zero] = 0
    enc_type[is_zero] = -1

    sparse_map: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    cands = np.flatnonzero((~is_zero) & (max_abs <= MAX_SPARSE_MAG) & ((nnz * 3 + 3) < best_rice_bits))
    for bi in cands:
        res_sp = _sparse_encode_stream(res_flat[bi])
        if res_sp is None:
            continue
        sbits = 3 + res_sp[0]
        if sbits < int(best_bits[bi]):
            best_bits[bi] = sbits
            enc_type[bi] = 0
            sparse_map[int(bi)] = (res_sp[1], res_sp[2])

    return best_bits, enc_type, best_rice_k, sparse_map


def _compute_guard_fixes(
    base_surf: np.ndarray,
    hae_f64: np.ndarray,
    q_step_m: float,
    quant_mode: str,
) -> tuple[np.ndarray, np.ndarray, bool]:
    """Compute exact half-step sparse guard fixes for a (B, B) block against exact float64 HAE."""
    f32 = np.float32
    gstep = f32(0.5 * q_step_m)
    margin = min(0.01, 0.05 * q_step_m)
    if quant_mode == "ceil":
        lo_g = margin
        hi_g = q_step_m - margin
    else:
        lo_g = -0.5 * q_step_m + margin
        hi_g = 0.5 * q_step_m - margin

    err = base_surf.astype(np.float64) - hae_f64
    bad = (err < lo_g) | (err > hi_g)
    if not np.any(bad):
        return np.zeros(base_surf.size, dtype=np.int32), base_surf, True

    dq = np.zeros(base_surf.shape, dtype=np.int32)
    b_err = err[bad]
    b_h = hae_f64[bad]
    # Smallest fix that brings the error back inside the window (the cheapest one to code).
    raw_dq = np.where(
        b_err < lo_g, np.ceil((lo_g - b_err) / float(gstep)), -np.ceil((b_err - hi_g) / float(gstep))
    ).astype(np.int32)

    # Exact float32 check & 1-step polish against float64 true HAE.
    cand = (base_surf[bad] + raw_dq.astype(np.float32) * gstep).astype(np.float64) - b_h
    raw_dq = np.where(cand < lo_g, raw_dq + 1, np.where(cand > hi_g, raw_dq - 1, raw_dq))
    if quant_mode == "ceil":
        rec_chk = (base_surf[bad] + raw_dq.astype(np.float32) * gstep).astype(np.float64)
        raw_dq = np.where(rec_chk < b_h, raw_dq + 1, raw_dq)

    if int(np.abs(raw_dq).max()) > MAX_SPARSE_MAG:
        return np.zeros(base_surf.size, dtype=np.int32), base_surf, False

    dq[bad] = raw_dq
    rec_out = base_surf + dq.astype(np.float32) * gstep
    if quant_mode == "ceil" and np.any(rec_out.astype(np.float64) < hae_f64):
        return np.zeros(base_surf.size, dtype=np.int32), base_surf, False
    return dq.reshape(-1), rec_out, True


# ---- Bit-cost search for DCT_GUARD blocks ----------------------------------------------------
#
# Rounding every coefficient to its nearest level gives the smallest surface error, not the smallest
# block: a coefficient often costs more bits than the guard fixes it saves.  The search starts from
# rounding with a dead zone, then moves one level at a time and keeps a step only if coefficient bits
# plus guard-fix bits fall.  The MGT1 format is unchanged.  encode_hae_grid() still derives the final
# surface and the exact fixes from the chosen levels, so rounding in the search cannot affect the
# quantization guarantee, only the size.

_EG0_BITS = _ueg0_bits_arr(np.arange(MAX_SPARSE_MAG + 1)).astype(np.int32)

# Effort -> (dead zones to start from, further passes from the best result).  A "-" pass tries one step
# towards zero at every level, a "+" pass one step away from zero.  Every start gets one "-" pass.
_DCT_SEARCH = {1: ((0.7,), ""), 2: ((0.5, 0.7, 0.85), "+-")}
MAX_DCT_EFFORT = max(_DCT_SEARCH)
_DCT_SEARCH_CHUNK = 256


def default_q_dct_mm(q_step_mm: int, dct_effort: int = 1) -> int:
    """DCT step that gave the smallest 1 deg residual tiles on average at this search effort."""
    return int(round(q_step_mm * (1.5 if dct_effort == 0 else 1.1)))


def _sparse_row_bits(pos: np.ndarray, mag: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    """Coded bits of one sparse list per row, from ascending flat positions and magnitudes >= 1."""
    rows, cols = shape
    row = pos // cols
    prev = np.empty_like(pos)
    prev[:1] = -1
    prev[1:] = pos[:-1]
    gap = pos - np.maximum(prev, row * cols - 1) - 1
    bits = _EG0_BITS[gap] + _EG0_BITS[mag - 1] + 1
    return np.bincount(row, weights=bits, minlength=rows).astype(np.int32)


def _guard_fix_bits(err: np.ndarray, half_window: float, inv_gstep: float) -> np.ndarray:
    """Coded bits of the guard fixes per row for errors measured from the centre of the window."""
    mag = np.abs(err)
    pos = np.flatnonzero(mag > half_window)
    steps = np.ceil((mag.reshape(-1)[pos] - half_window) * inv_gstep)
    return _sparse_row_bits(pos, np.clip(steps, 1, MAX_SPARSE_MAG).astype(np.int32), err.shape)


def _dct_block_bits(coef_bits: np.ndarray, fix_bits: np.ndarray) -> np.ndarray:
    """Total bits of a DCT_GUARD block: mode, coefficients, and the length prefix and fixes if any."""
    return 3 + coef_bits + np.where(fix_bits > 0, (coef_bits >> 8) + 9 + fix_bits, 0)


@dataclass
class _DctState:
    """Search state for some blocks: one row per block, levels and errors flattened in 2nd axis."""

    block: np.ndarray  # block number
    lev: np.ndarray  # int16 levels in scan order
    err: np.ndarray  # float32 surface error from the centre of the guard window
    coef_bits: np.ndarray
    fix_bits: np.ndarray
    bits: np.ndarray

    def take(self, sel: np.ndarray) -> "_DctState":
        return _DctState(
            self.block[sel], self.lev[sel], self.err[sel], self.coef_bits[sel], self.fix_bits[sel], self.bits[sel]
        )


def _sweep_dct_levels(
    st: _DctState, cand: np.ndarray, grow: np.ndarray, basis: np.ndarray, half_window: float, inv_gstep: float
) -> None:
    """Try one level step at every candidate, last scan position first, keeping those that save bits.

    `cand` must include every nonzero level.  A step adds +1 where `grow` is true and -1 elsewhere.
    """
    n, cells = cand.shape
    count = cand.sum(axis=1)
    rows, cols = np.nonzero(cand)
    first = np.concatenate(([0], np.cumsum(count)))
    table = np.zeros((n, int(count.max(initial=0))), dtype=np.int64)  # descending positions per row
    table[rows, first[rows + 1] - 1 - np.arange(rows.size)] = cols
    prev_nz = np.full((n, cells + 1), -1, dtype=np.int64)  # last nonzero level before each position
    np.maximum.accumulate(np.where(st.lev != 0, np.arange(cells), -1), axis=1, out=prev_nz[:, 1:])
    next_nz = np.full(n, cells, dtype=np.int64)

    for k in range(table.shape[1]):
        r = np.flatnonzero(count > k)
        i = table[r, k]
        old = st.lev[r, i].astype(np.int32)
        new = old + np.where(grow[r, i], 1, -1)
        before, after = prev_nz[r, i], next_nz[r]
        last = after == cells
        lead = _EG0_BITS[i - before - 1] + 1
        tail = np.where(last, 0, _EG0_BITS[after - i - 1])
        merged = np.where(last, 0, _EG0_BITS[after - before - 1])  # one gap if the level is zero

        def size(v: np.ndarray) -> np.ndarray:
            return np.where(v != 0, lead + _EG0_BITS[np.maximum(np.abs(v) - 1, 0)] + tail, merged)

        coef_bits = st.coef_bits[r] + size(new) - size(old)
        trial = basis[i]
        trial *= (new - old).astype(np.float32)[:, None]
        trial += st.err[r]
        fix_bits = _guard_fix_bits(trial, half_window, inv_gstep)
        bits = _dct_block_bits(coef_bits, fix_bits)
        keep = np.flatnonzero(bits < st.bits[r])
        kept = r[keep]
        st.err[kept] = trial[keep]
        st.lev[kept, i[keep]] = new[keep]
        st.coef_bits[kept], st.fix_bits[kept], st.bits[kept] = coef_bits[keep], fix_bits[keep], bits[keep]
        next_nz[r] = np.where(st.lev[r, i] != 0, i, after)


def _search_dct_levels(
    target: np.ndarray,
    coef: np.ndarray,
    other_bits: np.ndarray,
    q_dct_m: float,
    q_step_m: float,
    half_window: float,
    t_mat: np.ndarray,
    effort: int,
) -> np.ndarray:
    """Choose DCT levels by coded size for blocks of shape (n, b, b).

    `target` is what the DCT should add to the base (metres, centre of the guard window), `coef` its
    transform in units of the DCT step, and `other_bits` the size of the best other mode.  Returns
    (n, b, b) int32 levels, zero for blocks where DCT_GUARD does not come close to `other_bits`.
    """
    n, b, _ = coef.shape
    cells = b * b
    ad_v, ad_u = _antidiag_order(b)
    scale = np.float32(q_dct_m * 2.0 / b)
    basis = (t_mat[ad_v][:, :, None] * t_mat[ad_u][:, None, :]).reshape(cells, cells) * scale
    t_mat_t = t_mat.T.copy()
    half = np.float32(half_window)
    inv_gstep = np.float32(2.0 / q_step_m)
    starts, passes = _DCT_SEARCH[effort]
    levels = np.zeros((n, b, b), dtype=np.int32)

    for lo in range(0, n, _DCT_SEARCH_CHUNK):
        chunk = slice(lo, lo + _DCT_SEARCH_CHUNK)
        tgt = target[chunk].reshape(-1, cells)
        c_ad = coef[chunk][:, ad_v, ad_u]
        c_abs = np.abs(c_ad)
        rounded = np.rint(np.minimum(c_abs, MAX_SPARSE_MAG)).astype(np.int32)
        limit = other_bits[chunk]
        best = np.full(len(tgt), np.iinfo(np.int32).max, dtype=np.int32)
        found: list[_DctState] = []
        for dead_zone in starts:
            lev = np.where((rounded == 1) & (c_abs < dead_zone), 0, rounded)
            lev = np.where(c_ad < 0, -lev, lev).astype(np.int16)
            pos = np.flatnonzero(lev)
            coef_bits = _sparse_row_bits(pos, np.abs(lev.reshape(-1)[pos]).astype(np.int32), lev.shape)
            blk = np.flatnonzero((coef_bits > 0) & (coef_bits + 3 < 1.35 * limit))
            scaled = np.zeros((blk.size, b, b), dtype=np.float32)
            scaled[:, ad_v, ad_u] = lev[blk] * scale
            half_done = np.einsum("ij,njk->nik", t_mat_t, scaled)
            err = np.einsum("nik,kl->nil", half_done, t_mat).reshape(-1, cells) - tgt[blk]
            fix_bits = _guard_fix_bits(err, half, inv_gstep)
            st = _DctState(blk, lev[blk], err, coef_bits[blk], fix_bits, _dct_block_bits(coef_bits[blk], fix_bits))
            st = st.take(np.flatnonzero(st.bits < 1.35 * limit[blk]))
            _sweep_dct_levels(st, st.lev != 0, st.lev < 0, basis, half, inv_gstep)
            best[st.block] = np.minimum(best[st.block], st.bits)
            found.append(st)
        for st in found:
            st = st.take(np.flatnonzero(st.bits == best[st.block]))
            best[st.block] = -1  # equal results: the first one wins
            st = st.take(np.flatnonzero(st.bits < 1.15 * limit[st.block]))
            c_blk = c_ad[st.block]
            for step in passes:
                if step == "+":
                    _sweep_dct_levels(st, np.abs(c_blk) > 0.25, c_blk > 0, basis, half, inv_gstep)
                else:
                    _sweep_dct_levels(st, st.lev != 0, st.lev < 0, basis, half, inv_gstep)
            levels[(lo + st.block)[:, None], ad_v, ad_u] = st.lev
    return levels


def encode_hae_grid(
    hae_m: np.ndarray,
    lat_south_e7: int,
    lon_west_e7: int,
    span_e7: int,
    q_step_mm: int = 2000,
    quant_mode: str = "ceil",
    block_size: int = 30,
    sub_stride: int = 4,
    include_bmax: bool = True,
    max_pooled: bool = False,
    base_meta: dict[str, int] | None = None,
    base_q: np.ndarray | None = None,
    q_dct_mm: int = 0,
    dct_effort: int = 1,
    source_model: int = SRC_UNKNOWN,
    geoid_model: int = GEOID_UNKNOWN,
    source_version: int = 0,
) -> tuple[bytes, np.ndarray, EncodeStats]:
    """Quantize and encode a 2D WGS84 HAE grid (metres) into MGT1 v2 binary bytes.

    Returns (mgt_bytes, decoded_hae_m_float32, EncodeStats).
    """
    if hae_m.ndim != 2:
        raise ValueError(f"Expected 2D HAE grid, got shape {hae_m.shape}")
    rows, cols = int(hae_m.shape[0]), int(hae_m.shape[1])
    if rows <= 0 or cols <= 0 or rows > 65535 or cols > 65535:
        raise ValueError(f"Grid dimensions out of uint16 range: {rows}x{cols}")
    if not np.all(np.isfinite(hae_m)):
        raise ValueError("HAE grid contains NaN or Inf values")
    if block_size < 1 or block_size > MAX_BLOCK_SIZE:
        raise ValueError(f"block_size must be in [1, {MAX_BLOCK_SIZE}], got {block_size}")
    if rows % block_size != 0 or cols % block_size != 0:
        raise ValueError(f"Grid {rows}x{cols} must be divisible by block_size={block_size}")
    if sub_stride < 1 or sub_stride > 255:
        raise ValueError(f"sub_stride must be in [1, 255], got {sub_stride}")
    if q_step_mm < 1 or q_step_mm > 1_000_000:
        raise ValueError(f"q_step_mm must be in [1, 1000000], got {q_step_mm}")
    if q_dct_mm < 0 or q_dct_mm > 1_000_000:
        raise ValueError(f"q_dct_mm must be in [0, 1000000], got {q_dct_mm}")
    if dct_effort not in range(MAX_DCT_EFFORT + 1):
        raise ValueError(f"dct_effort must be in [0, {MAX_DCT_EFFORT}], got {dct_effort}")
    if span_e7 < 1 or span_e7 > 1_800_000_000:
        raise ValueError(f"span_e7 out of range: {span_e7}")
    if lat_south_e7 < -900_000_000 or lat_south_e7 + span_e7 > 900_000_000:
        raise ValueError(f"Latitude range [{lat_south_e7}, {lat_south_e7 + span_e7}] out of [-90e7, +90e7]")
    if lon_west_e7 < -1_800_000_000 or lon_west_e7 >= 1_800_000_000:
        raise ValueError(f"lon_west_e7 out of [-180e7, +180e7): {lon_west_e7}")
    if quant_mode not in ("ceil", "nearest"):
        raise ValueError(f"Unsupported quant_mode={quant_mode!r}")

    if not (0 <= source_model <= 255):
        raise ValueError(f"source_model must be in [0, 255], got {source_model}")
    if not (0 <= geoid_model <= 255):
        raise ValueError(f"geoid_model must be in [0, 255], got {geoid_model}")
    if not (0 <= source_version <= 65535):
        raise ValueError(f"source_version must be in [0, 65535], got {source_version}")

    has_base = base_meta is not None
    if has_base and base_q is None:
        raise ValueError("base_q is required when base_meta is provided")

    use_dct = (q_dct_mm > 0) and (block_size in (15, 30))
    if not use_dct:
        q_dct_mm = 0

    f32 = np.float32
    hae_f64 = hae_m.astype(np.float64)
    q_step_m = float(q_step_mm) / 1000.0
    q_step_f32 = f32(f32(q_step_mm) / f32(1000.0))

    b = block_size
    nt_r = rows // b
    nt_c = cols // b
    sub_count = (nt_c + sub_stride - 1) // sub_stride
    n_blocks = nt_r * nt_c

    if has_base:
        pred_surf = compute_base_pred_surface(
            base_meta, base_q, lat_south_e7, lon_west_e7, span_e7, rows, cols
        )
        diff_f64 = hae_f64 - pred_surf.astype(np.float64)
        scaled = diff_f64 / q_step_m
        if quant_mode == "ceil":
            q_f64 = np.ceil(scaled - 1e-9)
        else:
            q_f64 = np.rint(scaled)
        if float(q_f64.min()) < -32768.0 or float(q_f64.max()) > 32767.0:
            raise ValueError(
                f"Residual quantized deltas [{int(q_f64.min())}, {int(q_f64.max())}] "
                f"overflow int16_t (increase --quant-m)"
            )
        q_i32 = q_f64.astype(np.int32)
        rec_dpcm = pred_surf + q_i32.astype(np.float32) * q_step_f32
        if quant_mode == "ceil":
            for _ in range(4):
                under = rec_dpcm.astype(np.float64) < hae_f64
                if not np.any(under):
                    break
                q_i32 = np.where(under, q_i32 + 1, q_i32)
                if int(q_i32.min()) < -32768 or int(q_i32.max()) > 32767:
                    raise ValueError(
                        f"Residual quantized deltas [{int(q_i32.min())}, {int(q_i32.max())}] "
                        f"overflow int16_t after ceil rounding correction (increase --quant-m)"
                    )
                rec_dpcm = pred_surf + q_i32.astype(np.float32) * q_step_f32
            if np.any(rec_dpcm.astype(np.float64) < hae_f64):
                raise ValueError(
                    f"Cannot guarantee ceil quantization at q_step_mm={q_step_mm} within "
                    f"float32 precision (increase --quant-m)"
                )
        q_grid = q_i32.astype(np.int16)
    else:
        pred_surf = None
        scaled = hae_f64 / q_step_m
        if quant_mode == "ceil":
            q_f64 = np.ceil(scaled - 1e-9)
        else:
            q_f64 = np.rint(scaled)
        if float(q_f64.min()) < -32768.0 or float(q_f64.max()) > 32767.0:
            raise ValueError(
                f"Quantized elevations [{int(q_f64.min())}, {int(q_f64.max())}] "
                f"overflow int16_t (increase --quant-m)"
            )
        q_i32 = q_f64.astype(np.int32)
        rec_dpcm = q_i32.astype(np.float32) * q_step_f32
        if quant_mode == "ceil":
            for _ in range(4):
                under = rec_dpcm.astype(np.float64) < hae_f64
                if not np.any(under):
                    break
                q_i32 = np.where(under, q_i32 + 1, q_i32)
                if int(q_i32.min()) < -32768 or int(q_i32.max()) > 32767:
                    raise ValueError(
                        f"Quantized elevations [{int(q_i32.min())}, {int(q_i32.max())}] "
                        f"overflow int16_t after ceil rounding correction (increase --quant-m)"
                    )
                rec_dpcm = q_i32.astype(np.float32) * q_step_f32
            if np.any(rec_dpcm.astype(np.float64) < hae_f64):
                raise ValueError(
                    f"Cannot guarantee ceil quantization at q_step_mm={q_step_mm} within "
                    f"float32 precision (increase --quant-m)"
                )
        q_grid = q_i32.astype(np.int16)

    q_blocks = q_grid.reshape(nt_r, b, nt_c, b).transpose(0, 2, 1, 3).reshape(n_blocks, b, b)
    hae_blocks = hae_f64.reshape(nt_r, b, nt_c, b).transpose(0, 2, 1, 3).reshape(n_blocks, b, b)
    rec_blocks = rec_dpcm.reshape(nt_r, b, nt_c, b).transpose(0, 2, 1, 3).reshape(n_blocks, b, b).copy()
    if pred_surf is not None:
        pred_blocks = pred_surf.reshape(nt_r, b, nt_c, b).transpose(0, 2, 1, 3).reshape(n_blocks, b, b)
    else:
        pred_blocks = None

    res_med_3d = _med_residuals_blocks(q_blocks, has_base)
    res_slp_3d = _slope_residuals_blocks(q_blocks, has_base)
    if has_base:
        res_med_flat = res_med_3d.reshape(n_blocks, b * b)
        res_slp_flat = res_slp_3d.reshape(n_blocks, b * b)
    else:
        res_med_flat = res_med_3d.reshape(n_blocks, b * b)[:, 1:]
        res_slp_flat = res_slp_3d.reshape(n_blocks, b * b)[:, 1:]

    med_bits, med_enc, med_k, med_sp = _eval_dpcm_costs(res_med_flat)
    slp_bits, slp_enc, slp_k, slp_sp = _eval_dpcm_costs(res_slp_flat)

    chosen_mode = np.where(med_bits == 0, -1, MODE_DPCM_MED).astype(np.int8)
    best_bits = med_bits.copy()
    use_slope = (slp_bits > 0) & (slp_bits < best_bits)
    chosen_mode = np.where(use_slope, MODE_DPCM_SLOPE, chosen_mode)
    best_bits = np.where(use_slope, slp_bits, best_bits)

    sparse_fix_payloads: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    dct_payloads: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]] = {}

    margin = min(0.01, 0.05 * q_step_m)
    if quant_mode == "ceil":
        lo_g, hi_g, shift_m = margin, q_step_m - margin, 0.5 * q_step_m
    else:
        lo_g, hi_g, shift_m = -0.5 * q_step_m + margin, 0.5 * q_step_m - margin, 0.0

    is_skip = np.zeros(n_blocks, dtype=bool)
    if has_base:
        assert pred_blocks is not None
        err0 = pred_blocks.astype(np.float64) - hae_blocks
        bad0 = (err0 < lo_g) | (err0 > hi_g)
        bad_cnt = bad0.reshape(n_blocks, b * b).sum(axis=1)
        is_skip = bad_cnt == 0
        if np.any(is_skip):
            chosen_mode[is_skip] = -1
            best_bits[is_skip] = 0
            rec_blocks[is_skip] = pred_blocks[is_skip]

        sp_cands = np.flatnonzero((~is_skip) & ((bad_cnt * 3 + 2) < best_bits))
        for bi in sp_cands:
            dq_flat, rec_sp, ok = _compute_guard_fixes(
                pred_blocks[bi], hae_blocks[bi], q_step_m, quant_mode
            )
            if not ok:
                continue
            sp_enc = _sparse_encode_stream(dq_flat)
            if sp_enc is None:
                continue
            sbits = 2 + sp_enc[0]
            if sbits < int(best_bits[bi]):
                best_bits[bi] = sbits
                chosen_mode[bi] = MODE_SPARSE_FIX
                sparse_fix_payloads[int(bi)] = (sp_enc[1], sp_enc[2])
                rec_blocks[bi] = rec_sp

    if use_dct:
        t_mat = _build_dct_basis_f32(b)
        ad_v, ad_u = _antidiag_order(b)
        q_dct_m = float(q_dct_mm) / 1000.0
        q_dct_f32 = f32(f32(q_dct_mm) / f32(1000.0))
        fwd_scale = 2.0 / float(b)
        inv_scale_f32 = f32(q_dct_f32 * f32(2.0 / float(b)))
        t_mat_t = t_mat.T.copy()

        dct_cands = np.flatnonzero((chosen_mode != -1) & (best_bits > 16))
        if dct_cands.size > 0:
            if has_base:
                assert pred_blocks is not None
                base_c = pred_blocks[dct_cands]
            else:
                dc_c = q_blocks[dct_cands, 0, 0].astype(np.float32) * q_step_f32
                base_c = np.broadcast_to(dc_c[:, None, None], (dct_cands.size, b, b))

            dblk = (hae_blocks[dct_cands] + shift_m - base_c.astype(np.float64)).astype(np.float32)
            # 2-step einsum avoids macOS Accelerate float32 matmul spurious FPE warnings.
            tmp_f = np.einsum("ij,njk->nik", t_mat, dblk)
            coef = np.einsum("nik,lk->nil", tmp_f, t_mat) * f32(fwd_scale)
            coef_f64 = coef.astype(np.float64) / q_dct_m
            if dct_effort == 0:
                qc_all = np.rint(coef_f64).astype(np.int32)
            else:
                qc_all = _search_dct_levels(
                    dblk, coef_f64.astype(np.float32), best_bits[dct_cands], q_dct_m, q_step_m,
                    0.5 * (hi_g - lo_g), t_mat, dct_effort,
                )
            tmp_i = np.einsum("ij,njk->nik", t_mat_t, qc_all.astype(np.float32) * inv_scale_f32)
            add_all = np.einsum("nik,kl->nil", tmp_i, t_mat)

            for idx_c, bi in enumerate(dct_cands):
                qc_blk = qc_all[idx_c]
                qc_ad = qc_blk[ad_v, ad_u]
                if not np.any(qc_ad):
                    continue
                c_sp = _sparse_encode_stream(qc_ad)
                if c_sp is None:
                    continue
                dct_bits, c_gaps, c_vals = c_sp
                if 3 + dct_bits >= int(best_bits[bi]):
                    continue
                dct_surf = base_c[idx_c] + add_all[idx_c]
                dq_flat, rec_dct, ok = _compute_guard_fixes(
                    dct_surf, hae_blocks[bi], q_step_m, quant_mode
                )
                if not ok:
                    continue
                o_sp = _sparse_encode_stream(dq_flat)
                if o_sp is None:
                    continue
                out_bits, o_gaps, o_vals = o_sp
                has_out = o_vals.size > 0
                if has_out:
                    total_dct_bits = 3 + _urice_bitlen(dct_bits, 8) + dct_bits + out_bits
                else:
                    total_dct_bits = 3 + dct_bits
                if total_dct_bits < int(best_bits[bi]):
                    best_bits[bi] = total_dct_bits
                    chosen_mode[bi] = MODE_DCT_GUARD
                    dct_payloads[int(bi)] = (c_gaps, c_vals, o_gaps, o_vals, dct_bits)
                    rec_blocks[bi] = rec_dct

    rec_hae = rec_blocks.reshape(nt_r, nt_c, b, b).transpose(0, 2, 1, 3).reshape(rows, cols)
    rec_min_f32 = f32(rec_hae.min())
    rec_max_f32 = f32(rec_hae.max())
    tile_min_ref = float(rec_min_f32)
    tile_max_ref = max(float(rec_max_f32), float(hae_f64.max())) if quant_mode == "ceil" else float(rec_max_f32)
    tile_min_q = int(math.floor(tile_min_ref / float(q_step_f32)))
    tile_max_q = int(math.ceil(tile_max_ref / float(q_step_f32)))
    if -32770 <= tile_min_q <= 32770:
        while float(f32(tile_min_q + 1) * q_step_f32) <= tile_min_ref:
            tile_min_q += 1
        while float(f32(tile_min_q) * q_step_f32) > tile_min_ref:
            tile_min_q -= 1
    if -32770 <= tile_max_q <= 32770:
        while float(f32(tile_max_q - 1) * q_step_f32) >= tile_max_ref:
            tile_max_q -= 1
        while float(f32(tile_max_q) * q_step_f32) < tile_max_ref:
            tile_max_q += 1
    if tile_min_q < -32768 or tile_min_q > 32767 or tile_max_q < -32768 or tile_max_q > 32767:
        raise ValueError(
            f"Tile absolute HAE bounds [{tile_min_ref:.2f}, {tile_max_ref:.2f}] m "
            f"quantized at q_step_mm={q_step_mm} ([{tile_min_q}, {tile_max_q}]) overflow int16_t "
            f"header bounds (increase --quant-m)"
        )
    if tile_max_q < tile_min_q:
        tile_max_q = tile_min_q

    dcs = np.zeros(n_blocks, dtype=np.int32)
    bmax_deltas = np.zeros(n_blocks, dtype=np.int32)
    run_diffs = np.zeros(n_blocks, dtype=np.int32)
    k_dc = 0
    k_max = 0

    def _quantize_bmax_i32() -> np.ndarray:
        blk_max_f = rec_blocks.reshape(n_blocks, b * b).max(axis=1)
        blk_max_ref = blk_max_f.astype(np.float64)
        if quant_mode == "ceil":
            blk_max_ref = np.maximum(blk_max_ref, hae_blocks.reshape(n_blocks, b * b).max(axis=1))
        blk_max_q_f64 = np.ceil(blk_max_ref / float(q_step_f32))
        if float(blk_max_q_f64.min()) < -32770.0 or float(blk_max_q_f64.max()) > 32770.0:
            raise ValueError(
                f"Block max HAE bounds [{float(blk_max_ref.min()):.2f}, {float(blk_max_ref.max()):.2f}] m "
                f"quantized at q_step_mm={q_step_mm} overflow int16_t (increase --quant-m)"
            )
        blk_max_q = blk_max_q_f64.astype(np.int32)
        over_b = ((blk_max_q - 1).astype(np.float32) * q_step_f32).astype(np.float64) >= blk_max_ref
        if np.any(over_b):
            blk_max_q = np.where(over_b, blk_max_q - 1, blk_max_q)
        under_b = (blk_max_q.astype(np.float32) * q_step_f32).astype(np.float64) < blk_max_ref
        if np.any(under_b):
            blk_max_q = np.where(under_b, blk_max_q + 1, blk_max_q)
        if int(blk_max_q.min()) < -32768 or int(blk_max_q.max()) > 32767:
            raise ValueError(
                f"Block max HAE bounds [{int(blk_max_q.min())}, {int(blk_max_q.max())}] "
                f"at q_step_mm={q_step_mm} overflow int16_t (increase --quant-m)"
            )
        return blk_max_q

    if not has_base:
        dcs = q_blocks[:, 0, 0].astype(np.int32)
        dcs_2d = dcs.reshape(nt_r, nt_c)
        diffs_2d = np.empty_like(dcs_2d)
        for tc in range(nt_c):
            diffs_2d[:, tc] = dcs_2d[:, tc] if (tc % sub_stride == 0) else (dcs_2d[:, tc] - dcs_2d[:, tc - 1])
        run_diffs = diffs_2d.reshape(n_blocks)
        dc_zz = np.where(run_diffs >= 0, run_diffs << 1, (-run_diffs << 1) - 1)
        if int(dc_zz.max()) > MAX_URICE:
            raise ValueError(f"DC delta zigzag {int(dc_zz.max())} exceeds MAX_URICE={MAX_URICE}")
        k_dc = _best_urice_k(dc_zz)
        if include_bmax:
            blk_max_q = np.maximum(_quantize_bmax_i32(), dcs)
            bmax_deltas = blk_max_q - dcs
            k_max = _best_urice_k(bmax_deltas)
    elif include_bmax:
        blk_max_q = _quantize_bmax_i32()
        bmax_2d = blk_max_q.reshape(nt_r, nt_c)
        diffs_2d = np.empty_like(bmax_2d)
        for tc in range(nt_c):
            diffs_2d[:, tc] = bmax_2d[:, tc] if (tc % sub_stride == 0) else (bmax_2d[:, tc] - bmax_2d[:, tc - 1])
        run_diffs = diffs_2d.reshape(n_blocks)
        bm_zz = np.where(run_diffs >= 0, run_diffs << 1, (-run_diffs << 1) - 1)
        if int(bm_zz.max()) > MAX_URICE:
            raise ValueError(f"Block max delta zigzag {int(bm_zz.max())} exceeds MAX_URICE={MAX_URICE}")
        k_dc = _best_urice_k(bm_zz)

    k_ac = _best_urice_k(best_bits)

    res_med_zz = np.where(res_med_flat >= 0, res_med_flat << 1, (-res_med_flat << 1) - 1).astype(np.int64)
    res_slp_zz = np.where(res_slp_flat >= 0, res_slp_flat << 1, (-res_slp_flat << 1) - 1).astype(np.int64)

    bw = BitWriter()
    chk_off = np.zeros(nt_r * sub_count, dtype=np.uint32)

    def _write_sparse_list(gaps: np.ndarray, vals: np.ndarray) -> None:
        for g, v in zip(gaps.tolist(), vals.tolist()):
            bw.write_ueg0(g)
            av = -v if v < 0 else v
            bw.write_ueg0(av - 1)
            bw.write_bits(1 if v < 0 else 0, 1)

    for tr in range(nt_r):
        row_base = tr * nt_c
        chk_base = tr * sub_count
        for tc in range(nt_c):
            bi = row_base + tc
            if tc % sub_stride == 0:
                chk_off[chk_base + (tc // sub_stride)] = bw.bit_pos()
            if not has_base:
                bw.write_rice(int(run_diffs[bi]), k_dc)
                if include_bmax:
                    bw.write_urice(int(bmax_deltas[bi]), k_max)
            elif include_bmax:
                bw.write_rice(int(run_diffs[bi]), k_dc)

            ab = int(best_bits[bi])
            bw.write_urice(ab, k_ac)
            if ab == 0:
                continue

            start_pos = bw.bit_pos()
            m = int(chosen_mode[bi])
            if m in (MODE_DPCM_MED, MODE_DPCM_SLOPE):
                is_slp = m == MODE_DPCM_SLOPE
                enc = int(slp_enc[bi] if is_slp else med_enc[bi])
                if enc == 0:
                    bw.write_bits(m, 3)
                    gaps, vals = (slp_sp if is_slp else med_sp)[bi]
                    _write_sparse_list(gaps, vals)
                else:
                    k = int(slp_k[bi] if is_slp else med_k[bi])
                    bw.write_bits(m | (1 << 2) | (k << 3), 7)
                    zz_row = (res_slp_zz if is_slp else res_med_zz)[bi]
                    for u in zz_row.tolist():
                        bw.write_urice(u, k)
            elif m == MODE_SPARSE_FIX:
                bw.write_bits(MODE_SPARSE_FIX, 2)
                gaps, vals = sparse_fix_payloads[bi]
                _write_sparse_list(gaps, vals)
            elif m == MODE_DCT_GUARD:
                c_gaps, c_vals, o_gaps, o_vals, dct_bits = dct_payloads[bi]
                has_out = 1 if o_vals.size > 0 else 0
                bw.write_bits(MODE_DCT_GUARD | (has_out << 2), 3)
                if has_out:
                    bw.write_urice(dct_bits, 8)
                c_start = bw.bit_pos()
                _write_sparse_list(c_gaps, c_vals)
                if bw.bit_pos() - c_start != dct_bits:
                    raise RuntimeError(f"Internal DCT bit-length mismatch at block ({tr}, {tc})")
                if has_out:
                    _write_sparse_list(o_gaps, o_vals)
            else:
                raise RuntimeError(f"Unknown block mode {m}")

            written = bw.bit_pos() - start_pos
            if written != ab:
                raise RuntimeError(
                    f"Internal bit-length mismatch at block ({tr}, {tc}) mode={m}: "
                    f"expected {ab}, wrote {written}"
                )

    bit_words_list = bw.finish_words()
    bit_words = len(bit_words_list)
    if bit_words < 2 or bit_words > 0x07FFFFFF:
        raise ValueError(f"Bitstream word count out of range: {bit_words}")

    flags = 0
    if include_bmax:
        flags |= FLAG_HAS_BMAX
    if quant_mode == "ceil":
        flags |= FLAG_CEIL_QUANT
    if max_pooled:
        flags |= FLAG_MAX_POOLED
    if has_base:
        flags |= FLAG_HAS_BASE

    cfg_word = (
        (block_size & 0xFF)
        | ((sub_stride & 0xFF) << 8)
        | ((k_dc & 0x0F) << 16)
        | ((k_ac & 0x0F) << 20)
        | ((k_max & 0x0F) << 24)
        | ((flags & 0x0F) << 28)
    )
    minmax_word = (tile_min_q & 0xFFFF) | ((tile_max_q & 0xFFFF) << 16)
    prov_word = (source_model & 0xFF) | ((geoid_model & 0xFF) << 8) | ((source_version & 0xFFFF) << 16)
    header_prefix = struct.pack(
        "<IiiIIIIIIII",
        TERRAIN_MAGIC,
        lat_south_e7,
        lon_west_e7,
        span_e7,
        (rows << 16) | cols,
        cfg_word,
        minmax_word,
        q_step_mm,
        bit_words,
        q_dct_mm,
        prov_word,
    )
    chk_bytes = chk_off.astype("<u4").tobytes()
    bits_bytes = np.asarray(bit_words_list, dtype="<u4").tobytes()
    payload = chk_bytes + bits_bytes
    crc32_val = compute_mgt1_crc32(header_prefix, payload)
    header = header_prefix + struct.pack("<I", crc32_val)
    blob = header + payload

    stats = EncodeStats(
        rows=rows,
        cols=cols,
        block_size=block_size,
        sub_stride=sub_stride,
        q_step_mm=q_step_mm,
        q_dct_mm=q_dct_mm,
        flags=flags,
        k_dc=k_dc,
        k_ac=k_ac,
        k_max=k_max,
        tile_min_q=tile_min_q,
        tile_max_q=tile_max_q,
        header_bytes=len(header),
        index_bytes=len(chk_bytes),
        payload_bytes=len(bits_bytes),
        total_bytes=len(blob),
        n_const=int(np.sum(chosen_mode == -1)),
        n_med=int(np.sum(chosen_mode == MODE_DPCM_MED)),
        n_slope=int(np.sum(chosen_mode == MODE_DPCM_SLOPE)),
        n_sparse_fix=int(np.sum(chosen_mode == MODE_SPARSE_FIX)),
        n_dct_guard=int(np.sum(chosen_mode == MODE_DCT_GUARD)),
        bit_words=bit_words,
        source_model=source_model,
        geoid_model=geoid_model,
        source_version=source_version,
        crc32=crc32_val,
    )
    return blob, rec_hae, stats


# ---- Atomic publication & C header emission --------------------------------------------------


def write_bytes_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def format_c_header(blob: bytes, symbol: str, stats: EncodeStats, meta: str) -> str:
    if len(blob) % 4 != 0:
        raise ValueError("MGT1 blob length must be a multiple of 4 bytes")
    if not symbol or not (symbol[0].isalpha() or symbol[0] == "_") or not all(
        ch.isalnum() or ch == "_" for ch in symbol
    ):
        raise ValueError(f"Invalid C identifier for --symbol: {symbol!r}")
    words = np.frombuffer(blob, dtype="<u4")
    guard = f"MCU_GEO_{symbol.upper()}_H"
    lines = [
        f"/* Auto-generated by tools/encode_terrain.py ({meta}) */",
        f"/* {stats.rows}x{stats.cols}, B={stats.block_size}, s={stats.sub_stride}, "
        f"q={stats.q_step_mm}mm, q_dct={stats.q_dct_mm}mm, {stats.total_bytes} B ({len(words)} uint32_t words) */",
        f"#ifndef {guard}",
        f"#define {guard}",
        "",
        "#include <stdint.h>",
        "",
        f"static const uint32_t {symbol}[{len(words)}] = {{",
    ]
    for i in range(0, len(words), 8):
        chunk = ", ".join(f"0x{int(w):08x}U" for w in words[i : i + 8])
        lines.append(f"    {chunk},")
    lines.extend(["};", "", f"#endif /* {guard} */", ""])
    return "\n".join(lines)


# ---- Optional C decoder self-verification ----------------------------------------------------


def verify_with_c_decoder(
    blob: bytes,
    rec_hae: np.ndarray,
    hae_m: np.ndarray,
    quant_mode: str,
    q_step_mm: int,
    base_blob: bytes | None = None,
) -> None:
    """Compile src/terrain.c and verify 100% of decoded blocks + random point/block-max queries."""
    cc = shutil.which(os.environ.get("CC", "cc")) or shutil.which("gcc") or shutil.which("clang")
    if cc is None:
        raise RuntimeError("No C compiler found for --verify")

    class TerrainHandle(ctypes.Structure):
        _fields_ = [("opaque", ctypes.c_uint64 * 32)]

    READ_CB_TYPE = ctypes.CFUNCTYPE(
        ctypes.c_bool, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t
    )

    def _make_reader_cb(raw_bytes: bytes):
        def _cb(_ctx: int, off: int, dst: int, length: int) -> bool:
            if off + length > len(raw_bytes):
                return False
            ctypes.memmove(dst, raw_bytes[off : off + length], length)
            return True

        return READ_CB_TYPE(_cb)

    with tempfile.TemporaryDirectory(prefix="mcu_geo_tverify_") as td:
        so = Path(td) / "libterrain.so"
        subprocess.check_call([
            cc, "-O2", "-shared", "-fPIC", "-DMCU_GEO_NO_LIBM=1",
            f"-I{ROOT / 'include'}", str(ROOT / "src" / "terrain.c"), "-o", str(so),
        ])
        lib = ctypes.CDLL(str(so))
        lib.mcu_geo_terrain_verify_crc.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
        lib.mcu_geo_terrain_verify_crc.restype = ctypes.c_bool
        lib.mcu_geo_terrain_verify_crc_reader.argtypes = [READ_CB_TYPE, ctypes.c_void_p, ctypes.c_size_t]
        lib.mcu_geo_terrain_verify_crc_reader.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p]
        lib.mcu_geo_terrain_open.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open_reader.argtypes = [
            READ_CB_TYPE, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p,
        ]
        lib.mcu_geo_terrain_open_reader.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open_with_base.argtypes = [
            ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.mcu_geo_terrain_open_with_base.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open_with_base_reader.argtypes = [
            READ_CB_TYPE, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.mcu_geo_terrain_open_with_base_reader.restype = ctypes.c_bool
        lib.mcu_geo_terrain_decode_tile.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_int16)]
        lib.mcu_geo_terrain_decode_tile.restype = ctypes.c_bool
        lib.mcu_geo_terrain_decode_block_m.argtypes = [
            ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint, ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_decode_block_m.restype = ctypes.c_bool
        lib.mcu_geo_terrain_hae_e7_m.argtypes = [
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32, ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_hae_e7_m.restype = ctypes.c_bool
        lib.mcu_geo_terrain_block_max_e7_m.argtypes = [
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32, ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_block_max_e7_m.restype = ctypes.c_bool

        words = np.frombuffer(blob, dtype="<u4").copy()
        tile_cb = _make_reader_cb(blob)
        if not lib.mcu_geo_terrain_verify_crc(words.ctypes.data, words.nbytes):
            raise AssertionError("mcu_geo_terrain_verify_crc() rejected freshly encoded tile")
        if not lib.mcu_geo_terrain_verify_crc_reader(tile_cb, None, len(blob)):
            raise AssertionError("mcu_geo_terrain_verify_crc_reader() rejected freshly encoded tile")

        lat_s, lon_w, span_e7, rc_word, cfg = struct.unpack("<iiIII", blob[4:24])
        rows, cols = rc_word >> 16, rc_word & 0xFFFF
        b = cfg & 0xFF
        flags = (cfg >> 28) & 0x0F
        has_base = (flags & FLAG_HAS_BASE) != 0
        nt_r, nt_c = rows // b, cols // b

        handle = TerrainHandle()
        handle_uncached = TerrainHandle()
        handle_reader = TerrainHandle()
        base_handle = TerrainHandle()
        base_reader_handle = TerrainHandle()
        win_tile = (ctypes.c_uint32 * 64)()   # 256 B windowed scratch buffer
        win_base = (ctypes.c_uint32 * 64)()   # 256 B windowed scratch buffer for base
        base_words = None
        base_cb = None
        base_cache = None

        if has_base:
            if base_blob is None:
                raise ValueError("base_blob is required to verify a HAS_BASE residual tile")
            base_words = np.frombuffer(base_blob, dtype="<u4").copy()
            base_cb = _make_reader_cb(base_blob)
            if not lib.mcu_geo_terrain_verify_crc(base_words.ctypes.data, base_words.nbytes):
                raise AssertionError("mcu_geo_terrain_verify_crc() rejected base tile")
            if not lib.mcu_geo_terrain_open(base_words.ctypes.data, base_words.nbytes, ctypes.byref(base_handle)):
                raise AssertionError("mcu_geo_terrain_open() rejected base tile")
            if not lib.mcu_geo_terrain_open_reader(
                base_cb, None, len(base_blob), win_base, ctypes.sizeof(win_base), ctypes.byref(base_reader_handle)
            ):
                raise AssertionError("mcu_geo_terrain_open_reader() rejected base tile")
            b_rc = struct.unpack("<I", base_blob[16:20])[0]
            b_rows, b_cols = b_rc >> 16, b_rc & 0xFFFF
            base_cache = np.empty((b_rows, b_cols), dtype=np.int16)
            if not lib.mcu_geo_terrain_decode_tile(
                ctypes.byref(base_handle), base_cache.ctypes.data_as(ctypes.POINTER(ctypes.c_int16))
            ):
                raise AssertionError("mcu_geo_terrain_decode_tile() failed on base tile")
            if not lib.mcu_geo_terrain_open_with_base(
                words.ctypes.data, words.nbytes, ctypes.byref(base_handle),
                base_cache.ctypes.data, ctypes.byref(handle),
            ):
                raise AssertionError("mcu_geo_terrain_open_with_base(cached) rejected residual tile")
            if not lib.mcu_geo_terrain_open_with_base(
                words.ctypes.data, words.nbytes, ctypes.byref(base_handle),
                None, ctypes.byref(handle_uncached),
            ):
                raise AssertionError("mcu_geo_terrain_open_with_base(uncached) rejected residual tile")
            if not lib.mcu_geo_terrain_open_with_base_reader(
                tile_cb, None, len(blob), win_tile, ctypes.sizeof(win_tile),
                ctypes.byref(base_reader_handle), None, ctypes.byref(handle_reader),
            ):
                raise AssertionError("mcu_geo_terrain_open_with_base_reader() rejected residual tile")
        else:
            if not lib.mcu_geo_terrain_open(words.ctypes.data, words.nbytes, ctypes.byref(handle)):
                raise AssertionError("mcu_geo_terrain_open() rejected freshly encoded tile")
            if not lib.mcu_geo_terrain_open_reader(
                tile_cb, None, len(blob), win_tile, ctypes.sizeof(win_tile), ctypes.byref(handle_reader)
            ):
                raise AssertionError("mcu_geo_terrain_open_reader() rejected freshly encoded tile")

        buf_f = (ctypes.c_float * (b * b))()
        decoded = np.empty((rows, cols), dtype=np.float32)
        for tr in range(nt_r):
            for tc in range(nt_c):
                if not lib.mcu_geo_terrain_decode_block_m(ctypes.byref(handle), tr, tc, buf_f):
                    raise AssertionError(f"decode_block_m({tr}, {tc}) failed")
                decoded[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b] = np.ctypeslib.as_array(buf_f).reshape(b, b)

        max_enc_diff = float(np.max(np.abs(decoded.astype(np.float64) - rec_hae.astype(np.float64))))
        if max_enc_diff > 5e-3:
            raise AssertionError(f"C decoder diverges from encoder reconstruction by {max_enc_diff:.6f} m")

        q_step_m = q_step_mm / 1000.0
        err = decoded.astype(np.float64) - hae_m.astype(np.float64)
        min_err = float(err.min())
        max_err = float(err.max())
        if quant_mode == "ceil" and min_err < -1e-4:
            raise AssertionError(f"Ceil quantization under-predicted terrain by {-min_err:.6f} m")
        if quant_mode == "ceil" and max_err > q_step_m + 5e-3:
            raise AssertionError(f"Ceil quantization exceeded +{q_step_m} m bound: {max_err:.6f} m")

        rng = np.random.default_rng(2026)
        lat_n = lat_s + span_e7
        out_f = ctypes.c_float()
        out_u = ctypes.c_float()
        out_r = ctypes.c_float()
        bmax_f = ctypes.c_float()
        for _ in range(500):
            r = int(rng.integers(0, rows))
            c = int(rng.integers(0, cols))
            lat_e7 = lat_n - int((r + 0.5) * span_e7 / rows)
            lon_e7 = lon_w + int((c + 0.5) * span_e7 / cols)
            if not lib.mcu_geo_terrain_hae_e7_m(ctypes.byref(handle), lat_e7, lon_e7, ctypes.byref(out_f)):
                raise AssertionError(f"hae_e7_m failed at ({lat_e7}, {lon_e7})")
            if abs(out_f.value - float(decoded[r, c])) > 5e-3:
                raise AssertionError(f"Point query mismatch at ({r}, {c}): {out_f.value} != {decoded[r, c]}")
            if not lib.mcu_geo_terrain_hae_e7_m(ctypes.byref(handle_reader), lat_e7, lon_e7, ctypes.byref(out_r)):
                raise AssertionError(f"windowed reader hae_e7_m failed at ({lat_e7}, {lon_e7})")
            if abs(out_r.value - out_f.value) > 1e-5:
                raise AssertionError(f"Windowed vs mmap mismatch at ({r}, {c}): {out_r.value} != {out_f.value}")
            if has_base:
                if not lib.mcu_geo_terrain_hae_e7_m(ctypes.byref(handle_uncached), lat_e7, lon_e7, ctypes.byref(out_u)):
                    raise AssertionError(f"uncached hae_e7_m failed at ({lat_e7}, {lon_e7})")
                if abs(out_u.value - out_f.value) > 1e-5:
                    raise AssertionError(f"Cached vs uncached mismatch at ({r}, {c}): {out_f.value} != {out_u.value}")
            if not lib.mcu_geo_terrain_block_max_e7_m(ctypes.byref(handle), lat_e7, lon_e7, ctypes.byref(bmax_f)):
                raise AssertionError(f"block_max_e7_m failed at ({lat_e7}, {lon_e7})")
            tr, tc = r // b, c // b
            blk_max = float(decoded[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b].max())
            if bmax_f.value + 5e-3 < blk_max:
                raise AssertionError(f"Block max under-bound at ({tr}, {tc}): {bmax_f.value} < {blk_max}")

        print(
            f"Verified C decoder: CRC32 OK; 100% of {rows}x{cols} cells OK (max enc-dec diff {max_enc_diff:.4f} m); "
            f"HAE error range [{min_err:+.4f}, {max_err:+.4f}] m; 500 mmap/windowed point & block-max queries OK"
        )


# ---- Resampling helpers & CLI entrypoint -----------------------------------------------------


def area_max_pool(grid: np.ndarray, factor_r: int, factor_c: int | None = None) -> np.ndarray:
    fc = factor_r if factor_c is None else factor_c
    if factor_r == 1 and fc == 1:
        return grid
    r, c = grid.shape
    if r % factor_r != 0 or c % fc != 0:
        raise ValueError(f"Cannot max-pool {r}x{c} by factor ({factor_r}, {fc})")
    return grid.reshape(r // factor_r, factor_r, c // fc, fc).max(axis=(1, 3))


def dted_lon_thin_factor(lat_south_deg: float, span_deg: float) -> int:
    """DTED Level-2 longitude thinning divisor matching MIL-PRF-89020B latitude bands."""
    abs_lat = min(abs(lat_south_deg), abs(lat_south_deg + span_deg))
    if abs_lat >= 80.0:
        return 6
    if abs_lat >= 75.0:
        return 4
    if abs_lat >= 70.0:
        return 3
    if abs_lat >= 50.0:
        return 2
    return 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lat", type=float, required=True, help="South tile latitude in degrees (e.g. 34.0 or 34.4)")
    ap.add_argument("--lon", type=float, required=True, help="West tile longitude in degrees (e.g. -120.0 or -119.8)")
    ap.add_argument("--tile-deg", choices=("1.0", "0.1"), default="1.0", help="Tile span in degrees (default: 1.0)")
    ap.add_argument("--posting", choices=("30m", "300m"), default="30m", help="Cell posting (default: 30m)")

    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--terrarium-dir", type=Path, help="Cache directory for Mapzen Terrarium PNGs (<dir>/<z>/<x>/<y>.png)")
    src.add_argument("--npz", type=Path, help="Pre-stitched 30 m HAE .npz file (key 'hae_30m'; supports 0.1 deg slicing)")
    src.add_argument("--hgt", type=Path, help="SRTM/Skadi/Copernicus .hgt or .hgt.gz tile (1 deg; supports 0.1 deg slicing)")

    ap.add_argument(
        "--source-datum",
        choices=("egm96", "egm2008", "wgs84"),
        default=None,
        help="Vertical datum of source heights (REQUIRED for --hgt/--terrarium-dir: "
             "egm96 for SRTM/Mapzen Skadi/Terrarium, egm2008 for Copernicus GLO-30, wgs84 for HAE)",
    )
    ap.add_argument(
        "--geoid-pgm", "--egm2008", dest="geoid_pgm", type=Path, default=None,
        help="Path to GeographicLib geoid PGM matching --source-datum (e.g. egm96-15.pgm or egm2008-1.pgm)",
    )
    ap.add_argument("--egm2008-builtin", action="store_true", help="Use built-in mcu_geo_egm2008_dct32 (only with --source-datum egm2008)")
    ap.add_argument("--fetch-terrarium", action="store_true", help="Download missing Terrarium tiles into --terrarium-dir")
    ap.add_argument("--zoom", type=int, default=13, help="Mapzen Terrarium zoom level (default: 13)")

    ap.add_argument(
        "--void-policy",
        choices=("error", "fill-hgt", "fill-value"),
        default="error",
        help="How to handle void posts (<= -32760 in .hgt; default: error)",
    )
    ap.add_argument("--void-fill-hgt", type=Path, default=None, help="Secondary .hgt/.hgt.gz tile for --void-policy fill-hgt")
    ap.add_argument("--void-fill-m", type=float, default=None, help="Explicit MSL fill height (m) for --void-policy fill-value")
    ap.add_argument(
        "--source-model",
        choices=tuple(SOURCE_MODEL_IDS.keys()),
        default=None,
        help="Source DEM dataset identifier stored in header word 10 (auto-inferred when omitted)",
    )
    ap.add_argument(
        "--source-version",
        type=int,
        default=None,
        help="Source dataset/package version uint16 stored in header word 10 (default: 1 if source known else 0)",
    )
    ap.add_argument(
        "--allow-hgt-coord-mismatch",
        action="store_true",
        help="Explicit opt-in to bypass filename coordinate check for --hgt / --void-fill-hgt",
    )
    ap.add_argument("--water-mask", type=Path, default=None, help="Boolean water mask (.npy/.npz/.png/PGM) clamping water to >=0 m MSL while preserving below-sea-level land")
    ap.add_argument("--clamp-negative-msl", action="store_true", help="Explicit opt-in: clamp ALL negative MSL heights to 0 m (clamps below-sea-level land too unless --water-mask is given)")
    ap.add_argument("--save-npz", type=Path, default=None, help="Optional path to cache the converted 30 m HAE grid as .npz")

    ap.add_argument("--quant-m", type=float, default=2.0, help="Altitude quantization step in metres (e.g. 2.0 or 8.0; default: 2.0)")
    ap.add_argument("--quant-mode", choices=("ceil", "nearest"), default="ceil", help="Quantization rounding mode (default: ceil)")
    ap.add_argument("--block-size", type=int, default=30, help="Block size B in [1, 30] dividing grid dimensions (default: 30)")
    ap.add_argument("--sub-stride", type=int, default=4, help="Blocks per checkpoint in [1, 255] (default: 4)")
    ap.add_argument("--base-tile", type=Path, default=None, help="Standalone 300 m TAWS .mgt tile for pyramid residual encoding")
    ap.add_argument("--q-dct-m", type=float, default=None, help="DCT quantization step in metres (default with --base-tile/--enable-dct: 1.1*quant_m, or 1.5*quant_m at --dct-effort 0)")
    ap.add_argument(
        "--dct-effort", type=int, choices=range(MAX_DCT_EFFORT + 1), default=1,
        help="Bit-cost search for DCT blocks: 0 = round every coefficient to nearest, 1 = one search pass (default), "
        "2 = several starts and passes, smallest tiles but up to about 6x slower than 0; decoders need no change",
    )
    ap.add_argument("--enable-dct", action="store_true", help="Allow DCT_GUARD mode on standalone tiles")
    ap.add_argument("--dted-lon-thin", action="store_true", help="Apply conservative DTED-L2 area-max longitude thinning at >=50 deg latitude")
    bmax_grp = ap.add_mutually_exclusive_group()
    bmax_grp.add_argument("--no-block-max", action="store_true", help="Omit inline per-block max (default for --base-tile residual tiles)")
    bmax_grp.add_argument("--include-block-max", action="store_true", help="Include inline per-block max (default for standalone tiles)")

    ap.add_argument("--out-bin", type=Path, default=None, help="Output .mgt binary file path")
    ap.add_argument("--out-header", type=Path, default=None, help="Output C header path (static const uint32_t[])")
    ap.add_argument("--symbol", default="mcu_geo_terrain_tile", help="C array symbol name for --out-header")
    ap.add_argument("--verify", action="store_true", help="Compile src/terrain.c and verify 100%% of decoded cells")
    args = ap.parse_args(argv)

    profile_key = (args.tile_deg, args.posting)
    if profile_key not in PROFILES:
        ap.error(
            f"Unsupported profile --tile-deg {args.tile_deg} --posting {args.posting} "
            f"(supported: 1.0 deg @ 300m/30m, 0.1 deg @ 30m)"
        )
    span_e7, target_n, pool_factor = PROFILES[profile_key]
    lat_s_e7 = int(round(args.lat * 1e7))
    lon_w_e7 = int(round(args.lon * 1e7))
    lat_s = lat_s_e7 * 1e-7
    lon_w = lon_w_e7 * 1e-7
    lat_n = (lat_s_e7 + span_e7) * 1e-7
    lon_e = (lon_w_e7 + span_e7) * 1e-7

    # Step 1: obtain 30 m WGS84 HAE grid (converting every valid post BEFORE max-pooling)
    source_model_id = SOURCE_MODEL_IDS[args.source_model] if args.source_model is not None else SRC_UNKNOWN
    geoid_model_id = GEOID_UNKNOWN
    if args.npz is not None:
        hae_30m, source_model_id, geoid_model_id = load_npz_hae_grid(
            args.npz, lat_s_e7, lon_w_e7, span_e7,
            source_model_override=(SOURCE_MODEL_IDS[args.source_model] if args.source_model is not None else None),
        )
    else:
        if args.source_datum is None:
            ap.error(
                "--source-datum {egm96,egm2008,wgs84} is required for --hgt and --terrarium-dir "
                "(e.g. --source-datum egm96 for SRTM / Mapzen Skadi / Terrarium, "
                "--source-datum egm2008 for Copernicus GLO-30)"
            )
        source_datum = args.source_datum
        pgm_path = (
            None
            if (source_datum == "wgs84" or args.egm2008_builtin)
            else (args.geoid_pgm or find_default_geoid_pgm(source_datum))
        )
        if pgm_path is not None and not pgm_path.exists():
            raise FileNotFoundError(f"Geoid PGM not found: {pgm_path}")
        geoid_model_id = infer_geoid_model(
            source_datum, pgm_path=pgm_path, use_egm2008_builtin=args.egm2008_builtin
        )

        n_30m = target_n * pool_factor
        if args.terrarium_dir is not None:
            if args.source_model is None:
                source_model_id = SRC_MAPZEN_TERRARIUM
            if args.fetch_terrarium:
                fetch_terrarium_tiles(args.terrarium_dir, lat_s, lat_n, lon_w, lon_e, args.zoom)
            wmask_t = load_water_mask(args.water_mask, (n_30m, n_30m)) if args.water_mask is not None else None
            hae_30m = stitch_terrarium_hae_max(
                args.terrarium_dir, lat_s, lat_n, lon_w, lon_e, n_30m, n_30m,
                source_datum=source_datum, pgm_path=pgm_path,
                use_egm2008_builtin=args.egm2008_builtin, zoom=args.zoom,
                water_mask=wmask_t, clamp_negative_msl=args.clamp_negative_msl,
            )
        else:
            if args.source_model is None:
                hgt_l = args.hgt.name.lower()
                if "copernicus" in hgt_l or "glo30" in hgt_l:
                    source_model_id = SRC_COPERNICUS_GLO30
                elif "glo90" in hgt_l:
                    source_model_id = SRC_COPERNICUS_GLO90
                elif hgt_l.endswith(".hgt.gz"):
                    source_model_id = SRC_MAPZEN_SKADI
                else:
                    source_model_id = SRC_SRTM_V3
            wmask: np.ndarray | None = None
            if args.water_mask is not None:
                # Peek shape from primary HGT to validate mask shape cleanly
                raw_posts, _ = load_srtm_hgt_posts(args.hgt)
                full_cells = raw_posts.shape[0] - 1
                sub_cells = full_cells if args.tile_deg == "1.0" else (full_cells // 10)
                try:
                    wmask = load_water_mask(args.water_mask, (sub_cells + 1, sub_cells + 1))
                except ValueError:
                    wmask = load_water_mask(args.water_mask, (sub_cells, sub_cells))

            hae_30m = load_hgt_cell_max_hae(
                args.hgt, lat_s, lat_n, lon_w, lon_e,
                source_datum=source_datum, pgm_path=pgm_path,
                use_egm2008_builtin=args.egm2008_builtin,
                slice_subtile=(args.tile_deg != "1.0"),
                void_policy=args.void_policy,
                void_fill_hgt=args.void_fill_hgt,
                void_fill_m=args.void_fill_m,
                water_mask=wmask,
                clamp_negative_msl=args.clamp_negative_msl,
                allow_coord_mismatch=args.allow_hgt_coord_mismatch,
            )

        if args.save_npz is not None:
            args.save_npz.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(
                args.save_npz,
                hae_30m=hae_30m.astype(np.float32),
                lat_south=np.float64(lat_s),
                lon_west=np.float64(lon_w),
                span_deg=np.float64(span_e7 * 1e-7),
                source_datum=np.array(source_datum),
                source_model=np.int32(source_model_id),
                geoid_model=np.int32(geoid_model_id),
            )

    # Step 2: area-max downsample to target posting (+ optional DTED-L2 high-lat lon thinning)
    if hae_30m.shape[0] % target_n != 0 or hae_30m.shape[1] % target_n != 0:
        raise ValueError(f"Source grid {hae_30m.shape} is not divisible by target {target_n}x{target_n}")
    actual_pool_r = hae_30m.shape[0] // target_n
    lon_thin = dted_lon_thin_factor(lat_s, span_e7 * 1e-7) if args.dted_lon_thin else 1
    if (target_n // lon_thin) % args.block_size != 0:
        lon_thin = 1
    actual_pool_c = (hae_30m.shape[1] // target_n) * lon_thin
    hae_grid = area_max_pool(hae_30m, actual_pool_r, actual_pool_c)

    # Step 3: optional base tile load & MGT1 v2 encode
    base_blob: bytes | None = None
    base_meta: dict[str, int] | None = None
    base_q: np.ndarray | None = None
    if args.base_tile is not None:
        base_blob = args.base_tile.read_bytes()
        base_meta, base_q = decode_standalone_mgt_tile(base_blob)

    q_step_mm = int(round(args.quant_m * 1000.0))
    if args.q_dct_m is not None:
        q_dct_mm = int(round(args.q_dct_m * 1000.0))
    elif (base_meta is not None or args.enable_dct) and args.block_size in (15, 30):
        q_dct_mm = default_q_dct_mm(q_step_mm, args.dct_effort)
    else:
        q_dct_mm = 0

    if args.include_block_max:
        include_bmax = True
    elif args.no_block_max:
        include_bmax = False
    else:
        include_bmax = base_meta is None

    source_version = args.source_version if args.source_version is not None else (
        1 if source_model_id != SRC_UNKNOWN else 0
    )

    blob, rec_hae, stats = encode_hae_grid(
        hae_grid,
        lat_south_e7=lat_s_e7,
        lon_west_e7=lon_w_e7,
        span_e7=span_e7,
        q_step_mm=q_step_mm,
        quant_mode=args.quant_mode,
        block_size=args.block_size,
        sub_stride=args.sub_stride,
        include_bmax=include_bmax,
        max_pooled=(actual_pool_r > 1 or actual_pool_c > 1),
        base_meta=base_meta,
        base_q=base_q,
        q_dct_mm=q_dct_mm,
        dct_effort=args.dct_effort,
        source_model=source_model_id,
        geoid_model=geoid_model_id,
        source_version=source_version,
    )

    raw_bytes = stats.rows * stats.cols * 2
    bpp = stats.total_bytes * 8.0 / (stats.rows * stats.cols)
    ratio = raw_bytes / stats.total_bytes
    kind = "residual" if base_meta is not None else "standalone"
    print(
        f"Encoded [{lat_s:.1f}..{lat_n:.1f}N, {lon_w:.1f}..{lon_e:.1f}E] "
        f"{args.tile_deg}deg @ {args.posting} ({kind}, {stats.rows}x{stats.cols}, B={stats.block_size}, "
        f"s={stats.sub_stride}, q={stats.q_step_mm / 1000:.3g}m {args.quant_mode}, "
        f"q_dct={stats.q_dct_mm / 1000:.3g}m):\n"
        f"  Size  : {stats.total_bytes:,} B ({stats.total_bytes / 1024:.2f} KiB) "
        f"= {bpp:.3f} bpp ({ratio:.2f}x vs int16 raw {raw_bytes / 1024:.1f} KiB)\n"
        f"  Split : hdr={stats.header_bytes} B, chk={stats.index_bytes:,} B, "
        f"bits={stats.payload_bytes:,} B (k_dc={stats.k_dc}, k_ac={stats.k_ac}, k_max={stats.k_max})\n"
        f"  Modes : const/skip={stats.n_const:,}, med={stats.n_med:,}, slope={stats.n_slope:,}, "
        f"sparse_fix={stats.n_sparse_fix:,}, dct_guard={stats.n_dct_guard:,}\n"
        f"  Meta  : src={stats.source_model}, geoid={stats.geoid_model}, ver={stats.source_version}, "
        f"crc32=0x{stats.crc32:08x}\n"
        f"  HAE   : [{stats.tile_min_q * q_step_mm / 1000:.1f}, {stats.tile_max_q * q_step_mm / 1000:.1f}] m"
    )

    if args.out_bin is not None:
        write_bytes_atomic(args.out_bin, blob)
        print(f"Wrote binary tile: {args.out_bin}")

    if args.out_header is not None:
        meta = f"{lat_s:.1f}..{lat_n:.1f}N, {lon_w:.1f}..{lon_e:.1f}E, {args.posting}"
        hdr_text = format_c_header(blob, args.symbol, stats, meta)
        write_bytes_atomic(args.out_header, hdr_text.encode("ascii"))
        print(f"Wrote C header   : {args.out_header}")

    if args.verify:
        verify_with_c_decoder(blob, rec_hae, hae_grid, args.quant_mode, q_step_mm, base_blob=base_blob)

    return 0


if __name__ == "__main__":
    sys.exit(main())
