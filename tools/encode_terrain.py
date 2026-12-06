#!/usr/bin/env python3
"""Desktop encoder for sfwa/mcu-geo compressed WGS84 HAE terrain tiles (MGT1 format).

Supports Mapzen Terrarium RGB elevation PNGs (local cache or on-demand download from AWS
Public Datasets), pre-stitched HAE .npz grids, and SRTM .hgt tiles.  Converts MSL terrain
heights to height above the WGS84 ellipsoid (HAE = MSL + N) at encode time using EGM2008
so the MCU decoder needs zero geoid conversion at runtime.

Supported tile profiles (conservative area-max downsampling + 2 m ceil quantization by default):
  - 1.0 deg x 1.0 deg @ 30 m  (1",  3600 x 3600 cells)
  - 0.1 deg x 0.1 deg @ 30 m  (1",   360 x  360 cells)
  - 1.0 deg x 1.0 deg @ 90 m  (3",  1200 x 1200 cells, 3x3 area-max of 30 m)
  - 1.0 deg x 1.0 deg @ 300 m (10",  360 x  360 cells, 10x10 area-max of 30 m)
"""

from __future__ import annotations

import argparse
import concurrent.futures
import ctypes
import math
import os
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
HEADER_WORDS = 9
MAX_BLOCK_SIZE = 16
MAX_K = 13
MAX_SPARSE_MAG = 4095
MAX_URICE = 0x001FFFFF

FLAG_HAS_BMAX = 0x01
FLAG_CEIL_QUANT = 0x02
FLAG_MAX_POOLED = 0x04

TERRARIUM_URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"

# Exact profile table: (tile_deg_str, posting) -> (span_e7, grid_n, pool_factor)
PROFILES: dict[tuple[str, str], tuple[int, int, int]] = {
    ("1.0", "30m"): (10_000_000, 3600, 1),
    ("0.1", "30m"): (1_000_000, 360, 1),
    ("1.0", "90m"): (10_000_000, 1200, 3),
    ("1.0", "300m"): (10_000_000, 360, 10),
}


@dataclass
class EncodeStats:
    rows: int
    cols: int
    block_size: int
    sub_stride: int
    q_step_mm: int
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
    n_sparse: int
    n_rice: int
    bit_words: int


# ---- Bitstream writer (LSB-first uint32_t words matching src/mcu_geo_internal.h) -------------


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
        # Unary q ones followed by a 0 bit, then k LSB-first remainder bits.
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
        # u >= 0; stores z zeros, a 1 bit, then z LSB-first remainder bits.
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
        self.words.append(0)  # Mandatory trailing zero guard word for peek32_aligned / peek25.
        return self.words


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
            # Sub: cur[i] = (row[i] + cur[i - bpp]) & 0xff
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


# ---- Mapzen Terrarium fetching & stitching ---------------------------------------------------


def latlon_to_webmerc_tile(lat_deg: float, lon_deg: float, zoom: int) -> tuple[int, int]:
    n = 1 << zoom
    tx = int(math.floor((lon_deg + 180.0) / 360.0 * n))
    lat_r = math.radians(lat_deg)
    ty = int(math.floor((1.0 - math.asinh(math.tan(lat_r)) / math.pi) * 0.5 * n))
    return max(0, min(n - 1, tx)), max(0, min(n - 1, ty))


def terrarium_tile_bounds(
    lat_s: float, lat_n: float, lon_w: float, lon_e: float, zoom: int
) -> tuple[int, int, int, int]:
    eps = 1e-9
    x0, y0 = latlon_to_webmerc_tile(lat_n - eps, lon_w + eps, zoom)
    x1, y1 = latlon_to_webmerc_tile(lat_s + eps, lon_e - eps, zoom)
    return x0, x1, y0, y1


def fetch_terrarium_tiles(
    cache_dir: Path, lat_s: float, lat_n: float, lon_w: float, lon_e: float, zoom: int, workers: int = 8
) -> list[tuple[int, int, Path]]:
    x0, x1, y0, y1 = terrarium_tile_bounds(lat_s, lat_n, lon_w, lon_e, zoom)
    jobs: list[tuple[int, int, Path]] = []
    missing: list[tuple[int, int, Path]] = []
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


def stitch_terrarium_msl_max(
    cache_dir: Path,
    lat_s: float,
    lat_n: float,
    lon_w: float,
    lon_e: float,
    rows: int,
    cols: int,
    zoom: int = 13,
    clamp_ocean_zero: bool = True,
) -> np.ndarray:
    """Stitch Terrarium PNGs and conservatively area-max-pool pixels into (rows, cols) MSL metres."""
    x0, x1, y0, y1 = terrarium_tile_bounds(lat_s, lat_n, lon_w, lon_e, zoom)
    nx = x1 - x0 + 1
    ny = y1 - y0 + 1
    mosaic = np.empty((ny * 256, nx * 256), dtype=np.float32)

    for ix, x in enumerate(range(x0, x1 + 1)):
        for iy, y in enumerate(range(y0, y1 + 1)):
            p = cache_dir / str(zoom) / str(x) / f"{y}.png"
            if not p.exists():
                raise FileNotFoundError(
                    f"Missing Terrarium tile {p} (pass --fetch-terrarium to download)"
                )
            rgb = decode_png_rgb(p).astype(np.float32)
            # Mapzen Terrarium formula: elevation_m = (R * 256 + G + B / 256) - 32768
            elev = (rgb[:, :, 0] * 256.0 + rgb[:, :, 1] + rgb[:, :, 2] * (1.0 / 256.0)) - 32768.0
            mosaic[iy * 256 : (iy + 1) * 256, ix * 256 : (ix + 1) * 256] = elev

    if clamp_ocean_zero:
        np.maximum(mosaic, 0.0, out=mosaic)

    # Map each Web-Mercator mosaic pixel center into target geographic cells (rows x cols)
    # and take the conservative maximum of all source pixels overlapping each cell.
    n_world = float(1 << zoom) * 256.0
    px_x = np.arange(x0 * 256, (x1 + 1) * 256, dtype=np.float64) + 0.5
    px_y = np.arange(y0 * 256, (y1 + 1) * 256, dtype=np.float64) + 0.5
    lons = (px_x / n_world) * 360.0 - 180.0
    lats = np.degrees(np.arctan(np.sinh(np.pi * (1.0 - 2.0 * px_y / n_world))))

    dlat = (lat_n - lat_s) / float(rows)
    dlon = (lon_e - lon_w) / float(cols)

    # Pixel half-widths in degrees to ensure every overlapping pixel contributes to each cell
    cell_r_edges = lat_n - np.arange(rows + 1, dtype=np.float64) * dlat
    cell_c_edges = lon_w + np.arange(cols + 1, dtype=np.float64) * dlon

    # lats is strictly decreasing; reverse for searchsorted
    lats_asc = lats[::-1]
    mosaic_asc = mosaic[::-1, :]

    # For each row r (north to south: [lat_lo, lat_hi]) and col c ([lon_lo, lon_hi]),
    # find source pixel index slices (expanding to at least 1 nearest pixel if cell is finer).
    r_hi = np.searchsorted(lats_asc, cell_r_edges[:-1], side="right")
    r_lo = np.searchsorted(lats_asc, cell_r_edges[1:], side="left")
    c_lo = np.searchsorted(lons, cell_c_edges[:-1], side="left")
    c_hi = np.searchsorted(lons, cell_c_edges[1:], side="right")

    # Guarantee non-empty intervals (nearest pixel when cell is narrower than source pixel)
    empty_r = r_hi <= r_lo
    if np.any(empty_r):
        mid_r = np.clip(r_lo[empty_r], 0, len(lats_asc) - 1)
        r_lo[empty_r] = mid_r
        r_hi[empty_r] = mid_r + 1
    empty_c = c_hi <= c_lo
    if np.any(empty_c):
        mid_c = np.clip(c_lo[empty_c], 0, len(lons) - 1)
        c_lo[empty_c] = mid_c
        c_hi[empty_c] = mid_c + 1

    # Step 1: horizontal max over columns -> (len(lats_asc), cols)
    h_max = np.empty((mosaic_asc.shape[0], cols), dtype=np.float32)
    for c in range(cols):
        h_max[:, c] = mosaic_asc[:, c_lo[c] : c_hi[c]].max(axis=1)

    # Step 2: vertical max over rows -> (rows, cols)
    grid_msl = np.empty((rows, cols), dtype=np.float32)
    for r in range(rows):
        grid_msl[r, :] = h_max[r_lo[r] : r_hi[r], :].max(axis=0)

    return grid_msl


def load_srtm_hgt(path: Path, clamp_ocean_zero: bool = True) -> np.ndarray:
    """Load an SRTM1 (3601x3601) or SRTM3 (1201x1201) .hgt file into cell-max (N x N) MSL."""
    raw = np.fromfile(path, dtype=">i2")
    side = int(round(math.sqrt(raw.size)))
    if side * side != raw.size or side not in (1201, 3601):
        raise ValueError(f"Unsupported .hgt dimensions ({raw.size} samples) in {path}")
    arr = raw.reshape(side, side).astype(np.float32)
    # Replace SRTM void sentinel (-32768) with 0 m
    arr[arr <= -32760.0] = 0.0
    if clamp_ocean_zero:
        np.maximum(arr, 0.0, out=arr)
    # Area-max over the 4 corners of each posting cell -> (side-1) x (side-1)
    cell_max = np.maximum(
        np.maximum(arr[:-1, :-1], arr[:-1, 1:]),
        np.maximum(arr[1:, :-1], arr[1:, 1:]),
    )
    return cell_max


# ---- EGM2008 geoid undulation (PGM exact bilinear or built-in mcu_geo_egm2008_dct32) ---------


def _read_egm2008_pgm(path: Path) -> tuple[np.ndarray, float, float]:
    """Load a GeographicLib binary PGM geoid file (e.g. egm2008-1.pgm or egm2008-5.pgm)."""
    offset = 0.0
    scale = 1.0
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
            else:
                tokens.extend(line.split())
        w, h, maxval = int(tokens[0]), int(tokens[1]), int(tokens[2])
        if maxval != 65535:
            raise ValueError(f"{path}: expected 16-bit PGM (maxval=65535), got {maxval}")
        data = np.frombuffer(f.read(w * h * 2), dtype=">u2").reshape(h, w)
    return data, offset, scale


def evaluate_egm2008_grid(
    lat_centers: np.ndarray,
    lon_centers: np.ndarray,
    pgm_path: Path | None,
) -> np.ndarray:
    """Evaluate EGM2008 geoid undulation N (metres) on the 2D mesh (lat_centers, lon_centers)."""
    if pgm_path is not None:
        data, offset, scale = _read_egm2008_pgm(pgm_path)
        h, w = data.shape
        # Row 0 = +90 deg, Row h-1 = -90 deg; Col 0 = 0 deg, wraps modulo 360 deg.
        fy = (90.0 - lat_centers) * ((h - 1) / 180.0)
        fx = (lon_centers % 360.0) * (w / 360.0)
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
        return (offset + scale * raw).astype(np.float32)

    # Built-in fallback: compile mcu-geo's own mcu_geo_egm2008_dct32 (~0.11 m RMS) and sample
    # a coarse grid (every 30 arcsec) then bilinearly interpolate (geoid varies < 0.01 m / 30").
    cc = shutil.which(os.environ.get("CC", "cc")) or shutil.which("gcc") or shutil.which("clang")
    if cc is None:
        raise RuntimeError(
            "No --egm2008 PGM supplied and no C compiler found for built-in EGM2008 fallback"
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

        ny_c = max(2, min(len(lat_centers), 65))
        nx_c = max(2, min(len(lon_centers), 65))
        lat_c = np.linspace(lat_centers[0], lat_centers[-1], ny_c)
        lon_c = np.linspace(lon_centers[0], lon_centers[-1], nx_c)
        coarse = np.empty((ny_c, nx_c), dtype=np.float32)
        for i, la in enumerate(lat_c):
            for j, lo in enumerate(lon_c):
                coarse[i, j] = fn(float(la), float(lo))

        # Bilinearly upsample smooth geoid field to (len(lat_centers), len(lon_centers))
        ty = np.linspace(0.0, ny_c - 1, len(lat_centers))
        tx = np.linspace(0.0, nx_c - 1, len(lon_centers))
        r0 = np.clip(np.floor(ty).astype(np.int32), 0, ny_c - 2)
        c0 = np.clip(np.floor(tx).astype(np.int32), 0, nx_c - 2)
        v = (ty - r0)[:, None]
        u = (tx - c0)[None, :]
        out = (
            (1.0 - v) * ((1.0 - u) * coarse[np.ix_(r0, c0)] + u * coarse[np.ix_(r0, c0 + 1)])
            + v * ((1.0 - u) * coarse[np.ix_(r0 + 1, c0)] + u * coarse[np.ix_(r0 + 1, c0 + 1)])
        )
        return out.astype(np.float32)


def find_default_egm2008_pgm() -> Path | None:
    for cand in (
        ROOT.parent / "geoids" / "egm2008-1.pgm",
        ROOT / "geoids" / "egm2008-1.pgm",
        ROOT.parent / "geoids" / "egm2008-5.pgm",
        Path("/usr/share/GeographicLib/geoids/egm2008-1.pgm"),
        Path("/usr/local/share/GeographicLib/geoids/egm2008-1.pgm"),
    ):
        if cand.exists():
            return cand
    return None


# ---- Core MGT1 encoder (vectorized MED + optimal CONST / SPARSE / RICE per block) ------------


def _med_residuals_blocks(blocks: np.ndarray) -> np.ndarray:
    """Compute exact integer MED-DPCM residuals for blocks of shape (N, B, B) -> int32 (N, B, B).

    Matches terrain_med() in src/terrain.c bit-for-bit.  res[:, 0, 0] is unused (DC stored in header).
    """
    blk = blocks.astype(np.int32)
    res = np.zeros_like(blk, dtype=np.int32)
    # Row 0: pred = west
    if blk.shape[2] > 1:
        res[:, 0, 1:] = blk[:, 0, 1:] - blk[:, 0, :-1]
    # Col 0: pred = north
    if blk.shape[1] > 1:
        res[:, 1:, 0] = blk[:, 1:, 0] - blk[:, :-1, 0]
    # Interior: MED(W, N, NW)
    if blk.shape[1] > 1 and blk.shape[2] > 1:
        w = blk[:, 1:, :-1]
        n = blk[:, :-1, 1:]
        nw = blk[:, :-1, :-1]
        mn = np.minimum(w, n)
        mx = np.maximum(w, n)
        pred = np.where(nw >= mx, mn, np.where(nw <= mn, mx, w + n - nw))
        res[:, 1:, 1:] = blk[:, 1:, 1:] - pred
    return res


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
    # Bit length of ueg0(u) = 2 * floor(log2(u + 1)) + 1
    vp = u.astype(np.int64) + 1
    z = np.floor(np.log2(vp)).astype(np.int64)
    return 2 * z + 1


def encode_hae_grid(
    hae_m: np.ndarray,
    lat_south_e7: int,
    lon_west_e7: int,
    span_e7: int,
    q_step_mm: int = 2000,
    quant_mode: str = "ceil",
    block_size: int = 15,
    sub_stride: int = 4,
    include_bmax: bool = True,
    max_pooled: bool = False,
) -> tuple[bytes, np.ndarray, EncodeStats]:
    """Quantize and encode a 2D WGS84 HAE grid (metres) into MGT1 binary bytes.

    Returns (mgt_bytes, q_grid_int16, EncodeStats).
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
    if span_e7 < 1 or span_e7 > 1_800_000_000:
        raise ValueError(f"span_e7 out of range: {span_e7}")
    if lat_south_e7 < -900_000_000 or lat_south_e7 + span_e7 > 900_000_000:
        raise ValueError(f"Latitude range [{lat_south_e7}, {lat_south_e7 + span_e7}] out of [-90e7, +90e7]")
    if lon_west_e7 < -1_800_000_000 or lon_west_e7 >= 1_800_000_000:
        raise ValueError(f"lon_west_e7 out of [-180e7, +180e7): {lon_west_e7}")
    if quant_mode not in ("ceil", "nearest"):
        raise ValueError(f"Unsupported quant_mode={quant_mode!r}")

    q_step_m = float(q_step_mm) * 1e-3
    scaled = hae_m.astype(np.float64) / q_step_m
    if quant_mode == "ceil":
        # Tiny epsilon avoids bumping exact float32 multiples like 20.00000000001 up by 1 step
        q_f64 = np.ceil(scaled - 1e-9)
    else:
        q_f64 = np.rint(scaled)

    q_min = int(q_f64.min())
    q_max = int(q_f64.max())
    if q_min < -32768 or q_max > 32767:
        raise ValueError(
            f"Quantized elevations [{q_min}, {q_max}] overflow int16_t (increase --quant-m)"
        )
    q_grid = q_f64.astype(np.int16)

    b = block_size
    nt_r = rows // b
    nt_c = cols // b
    sub_count = (nt_c + sub_stride - 1) // sub_stride
    n_blocks = nt_r * nt_c

    # Reshape into (nt_r, nt_c, b, b) -> (n_blocks, b, b)
    blocks = q_grid.reshape(nt_r, b, nt_c, b).transpose(0, 2, 1, 3).reshape(n_blocks, b, b)
    res_3d = _med_residuals_blocks(blocks)
    res_flat = res_3d.reshape(n_blocks, b * b)[:, 1:]  # (n_blocks, b*b - 1)

    dcs = blocks[:, 0, 0].astype(np.int32)
    bmax_deltas = blocks.reshape(n_blocks, b * b).max(axis=1).astype(np.int32) - dcs

    # Compute DC deltas resetting at each checkpoint along every block row
    dcs_2d = dcs.reshape(nt_r, nt_c)
    dc_diffs_2d = np.empty_like(dcs_2d)
    for tc in range(nt_c):
        if tc % sub_stride == 0:
            dc_diffs_2d[:, tc] = dcs_2d[:, tc]
        else:
            dc_diffs_2d[:, tc] = dcs_2d[:, tc] - dcs_2d[:, tc - 1]
    dc_diffs = dc_diffs_2d.reshape(n_blocks)
    dc_zz = np.where(dc_diffs >= 0, dc_diffs << 1, (-dc_diffs << 1) - 1)
    if int(dc_zz.max()) > MAX_URICE:
        raise ValueError(f"DC delta zigzag {int(dc_zz.max())} exceeds MAX_URICE={MAX_URICE}")

    k_dc = _best_urice_k(dc_zz)
    k_max = _best_urice_k(bmax_deltas) if include_bmax else 0

    # Vectorized per-block mode selection:
    #   mode = -1 : CONST  (ac_bits = 0, all residuals == 0)
    #   mode =  0 : SPARSE (1-bit mode + ueg0(gap) + ueg0(|e|-1) + sign)
    #   mode =  1 : RICE   (1-bit mode + 4-bit k + Rice(k) for all b*b - 1 residuals)
    res_zz = np.where(res_flat >= 0, res_flat << 1, (-res_flat << 1) - 1).astype(np.int64)
    if res_zz.size and int(res_zz.max()) > MAX_URICE:
        raise ValueError(f"MED residual zigzag {int(res_zz.max())} exceeds MAX_URICE={MAX_URICE}")

    # Optimal Rice bit cost per block across k in [0..MAX_K]
    n_ac = b * b - 1
    if n_ac > 0:
        best_rice_bits = np.full(n_blocks, 1 << 60, dtype=np.int64)
        best_rice_k = np.zeros(n_blocks, dtype=np.int32)
        for k in range(MAX_K + 1):
            cost = 5 + ((res_zz >> k) + (1 + k)).sum(axis=1)
            better = cost < best_rice_bits
            best_rice_bits = np.where(better, cost, best_rice_bits)
            best_rice_k = np.where(better, k, best_rice_k)

        is_const = np.all(res_flat == 0, axis=1)
        abs_res = np.abs(res_flat)
        max_abs = abs_res.max(axis=1)
        nnz = np.count_nonzero(res_flat, axis=1)
    else:
        best_rice_bits = np.zeros(n_blocks, dtype=np.int64)
        best_rice_k = np.zeros(n_blocks, dtype=np.int32)
        is_const = np.ones(n_blocks, dtype=bool)
        max_abs = np.zeros(n_blocks, dtype=np.int32)
        nnz = np.zeros(n_blocks, dtype=np.int32)

    # Compute exact SPARSE bit lengths for non-const candidate blocks (only blocks where sparse
    # has a realistic chance of beating Rice: max_abs <= 4095 and nnz * 3 + 1 < best_rice_bits).
    mode_arr = np.ones(n_blocks, dtype=np.int8)  # default RICE
    ac_bits_arr = best_rice_bits.copy()
    mode_arr[is_const] = -1
    ac_bits_arr[is_const] = 0

    sparse_cands = np.flatnonzero(
        (~is_const) & (max_abs <= MAX_SPARSE_MAG) & ((nnz * 3 + 1) < best_rice_bits)
    )
    sparse_entries: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for bi in sparse_cands:
        row_res = res_flat[bi]
        nz_pos = np.flatnonzero(row_res)
        # Gaps: first gap is nz_pos[0], subsequent gaps are diff(nz_pos) - 1
        gaps = np.empty_like(nz_pos)
        gaps[0] = nz_pos[0]
        if nz_pos.size > 1:
            gaps[1:] = np.diff(nz_pos) - 1
        vals = row_res[nz_pos]
        sbits = 1 + int(_ueg0_bits_arr(gaps).sum() + _ueg0_bits_arr(np.abs(vals) - 1).sum() + vals.size)
        if sbits < int(best_rice_bits[bi]):
            mode_arr[bi] = 0
            ac_bits_arr[bi] = sbits
            sparse_entries[int(bi)] = (gaps, vals)

    k_ac = _best_urice_k(ac_bits_arr)

    # Emit bitstream + checkpoint table
    bw = BitWriter()
    chk_off = np.zeros(nt_r * sub_count, dtype=np.uint32)
    n_const = int(np.sum(mode_arr == -1))
    n_sparse = int(np.sum(mode_arr == 0))
    n_rice = int(np.sum(mode_arr == 1))

    for tr in range(nt_r):
        row_base = tr * nt_c
        chk_base = tr * sub_count
        for tc in range(nt_c):
            bi = row_base + tc
            if tc % sub_stride == 0:
                chk_off[chk_base + (tc // sub_stride)] = bw.bit_pos()
            bw.write_rice(int(dc_diffs[bi]), k_dc)
            if include_bmax:
                bw.write_urice(int(bmax_deltas[bi]), k_max)
            ab = int(ac_bits_arr[bi])
            bw.write_urice(ab, k_ac)
            if ab == 0:
                continue
            start_pos = bw.bit_pos()
            m = int(mode_arr[bi])
            if m == 0:
                bw.write_bits(0, 1)
                gaps, vals = sparse_entries[bi]
                for g, v in zip(gaps.tolist(), vals.tolist()):
                    bw.write_ueg0(g)
                    av = -v if v < 0 else v
                    bw.write_ueg0(av - 1)
                    bw.write_bits(1 if v < 0 else 0, 1)
            else:
                k = int(best_rice_k[bi])
                bw.write_bits(1 | (k << 1), 5)
                for u in res_zz[bi].tolist():
                    bw.write_urice(u, k)
            written = bw.bit_pos() - start_pos
            if written != ab:
                raise RuntimeError(
                    f"Internal bit-length mismatch at block ({tr}, {tc}): expected {ab}, wrote {written}"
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

    cfg_word = (
        (block_size & 0xFF)
        | ((sub_stride & 0xFF) << 8)
        | ((k_dc & 0x0F) << 16)
        | ((k_ac & 0x0F) << 20)
        | ((k_max & 0x0F) << 24)
        | ((flags & 0x0F) << 28)
    )
    minmax_word = (q_min & 0xFFFF) | ((q_max & 0xFFFF) << 16)
    header = struct.pack(
        "<IiiIIIIII",
        TERRAIN_MAGIC,
        lat_south_e7,
        lon_west_e7,
        span_e7,
        (rows << 16) | cols,
        cfg_word,
        minmax_word,
        q_step_mm,
        bit_words,
    )
    chk_bytes = chk_off.astype("<u4").tobytes()
    bits_bytes = np.asarray(bit_words_list, dtype="<u4").tobytes()
    blob = header + chk_bytes + bits_bytes

    stats = EncodeStats(
        rows=rows,
        cols=cols,
        block_size=block_size,
        sub_stride=sub_stride,
        q_step_mm=q_step_mm,
        flags=flags,
        k_dc=k_dc,
        k_ac=k_ac,
        k_max=k_max,
        tile_min_q=q_min,
        tile_max_q=q_max,
        header_bytes=len(header),
        index_bytes=len(chk_bytes),
        payload_bytes=len(bits_bytes),
        total_bytes=len(blob),
        n_const=n_const,
        n_sparse=n_sparse,
        n_rice=n_rice,
        bit_words=bit_words,
    )
    return blob, q_grid, stats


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
        f"q={stats.q_step_mm}mm, {stats.total_bytes} B ({len(words)} uint32_t words) */",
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


def verify_with_c_decoder(blob: bytes, q_grid: np.ndarray, hae_m: np.ndarray, quant_mode: str, q_step_mm: int) -> None:
    """Compile src/terrain.c and verify 100% of decoded blocks + random point/box queries."""
    cc = shutil.which(os.environ.get("CC", "cc")) or shutil.which("gcc") or shutil.which("clang")
    if cc is None:
        raise RuntimeError("No C compiler found for --verify")

    class TerrainHandle(ctypes.Structure):
        _fields_ = [("opaque", ctypes.c_uint64 * 16)]

    with tempfile.TemporaryDirectory(prefix="mcu_geo_tverify_") as td:
        so = Path(td) / "libterrain.so"
        subprocess.check_call([
            cc, "-O2", "-shared", "-fPIC", "-DMCU_GEO_NO_LIBM=1",
            f"-I{ROOT / 'include'}", str(ROOT / "src" / "terrain.c"), "-o", str(so),
        ])
        lib = ctypes.CDLL(str(so))
        lib.mcu_geo_terrain_open.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p]
        lib.mcu_geo_terrain_open.restype = ctypes.c_bool
        lib.mcu_geo_terrain_decode_block.argtypes = [
            ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint, ctypes.POINTER(ctypes.c_int16),
        ]
        lib.mcu_geo_terrain_decode_block.restype = ctypes.c_bool
        lib.mcu_geo_terrain_hae_e7_m.argtypes = [
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32, ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_hae_e7_m.restype = ctypes.c_bool
        lib.mcu_geo_terrain_block_max_e7_m.argtypes = [
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32, ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_block_max_e7_m.restype = ctypes.c_bool

        words = np.frombuffer(blob, dtype="<u4").copy()  # guaranteed >= 4-byte aligned
        handle = TerrainHandle()
        ok = lib.mcu_geo_terrain_open(words.ctypes.data, words.nbytes, ctypes.byref(handle))
        if not ok:
            raise AssertionError("mcu_geo_terrain_open() rejected freshly encoded tile")

        rows, cols = q_grid.shape
        lat_s, lon_w, span_e7, rc_word, cfg = struct.unpack("<iiIII", blob[4:24])
        b = cfg & 0xFF
        nt_r, nt_c = rows // b, cols // b
        buf = (ctypes.c_int16 * (b * b))()
        decoded = np.empty_like(q_grid)
        for tr in range(nt_r):
            for tc in range(nt_c):
                if not lib.mcu_geo_terrain_decode_block(ctypes.byref(handle), tr, tc, buf):
                    raise AssertionError(f"decode_block({tr}, {tc}) failed")
                decoded[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b] = np.ctypeslib.as_array(buf).reshape(b, b)

        if not np.array_equal(decoded, q_grid):
            diff = np.argwhere(decoded != q_grid)
            r0, c0 = int(diff[0, 0]), int(diff[0, 1])
            raise AssertionError(
                f"Decoded grid mismatch at ({r0}, {c0}): got {decoded[r0, c0]}, expected {q_grid[r0, c0]}"
            )

        # Verify safety error bounds against unquantized HAE grid
        q_step_m = q_step_mm * 1e-3
        dec_m = decoded.astype(np.float64) * q_step_m
        err = dec_m - hae_m.astype(np.float64)
        min_err = float(err.min())
        max_err = float(err.max())
        if quant_mode == "ceil" and min_err < -1e-5:
            raise AssertionError(f"Ceil quantization under-predicted terrain by {-min_err:.6f} m")

        # Spot-check point and block-max queries across 500 deterministic coordinates
        rng = np.random.default_rng(2026)
        lat_n = lat_s + span_e7
        out_f = ctypes.c_float()
        bmax_f = ctypes.c_float()
        for _ in range(500):
            r = int(rng.integers(0, rows))
            c = int(rng.integers(0, cols))
            lat_e7 = lat_n - int((r + 0.5) * span_e7 / rows)
            lon_e7 = lon_w + int((c + 0.5) * span_e7 / cols)
            if not lib.mcu_geo_terrain_hae_e7_m(ctypes.byref(handle), lat_e7, lon_e7, ctypes.byref(out_f)):
                raise AssertionError(f"hae_e7_m failed at ({lat_e7}, {lon_e7})")
            exp_m = float(q_grid[r, c]) * q_step_m
            if abs(out_f.value - exp_m) > 1e-3:
                raise AssertionError(f"Point query mismatch at ({r}, {c}): {out_f.value} != {exp_m}")
            if not lib.mcu_geo_terrain_block_max_e7_m(ctypes.byref(handle), lat_e7, lon_e7, ctypes.byref(bmax_f)):
                raise AssertionError(f"block_max_e7_m failed at ({lat_e7}, {lon_e7})")
            tr, tc = r // b, c // b
            exp_bmax = float(q_grid[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b].max()) * q_step_m
            if abs(bmax_f.value - exp_bmax) > 1e-3:
                raise AssertionError(f"Block max mismatch at ({tr}, {tc}): {bmax_f.value} != {exp_bmax}")

        print(
            f"Verified C decoder: 100% of {rows}x{cols} cells exact; "
            f"HAE error range [{min_err:+.4f}, {max_err:+.4f}] m; 500 point & block-max queries OK"
        )


# ---- CLI entrypoint --------------------------------------------------------------------------


def area_max_pool(grid: np.ndarray, factor: int) -> np.ndarray:
    if factor == 1:
        return grid
    r, c = grid.shape
    if r % factor != 0 or c % factor != 0:
        raise ValueError(f"Cannot max-pool {r}x{c} by factor {factor}")
    return grid.reshape(r // factor, factor, c // factor, factor).max(axis=(1, 3))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lat", type=float, required=True, help="South tile latitude in degrees (e.g. 34.0 or 34.4)")
    ap.add_argument("--lon", type=float, required=True, help="West tile longitude in degrees (e.g. -120.0 or -119.8)")
    ap.add_argument("--tile-deg", choices=("1.0", "0.1"), default="1.0", help="Tile span in degrees (default: 1.0)")
    ap.add_argument("--posting", choices=("30m", "90m", "300m"), default="30m", help="Cell posting (default: 30m)")

    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--terrarium-dir", type=Path, help="Cache directory for Mapzen Terrarium PNGs (<dir>/<z>/<x>/<y>.png)")
    src.add_argument("--npz", type=Path, help="Pre-stitched 30 m HAE .npz file (key 'hae_30m'; supports 0.1 deg slicing)")
    src.add_argument("--hgt", type=Path, help="SRTM1/SRTM3 .hgt tile (1 deg x 1 deg)")

    ap.add_argument("--fetch-terrarium", action="store_true", help="Download missing Terrarium tiles into --terrarium-dir")
    ap.add_argument("--zoom", type=int, default=13, help="Mapzen Terrarium zoom level (default: 13)")
    ap.add_argument("--egm2008", type=Path, default=None, help="Path to GeographicLib egm2008-1.pgm (or -5.pgm)")
    ap.add_argument("--egm2008-builtin", action="store_true", help="Use mcu-geo's built-in mcu_geo_egm2008_dct32 instead of PGM")
    ap.add_argument("--no-clamp-ocean-zero", action="store_true", help="Keep negative MSL bathymetry instead of clamping to 0 m MSL")
    ap.add_argument("--save-npz", type=Path, default=None, help="Optional path to cache the stitched 30 m HAE grid as .npz")

    ap.add_argument("--quant-m", type=float, default=2.0, help="Altitude quantization step in metres (default: 2.0)")
    ap.add_argument("--quant-mode", choices=("ceil", "nearest"), default="ceil", help="Quantization rounding mode (default: ceil)")
    ap.add_argument("--block-size", type=int, default=15, help="Block size B in [1, 16] dividing grid dimensions (default: 15)")
    ap.add_argument("--sub-stride", type=int, default=4, help="Blocks per checkpoint in [1, 255] (default: 4)")
    ap.add_argument("--no-block-max", action="store_true", help="Omit inline per-block max delta (disables O(1) block_max)")

    ap.add_argument("--out-bin", type=Path, default=None, help="Output .mgt binary file path")
    ap.add_argument("--out-header", type=Path, default=None, help="Output C header path (static const uint32_t[])")
    ap.add_argument("--symbol", default="mcu_geo_terrain_tile", help="C array symbol name for --out-header")
    ap.add_argument("--verify", action="store_true", help="Compile src/terrain.c and verify 100%% of decoded cells")
    args = ap.parse_args(argv)

    profile_key = (args.tile_deg, args.posting)
    if profile_key not in PROFILES:
        ap.error(
            f"Unsupported profile --tile-deg {args.tile_deg} --posting {args.posting} "
            f"(supported: 1.0 deg @ 30m/90m/300m, 0.1 deg @ 30m)"
        )
    span_e7, target_n, pool_factor = PROFILES[profile_key]
    lat_s_e7 = int(round(args.lat * 1e7))
    lon_w_e7 = int(round(args.lon * 1e7))
    lat_s = lat_s_e7 * 1e-7
    lon_w = lon_w_e7 * 1e-7
    lat_n = (lat_s_e7 + span_e7) * 1e-7
    lon_e = (lon_w_e7 + span_e7) * 1e-7
    clamp_ocean = not args.no_clamp_ocean_zero

    # Step 1: obtain 30 m (or target) WGS84 HAE grid
    if args.npz is not None:
        npz = np.load(args.npz)
        if "hae_30m" not in npz:
            raise ValueError(f"{args.npz} missing required key 'hae_30m'")
        hae_src = npz["hae_30m"].astype(np.float32)
        src_lat_s = float(npz["lat_south"]) if "lat_south" in npz else math.floor(lat_s + 1e-9)
        src_lon_w = float(npz["lon_west"]) if "lon_west" in npz else math.floor(lon_w + 1e-9)
        src_span_e7 = int(round(float(npz["span_deg"]) * 1e7)) if "span_deg" in npz else 10_000_000
        src_n = hae_src.shape[0]
        if hae_src.shape != (src_n, src_n):
            raise ValueError(f"Expected square hae_30m grid in {args.npz}, got {hae_src.shape}")
        if span_e7 == src_span_e7 and lat_s_e7 == int(round(src_lat_s * 1e7)) and lon_w_e7 == int(round(src_lon_w * 1e7)):
            hae_30m = hae_src
        else:
            # Slice sub-tile (e.g. 0.1 deg from a cached 1.0 deg 3600x3600 grid)
            src_lat_n_e7 = int(round(src_lat_s * 1e7)) + src_span_e7
            src_lon_w_e7 = int(round(src_lon_w * 1e7))
            r0 = int(round((src_lat_n_e7 - (lat_s_e7 + span_e7)) * src_n / src_span_e7))
            c0 = int(round((lon_w_e7 - src_lon_w_e7) * src_n / src_span_e7))
            sub_n = int(round(span_e7 * src_n / src_span_e7))
            if r0 < 0 or c0 < 0 or r0 + sub_n > src_n or c0 + sub_n > src_n:
                raise ValueError(
                    f"Requested tile [{lat_s}, {lat_n}]x[{lon_w}, {lon_e}] lies outside {args.npz}"
                )
            hae_30m = hae_src[r0 : r0 + sub_n, c0 : c0 + sub_n]
    else:
        n_30m = target_n * pool_factor
        if args.terrarium_dir is not None:
            if args.fetch_terrarium:
                fetch_terrarium_tiles(args.terrarium_dir, lat_s, lat_n, lon_w, lon_e, args.zoom)
            msl_30m = stitch_terrarium_msl_max(
                args.terrarium_dir, lat_s, lat_n, lon_w, lon_e, n_30m, n_30m,
                zoom=args.zoom, clamp_ocean_zero=clamp_ocean,
            )
        else:
            if args.tile_deg != "1.0":
                ap.error("--hgt input requires --tile-deg 1.0")
            msl_30m = load_srtm_hgt(args.hgt, clamp_ocean_zero=clamp_ocean)
            if msl_30m.shape[0] < target_n or msl_30m.shape[0] % target_n != 0:
                raise ValueError(
                    f"SRTM grid {msl_30m.shape} cannot produce target {target_n}x{target_n}"
                )
            n_30m = msl_30m.shape[0]

        pgm_path = None if args.egm2008_builtin else (args.egm2008 or find_default_egm2008_pgm())
        if pgm_path is not None and not pgm_path.exists():
            raise FileNotFoundError(f"EGM2008 PGM not found: {pgm_path}")
        lat_centers = lat_n - (np.arange(n_30m, dtype=np.float64) + 0.5) * ((lat_n - lat_s) / n_30m)
        lon_centers = lon_w + (np.arange(n_30m, dtype=np.float64) + 0.5) * ((lon_e - lon_w) / n_30m)
        geoid = evaluate_egm2008_grid(lat_centers, lon_centers, pgm_path)
        hae_30m = msl_30m + geoid

        if args.save_npz is not None:
            args.save_npz.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(
                args.save_npz,
                hae_30m=hae_30m,
                msl_30m=msl_30m,
                geoid_30m=geoid,
                lat_south=np.float64(lat_s),
                lon_west=np.float64(lon_w),
                span_deg=np.float64(span_e7 * 1e-7),
            )

    # Step 2: area-max downsample to target posting (preserving terrain-avoidance safety!)
    if hae_30m.shape[0] % target_n != 0 or hae_30m.shape[1] % target_n != 0:
        raise ValueError(f"Source grid {hae_30m.shape} is not divisible by target {target_n}x{target_n}")
    actual_pool = hae_30m.shape[0] // target_n
    hae_grid = area_max_pool(hae_30m, actual_pool)

    # Step 3: encode to MGT1
    q_step_mm = int(round(args.quant_m * 1000.0))
    blob, q_grid, stats = encode_hae_grid(
        hae_grid,
        lat_south_e7=lat_s_e7,
        lon_west_e7=lon_w_e7,
        span_e7=span_e7,
        q_step_mm=q_step_mm,
        quant_mode=args.quant_mode,
        block_size=args.block_size,
        sub_stride=args.sub_stride,
        include_bmax=not args.no_block_max,
        max_pooled=(actual_pool > 1),
    )

    raw_bytes = stats.rows * stats.cols * 2
    bpp = stats.total_bytes * 8.0 / (stats.rows * stats.cols)
    ratio = raw_bytes / stats.total_bytes
    print(
        f"Encoded [{lat_s:.1f}..{lat_n:.1f}N, {lon_w:.1f}..{lon_e:.1f}E] "
        f"{args.tile_deg}deg @ {args.posting} ({stats.rows}x{stats.cols}, B={stats.block_size}, "
        f"s={stats.sub_stride}, q={stats.q_step_mm / 1000:.3g}m {args.quant_mode}):\n"
        f"  Size  : {stats.total_bytes:,} B ({stats.total_bytes / 1024:.2f} KiB) "
        f"= {bpp:.3f} bpp ({ratio:.2f}x vs int16 raw {raw_bytes / 1024:.1f} KiB)\n"
        f"  Split : hdr={stats.header_bytes} B, chk={stats.index_bytes:,} B, "
        f"bits={stats.payload_bytes:,} B (k_dc={stats.k_dc}, k_ac={stats.k_ac}, k_max={stats.k_max})\n"
        f"  Modes : const={stats.n_const:,}, sparse={stats.n_sparse:,}, rice={stats.n_rice:,}\n"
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
        verify_with_c_decoder(blob, q_grid, hae_grid, args.quant_mode, q_step_mm)

    return 0


if __name__ == "__main__":
    sys.exit(main())
