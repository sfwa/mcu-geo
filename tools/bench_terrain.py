#!/usr/bin/env python3
"""Benchmark sfwa/mcu-geo terrain compression and bare-metal Cortex-M7 QEMU decode performance.

Encodes real WGS84 HAE terrain grids across all supported profiles (1 deg @ 300 m, 1 deg @ 90 m,
1 deg @ 30 m, and 0.1 deg @ 30 m sub-tiles), verifies 100% of decoded cells against src/terrain.c,
and runs bare-metal Cortex-M7 QEMU (mps2-an500, -icount shift=0) benchmarks measuring exact
instruction counts and stack high-water marks.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import encode_terrain as et  # noqa: E402


QEMU_BENCH_C = r"""
#include "mcu_geo.h"

extern const uint32_t terrain_blob_start[];
extern const uint32_t terrain_blob_end[];

void qemu_print(const char *s);
void qemu_print_u64(uint64_t v);
void qemu_timer_start(void);
uint64_t qemu_instructions(void);
void qemu_stack_paint(void);
uint32_t qemu_stack_used(void);

#define N_SAMPLES 256U

static volatile float sink_f;
static volatile int16_t sink_q;

int main(void)
{
    size_t blob_bytes = (size_t)((const uint8_t *)terrain_blob_end - (const uint8_t *)terrain_blob_start);
    mcu_geo_terrain_t tile;

    /* 1. open() cost & stack */
    qemu_stack_paint();
    qemu_timer_start();
    uint64_t t0 = qemu_instructions();
    bool ok = mcu_geo_terrain_open(terrain_blob_start, blob_bytes, &tile);
    uint64_t t1 = qemu_instructions();
    uint32_t st_open = qemu_stack_used();
    if (!ok) {
        qemu_print("OPEN_FAIL\n");
        return 1;
    }
    uint64_t open_insns = t1 - t0;

    /* Deterministic pseudo-random coordinates across the tile (LCG). */
    int32_t lats[N_SAMPLES];
    int32_t lons[N_SAMPLES];
    uint32_t rng = 0x12345678U;
    for (unsigned i = 0U; i < N_SAMPLES; ++i) {
        rng = rng * 1664525U + 1013904223U;
        uint32_t f_la = rng >> 8U;
        rng = rng * 1664525U + 1013904223U;
        uint32_t f_lo = rng >> 8U;
        lats[i] = tile.lat_south_e7 + (int32_t)(((uint64_t)f_la * tile.span_e7) >> 24U);
        lons[i] = tile.lon_west_e7 + (int32_t)(((uint64_t)f_lo * tile.span_e7) >> 24U);
    }

    /* 2. Random point queries: mcu_geo_terrain_hae_e7_m() mean, min, max, stack */
    float acc = 0.0f;
    uint64_t hae_total = 0U;
    uint64_t hae_max = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < N_SAMPLES; ++i) {
        float h = 0.0f;
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_hae_e7_m(&tile, lats[i], lons[i], &h);
        uint64_t b = qemu_instructions();
        if (!r) {
            qemu_print("HAE_FAIL\n");
            return 1;
        }
        uint64_t d = b - a;
        hae_total += d;
        if (d > hae_max) {
            hae_max = d;
        }
        acc += h;
    }
    uint32_t st_hae = qemu_stack_used();

    /* 3. O(1) block max: mcu_geo_terrain_block_max_e7_m() */
    uint64_t bmax_total = 0U;
    uint64_t bmax_max = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < N_SAMPLES; ++i) {
        float h = 0.0f;
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_block_max_e7_m(&tile, lats[i], lons[i], &h);
        uint64_t b = qemu_instructions();
        if (!r) {
            qemu_print("BMAX_FAIL\n");
            return 1;
        }
        uint64_t d = b - a;
        bmax_total += d;
        if (d > bmax_max) {
            bmax_max = d;
        }
        acc += h;
    }
    uint32_t st_bmax = qemu_stack_used();

    /* 4. TAWS ~5 km x 5 km corridor box max (0.045 deg x 0.045 deg) */
    int32_t box_half = 225000; /* 0.0225 deg ~= 2.5 km */
    uint64_t box_total = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < 64U; ++i) {
        float h = 0.0f;
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_box_max_e7_m(&tile, lats[i] - box_half, lats[i] + box_half,
                                              lons[i] - box_half, lons[i] + box_half, &h);
        uint64_t b = qemu_instructions();
        if (!r) {
            qemu_print("BOX_FAIL\n");
            return 1;
        }
        box_total += (b - a);
        acc += h;
    }
    uint32_t st_box = qemu_stack_used();

    /* 5. Full block decode: mcu_geo_terrain_decode_block() */
    int16_t blk[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE * MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    uint64_t dec_total = 0U;
    uint64_t dec_max = 0U;
    int32_t qsum = 0;
    qemu_stack_paint();
    for (unsigned i = 0U; i < 64U; ++i) {
        unsigned tr = (unsigned)((uint32_t)(lats[i] - tile.lat_south_e7) % tile.nt_r);
        unsigned tc = (unsigned)((uint32_t)(lons[i] - tile.lon_west_e7) % tile.nt_c);
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_decode_block(&tile, tr, tc, blk);
        uint64_t b = qemu_instructions();
        if (!r) {
            qemu_print("DEC_FAIL\n");
            return 1;
        }
        uint64_t d = b - a;
        dec_total += d;
        if (d > dec_max) {
            dec_max = d;
        }
        qsum += blk[0];
    }
    uint32_t st_dec = qemu_stack_used();

    sink_f = acc;
    sink_q = (int16_t)qsum;

    qemu_print("OPEN="); qemu_print_u64(open_insns);
    qemu_print(" ST_OPEN="); qemu_print_u64(st_open);
    qemu_print(" HAE_AVG="); qemu_print_u64(hae_total / N_SAMPLES);
    qemu_print(" HAE_MAX="); qemu_print_u64(hae_max);
    qemu_print(" ST_HAE="); qemu_print_u64(st_hae);
    qemu_print(" BMAX_AVG="); qemu_print_u64(bmax_total / N_SAMPLES);
    qemu_print(" BMAX_MAX="); qemu_print_u64(bmax_max);
    qemu_print(" ST_BMAX="); qemu_print_u64(st_bmax);
    qemu_print(" BOX5K_AVG="); qemu_print_u64(box_total / 64U);
    qemu_print(" ST_BOX="); qemu_print_u64(st_box);
    qemu_print(" DEC_AVG="); qemu_print_u64(dec_total / 64U);
    qemu_print(" DEC_MAX="); qemu_print_u64(dec_max);
    qemu_print(" ST_DEC="); qemu_print_u64(st_dec);
    qemu_print("\n");
    return 0;
}
"""


def find_arm_toolchain() -> Path:
    cand = ROOT.parent / ".toolchains" / "arm-none-eabi" / "bin"
    if (cand / "arm-none-eabi-gcc").exists():
        return cand
    which = shutil.which("arm-none-eabi-gcc")
    if which:
        return Path(which).parent
    raise RuntimeError("arm-none-eabi-gcc not found")


def find_qemu_arm() -> str:
    cand = ROOT.parent / ".toolchains" / "qemu-arm" / "bin" / "qemu-system-arm"
    if cand.exists():
        return str(cand)
    which = shutil.which("qemu-system-arm")
    if which:
        return which
    raise RuntimeError("qemu-system-arm not found")


def run_qemu_terrain_bench(
    tmp: Path, arm_bin: Path, qemu: str, blob: bytes, label: str, opt: str, fast_le: int
) -> dict[str, int]:
    gcc = str(arm_bin / "arm-none-eabi-gcc")
    m7_cpu = ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"]
    bin_path = tmp / f"{label}.mgt"
    bin_path.write_bytes(blob)

    asm_path = tmp / f"{label}_blob.S"
    asm_path.write_text(
        ".section .rodata.terrain_blob, \"a\"\n"
        ".balign 4\n"
        ".global terrain_blob_start\n"
        ".global terrain_blob_end\n"
        "terrain_blob_start:\n"
        f'.incbin "{bin_path}"\n'
        ".balign 4\n"
        "terrain_blob_end:\n",
        encoding="ascii",
    )
    drv_c = tmp / "bench_terrain_qemu.c"
    if not drv_c.exists():
        drv_c.write_text(QEMU_BENCH_C, encoding="ascii")

    startup_o = tmp / "startup.o"
    if not startup_o.exists():
        subprocess.check_call([
            gcc, *m7_cpu, "-Os", "-std=c11", "-ffreestanding", "-fno-tree-loop-distribute-patterns",
            "-ffunction-sections", "-fdata-sections",
            "-c", str(ROOT / "tools" / "qemu" / "startup.c"), "-o", str(startup_o),
        ])

    terrain_o = tmp / f"terrain_{opt.lstrip('-')}_f{fast_le}.o"
    if not terrain_o.exists():
        subprocess.check_call([
            gcc, *m7_cpu, opt, "-std=c11", "-Wall", "-Wextra", "-Werror",
            "-DMCU_GEO_NO_LIBM=1", f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}",
            "-ffunction-sections", "-fdata-sections",
            f"-I{ROOT / 'include'}", "-c", str(ROOT / "src" / "terrain.c"), "-o", str(terrain_o),
        ])

    drv_o = tmp / f"drv_{opt.lstrip('-')}.o"
    if not drv_o.exists():
        subprocess.check_call([
            gcc, *m7_cpu, opt, "-std=c11", "-Wall", "-Wextra", "-Werror",
            "-DMCU_GEO_NO_LIBM=1", "-ffunction-sections", "-fdata-sections",
            f"-I{ROOT / 'include'}", "-c", str(drv_c), "-o", str(drv_o),
        ])

    blob_o = tmp / f"{label}_blob.o"
    subprocess.check_call([gcc, *m7_cpu, "-c", str(asm_path), "-o", str(blob_o)])

    elf = tmp / f"{label}_{opt.lstrip('-')}_f{fast_le}.elf"
    subprocess.check_call([
        gcc, *m7_cpu, opt, "-nostartfiles", f"-T{ROOT / 'tools' / 'qemu' / 'link.ld'}",
        "-Wl,--gc-sections", "-Wl,--no-warn-rwx-segments",
        str(startup_o), str(terrain_o), str(drv_o), str(blob_o),
        "-nostdlib", "-lgcc", "-o", str(elf),
    ])

    res = subprocess.run([
        qemu, "-M", "mps2-an500", "-icount", "shift=0",
        "-semihosting-config", "enable=on,target=native",
        "-nographic", "-monitor", "none", "-serial", "none",
        "-kernel", str(elf),
    ], capture_output=True, text=True, timeout=120, check=True)
    line = (res.stdout + res.stderr).strip().splitlines()[-1]
    if "OPEN=" not in line:
        raise RuntimeError(f"Unexpected QEMU output for {label}:\n{res.stdout}\n{res.stderr}")
    metrics: dict[str, int] = {}
    for tok in line.split():
        k, v = tok.split("=")
        metrics[k] = int(v)
    return metrics


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--npz", type=Path, required=True, help="30 m 1x1 deg HAE .npz file (key 'hae_30m')")
    ap.add_argument("--lat", type=float, default=34.0, help="South tile latitude (default: 34.0)")
    ap.add_argument("--lon", type=float, default=-120.0, help="West tile longitude (default: -120.0)")
    ap.add_argument("--quant-m", type=float, default=2.0, help="Quantization step in metres (default: 2.0)")
    ap.add_argument("--skip-verify", action="store_true", help="Skip full-grid host C verification")
    args = ap.parse_args()

    npz = np.load(args.npz)
    hae_30m = npz["hae_30m"].astype(np.float32)
    q_mm = int(round(args.quant_m * 1000.0))
    lat_s_e7 = int(round(args.lat * 1e7))
    lon_w_e7 = int(round(args.lon * 1e7))

    # Build the 5 representative test profiles on the 1x1 deg SoCal grid:
    #   1) 1.0 deg @ 300 m (360x360, 10x10 area-max)
    #   2) 1.0 deg @ 90 m  (1200x1200, 3x3 area-max)
    #   3) 1.0 deg @ 30 m  (3600x3600, full 1" posting)
    #   4) 0.1 deg @ 30 m  coastal+mountains (Santa Barbara 34.4..34.5N, -119.8..-119.7E)
    #   5) 0.1 deg @ 30 m  steep mountains   (Topatopa/Ojai 34.4..34.5N, -119.1..-119.0E)
    profiles = [
        ("1deg_300m",       et.area_max_pool(hae_30m, 10), lat_s_e7, lon_w_e7, 10_000_000, True),
        ("0.1deg_30m_coast", hae_30m[1800:2160, 720:1080], lat_s_e7 + 4_000_000, lon_w_e7 + 2_000_000, 1_000_000, False),
        ("0.1deg_30m_mtn",  hae_30m[1800:2160, 3240:3600], lat_s_e7 + 4_000_000, lon_w_e7 + 9_000_000, 1_000_000, False),
        ("1deg_90m",        et.area_max_pool(hae_30m, 3),  lat_s_e7, lon_w_e7, 10_000_000, True),
        ("1deg_30m",        hae_30m,                       lat_s_e7, lon_w_e7, 10_000_000, False),
    ]

    arm_bin = find_arm_toolchain()
    qemu = find_qemu_arm()

    with tempfile.TemporaryDirectory(prefix="mcu_geo_tbench_") as td:
        tmp = Path(td)

        # Print src/terrain.c code size across Cortex-M7, M4F, M0+
        print("=== src/terrain.c Flash & RAM Footprint (NO_LIBM=1, -Oz) ===")
        for cpu, fpu, abi in [
            ("cortex-m7", "fpv5-sp-d16", "hard"),
            ("cortex-m4", "fpv4-sp-d16", "hard"),
            ("cortex-m0plus", "", "soft"),
        ]:
            o = tmp / f"size_{cpu}.o"
            cmd = [
                str(arm_bin / "arm-none-eabi-gcc"), f"-mcpu={cpu}", "-mthumb",
                *(["-mfpu=" + fpu] if fpu else []), f"-mfloat-abi={abi}",
                "-Oz", "-std=c11", "-DMCU_GEO_NO_LIBM=1",
                *(["-DMCU_GEO_NO_HW_SQRT=1"] if not fpu else []),
                "-ffunction-sections", "-fdata-sections",
                f"-I{ROOT / 'include'}", "-c", str(ROOT / "src" / "terrain.c"), "-o", str(o),
            ]
            subprocess.check_call(cmd)
            sz_out = subprocess.check_output([str(arm_bin / "arm-none-eabi-size"), str(o)], text=True)
            vals = sz_out.strip().splitlines()[-1].split()
            print(f"  {cpu:14s}: text={int(vals[0]):5d} B, data={vals[1]} B, bss={vals[2]} B")

        for b, stride in [(15, 4), (12, 4)]:
            print(f"\n=== MGT1 Compression & Cortex-M7 QEMU Performance (B={b}, s={stride}, q={args.quant_m:g} m ceil, HAS_BMAX=1) ===")
            print(
                f"{'Profile':17s} | {'Size':>10s} | {'bpp':>5s} | {'Ratio':>5s} | "
                f"{'Oz hae avg/max':>15s} | {'O2 hae avg/max':>15s} | {'O2+LE hae avg':>13s} | "
                f"{'bmax Oz':>7s} | {'5km Oz':>7s} | {'decBlk Oz':>9s} | {'stk':>4s}"
            )
            print("-" * 136)
            for name, grid, la_s, lo_w, sp_e7, pooled in profiles:
                blob, q_grid, st = et.encode_hae_grid(
                    grid, la_s, lo_w, sp_e7, q_step_mm=q_mm, quant_mode="ceil",
                    block_size=b, sub_stride=stride, include_bmax=True, max_pooled=pooled,
                )
                if not args.skip_verify and b == 15:
                    et.verify_with_c_decoder(blob, q_grid, grid, "ceil", q_mm)

                m_oz = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{name}_b{b}", "-Oz", 0)
                m_o2 = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{name}_b{b}", "-O2", 0)
                m_le = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{name}_b{b}", "-O2", 1)

                raw_b = st.rows * st.cols * 2
                bpp = st.total_bytes * 8.0 / (st.rows * st.cols)
                ratio = raw_b / st.total_bytes
                sz_str = f"{st.total_bytes / 1024:.1f} KiB" if st.total_bytes < 1024 * 1024 else f"{st.total_bytes / (1024*1024):.2f} MiB"
                print(
                    f"{name:17s} | {sz_str:>10s} | {bpp:5.2f} | {ratio:4.2f}x | "
                    f"{m_oz['HAE_AVG']:6d} / {m_oz['HAE_MAX']:6d} | "
                    f"{m_o2['HAE_AVG']:6d} / {m_o2['HAE_MAX']:6d} | "
                    f"{m_le['HAE_AVG']:13d} | "
                    f"{m_oz['BMAX_AVG']:7d} | {m_oz['BOX5K_AVG']:7d} | {m_oz['DEC_AVG']:9d} | "
                    f"{m_oz['ST_HAE']:3d}B"
                )
    return 0


if __name__ == "__main__":
    sys.exit(main())
