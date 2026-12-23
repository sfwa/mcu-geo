#!/usr/bin/env python3
"""Benchmark sfwa/mcu-geo MGT1 terrain compression and bare-metal Cortex-M7 QEMU performance.

Encodes real WGS84 HAE terrain grids across the 300 m TAWS area-max base + 30 m pyramid residual
architecture (B=30 default, q=2 m and q=8 m conservative ceil quantization; 1.0 deg @ 300 m,
1.0 deg @ 30 m residual, and 0.1 deg @ 30 m residual sub-tiles), verifies 100% of decoded cells
against src/terrain.c, and runs bare-metal Cortex-M7 QEMU (mps2-an500, -icount shift=0) benchmarks
measuring exact instruction counts and stack high-water marks.
"""

from __future__ import annotations

import argparse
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
#ifdef BENCH_HAS_BASE
extern const uint32_t base_blob_start[];
extern const uint32_t base_blob_end[];
#ifdef BENCH_USE_BASE_CACHE
static int16_t base_cache_buf[360 * 360];
#endif
#endif

void qemu_print(const char *s);
void qemu_print_u64(uint64_t v);
void qemu_timer_start(void);
uint64_t qemu_instructions(void);
void qemu_stack_paint(void);
uint32_t qemu_stack_used(void);

#define N_SAMPLES 256U

static volatile float sink_f;
static float blk_m_buf[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE * MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];

int main(void)
{
    size_t blob_bytes = (size_t)((const uint8_t *)terrain_blob_end - (const uint8_t *)terrain_blob_start);
    mcu_geo_terrain_t tile;
    uint64_t open_insns = 0U;
    uint32_t st_open = 0U;

#ifdef BENCH_HAS_BASE
    size_t base_bytes = (size_t)((const uint8_t *)base_blob_end - (const uint8_t *)base_blob_start);
    mcu_geo_terrain_t base_tile;
    if (!mcu_geo_terrain_open(base_blob_start, base_bytes, &base_tile)) {
        qemu_print("BASE_OPEN_FAIL\n");
        return 1;
    }
    const int16_t *cache_ptr = NULL;
#ifdef BENCH_USE_BASE_CACHE
    if (!mcu_geo_terrain_decode_tile(&base_tile, base_cache_buf)) {
        qemu_print("BASE_DEC_FAIL\n");
        return 1;
    }
    cache_ptr = base_cache_buf;
#endif
    qemu_stack_paint();
    qemu_timer_start();
    uint64_t t0 = qemu_instructions();
    bool ok = mcu_geo_terrain_open_with_base(terrain_blob_start, blob_bytes, &base_tile, cache_ptr, &tile);
    uint64_t t1 = qemu_instructions();
    st_open = qemu_stack_used();
    if (!ok) {
        qemu_print("OPEN_FAIL\n");
        return 1;
    }
    open_insns = t1 - t0;
#else
    qemu_stack_paint();
    qemu_timer_start();
    uint64_t t0 = qemu_instructions();
    bool ok = mcu_geo_terrain_open(terrain_blob_start, blob_bytes, &tile);
    uint64_t t1 = qemu_instructions();
    st_open = qemu_stack_used();
    if (!ok) {
        qemu_print("OPEN_FAIL\n");
        return 1;
    }
    open_insns = t1 - t0;
#endif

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

    /* Random point queries: mcu_geo_terrain_hae_e7_m() */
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

    /* Block max & 5 km x 5 km corridor box max (on tile itself if HAS_BMAX, else on base) */
#ifdef BENCH_HAS_BASE
    const mcu_geo_terrain_t *taws = &base_tile;
#else
    const mcu_geo_terrain_t *taws = &tile;
#endif
    uint64_t bmax_total = 0U;
    uint64_t bmax_max = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < N_SAMPLES; ++i) {
        float h = 0.0f;
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_block_max_e7_m(taws, lats[i], lons[i], &h);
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

    int32_t box_half = 225000; /* 0.0225 deg ~= 2.5 km */
    uint64_t box_total = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < 64U; ++i) {
        float h = 0.0f;
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_box_max_e7_m(taws, lats[i] - box_half, lats[i] + box_half,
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

    /* Full block decode: mcu_geo_terrain_decode_block_m() */
    uint64_t dec_total = 0U;
    uint64_t dec_max = 0U;
    qemu_stack_paint();
    for (unsigned i = 0U; i < 32U; ++i) {
        unsigned tr = (unsigned)((uint32_t)(lats[i] - tile.lat_south_e7) % tile.nt_r);
        unsigned tc = (unsigned)((uint32_t)(lons[i] - tile.lon_west_e7) % tile.nt_c);
        uint64_t a = qemu_instructions();
        bool r = mcu_geo_terrain_decode_block_m(&tile, tr, tc, blk_m_buf);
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
        acc += blk_m_buf[0];
    }
    uint32_t st_dec = qemu_stack_used();

    sink_f = acc;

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
    qemu_print(" DEC_AVG="); qemu_print_u64(dec_total / 32U);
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
    tmp: Path,
    arm_bin: Path,
    qemu: str,
    blob: bytes,
    label: str,
    opt: str,
    fast_le: int,
    base_blob: bytes | None = None,
    use_base_cache: bool = False,
) -> dict[str, int]:
    gcc = str(arm_bin / "arm-none-eabi-gcc")
    m7_cpu = ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"]
    bin_path = tmp / f"{label}.mgt"
    bin_path.write_bytes(blob)

    asm_lines = [
        '.section .terrain_blob, "a"',
        ".balign 4",
        ".global terrain_blob_start",
        ".global terrain_blob_end",
        "terrain_blob_start:",
        f'.incbin "{bin_path}"',
        ".balign 4",
        "terrain_blob_end:",
    ]
    defs = ["-DMCU_GEO_NO_LIBM=1"]
    drv_tag = f"{opt.lstrip('-')}"
    if base_blob is not None:
        base_path = tmp / f"{label}_base.mgt"
        base_path.write_bytes(base_blob)
        asm_lines.extend([
            ".balign 4",
            ".global base_blob_start",
            ".global base_blob_end",
            "base_blob_start:",
            f'.incbin "{base_path}"',
            ".balign 4",
            "base_blob_end:",
        ])
        defs.append("-DBENCH_HAS_BASE=1")
        drv_tag += "_base"
        if use_base_cache:
            defs.append("-DBENCH_USE_BASE_CACHE=1")
            drv_tag += "_cache"

    asm_path = tmp / f"{label}_blob.S"
    asm_path.write_text("\n".join(asm_lines) + "\n", encoding="ascii")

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

    drv_o = tmp / f"drv_{drv_tag}.o"
    if not drv_o.exists():
        subprocess.check_call([
            gcc, *m7_cpu, opt, "-std=c11", "-Wall", "-Wextra", "-Werror",
            *defs, "-ffunction-sections", "-fdata-sections",
            f"-I{ROOT / 'include'}", "-c", str(drv_c), "-o", str(drv_o),
        ])

    blob_o = tmp / f"{label}_blob.o"
    subprocess.check_call([gcc, *m7_cpu, "-c", str(asm_path), "-o", str(blob_o)])

    elf = tmp / f"{label}_{drv_tag}_f{fast_le}.elf"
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
    ], capture_output=True, text=True, timeout=180, check=True)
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
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--npz", type=Path, help="30 m 1x1 deg HAE .npz file (key 'hae_30m')")
    src.add_argument("--hgt", type=Path, help="1x1 deg .hgt / .hgt.gz file")
    ap.add_argument("--source-datum", choices=("egm96", "egm2008", "wgs84"), default="egm96")
    ap.add_argument("--geoid-pgm", type=Path, default=None)
    ap.add_argument("--clamp-negative-msl", action="store_true")
    ap.add_argument("--lat", type=float, default=34.0, help="South tile latitude (default: 34.0)")
    ap.add_argument("--lon", type=float, default=-120.0, help="West tile longitude (default: -120.0)")
    ap.add_argument("--quant-list", default="2,8", help="Comma-separated quant steps in metres (default: 2,8)")
    ap.add_argument("--block-size", type=int, default=30, help="Block size B (default: 30)")
    ap.add_argument("--skip-verify", action="store_true", help="Skip full-grid host C verification")
    args = ap.parse_args()

    if args.npz is not None:
        npz = np.load(args.npz)
        hae_30m = npz["hae_30m"].astype(np.float64)
    else:
        pgm = args.geoid_pgm or et.find_default_geoid_pgm(args.source_datum)
        hae_30m = et.load_hgt_cell_max_hae(
            args.hgt, args.lat, args.lat + 1.0, args.lon, args.lon + 1.0,
            source_datum=args.source_datum, pgm_path=pgm,
            clamp_negative_msl=args.clamp_negative_msl,
        )

    lat_s_e7 = int(round(args.lat * 1e7))
    lon_w_e7 = int(round(args.lon * 1e7))
    b = args.block_size
    stride = 4
    quants = [float(x) for x in args.quant_list.split(",")]

    arm_bin = find_arm_toolchain()
    qemu = find_qemu_arm()

    with tempfile.TemporaryDirectory(prefix="mcu_geo_tbench_") as td:
        tmp = Path(td)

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
                "-fno-math-errno", "-fno-trapping-math",
                f"-I{ROOT / 'include'}", "-c", str(ROOT / "src" / "terrain.c"), "-o", str(o),
            ]
            subprocess.check_call(cmd)
            sz_out = subprocess.check_output([str(arm_bin / "arm-none-eabi-size"), str(o)], text=True)
            vals = sz_out.strip().splitlines()[-1].split()
            print(f"  {cpu:14s}: text={int(vals[0]):5d} B, data={vals[1]} B, bss={vals[2]} B")

        hae_300m = et.area_max_pool(hae_30m, 10)
        sub_coast = hae_30m[1800:2160, 720:1080]   # 34.4..34.5N, -119.8..-119.7E
        sub_mtn = hae_30m[1800:2160, 3240:3600]    # 34.4..34.5N, -119.1..-119.0E

        for q_m in quants:
            q_mm = int(round(q_m * 1000.0))
            q_dct_mm = et.default_q_dct_mm(q_mm)
            print(f"\n=== MGT1 v2 Pyramid Benchmarks (B={b}, s={stride}, q={q_m:g} m ceil, q_dct={q_dct_mm/1000:g} m) ===")
            print(
                f"{'Profile':24s} | {'Size':>10s} | {'bpp':>5s} | {'Ratio':>6s} | "
                f"{'Oz hae avg/max':>15s} | {'O2 hae avg/max':>15s} | {'O2+LE hae avg':>13s} | "
                f"{'bmax Oz':>7s} | {'5km Oz':>7s} | {'decBlk Oz':>9s} | {'stk':>4s}"
            )
            print("-" * 145)

            # 1. Standalone 1 deg @ 300 m TAWS area-max base
            b300, rec300, st300 = et.encode_hae_grid(
                hae_300m, lat_s_e7, lon_w_e7, 10_000_000,
                q_step_mm=q_mm, quant_mode="ceil", block_size=b, sub_stride=stride,
                include_bmax=True, max_pooled=True,
            )
            if not args.skip_verify:
                et.verify_with_c_decoder(b300, rec300, hae_300m, "ceil", q_mm)
            bm, bq = et.decode_standalone_mgt_tile(b300)

            rows_to_bench = [
                ("1deg_300m_TAWS", b300, st300, None, False),
            ]

            # 2. Residual 0.1 deg @ 30 m coastal + mountain & 1 deg @ 30 m (cached & uncached)
            for name, grid, la_s, lo_w, sp_e7, bench_modes in [
                ("0.1deg_30m_coast", sub_coast, lat_s_e7 + 4_000_000, lon_w_e7 + 2_000_000, 1_000_000, [False, True]),
                ("0.1deg_30m_mtn",   sub_mtn,   lat_s_e7 + 4_000_000, lon_w_e7 + 9_000_000, 1_000_000, [False, True]),
                ("1deg_30m_res",     hae_30m,   lat_s_e7,             lon_w_e7,            10_000_000, [False, True]),
            ]:
                blob, rec, st = et.encode_hae_grid(
                    grid, la_s, lo_w, sp_e7, q_step_mm=q_mm, quant_mode="ceil",
                    block_size=b, sub_stride=stride, include_bmax=False, max_pooled=False,
                    base_meta=bm, base_q=bq, q_dct_mm=q_dct_mm,
                )
                if not args.skip_verify:
                    et.verify_with_c_decoder(blob, rec, grid, "ceil", q_mm, base_blob=b300)
                for use_cache in bench_modes:
                    tag = f"{name}_{'cache' if use_cache else '0ram'}"
                    rows_to_bench.append((tag, blob, st, b300, use_cache))

            for tag, blob, st, base_b, use_cache in rows_to_bench:
                m_oz = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{tag}_q{q_mm}", "-Oz", 0, base_b, use_cache)
                m_o2 = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{tag}_q{q_mm}", "-O2", 0, base_b, use_cache)
                m_le = run_qemu_terrain_bench(tmp, arm_bin, qemu, blob, f"{tag}_q{q_mm}", "-O2", 1, base_b, use_cache)
                raw_b = st.rows * st.cols * 2
                bpp = st.total_bytes * 8.0 / (st.rows * st.cols)
                ratio = raw_b / st.total_bytes
                sz_str = f"{st.total_bytes / 1024:.1f} KiB" if st.total_bytes < 1024 * 1024 else f"{st.total_bytes / (1024 * 1024):.2f} MiB"
                print(
                    f"{tag:24s} | {sz_str:>10s} | {bpp:5.2f} | {ratio:5.2f}x | "
                    f"{m_oz['HAE_AVG']:6d} / {m_oz['HAE_MAX']:6d} | "
                    f"{m_o2['HAE_AVG']:6d} / {m_o2['HAE_MAX']:6d} | "
                    f"{m_le['HAE_AVG']:13d} | "
                    f"{m_oz['BMAX_AVG']:7d} | {m_oz['BOX5K_AVG']:7d} | {m_oz['DEC_AVG']:9d} | "
                    f"{m_oz['ST_HAE']:3d}B"
                )
    return 0


if __name__ == "__main__":
    sys.exit(main())
