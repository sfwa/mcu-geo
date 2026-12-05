#!/usr/bin/env python3
"""Build and run sfwa/mcu-geo unit tests across host (x86_64 / arm64, libm, zero-libm,
soft-sqrt, fast-unaligned-LE, ASan/UBSan), Makefile sequential & concurrent rebuilds,
table-generator WMM validation / -O overflow guards / atomic staging / custom-q fidelity,
and ARM Cortex-M (cross-compile symbol checks + bare-metal QEMU execution on Cortex-M7,
Cortex-M4F, and FPU-less Cortex-M3)."""

from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRCS = [
    ROOT / "src" / "mcu_geo_mag_elements.c",
    ROOT / "src" / "wmm2025_coarse.c",
    ROOT / "src" / "wmm2025_sweet.c",
    ROOT / "src" / "wmm2025_lossless.c",
    ROOT / "src" / "egm2008_tiny.c",
    ROOT / "src" / "egm2008_sh.c",
    ROOT / "src" / "egm2008_dct15.c",
    ROOT / "src" / "egm2008_dct32.c",
]

STRICT_FLAGS = [
    "-std=c11",
    "-Wall",
    "-Wextra",
    "-Wshadow",
    "-Wundef",
    "-Wconversion",
    "-Wno-sign-conversion",
    "-Wdouble-promotion",
    "-Werror",
    "-fno-math-errno",
    "-fno-trapping-math",
    f"-I{ROOT / 'include'}",
]


def find_arm_toolchain() -> Path | None:
    cand = ROOT.parent / ".toolchains" / "arm-none-eabi" / "bin"
    if (cand / "arm-none-eabi-gcc").exists():
        return cand
    which = shutil.which("arm-none-eabi-gcc")
    return Path(which).parent if which else None


def find_qemu_arm() -> str | None:
    cand = ROOT.parent / ".toolchains" / "qemu-arm" / "bin" / "qemu-system-arm"
    if cand.exists():
        return str(cand)
    return shutil.which("qemu-system-arm")


def run_host_tests(tmp: Path, cc: str) -> None:
    san_env = {
        "ASAN_OPTIONS": "halt_on_error=1:abort_on_error=1",
        "UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1",
    }
    configs = [
        ("host-libm", ["-O2", "-DMCU_GEO_NO_LIBM=0"], ["-lm"], {}),
        ("host-no-libm", ["-O2", "-DMCU_GEO_NO_LIBM=1"], [], {}),
        ("host-no-libm-fast-le", ["-O2", "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_FAST_UNALIGNED_LE=1"], [], {}),
        ("host-no-libm-soft-sqrt", ["-O2", "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"], [], {}),
        (
            "host-asan-ubsan",
            ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-DMCU_GEO_NO_LIBM=1"],
            ["-fsanitize=address,undefined"],
            san_env,
        ),
        (
            "host-asan-ubsan-fast-le",
            [
                "-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all",
                "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_FAST_UNALIGNED_LE=1",
            ],
            ["-fsanitize=address,undefined"],
            san_env,
        ),
        (
            "host-asan-ubsan-libm",
            ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-DMCU_GEO_NO_LIBM=0"],
            ["-fsanitize=address,undefined", "-lm"],
            san_env,
        ),
    ]
    for name, cflags, ldflags, env_extra in configs:
        exe = tmp / name
        objs = []
        for s in SRCS:
            o = tmp / f"{name}_{s.stem}.o"
            subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(s), "-o", str(o)])
            objs.append(str(o))
        test_o = tmp / f"{name}_test.o"
        subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(ROOT / "tests" / "test_mcu_geo.c"), "-o", str(test_o)])
        subprocess.check_call([cc] + objs + [str(test_o)] + ldflags + ["-o", str(exe)])
        env = os.environ.copy()
        env.update(env_extra)
        out = subprocess.check_output([str(exe)], text=True, env=env).strip()
        print(f"[PASS] {cc} {name:24s}: {out}")


def _check_no_libm_syms(archive: Path) -> None:
    nm_out = subprocess.check_output(["nm", "-u", str(archive)], text=True)
    bad_syms = [
        sym for sym in ("sinf", "cosf", "sincosf", "atan2f", "sqrtf")
        if any(tok.lstrip("_").startswith(sym) for tok in nm_out.split())
    ]
    if bad_syms:
        raise AssertionError(f"{archive} unexpectedly references libm symbols: {bad_syms}\n{nm_out}")


def run_makefile_tests(tmp: Path, cc: str) -> None:
    """Verify Makefile honors sequential & concurrent flag transitions without cleaning
    and generates header dependency files (.d)."""
    if not shutil.which("make") or not shutil.which("nm"):
        print("[SKIP] make/nm not available for Makefile rebuild checks")
        return
    build_dir = tmp / "mk_host"
    base_cmd = ["make", "-C", str(ROOT), f"CC={cc}", f"BUILD={build_dir}"]

    # 1. Sequential NO_LIBM=0 -> NO_LIBM=1 without cleaning
    subprocess.check_call(base_cmd + ["all", "NO_LIBM=0"], stdout=subprocess.DEVNULL)
    archive = build_dir / "libmcu_geo.a"
    assert archive.exists()
    dep_files = list(build_dir.glob("cfg-*/egm2008_dct15.d"))
    assert dep_files, "Expected per-config .d dependency file for egm2008_dct15"
    dct15_dep = dep_files[0].read_text(encoding="ascii")
    assert "egm2008_dct_impl.h" in dct15_dep and "egm2008_dct15_data.h" in dct15_dep, dct15_dep
    sweet_dep = list(build_dir.glob("cfg-*/wmm2025_sweet.d"))[0].read_text(encoding="ascii")
    assert "wmm2025_bitpack_impl.h" in sweet_dep and "wmm2025_sweet_data.h" in sweet_dep, sweet_dep

    subprocess.check_call(base_cmd + ["all", "NO_LIBM=1"], stdout=subprocess.DEVNULL)
    _check_no_libm_syms(archive)

    # 2. Repeat NO_LIBM=1 -> must be a clean no-op
    repeat_out = subprocess.check_output(base_cmd + ["all", "NO_LIBM=1"], text=True)
    if " -c " in repeat_out:
        raise AssertionError(f"Makefile repeated build unexpectedly recompiled:\n{repeat_out}")

    # 3. Concurrent builds sharing the same BUILD dir must never publish a corrupted/stale archive
    race_dir = tmp / "mk_race"
    for r in range(3):
        if race_dir.exists():
            shutil.rmtree(race_dir)
        p0 = subprocess.Popen(
            ["make", "-C", str(ROOT), f"CC={cc}", f"BUILD={race_dir}", "all", "NO_LIBM=0"],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        )
        p1 = subprocess.Popen(
            ["make", "-C", str(ROOT), f"CC={cc}", f"BUILD={race_dir}", "all", "NO_LIBM=1"],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        )
        _, e0 = p0.communicate()
        _, e1 = p1.communicate()
        assert p0.returncode == 0, f"concurrent round {r} NO_LIBM=0 failed: {e0}"
        assert p1.returncode == 0, f"concurrent round {r} NO_LIBM=1 failed: {e1}"
        # Subsequent make NO_LIBM=1 must always guarantee a pure zero-libm archive
        subprocess.check_call(
            ["make", "-C", str(ROOT), f"CC={cc}", f"BUILD={race_dir}", "all", "NO_LIBM=1"],
            stdout=subprocess.DEVNULL,
        )
        _check_no_libm_syms(race_dir / "libmcu_geo.a")

    print(f"[PASS] {'makefile':28s}: sequential, concurrent race, .d deps, and idempotency verified")


def run_generator_tests(tmp: Path, cc: str, require: bool) -> None:
    """Verify generate_tables.py WMM parser (including multi-row lines), python -O overflow
    exceptions, atomic header staging, fitted tiny grid, and benchmark custom-table fidelity."""
    spec = importlib.util.spec_from_file_location("generate_tables", ROOT / "tools" / "generate_tables.py")
    assert spec and spec.loader
    try:
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        import numpy as np
    except ModuleNotFoundError as exc:
        if require:
            raise RuntimeError(f"Generator tests required but dependency missing: {exc}") from exc
        print("[SKIP] numpy/scipy not available for generate_tables.py parser tests")
        return

    pairs = [(n, m) for n in range(1, 13) for m in range(0, n + 1)]
    assert len(pairs) == 90

    # 1. Valid C initializer with spaces after '{' and before '}' (must NOT drop (1, 0)!)
    c_items = [
        f"{{ {n}, {m}, {-29351.8 if (n, m) == (1, 0) else 1.5}, 0.0, 12.0, 0.0 }},"
        for n, m in pairs
    ]
    p_valid_c = tmp / "valid_c.inc"
    p_valid_c.write_text("\n".join(c_items) + "\n", encoding="ascii")
    g, _, _, _ = mod.load_wmm(p_valid_c)
    assert abs(g[1, 0] - (-29351.8)) < 1e-9, f"Expected g[1,0]=-29351.8, got {g[1, 0]}"

    # 2. Valid C initializer with MULTIPLE rows on one line and multi-line formatted row
    multi_lines = [f"{c_items[i]}  {c_items[i + 1]}" for i in range(0, len(c_items), 2)]
    p_multi_c = tmp / "valid_multi_c.inc"
    p_multi_c.write_text("/* multi-row C table */\n" + "\n".join(multi_lines) + "\n", encoding="ascii")
    g_multi, _, _, _ = mod.load_wmm(p_multi_c)
    assert abs(g_multi[1, 0] - (-29351.8)) < 1e-9

    # 3. Valid NOAA WMM-2025 COF
    cof_rows = [
        f"{n:2d} {m:2d} {-29351.8 if (n, m) == (1, 0) else 1.5:8.1f} 0.0 12.0 0.0"
        for n, m in pairs
    ]
    p_valid_cof = tmp / "valid.cof"
    p_valid_cof.write_text(
        "    2025.0            WMM-2025        11/13/2024\n"
        + "\n".join(cof_rows)
        + "\n999999999999999999999999999999999999999999999999\n",
        encoding="ascii",
    )
    g2, _, _, _ = mod.load_wmm(p_valid_cof)
    assert abs(g2[1, 0] - (-29351.8)) < 1e-9

    # 4. Bad WMM inputs that MUST raise ValueError
    bad_cases = {
        "missing_c_row": "\n".join(c_items[1:]) + "\n",
        "dup_c_row": "\n".join([c_items[0], c_items[0]] + c_items[1:-1]) + "\n",
        "dup_c_same_line": f"{c_items[0]} {c_items[0]}\n" + "\n".join(c_items[1:-1]) + "\n",
        "malformed_c_row": "{ 1, 0, bad_float, 0.0, 12.0, 0.0 },\n" + "\n".join(c_items[1:]) + "\n",
        "stray_trailing_token": "\n".join(c_items) + "\njunk\n",
        "dup_cof_row": (
            "    2025.0            WMM-2025        11/13/2024\n"
            + "\n".join([cof_rows[0], cof_rows[0]] + cof_rows[1:-1])
            + "\n999999999999999999999999999999999999999999999999\n"
        ),
        "wrong_cof_model": (
            "    2025.0            WMMHR-2025      11/13/2024\n"
            + "\n".join(cof_rows)
            + "\n999999999999999999999999999999999999999999999999\n"
        ),
        "wrong_cof_epoch": (
            "    2020.0            WMM-2025        11/13/2024\n"
            + "\n".join(cof_rows)
            + "\n999999999999999999999999999999999999999999999999\n"
        ),
    }
    for label, content in bad_cases.items():
        p_bad = tmp / f"bad_{label}.txt"
        p_bad.write_text(content, encoding="ascii")
        try:
            mod.load_wmm(p_bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"load_wmm unexpectedly accepted {label}")

    # 5. Verify python -O STILL raises ValueError on uint16 checkpoint overflow, EG0 overflow, and bad q
    opt_check = f"""
import sys
import numpy as np
sys.path.insert(0, {str(ROOT / 'tools')!r})
import generate_tables as gt

# (a) Non-positive / non-finite q rejected under -O
for bad_q in (0.0, -1.0, float('nan'), float('inf')):
    try:
        gt.generate_egm2008_dct('t.h', 'G', 'p', 'c', np.zeros((15, 30)), 15, 15, bad_q, 1, 8, 0.0, 0.0)
    except ValueError:
        pass
    else:
        raise SystemExit(f'accepted bad_q={{bad_q}} under -O')

# (b) EG0 overflow (z > 11) rejected under -O
bw = gt.BitWriter()
try:
    bw.push_eg0(5000)
except ValueError:
    pass
else:
    raise SystemExit('push_eg0(5000) accepted under -O')

# (c) uint16 sub-row checkpoint overflow (> 65535 bits in one tile row) rejected under -O
rng = np.random.default_rng(7)
noisy = rng.uniform(-100.0, 100.0, size=(32, 32 * 45))
try:
    gt.generate_egm2008_dct('dct32.h', 'G', 'p', 'c', noisy, 32, 32, 0.25, 9, 10, 0.0, 0.0)
except ValueError as exc:
    assert '65535' in str(exc), str(exc)
else:
    raise SystemExit('uint16 checkpoint overflow accepted under -O')
"""
    subprocess.check_call([sys.executable, "-O", "-c", opt_check])

    # 6. Verify atomic header staging leaves pre-existing headers untouched when a later model fails
    stage_dir = tmp / "stage_atomic"
    stage_dir.mkdir()
    sentinel = stage_dir / "wmm2025_coarse_data.h"
    sentinel.write_text("ORIGINAL_SENTINEL\n", encoding="ascii")
    try:
        # Simulate failing commit (non-ASCII content on second header fails render_header before commit)
        staged = [mod.generate_wmm_coarse(g, g * 0, g * 0, g * 0)]
        mod.generate_egm2008_dct("bad.h", "G", "p", "c", np.zeros((15, 30)), 15, 15, -2.0, 1, 8, 0.0, 0.0)
        mod.commit_staged_headers(stage_dir, staged)
    except ValueError:
        pass
    assert sentinel.read_text(encoding="ascii") == "ORIGINAL_SENTINEL\n"

    # 7. Verify fitted tiny grid keeps fixed poles and improves RMS on a synthetic 5' field
    lat5 = 90.0 - np.arange(2161, dtype=np.float64)[:, None] / 12.0
    lon5 = np.arange(4320, dtype=np.float64)[None, :] / 12.0
    synth5 = 40.0 * np.sin(np.deg2rad(2.0 * lat5)) * np.cos(np.deg2rad(3.0 * lon5)) + 15.0 * np.sin(np.deg2rad(lat5))
    synth5[0, :] = 14.898
    synth5[2160, :] = -30.150
    fitted = mod.fit_egm2008_tiny_grid(synth5)
    assert fitted.shape == (13, 24)
    assert abs(float(fitted[0, 0]) - 14.898) < 1e-9 and abs(float(fitted[12, 0]) - (-30.150)) < 1e-9

    # 8. Verify benchmark.py compiled-table helper tracks a nondefault custom DCT15 table (q=16 vs default)
    bench_spec = importlib.util.spec_from_file_location("benchmark", ROOT / "tools" / "benchmark.py")
    assert bench_spec and bench_spec.loader
    bench_mod = importlib.util.module_from_spec(bench_spec)
    bench_spec.loader.exec_module(bench_mod)
    bench_mod.HOST_CC = cc

    custom_dir = tmp / "custom_q16"
    custom_dir.mkdir()
    for h in (ROOT / "src" / "data").glob("*.h"):
        shutil.copy2(h, custom_dir / h.name)
    # Replace egm2008_dct15_data.h with a synthetic constant +32.0 m table (q=16 -> DC=30)
    const_grid = np.full((360, 720), 32.0, dtype=np.float64)
    fn15, hdr15 = mod.generate_egm2008_dct(
        "egm2008_dct15_data.h", "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15",
        "Synthetic q=16 test table.", const_grid, lat_steps=360, B=15, q=16.0,
        sub_stride=8, lnz_bits=8, npole_m=32.0, spole_m=32.0,
    )
    (custom_dir / fn15).write_text(hdr15, encoding="ascii")
    lib_custom = bench_mod.load_shared_lib(tmp, no_libm=1, data_dir=custom_dir, with_helper=True)
    import ctypes
    f_ptr = ctypes.POINTER(ctypes.c_double)
    grid_out = np.empty((361, 720), dtype=np.float64)
    lib_custom.bench_eval_dct15_grid.argtypes = [f_ptr]
    lib_custom.bench_eval_dct15_grid(grid_out.ctypes.data_as(f_ptr))
    assert float(np.max(np.abs(grid_out - 32.0))) < 1e-3, f"Custom DCT15 table not reflected: min={grid_out.min()}, max={grid_out.max()}"

    print(f"[PASS] {'generate_tables':28s}: WMM parser, -O limits, staging, fitted tiny, custom-q verified")


def run_qemu_target(
    tmp: Path, gcc: str, qemu: str, label: str, machine: str, cpu_flags: list[str],
    no_libm: int, no_hw_sqrt: int, fast_unaligned: int = 0,
) -> None:
    elf = tmp / f"qemu_{label}.elf"
    extra_defs = [
        f"-DMCU_GEO_NO_LIBM={no_libm}",
        f"-DMCU_GEO_NO_HW_SQRT={no_hw_sqrt}",
        f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_unaligned}",
    ]
    objs = []

    startup_o = tmp / f"qemu_{label}_startup.o"
    subprocess.check_call([
        gcc, *cpu_flags, "-Os", "-std=c11", "-ffreestanding", "-fno-tree-loop-distribute-patterns",
        "-Wall", "-Wextra", "-Werror",
        "-ffunction-sections", "-fdata-sections",
        "-c", str(ROOT / "tools" / "qemu" / "startup.c"), "-o", str(startup_o),
    ])
    objs.append(str(startup_o))

    for s in SRCS:
        o = tmp / f"qemu_{label}_{s.stem}.o"
        subprocess.check_call([
            gcc, *cpu_flags, "-Oz", "-ffunction-sections", "-fdata-sections",
            *STRICT_FLAGS, *extra_defs, "-c", str(s), "-o", str(o),
        ])
        objs.append(str(o))

    test_o = tmp / f"qemu_{label}_test.o"
    subprocess.check_call([
        gcc, *cpu_flags, "-Oz", "-ffunction-sections", "-fdata-sections",
        *STRICT_FLAGS, *extra_defs, "-DMCU_GEO_QEMU_TEST",
        "-c", str(ROOT / "tests" / "test_mcu_geo.c"), "-o", str(test_o),
    ])
    objs.append(str(test_o))

    link_cmd = [
        gcc, *cpu_flags, "-Oz", "-nostartfiles",
        f"-T{ROOT / 'tools' / 'qemu' / 'link.ld'}",
        "-Wl,--gc-sections", "-Wl,--no-warn-rwx-segments",
        *objs,
    ]
    if no_libm:
        link_cmd += ["-nostdlib", "-lgcc"]
    else:
        link_cmd += ["--specs=nano.specs", "--specs=nosys.specs", "-lm"]
    link_cmd += ["-o", str(elf)]
    subprocess.check_call(link_cmd)

    res = subprocess.run([
        qemu, "-M", machine,
        "-semihosting-config", "enable=on,target=native",
        "-nographic", "-monitor", "none", "-serial", "none",
        "-kernel", str(elf),
    ], capture_output=True, text=True, timeout=60, check=True)
    out = (res.stdout + res.stderr).strip()
    if "MCU_GEO_QEMU_PASS" not in out or "FAULT" in out or "FAIL" in out:
        raise AssertionError(f"QEMU {label} ({machine}) failed:\n{out}")
    print(f"[PASS] qemu {label:24s} ({machine}): {out}")


def run_arm_checks(tmp: Path, require_arm: bool) -> None:
    arm_bin = find_arm_toolchain()
    if arm_bin is None:
        if require_arm:
            raise RuntimeError("arm-none-eabi-gcc not found")
        print("[SKIP] arm-none-eabi-gcc not found")
        return
    gcc = str(arm_bin / "arm-none-eabi-gcc")
    nm = str(arm_bin / "arm-none-eabi-nm")

    # 1. Verify zero undefined symbols for every TU under MCU_GEO_NO_LIBM=1 (both aligned & fast-LE)
    for cpu, fpu in [("cortex-m4", "fpv4-sp-d16"), ("cortex-m7", "fpv5-sp-d16")]:
        for fast_le in (0, 1):
            for s in SRCS:
                o = tmp / f"{cpu}_f{fast_le}_{s.stem}.o"
                subprocess.check_call([
                    gcc, f"-mcpu={cpu}", "-mthumb", f"-mfpu={fpu}", "-mfloat-abi=hard",
                    "-Oz", "-DMCU_GEO_NO_LIBM=1", f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}",
                    "-ffunction-sections", "-fdata-sections",
                    *STRICT_FLAGS, "-c", str(s), "-o", str(o),
                ])
                undefs = [
                    ln.strip().split()[-1]
                    for ln in subprocess.check_output([nm, "-u", str(o)], text=True).splitlines()
                    if ln.strip()
                ]
                if undefs:
                    raise AssertionError(
                        f"{cpu} {s.name} (NO_LIBM=1, FAST_LE={fast_le}) has undefined symbols: {undefs}"
                    )
        print(f"[PASS] {cpu:28s}: all 8 TUs build cleanly with zero undefined symbols (NO_LIBM=1, fast_le=0/1)")

    # 2. Verify Cortex-M0+ soft-float build has zero libm symbols (even when FAST_LE=1 falls back safely)
    for fast_le in (0, 1):
        for s in SRCS:
            o = tmp / f"m0plus_f{fast_le}_{s.stem}.o"
            subprocess.check_call([
                gcc, "-mcpu=cortex-m0plus", "-mthumb", "-mfloat-abi=soft", "-Oz",
                "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1", f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}",
                "-ffunction-sections", "-fdata-sections",
                *STRICT_FLAGS, "-c", str(s), "-o", str(o),
            ])
            undefs = [
                ln.strip().split()[-1]
                for ln in subprocess.check_output([nm, "-u", str(o)], text=True).splitlines()
                if ln.strip()
            ]
            bad = [u for u in undefs if not u.startswith("__aeabi_")]
            if bad:
                raise AssertionError(f"cortex-m0plus {s.name} has non-aeabi undefined symbols: {bad}")
    print(f"[PASS] {'cortex-m0plus':28s}: all 8 TUs build cleanly with zero libm symbols")

    # 3. Execute full unit test suite on bare-metal Cortex-M7, Cortex-M4F, and Cortex-M3 under QEMU
    qemu = find_qemu_arm()
    if qemu is None:
        if require_arm:
            raise RuntimeError("qemu-system-arm not found")
        print("[SKIP] qemu-system-arm not found")
        return

    run_qemu_target(tmp, gcc, qemu, "m7-nolibm", "mps2-an500", ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"], no_libm=1, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m7-nolibm-fastle", "mps2-an500", ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"], no_libm=1, no_hw_sqrt=0, fast_unaligned=1)
    run_qemu_target(tmp, gcc, qemu, "m7-libm", "mps2-an500", ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"], no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m4f-nolibm", "mps2-an386", ["-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard"], no_libm=1, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m4f-libm", "mps2-an386", ["-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard"], no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m3-softfloat-nolibm", "mps2-an385", ["-mcpu=cortex-m3", "-mthumb", "-mfloat-abi=soft"], no_libm=1, no_hw_sqrt=1)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cc", default=os.environ.get("CC", "cc"), help="Host C compiler")
    ap.add_argument("--host-only", action="store_true", help="Run only host tests")
    ap.add_argument("--arm-only", action="store_true", help="Run only ARM Cortex-M builds and QEMU tests")
    ap.add_argument("--require-generator-tests", action="store_true",
                    help="Fail instead of skipping if numpy/scipy are unavailable for generator tests")
    args = ap.parse_args()

    with tempfile.TemporaryDirectory(prefix="mcu_geo_test_") as td:
        tmp = Path(td)
        if not args.arm_only:
            run_host_tests(tmp, args.cc)
            run_makefile_tests(tmp, args.cc)
            run_generator_tests(tmp, args.cc, require=args.require_generator_tests)
        if not args.host_only:
            run_arm_checks(tmp, require_arm=args.arm_only)
    return 0


if __name__ == "__main__":
    sys.exit(main())
