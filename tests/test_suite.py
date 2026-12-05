#!/usr/bin/env python3
"""Build and run sfwa/mcu-geo unit tests across host (x86_64 / arm64, libm, zero-libm,
soft-sqrt, fast-unaligned-LE, ASan/UBSan), Makefile sequential/concurrent/pause-race/quote-hash
builds, table-generator WMM validation / -O overflow & f32-bounds guards / atomic directory
publication / fitted profiles / custom-q fidelity, and ARM Cortex-M (GCC + Clang cross-compile
symbol checks + bare-metal QEMU execution including CCR.UNALIGN_TRP=1 alignment-trap tests)."""

from __future__ import annotations

import argparse
import ctypes
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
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


def find_arm_clang(tmp: Path) -> str | None:
    cand = shutil.which("clang")
    if not cand:
        return None
    probe_c = tmp / "_arm_probe.c"
    probe_o = tmp / "_arm_probe.o"
    probe_c.write_text("int probe(void) { return 0; }\n", encoding="ascii")
    res = subprocess.run(
        [
            cand, "--target=arm-none-eabi", "-mcpu=cortex-m7", "-mthumb",
            "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard", "-c", str(probe_c), "-o", str(probe_o),
        ],
        capture_output=True,
    )
    return cand if res.returncode == 0 else None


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
    """Verify Makefile sequential & concurrent transitions, warm pause race under lock,
    quote-safe flag hashing, CFLAGS overrides without -MMD, direct config-lib, and .d deps."""
    if not shutil.which("make") or not shutil.which("nm"):
        print("[SKIP] make/nm not available for Makefile rebuild checks")
        return
    build_dir = tmp / "mk_host"
    base_cmd = ["make", "--no-print-directory", "-C", str(ROOT), f"CC={cc}", f"BUILD={build_dir}"]

    # 1. Quote-safe flag hashing (-include "config debug.h" != -include configdebug.h)
    p1 = subprocess.check_output(
        base_cmd + ['EXTRA_CFLAGS=-include "config debug.h"', "print-config-lib"], text=True
    ).strip()
    p2 = subprocess.check_output(
        base_cmd + ["EXTRA_CFLAGS=-include configdebug.h", "print-config-lib"], text=True
    ).strip()
    assert len(p1.splitlines()) == 1 and len(p2.splitlines()) == 1, (p1, p2)
    assert p1 != p2, f"Quote collision in Makefile config ID: {p1} == {p2}"

    # 2. Ordinary CFLAGS override without -MMD + direct config-lib target
    ovr_dir = tmp / "mk_ovr"
    ovr_cmd = ["make", "--no-print-directory", "-C", str(ROOT), f"CC={cc}", f"BUILD={ovr_dir}", "CFLAGS=-O2 -Iinclude"]
    subprocess.check_call(ovr_cmd + ["config-lib"], stdout=subprocess.DEVNULL)
    ovr_lib = Path(subprocess.check_output(ovr_cmd + ["print-config-lib"], text=True).strip())
    assert ovr_lib.exists() and not (ovr_dir / "libmcu_geo.a").exists()

    # 3. Sequential NO_LIBM=0 -> NO_LIBM=1 without cleaning + .d dependency check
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

    # 4. Repeat NO_LIBM=1 -> zero recompilation
    repeat_out = subprocess.check_output(base_cmd + ["all", "NO_LIBM=1"], text=True)
    if " -c " in repeat_out:
        raise AssertionError(f"Makefile repeated build unexpectedly recompiled:\n{repeat_out}")

    # 5. Warm-build pause-and-resume race: hold .lock while NO_LIBM=1 enters publish-host,
    #    publish NO_LIBM=0 under the lock, release .lock -> NO_LIBM=1 MUST republish cleanly!
    lock = build_dir / ".lock"
    os.mkdir(lock)
    proc = subprocess.Popen(
        base_cmd + ["all", "NO_LIBM=1"], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True
    )
    time.sleep(0.2)
    cfg0 = Path(subprocess.check_output(base_cmd + ["NO_LIBM=0", "print-config-lib"], text=True).strip())
    shutil.copy2(cfg0, archive)
    (build_dir / ".active").write_text(cfg0.parent.name.removeprefix("cfg-") + "\n", encoding="ascii")
    os.rmdir(lock)
    _, err = proc.communicate(timeout=30)
    assert proc.returncode == 0, f"Warm pause race failed: {err}"
    _check_no_libm_syms(archive)

    # 6. Concurrent cold builds sharing the same BUILD dir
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
        subprocess.check_call(
            ["make", "-C", str(ROOT), f"CC={cc}", f"BUILD={race_dir}", "all", "NO_LIBM=1"],
            stdout=subprocess.DEVNULL,
        )
        _check_no_libm_syms(race_dir / "libmcu_geo.a")

    print(f"[PASS] {'makefile':28s}: quote-hash, CFLAGS override, warm pause race & concurrent builds verified")


def run_generator_tests(tmp: Path, cc: str, require: bool) -> None:
    """Verify generate_tables.py WMM parser, python -O limits & float32/int32 bounds,
    atomic directory publication under concurrency, fitted profiles, and custom-q fidelity."""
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

    # 1. Valid C initializer with spaces after '{' and before '}'
    c_items = [
        f"{{ {n}, {m}, {-29351.8 if (n, m) == (1, 0) else 1.5}, 0.0, 12.0, 0.0 }},"
        for n, m in pairs
    ]
    p_valid_c = tmp / "valid_c.inc"
    p_valid_c.write_text("\n".join(c_items) + "\n", encoding="ascii")
    g, _, _, _ = mod.load_wmm(p_valid_c)
    assert abs(g[1, 0] - (-29351.8)) < 1e-9

    # 2. Valid C initializer with multiple rows on one line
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

    # 5. Verify python -O enforces ALL numeric/encoding limits (including 1e100 & 1e-45 f32 bounds)
    opt_check = f"""
import sys
import numpy as np
sys.path.insert(0, {str(ROOT / 'tools')!r})
import generate_tables as gt

# (a) Non-positive, non-finite, float32-overflow (1e100), and float32-underflow (1e-45) q rejected under -O
for bad_q in (0.0, -1.0, float('nan'), float('inf'), 1e100, 1e-45):
    try:
        gt.generate_egm2008_dct('t.h', 'G', 'p', 'c', np.zeros((15, 30)), 15, 15, bad_q, 1, 0.0, 0.0)
    except ValueError:
        pass
    else:
        raise SystemExit(f'accepted bad_q={{bad_q}} under -O')

# (b) Coefficient overflow before int32 narrowing rejected under -O
try:
    gt.generate_egm2008_dct('t.h', 'G', 'p', 'c', np.full((15, 30), 1e10), 15, 15, 1.0, 1, 0.0, 0.0)
except ValueError:
    pass
else:
    raise SystemExit('accepted int32 overflow under -O')

# (c) EG0 overflow (z > 11) rejected under -O
bw = gt.BitWriter()
try:
    bw.push_eg0(5000)
except ValueError:
    pass
else:
    raise SystemExit('push_eg0(5000) accepted under -O')

# (d) uint16 sub-row checkpoint overflow (> 65535 bits in one tile row) rejected under -O
rng = np.random.default_rng(7)
noisy = rng.uniform(-100.0, 100.0, size=(32, 32 * 45))
try:
    gt.generate_egm2008_dct('dct32.h', 'G', 'p', 'c', noisy, 32, 32, 0.25, 9, 0.0, 0.0)
except ValueError as exc:
    assert '65535' in str(exc), str(exc)
else:
    raise SystemExit('uint16 checkpoint overflow accepted under -O')
"""
    subprocess.check_call([sys.executable, "-O", "-c", opt_check])

    # 6. Verify atomic directory-swap publication never produces a mixture under concurrent writers
    pub_dir = tmp / "atomic_pub"
    names = [f"h{i}.h" for i in range(7)]
    mod.commit_staged_headers(pub_dir, [(n, "GEN_0\n") for n in names])
    errors: list[Exception] = []

    def writer(tag: str) -> None:
        try:
            for k in range(15):
                mod.commit_staged_headers(pub_dir, [(n, f"{tag}_{k}\n") for n in names])
        except Exception as exc:
            errors.append(exc)

    t1 = threading.Thread(target=writer, args=("PROF_A",))
    t2 = threading.Thread(target=writer, args=("PROF_B",))
    t1.start()
    t2.start()
    t1.join()
    t2.join()
    assert not errors, f"Concurrent atomic publish failed: {errors}"
    final_vals = {(pub_dir / n).read_text(encoding="ascii") for n in names}
    assert len(final_vals) == 1, f"Mixed table generation published! {final_vals}"

    # Also verify symlink-backed atomic switch
    gen0 = tmp / ".sym_pub.gen.0"
    gen0.mkdir()
    for n in names:
        (gen0 / n).write_text("SYM_0\n", encoding="ascii")
    sym_pub = tmp / "sym_pub"
    os.symlink(gen0.name, sym_pub)
    mod.commit_staged_headers(sym_pub, [(n, "SYM_1\n") for n in names])
    assert sym_pub.is_symlink()
    assert sym_pub.resolve() != gen0.resolve() and not gen0.exists()
    assert {(sym_pub / n).read_text(encoding="ascii") for n in names} == {"SYM_1\n"}

    # 7. Verify fitted tiny & fitted DCT15 preserve fixed poles
    lat5 = 90.0 - np.arange(2161, dtype=np.float64)[:, None] / 12.0
    lon5 = np.arange(4320, dtype=np.float64)[None, :] / 12.0
    synth5 = 40.0 * np.sin(np.deg2rad(2.0 * lat5)) * np.cos(np.deg2rad(3.0 * lon5)) + 15.0 * np.sin(np.deg2rad(lat5))
    synth5[0, :] = 14.898
    synth5[2160, :] = -30.150
    fitted_tiny = mod.fit_egm2008_tiny_grid(synth5)
    assert fitted_tiny.shape == (13, 24)
    assert abs(float(fitted_tiny[0, 0]) - 14.898) < 1e-9 and abs(float(fitted_tiny[12, 0]) - (-30.150)) < 1e-9
    fitted_d15 = mod.fit_egm2008_dct15_grid(synth5)
    assert fitted_d15.shape == (360, 720)
    assert abs(float(fitted_d15[0, 0]) - 14.898) < 1e-9

    # 8. Verify benchmark.py compiled-table helper tracks a nondefault custom DCT15 table (q=16)
    bench_spec = importlib.util.spec_from_file_location("benchmark", ROOT / "tools" / "benchmark.py")
    assert bench_spec and bench_spec.loader
    bench_mod = importlib.util.module_from_spec(bench_spec)
    bench_spec.loader.exec_module(bench_mod)
    bench_mod.HOST_CC = cc

    custom_dir = tmp / "custom_q16"
    custom_dir.mkdir()
    for h in (ROOT / "src" / "data").glob("*.h"):
        shutil.copy2(h, custom_dir / h.name)
    const_grid = np.full((360, 720), 32.0, dtype=np.float64)
    fn15, hdr15 = mod.generate_egm2008_dct(
        "egm2008_dct15_data.h", "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15",
        "Synthetic q=16 test table.", const_grid, lat_steps=360, B=15, q=16.0,
        sub_stride=8, npole_m=32.0, spole_m=32.0,
    )
    (custom_dir / fn15).write_text(hdr15, encoding="ascii")
    lib_custom = bench_mod.load_shared_lib(tmp, no_libm=1, data_dir=custom_dir, with_helper=True)
    f_ptr = ctypes.POINTER(ctypes.c_double)
    grid_out = np.empty((361, 720), dtype=np.float64)
    lib_custom.bench_eval_dct15_grid.argtypes = [f_ptr]
    lib_custom.bench_eval_dct15_grid(grid_out.ctypes.data_as(f_ptr))
    assert float(np.max(np.abs(grid_out - 32.0))) < 1e-3

    print(f"[PASS] {'generate_tables':28s}: WMM parser, -O/f32 limits, atomic swap, fitted profiles & custom-q verified")


def run_qemu_target(
    tmp: Path, link_gcc: str, compile_cc: str, qemu: str, label: str, machine: str,
    compile_flags: list[str], link_cpu_flags: list[str], no_libm: int, no_hw_sqrt: int,
    fast_unaligned: int = 0, trap_unaligned: bool = False, expect_fault: bool = False,
) -> None:
    elf = tmp / f"qemu_{label}.elf"
    extra_defs = [
        f"-DMCU_GEO_NO_LIBM={no_libm}",
        f"-DMCU_GEO_NO_HW_SQRT={no_hw_sqrt}",
        f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_unaligned}",
    ]
    objs = []

    startup_o = tmp / f"qemu_{label}_startup.o"
    startup_cmd = [
        link_gcc, *link_cpu_flags, "-Os", "-std=c11", "-ffreestanding", "-fno-tree-loop-distribute-patterns",
        "-Wall", "-Wextra", "-Werror", "-ffunction-sections", "-fdata-sections",
    ]
    if trap_unaligned:
        startup_cmd.append("-DMCU_GEO_QEMU_TRAP_UNALIGNED")
    startup_cmd += ["-c", str(ROOT / "tools" / "qemu" / "startup.c"), "-o", str(startup_o)]
    subprocess.check_call(startup_cmd)
    objs.append(str(startup_o))

    for s in SRCS:
        o = tmp / f"qemu_{label}_{s.stem}.o"
        subprocess.check_call([
            compile_cc, *compile_flags, "-ffunction-sections", "-fdata-sections",
            *STRICT_FLAGS, *extra_defs, "-c", str(s), "-o", str(o),
        ])
        objs.append(str(o))

    test_o = tmp / f"qemu_{label}_test.o"
    subprocess.check_call([
        compile_cc, *compile_flags, "-ffunction-sections", "-fdata-sections",
        *STRICT_FLAGS, *extra_defs, "-DMCU_GEO_QEMU_TEST",
        "-c", str(ROOT / "tests" / "test_mcu_geo.c"), "-o", str(test_o),
    ])
    objs.append(str(test_o))

    link_cmd = [
        link_gcc, *link_cpu_flags, "-Oz", "-nostartfiles",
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
    if expect_fault:
        if "FAULT" not in out:
            raise AssertionError(f"QEMU {label} expected FAULT under CCR.UNALIGN_TRP=1, got:\n{out}")
        print(f"[PASS] qemu {label:24s} ({machine}): verified CCR.UNALIGN_TRP=1 traps ({out})")
        return
    if "MCU_GEO_QEMU_PASS" not in out or "FAULT" in out or "FAIL" in out:
        raise AssertionError(f"QEMU {label} ({machine}) failed:\n{out}")
    print(f"[PASS] qemu {label:24s} ({machine}): {out}")


def run_arm_checks(tmp: Path, require_arm: bool, require_arm_clang: bool) -> None:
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

    m7_cpu = ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"]
    m4_cpu = ["-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard"]
    m3_cpu = ["-mcpu=cortex-m3", "-mthumb", "-mfloat-abi=soft"]

    run_qemu_target(tmp, gcc, gcc, qemu, "m7-nolibm", "mps2-an500", [*m7_cpu, "-Oz"], m7_cpu, no_libm=1, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, gcc, qemu, "m7-nolibm-fastle", "mps2-an500", [*m7_cpu, "-Oz"], m7_cpu, no_libm=1, no_hw_sqrt=0, fast_unaligned=1)
    run_qemu_target(tmp, gcc, gcc, qemu, "m7-nolibm-trap-Oz", "mps2-an500", [*m7_cpu, "-Oz"], m7_cpu, no_libm=1, no_hw_sqrt=0, trap_unaligned=True)
    run_qemu_target(tmp, gcc, gcc, qemu, "m7-nolibm-trap-O2", "mps2-an500", [*m7_cpu, "-O2"], m7_cpu, no_libm=1, no_hw_sqrt=0, trap_unaligned=True)
    run_qemu_target(tmp, gcc, gcc, qemu, "m7-fastle-trap-neg", "mps2-an500", [*m7_cpu, "-Oz"], m7_cpu, no_libm=1, no_hw_sqrt=0, fast_unaligned=1, trap_unaligned=True, expect_fault=True)
    run_qemu_target(tmp, gcc, gcc, qemu, "m7-libm", "mps2-an500", [*m7_cpu, "-Oz"], m7_cpu, no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, gcc, qemu, "m4f-nolibm", "mps2-an386", [*m4_cpu, "-Oz"], m4_cpu, no_libm=1, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, gcc, qemu, "m4f-libm", "mps2-an386", [*m4_cpu, "-Oz"], m4_cpu, no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, gcc, qemu, "m3-softfloat-nolibm", "mps2-an385", [*m3_cpu, "-Oz"], m3_cpu, no_libm=1, no_hw_sqrt=1)

    # 4. ARM Clang alignment-trap tests (CCR.UNALIGN_TRP=1, both -Oz and -O2, with and without -mno-unaligned-access)
    arm_clang = find_arm_clang(tmp)
    if arm_clang is None:
        if require_arm_clang:
            raise RuntimeError("ARM-capable clang not found (--require-arm-clang)")
        print("[SKIP] ARM-capable clang not found for Cortex-M7 Clang alignment-trap tests")
        return
    clang_m7 = ["--target=arm-none-eabi", *m7_cpu, "-fshort-enums"]
    run_qemu_target(tmp, gcc, arm_clang, qemu, "m7-clang-Oz-trap", "mps2-an500", [*clang_m7, "-Oz"], m7_cpu, no_libm=1, no_hw_sqrt=0, trap_unaligned=True)
    run_qemu_target(tmp, gcc, arm_clang, qemu, "m7-clang-O2-trap", "mps2-an500", [*clang_m7, "-O2"], m7_cpu, no_libm=1, no_hw_sqrt=0, trap_unaligned=True)
    run_qemu_target(tmp, gcc, arm_clang, qemu, "m7-clang-Oz-noalign", "mps2-an500", [*clang_m7, "-Oz", "-mno-unaligned-access"], m7_cpu, no_libm=1, no_hw_sqrt=0, trap_unaligned=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cc", default=os.environ.get("CC", "cc"), help="Host C compiler")
    ap.add_argument("--host-only", action="store_true", help="Run only host tests")
    ap.add_argument("--arm-only", action="store_true", help="Run only ARM Cortex-M builds and QEMU tests")
    ap.add_argument("--require-generator-tests", action="store_true",
                    help="Fail instead of skipping if numpy/scipy are unavailable for generator tests")
    ap.add_argument("--require-arm-clang", action="store_true",
                    help="Fail instead of skipping if ARM-capable clang is unavailable")
    args = ap.parse_args()

    with tempfile.TemporaryDirectory(prefix="mcu_geo_test_") as td:
        tmp = Path(td)
        if not args.arm_only:
            run_host_tests(tmp, args.cc)
            run_makefile_tests(tmp, args.cc)
            run_generator_tests(tmp, args.cc, require=args.require_generator_tests)
        if not args.host_only:
            run_arm_checks(tmp, require_arm=args.arm_only, require_arm_clang=args.require_arm_clang)
    return 0


if __name__ == "__main__":
    sys.exit(main())
