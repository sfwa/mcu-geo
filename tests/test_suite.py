#!/usr/bin/env python3
"""Build and run sfwa/mcu-geo unit tests across host (x86_64 / arm64, libm, zero-libm,
soft-sqrt, ASan/UBSan) and ARM Cortex-M (cross-compile symbol checks + bare-metal
QEMU execution on Cortex-M7, Cortex-M4F, and FPU-less Cortex-M3)."""

from __future__ import annotations

import argparse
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
    configs = [
        ("host-libm", ["-O2", "-DMCU_GEO_NO_LIBM=0"], ["-lm"]),
        ("host-no-libm", ["-O2", "-DMCU_GEO_NO_LIBM=1"], []),
        ("host-no-libm-soft-sqrt", ["-O2", "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"], []),
        ("host-asan-ubsan", ["-O1", "-g", "-fsanitize=address,undefined", "-DMCU_GEO_NO_LIBM=1"], ["-fsanitize=address,undefined"]),
    ]
    for name, cflags, ldflags in configs:
        exe = tmp / name
        objs = []
        for s in SRCS:
            o = tmp / f"{name}_{s.stem}.o"
            subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(s), "-o", str(o)])
            objs.append(str(o))
        test_o = tmp / f"{name}_test.o"
        subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(ROOT / "tests" / "test_mcu_geo.c"), "-o", str(test_o)])
        subprocess.check_call([cc] + objs + [str(test_o)] + ldflags + (["-lm"] if "-lm" not in ldflags else []) + ["-o", str(exe)])
        out = subprocess.check_output([str(exe)], text=True).strip()
        print(f"[PASS] {cc} {name:24s}: {out}")


def run_qemu_target(
    tmp: Path, gcc: str, qemu: str, label: str, machine: str, cpu_flags: list[str], no_libm: int, no_hw_sqrt: int
) -> None:
    elf = tmp / f"qemu_{label}.elf"
    extra_defs = [f"-DMCU_GEO_NO_LIBM={no_libm}", f"-DMCU_GEO_NO_HW_SQRT={no_hw_sqrt}"]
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
        # Pure freestanding zero-libm link (only libgcc for soft-float cores)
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

    # 1. Verify zero undefined symbols for every TU under MCU_GEO_NO_LIBM=1 on Cortex-M4F & M7
    for cpu, fpu in [("cortex-m4", "fpv4-sp-d16"), ("cortex-m7", "fpv5-sp-d16")]:
        for s in SRCS:
            o = tmp / f"{cpu}_{s.stem}.o"
            subprocess.check_call([
                gcc, f"-mcpu={cpu}", "-mthumb", f"-mfpu={fpu}", "-mfloat-abi=hard",
                "-Oz", "-DMCU_GEO_NO_LIBM=1",
                "-ffunction-sections", "-fdata-sections",
                *STRICT_FLAGS, "-c", str(s), "-o", str(o),
            ])
            undefs = [
                ln.strip().split()[-1]
                for ln in subprocess.check_output([nm, "-u", str(o)], text=True).splitlines()
                if ln.strip()
            ]
            if undefs:
                raise AssertionError(f"{cpu} {s.name} with MCU_GEO_NO_LIBM=1 has undefined symbols: {undefs}")
        print(f"[PASS] {cpu:28s}: all 8 TUs build cleanly with zero undefined symbols (NO_LIBM=1)")

    # 2. Verify Cortex-M0+ soft-float build has zero libm symbols (only __aeabi_* helpers)
    for s in SRCS:
        o = tmp / f"m0plus_{s.stem}.o"
        subprocess.check_call([
            gcc, "-mcpu=cortex-m0plus", "-mthumb", "-Oz",
            "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1",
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
    run_qemu_target(tmp, gcc, qemu, "m7-libm", "mps2-an500", ["-mcpu=cortex-m7", "-mthumb", "-mfpu=fpv5-sp-d16", "-mfloat-abi=hard"], no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m4f-nolibm", "mps2-an386", ["-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard"], no_libm=1, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m4f-libm", "mps2-an386", ["-mcpu=cortex-m4", "-mthumb", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard"], no_libm=0, no_hw_sqrt=0)
    run_qemu_target(tmp, gcc, qemu, "m3-softfloat-nolibm", "mps2-an385", ["-mcpu=cortex-m3", "-mthumb", "-mfloat-abi=soft"], no_libm=1, no_hw_sqrt=1)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cc", default=os.environ.get("CC", "cc"), help="Host C compiler")
    ap.add_argument("--host-only", action="store_true", help="Run only host tests")
    ap.add_argument("--arm-only", action="store_true", help="Run only ARM Cortex-M builds and QEMU tests")
    args = ap.parse_args()

    with tempfile.TemporaryDirectory(prefix="mcu_geo_test_") as td:
        tmp = Path(td)
        if not args.arm_only:
            run_host_tests(tmp, args.cc)
        if not args.host_only:
            run_arm_checks(tmp, require_arm=args.arm_only)
    return 0


if __name__ == "__main__":
    sys.exit(main())
