#!/usr/bin/env python3
"""Build and run sfwa/mcu-geo tests across host (libm, zero-libm, soft-sqrt, ASan/UBSan)
and ARM Cortex-M4F / Cortex-M7 / Cortex-M0+ cross-compilation checks."""

from __future__ import annotations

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


def run_host_tests(tmp: Path) -> None:
    cc = os.environ.get("CC", "cc")
    configs = [
        ("host-libm", ["-O2", "-DMCU_GEO_NO_LIBM=0"], ["-lm"]),
        ("host-no-libm", ["-O2", "-DMCU_GEO_NO_LIBM=1"], []),
        ("host-no-libm-soft-sqrt", ["-O2", "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"], []),
        ("host-asan-ubsan", ["-O1", "-g", "-fsanitize=address,undefined", "-DMCU_GEO_NO_LIBM=1"], ["-fsanitize=address,undefined"]),
    ]
    for name, cflags, ldflags in configs:
        exe = tmp / name
        # Build library units with strict flags (and no -lm for NO_LIBM builds!)
        objs = []
        for s in SRCS:
            o = tmp / f"{name}_{s.stem}.o"
            subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(s), "-o", str(o)])
            objs.append(str(o))
        # Test harness itself uses <math.h> (fabsf, isfinite) so link -lm only on the harness if needed
        test_o = tmp / f"{name}_test.o"
        subprocess.check_call([cc] + STRICT_FLAGS + cflags + ["-c", str(ROOT / "tests" / "test_mcu_geo.c"), "-o", str(test_o)])
        subprocess.check_call([cc] + objs + [str(test_o)] + ldflags + (["-lm"] if "-lm" not in ldflags else []) + ["-o", str(exe)])
        out = subprocess.check_output([str(exe)], text=True).strip()
        print(f"[PASS] {name:24s}: {out}")


def run_arm_checks(tmp: Path) -> None:
    arm_bin = find_arm_toolchain()
    if arm_bin is None:
        print("[SKIP] arm-none-eabi-gcc not found")
        return
    gcc = str(arm_bin / "arm-none-eabi-gcc")
    nm = str(arm_bin / "arm-none-eabi-nm")

    # Verify EVERY translation unit compiles cleanly and has ZERO undefined symbols with MCU_GEO_NO_LIBM=1!
    for cpu, fpu in [("cortex-m4", "fpv4-sp-d16"), ("cortex-m7", "fpv5-sp-d16")]:
        for s in SRCS:
            o = tmp / f"{cpu}_{s.stem}.o"
            subprocess.check_call([
                gcc, f"-mcpu={cpu}", "-mthumb", f"-mfpu={fpu}", "-mfloat-abi=hard",
                "-Oz", "-DMCU_GEO_NO_LIBM=1",
                "-ffunction-sections", "-fdata-sections",
            ] + STRICT_FLAGS + ["-c", str(s), "-o", str(o)])
            undefs = [
                ln.strip().split()[-1]
                for ln in subprocess.check_output([nm, "-u", str(o)], text=True).splitlines()
                if ln.strip()
            ]
            if undefs:
                raise AssertionError(f"{cpu} {s.name} with MCU_GEO_NO_LIBM=1 has undefined symbols: {undefs}")
        print(f"[PASS] {cpu:24s}: all 8 TUs build cleanly under -Werror with zero undefined symbols (MCU_GEO_NO_LIBM=1)")

    # Also verify Cortex-M0+ build with soft-sqrt (only libgcc __aeabi_* float helpers allowed, zero libm!)
    for s in SRCS:
        o = tmp / f"m0plus_{s.stem}.o"
        subprocess.check_call([
            gcc, "-mcpu=cortex-m0plus", "-mthumb", "-Oz",
            "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1",
            "-ffunction-sections", "-fdata-sections",
        ] + STRICT_FLAGS + ["-c", str(s), "-o", str(o)])
        undefs = [
            ln.strip().split()[-1]
            for ln in subprocess.check_output([nm, "-u", str(o)], text=True).splitlines()
            if ln.strip()
        ]
        bad = [u for u in undefs if not u.startswith("__aeabi_")]
        if bad:
            raise AssertionError(f"cortex-m0plus {s.name} has non-aeabi undefined symbols: {bad}")
    print(f"[PASS] {'cortex-m0plus':24s}: all 8 TUs build cleanly with zero libm symbols")


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="mcu_geo_test_") as td:
        tmp = Path(td)
        run_host_tests(tmp)
        run_arm_checks(tmp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
