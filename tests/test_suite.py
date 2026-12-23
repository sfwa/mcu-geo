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
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

try:
    import fcntl
except ImportError:  # pragma: no cover
    fcntl = None  # type: ignore[assignment]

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
    ROOT / "src" / "terrain.c",
    ROOT / "src" / "wgs84.c",
    ROOT / "src" / "isa.c",
    ROOT / "src" / "gnss_time.c",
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
        ("host-no-libm-wmm-lut", ["-O2", "-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_WMM_NORM_LUT=1"], [], {}),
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


WGS84_ACCURACY_C = r"""
#include "mcu_geo.h"
#include <math.h>
#include <stdio.h>

static double err2(const double a[3], double x, double y, double z)
{
    return (a[0] - x) * (a[0] - x) + (a[1] - y) * (a[1] - y) + (a[2] - z) * (a[2] - z);
}

/* Binary64 forward transform in metres: about 1 nm of rounding. */
static void exact(int64_t lat_e8, int64_t lon_e8, int32_t hae_mm, double out[3])
{
    const double rad = 3.14159265358979323846 / 180.0e8, f = 1.0 / 298.257223563;
    const double e2 = f * (2.0 - f), h = (double)hae_mm * 1e-3;
    const double sl = sin((double)lat_e8 * rad), cl = cos((double)lat_e8 * rad);
    const double n = 6378137.0 / sqrt(1.0 - e2 * sl * sl);
    out[0] = (n + h) * cl * cos((double)lon_e8 * rad);
    out[1] = (n + h) * cl * sin((double)lon_e8 * rad);
    out[2] = (n * (1.0 - e2) + h) * sl;
}

static uint64_t rng = 88172645463325252ULL;

static uint64_t next(uint64_t span)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return (rng >> 1) % span;
}

int main(void)
{
    double worst[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (long i = 0; i < 300000; ++i) {
        const int32_t top_mm = (i % 2 == 0) ? 12000000 : 200000000;
        const mcu_geo_lla_e8_t in = {(int64_t)next(18000000001ULL) - 9000000000LL,
                                     (int64_t)next(36000000001ULL) - 18000000000LL,
                                     (int32_t)next((uint64_t)top_mm + 500001ULL) - 500000};
        mcu_geo_ecef_q10_t q;
        mcu_geo_ecef_mm_t m;
        mcu_geo_lla_e8_t o8;
        mcu_geo_lla_e7_t o7, o7m;
        double want[3], got[3], e[5];
        exact(in.lat_e8, in.lon_e8, in.hae_mm, want);
        mcu_geo_wgs84_lla_e8_to_ecef_q10(&in, &q);
        mcu_geo_wgs84_lla_e8_to_ecef_mm(&in, &m);
        const double qx = (double)q.x_q10 / 1024.0, qy = (double)q.y_q10 / 1024.0, qz = (double)q.z_q10 / 1024.0;
        const double mx = (double)m.x_mm / 1000.0, my = (double)m.y_mm / 1000.0, mz = (double)m.z_mm / 1000.0;
        e[0] = err2(want, qx, qy, qz);
        e[1] = err2(want, mx, my, mz);
        if (!mcu_geo_wgs84_ecef_q10_to_lla_e8(&q, &o8) || !mcu_geo_wgs84_ecef_q10_to_lla_e7(&q, &o7) ||
            !mcu_geo_wgs84_ecef_mm_to_lla_e7(&m, &o7m)) {
            return 1;
        }
        exact(o8.lat_e8, o8.lon_e8, o8.hae_mm, got);
        e[2] = err2(got, qx, qy, qz);
        exact((int64_t)o7.lat_e7 * 10LL, (int64_t)o7.lon_e7 * 10LL, o7.hae_mm, got);
        e[3] = err2(got, qx, qy, qz);
        exact((int64_t)o7m.lat_e7 * 10LL, (int64_t)o7m.lon_e7 * 10LL, o7m.hae_mm, got);
        e[4] = err2(got, mx, my, mz);
        for (int k = 0; k < 5; ++k) {
            worst[k] = (e[k] > worst[k]) ? e[k] : worst[k];
        }
    }
    for (int k = 0; k < 5; ++k) {
        printf("%.4f ", 1e3 * sqrt(worst[k]));
    }
    return 0;
}
"""


def run_wgs84_accuracy_tests(tmp: Path, cc: str) -> None:
    """Sweep the WGS84 transforms over the globe against binary64 at the REQ-WGS-HLR-002 limits."""
    src = tmp / "wgs84_accuracy.c"
    src.write_text(WGS84_ACCURACY_C, encoding="ascii")
    names = ("e8->Q10", "e8->mm", "Q10->e8", "Q10->e7", "mm->e7")
    limits_mm = (3.0, 3.0, 3.0, 10.0, 10.0)
    for cfg, flags in (
        ("libm", ["-DMCU_GEO_NO_LIBM=0"]),
        ("no-libm", ["-DMCU_GEO_NO_LIBM=1"]),
        ("no-libm-soft-sqrt", ["-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"]),
    ):
        exe = tmp / f"wgs84_accuracy_{cfg}"
        subprocess.check_call(
            [cc] + STRICT_FLAGS + ["-O2"] + flags + [str(src), str(ROOT / "src" / "wgs84.c"), "-lm", "-o", str(exe)]
        )
        worst = [float(v) for v in subprocess.check_output([str(exe)], text=True).split()]
        assert len(worst) == len(names), f"WGS84 {cfg}: inverse rejected a valid ECEF point"
        for name, got, limit in zip(names, worst, limits_mm):
            assert got <= limit, f"WGS84 {cfg} {name}: worst 3-D error {got} mm exceeds {limit} mm"
        report = ", ".join(f"{n} {w:.2f}" for n, w in zip(names, worst))
        print(f"[PASS] {cc} wgs84-{cfg:18s}: worst 3-D error in mm over 300,000 points: {report}")


WGS84_GEODESIC_C = r"""
#include "mcu_geo.h"
#include <math.h>
#include <stdio.h>

static const double pi = 3.14159265358979323846, a = 6378137.0, f = 1.0 / 298.257223563;

/* Vincenty (1975) inverse in binary64, converged: distance in metres, azimuth and arc in radians. */
static void inverse(double lat1, double lat2, double dlon, double *dist, double *azi, double *arc)
{
    const double u1 = atan2((1.0 - f) * sin(lat1), cos(lat1)), u2 = atan2((1.0 - f) * sin(lat2), cos(lat2));
    const double s1 = sin(u1), c1 = cos(u1), s2 = sin(u2), c2 = cos(u2), ep2 = 1.0 / ((1.0 - f) * (1.0 - f)) - 1.0;
    double lam = dlon, x = 0.0, y = 0.0, ss = 0.0, cs = 1.0, ca2 = 1.0, c2m = 0.0;
    for (int i = 0; i < 40; ++i) {
        y = c2 * sin(lam);
        x = c1 * s2 - s1 * c2 * cos(lam);
        ss = sqrt(x * x + y * y);
        cs = s1 * s2 + c1 * c2 * cos(lam);
        *arc = atan2(ss, cs);
        const double sa = c1 * y / ss;
        ca2 = 1.0 - sa * sa;
        c2m = (ca2 > 1e-15) ? cs - 2.0 * s1 * s2 / ca2 : 0.0;
        const double cc = f / 16.0 * ca2 * (4.0 + f * (4.0 - 3.0 * ca2));
        lam = dlon + (1.0 - cc) * f * sa * (*arc + cc * ss * (c2m + cc * cs * (2.0 * c2m * c2m - 1.0)));
    }
    const double w = ca2 * ep2, aa = 1.0 + w / 16384.0 * (4096.0 + w * (-768.0 + w * (320.0 - 175.0 * w)));
    const double bb = w / 1024.0 * (256.0 + w * (-128.0 + w * (74.0 - 47.0 * w)));
    *azi = atan2(y, x);
    *dist = a * (1.0 - f) * aa * (*arc - bb * ss * (c2m + bb / 4.0 * (cs * (2.0 * c2m * c2m - 1.0) -
            bb / 6.0 * c2m * (4.0 * ss * ss - 3.0) * (4.0 * c2m * c2m - 3.0))));
}

static uint64_t rng = 88172645463325252ULL;

static double uniform(double lo, double hi)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return lo + (hi - lo) * (double)(rng >> 11) / 9007199254740992.0;
}

static void worse(double *worst, double e)
{
    *worst = (fabs(e) > *worst) ? fabs(e) : *worst;
}

int main(void)
{
    const double e7 = pi / 180.0e7;
    double worst[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (long i = 0; i < 200000; ++i) {
        /* A start point, every 64th on a pole, and a leg of 1 to 50 or 50 to 18,000 km. */
        const double lat = (i % 64 == 0) ? copysign(0.5 * pi, uniform(-1.0, 1.0)) : asin(uniform(-1.0, 1.0));
        const double arc = ((i % 2 == 0) ? uniform(1.0, 50.0) : uniform(50.0, 18000.0)) / 6371.0;
        const double brg = uniform(0.0, 2.0 * pi), lon = uniform(-pi, pi);
        const double z2 = sin(lat) * cos(arc) + cos(lat) * sin(arc) * cos(brg);
        const double dl = atan2(sin(brg) * sin(arc), cos(lat) * cos(arc) - sin(lat) * sin(arc) * cos(brg));
        const int32_t lat1 = (int32_t)lrint(lat / e7), lon1 = (int32_t)lrint(lon / e7);
        const int32_t lat2 = (int32_t)lrint(asin(fmax(-1.0, fmin(1.0, z2))) / e7);
        const int32_t lon2 = (int32_t)lrint(remainder(lon + dl, 2.0 * pi) / e7);
        double dist, azi, sigma, dist2, azi2;
        inverse(lat1 * e7, lat2 * e7, remainder(((double)lon2 - lon1) * e7, 2.0 * pi), &dist, &azi, &sigma);
        float b = -1.0f;
        const float d = mcu_geo_wgs84_distance_bearing_e7(lat1, lon1, lat2, lon2, &b);
        if (!(b >= 0.0f && b < 360.0f)) {
            return 1;
        }
        worse(&worst[(dist < 1.0e7) ? 0 : 1], remainder((double)b - azi * 180.0 / pi, 360.0));
        worse(&worst[(dist < 5.0e4) ? 2 : (dist < 1.0e7) ? 3 : 4], (double)d - dist);

        /* The direct problem for the same leg, judged by the inverse from the start to its result. */
        const float b_in = (float)(azi * 180.0 / pi), d_in = (float)dist;
        int32_t lat3, lon3;
        mcu_geo_wgs84_destination_e7(lat1, lon1, b_in, d_in, &lat3, &lon3);
        inverse(lat1 * e7, lat3 * e7, remainder(((double)lon3 - lon1) * e7, 2.0 * pi), &dist2, &azi2, &sigma);
        worse(&worst[(dist < 5.0e4) ? 5 : 6],
              hypot(dist2 - (double)d_in, a * sin(sigma) * remainder(azi2 - (double)b_in * pi / 180.0, 2.0 * pi)));
    }
    for (int k = 0; k < 7; ++k) {
        printf("%.7f ", worst[k]);
    }
    return 0;
}
"""


def run_wgs84_geodesic_tests(tmp: Path, cc: str) -> None:
    """Check distance, initial bearing and destination against binary64 Vincenty at the REQ-WGS-LLR-012 limits."""
    src = tmp / "wgs84_geodesic.c"
    src.write_text(WGS84_GEODESIC_C, encoding="ascii")
    limits = (
        ("bearing to 10,000 km", 5e-4, "deg"), ("to 18,000 km", 0.02, "deg"),
        ("distance to 50 km", 0.02, "m"), ("to 10,000 km", 20.0, "m"), ("to 18,000 km", 250.0, "m"),
        ("destination to 50 km", 0.1, "m"), ("to 18,000 km", 10.0, "m"),
    )
    for cfg, flags in (
        ("libm", ["-DMCU_GEO_NO_LIBM=0"]),
        ("no-libm", ["-DMCU_GEO_NO_LIBM=1"]),
        ("no-libm-soft-sqrt", ["-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"]),
    ):
        exe = tmp / f"wgs84_geodesic_{cfg}"
        subprocess.check_call(
            [cc] + STRICT_FLAGS + ["-O2"] + flags + [str(src), str(ROOT / "src" / "wgs84.c"), "-lm", "-o", str(exe)]
        )
        worst = [float(v) for v in subprocess.check_output([str(exe)], text=True).split()]
        assert len(worst) == len(limits), f"WGS84 {cfg}: bearing outside [0, 360) deg"
        for got, (name, limit, unit) in zip(worst, limits):
            assert got <= limit, f"WGS84 {cfg} {name}: worst error {got} {unit} exceeds {limit} {unit}"
        report = ", ".join(f"{name} {got:.3g} {unit}" for got, (name, _, unit) in zip(worst, limits))
        print(f"[PASS] {cc} geodesic-{cfg:15s}: worst error over 200,000 legs: {report}")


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

    # 1. Quote- and whitespace-safe flag hashing
    p1 = subprocess.check_output(
        base_cmd + ['EXTRA_CFLAGS=-include "config debug.h"', "print-config-lib"], text=True
    ).strip()
    p2 = subprocess.check_output(
        base_cmd + ["EXTRA_CFLAGS=-include configdebug.h", "print-config-lib"], text=True
    ).strip()
    p3 = subprocess.check_output(
        base_cmd + ['EXTRA_CFLAGS=-include "a  b.h"', "print-config-lib"], text=True
    ).strip()
    p4 = subprocess.check_output(
        base_cmd + ['EXTRA_CFLAGS=-include "a b.h"', "print-config-lib"], text=True
    ).strip()
    assert all(len(p.splitlines()) == 1 for p in (p1, p2, p3, p4)), (p1, p2, p3, p4)
    assert p1 != p2, f"Quote collision in Makefile config ID: {p1} == {p2}"
    assert p3 != p4, f"Whitespace-collapse collision in Makefile config ID: {p3} == {p4}"

    # 2. Ordinary CFLAGS override preserves NO_LIBM=1 vs NO_LIBM=0 + direct config-lib target
    ovr_dir = tmp / "mk_ovr"
    ovr_cmd = ["make", "--no-print-directory", "-C", str(ROOT), f"CC={cc}", f"BUILD={ovr_dir}", "CFLAGS=-O2 -Iinclude"]
    ovr_lib0 = Path(subprocess.check_output(ovr_cmd + ["NO_LIBM=0", "print-config-lib"], text=True).strip())
    ovr_lib1 = Path(subprocess.check_output(ovr_cmd + ["NO_LIBM=1", "print-config-lib"], text=True).strip())
    assert ovr_lib0 != ovr_lib1, f"CFLAGS override collapsed NO_LIBM=0/1 config IDs: {ovr_lib0}"
    subprocess.check_call(ovr_cmd + ["NO_LIBM=0", "config-lib"], stdout=subprocess.DEVNULL)
    subprocess.check_call(ovr_cmd + ["NO_LIBM=1", "config-lib"], stdout=subprocess.DEVNULL)
    assert ovr_lib0.exists() and ovr_lib1.exists() and not (ovr_dir / "libmcu_geo.a").exists()
    _check_no_libm_syms(ovr_lib1)
    # Also verify shared archive transition under CFLAGS override
    subprocess.check_call(ovr_cmd + ["NO_LIBM=0", "all"], stdout=subprocess.DEVNULL)
    subprocess.check_call(ovr_cmd + ["NO_LIBM=1", "all"], stdout=subprocess.DEVNULL)
    _check_no_libm_syms(ovr_dir / "libmcu_geo.a")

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

    # 5. Warm-build pause-and-resume race + SIGKILL lock recovery under process-lifetime flock
    lock_path = build_dir / ".publish.lock"
    if fcntl is not None:
        lock_fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o644)
        try:
            fcntl.flock(lock_fd, fcntl.LOCK_EX)
            proc = subprocess.Popen(
                base_cmd + ["all", "NO_LIBM=1"], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True
            )
            time.sleep(0.2)
            cfg0 = Path(subprocess.check_output(base_cmd + ["NO_LIBM=0", "print-config-lib"], text=True).strip())
            shutil.copy2(cfg0, archive)
            (build_dir / ".active").write_text(cfg0.parent.name.removeprefix("cfg-") + "\n", encoding="ascii")
        finally:
            os.close(lock_fd)
        _, err = proc.communicate(timeout=30)
        assert proc.returncode == 0, f"Warm pause race failed: {err}"
        _check_no_libm_syms(archive)

        # SIGKILL a lock-holding publisher process and verify immediate recovery (no stale lock)
        holder = subprocess.Popen(
            [
                sys.executable, "-c",
                f"import fcntl, os, time; fd = os.open({str(lock_path)!r}, os.O_CREAT | os.O_RDWR, 0o644); "
                "fcntl.flock(fd, fcntl.LOCK_EX); print('LOCKED', flush=True); time.sleep(60)",
            ],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        assert holder.stdout is not None and holder.stdout.readline().strip() == "LOCKED"
        holder.kill()
        holder.wait(timeout=10)
        t_rec = time.monotonic()
        subprocess.check_call(base_cmd + ["all", "NO_LIBM=1"], stdout=subprocess.DEVNULL, timeout=15)
        assert time.monotonic() - t_rec < 10.0, "Stale lock recovery took too long after SIGKILL"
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
# (e) WMM bitpack invalid qm/qs/zero-width and sparse DCT coder bounds rejected under -O
g_z = np.zeros((13, 13))
g_z[1, 0] = -29351.8
for bad_qm, bad_qs in ((1e-45, 3.0), (1e100, 3.0), (8.0, 1e-45), (1e6, 3.0)):
    try:
        gt.generate_wmm_bitpack('w.h', 'G', 'p', 'c', g_z, np.zeros((13, 13)), np.zeros((13, 13)), np.zeros((13, 13)), 10, 4, bad_qm, bad_qs, 2027.5)
    except ValueError:
        pass
    else:
        raise SystemExit(f'accepted bad WMM sweet qm={{bad_qm}}, qs={{bad_qs}} under -O')
for fn_call in (lambda: bw.push_ueg0(-1), lambda: bw.push_ueg0(5000), lambda: bw.push_nz_magsign(0), lambda: bw.push_nz_magsign(5000)):
    try:
        fn_call()
    except ValueError:
        pass
    else:
        raise SystemExit('accepted invalid ueg0/magsign under -O')
try:
    gt.generate_egm2008_dct('t.h', 'G', 'p', 'c', np.zeros((15, 30)), 15, 15, 1.0, 1, 0.0, 0.0, dct_format='bogus')
except ValueError:
    pass
else:
    raise SystemExit('accepted invalid dct_format under -O')
"""
    subprocess.check_call([sys.executable, "-O", "-c", opt_check])

    # 6. Verify atomic publication rejects caller-owned files (nested & symlink) without deletion,
    #    never mixes concurrent writers, and never hides/removes out_dir in non-exchange fallback.
    caller_dir = tmp / "caller_owned_pub"
    names = [f"h{i}.h" for i in range(7)]
    mod.commit_staged_headers(caller_dir, [(n, "ORIG\n") for n in names])
    nested = caller_dir / "notes" / "caller-owned.txt"
    nested.parent.mkdir()
    nested.write_text("DO NOT DELETE\n", encoding="ascii")
    try:
        mod.commit_staged_headers(caller_dir, [(n, "NEW\n") for n in names])
    except ValueError as exc:
        assert "notes" in str(exc), str(exc)
    else:
        raise AssertionError("commit_staged_headers overwrote directory containing caller-owned notes/")
    assert nested.read_text(encoding="ascii") == "DO NOT DELETE\n"
    assert {(caller_dir / n).read_text(encoding="ascii") for n in names} == {"ORIG\n"}

    # Symlink pointing to directory with caller-owned file must also be rejected untouched
    sym_caller = tmp / "sym_caller_owned"
    os.symlink(caller_dir.name, sym_caller)
    try:
        mod.commit_staged_headers(sym_caller, [(n, "NEW\n") for n in names])
    except ValueError:
        pass
    else:
        raise AssertionError("commit_staged_headers overwrote symlink pointing to caller-owned files")
    assert sym_caller.is_symlink() and nested.read_text(encoding="ascii") == "DO NOT DELETE\n"

    pub_dir = tmp / "atomic_pub"
    mod.commit_staged_headers(pub_dir, [(n, "GEN_0\n") for n in names])
    errors: list[Exception] = []

    def writer(target: Path, tag: str) -> None:
        try:
            for k in range(15):
                mod.commit_staged_headers(target, [(n, f"{tag}_{k}\n") for n in names])
        except Exception as exc:
            errors.append(exc)

    t1 = threading.Thread(target=writer, args=(pub_dir, "PROF_A"))
    t2 = threading.Thread(target=writer, args=(pub_dir, "PROF_B"))
    t1.start()
    t2.start()
    t1.join()
    t2.join()
    assert not errors, f"Concurrent atomic publish failed: {errors}"
    final_vals = {(pub_dir / n).read_text(encoding="ascii") for n in names}
    assert len(final_vals) == 1, f"Mixed table generation published! {final_vals}"

    # Verify non-RENAME_EXCHANGE fallback keeps out_dir present (zero .bak dirs) under concurrency
    fb_dir = tmp / "fallback_pub"
    mod.commit_staged_headers(fb_dir, [(n, "FB_0\n") for n in names])
    orig_swap = mod._atomic_swap_dirs
    try:
        mod._atomic_swap_dirs = lambda _a, _b: False
        tf1 = threading.Thread(target=writer, args=(fb_dir, "FB_A"))
        tf2 = threading.Thread(target=writer, args=(fb_dir, "FB_B"))
        tf1.start()
        tf2.start()
        tf1.join()
        tf2.join()
    finally:
        mod._atomic_swap_dirs = orig_swap
    assert not errors, f"Concurrent fallback publish failed: {errors}"
    assert fb_dir.is_dir() and not list(tmp.glob(".fallback_pub.bak.*"))
    assert len({(fb_dir / n).read_text(encoding="ascii") for n in names}) == 1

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

    # 8. Verify repeated custom benchmark.py loads in the SAME process and tmp dir never cache stale libs
    bench_spec = importlib.util.spec_from_file_location("benchmark", ROOT / "tools" / "benchmark.py")
    assert bench_spec and bench_spec.loader
    bench_mod = importlib.util.module_from_spec(bench_spec)
    bench_spec.loader.exec_module(bench_mod)
    bench_mod.HOST_CC = cc

    f_ptr = ctypes.POINTER(ctypes.c_double)
    for label, q_val, const_m in (("custom_q16", 16.0, 32.0), ("custom_q64", 64.0, 64.0)):
        custom_dir = tmp / label
        custom_dir.mkdir()
        for h in (ROOT / "src" / "data").glob("*.h"):
            shutil.copy2(h, custom_dir / h.name)
        const_grid = np.full((360, 720), const_m, dtype=np.float64)
        fn15, hdr15 = mod.generate_egm2008_dct(
            "egm2008_dct15_data.h", "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15",
            f"Synthetic q={q_val} test table.", const_grid, lat_steps=360, B=15, q=q_val,
            sub_stride=8, npole_m=const_m, spole_m=const_m,
        )
        (custom_dir / fn15).write_text(hdr15, encoding="ascii")
        lib_custom = bench_mod.load_shared_lib(tmp, no_libm=1, data_dir=custom_dir, with_helper=True)
        eval_fn = lib_custom.mcu_geo_egm2008_dct15
        eval_fn.argtypes = [ctypes.c_float, ctypes.c_float]
        eval_fn.restype = ctypes.c_float
        pt = float(eval_fn(45.0, 150.0))
        assert abs(pt - const_m) < 1e-3, f"{label} returned stale/wrong value {pt} != {const_m}"
        grid_out = np.empty((361, 720), dtype=np.float64)
        lib_custom.bench_eval_dct15_grid.argtypes = [f_ptr]
        lib_custom.bench_eval_dct15_grid(grid_out.ctypes.data_as(f_ptr))
        assert float(np.max(np.abs(grid_out - const_m))) < 1e-3

    # 9. Verify v1 dense (zero-run skip), legacy v1 (no FORMAT macro), and v2 sparse DCT formats
    #    produce bit-identical outputs on nontrivial multi-frequency grids (aligned & fast-LE).
    lat30 = 90.0 - np.arange(360, dtype=np.float64)[:, None] * 0.5
    lon30 = np.arange(720, dtype=np.float64)[None, :] * 0.5
    rich_g30 = (
        45.0 * np.sin(np.deg2rad(2.0 * lat30)) * np.cos(np.deg2rad(3.0 * lon30))
        + 12.0 * np.cos(np.deg2rad(11.0 * lat30 + 7.0 * lon30))
        + 4.0 * np.sin(np.deg2rad(29.0 * lat30 - 17.0 * lon30))
    )
    fn_d, hdr_dense = mod.generate_egm2008_dct(
        "egm2008_dct15_data.h", "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15",
        "Dense v1 test.", rich_g30, lat_steps=360, B=15, q=2.0,
        sub_stride=8, npole_m=14.5, spole_m=-29.5, dct_format="dense",
    )
    _, hdr_sparse = mod.generate_egm2008_dct(
        "egm2008_dct15_data.h", "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15",
        "Sparse v2 test.", rich_g30, lat_steps=360, B=15, q=2.0,
        sub_stride=8, npole_m=14.5, spole_m=-29.5, dct_format="sparse",
    )
    hdr_legacy = "\n".join(ln for ln in hdr_dense.splitlines() if "_FORMAT" not in ln) + "\n"
    dct_libs = {}
    for tag, hdr_txt, fast_le in (
        ("dense_aln", hdr_dense, 0),
        ("dense_fle", hdr_dense, 1),
        ("legacy_aln", hdr_legacy, 0),
        ("sparse_aln", hdr_sparse, 0),
        ("sparse_fle", hdr_sparse, 1),
    ):
        ddir = tmp / f"dct_fmt_{tag}"
        ddir.mkdir()
        for h in (ROOT / "src" / "data").glob("*.h"):
            shutil.copy2(h, ddir / h.name)
        (ddir / fn_d).write_text(hdr_txt, encoding="ascii")
        lib = bench_mod.load_shared_lib(
            tmp, no_libm=1, data_dir=ddir,
            extra_defs=[f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}"],
        )
        fn = lib.mcu_geo_egm2008_dct15
        fn.argtypes = [ctypes.c_float, ctypes.c_float]
        fn.restype = ctypes.c_float
        dct_libs[tag] = fn

    # Check interior, H-seams, V-seams, 4-tile corners, Greenwich wrap, and poles
    test_coords = [
        (90.0, 0.0), (-90.0, 123.0), (89.75, 359.75), (-89.75, 0.0),
        (15.25, 22.25), (15.25, 29.75), (-37.8, 144.9), (0.0, 359.8),
    ]
    rng = np.random.default_rng(42)
    for la, lo in zip(rng.uniform(-89.9, 89.9, size=150), rng.uniform(-180.0, 540.0, size=150)):
        test_coords.append((float(la), float(lo)))
    for la, lo in test_coords:
        ref_v = float(dct_libs["dense_aln"](la, lo))
        for tag, fn in dct_libs.items():
            got = float(fn(la, lo))
            assert got == ref_v, f"DCT format mismatch ({tag}) at ({la}, {lo}): {got} != {ref_v}"

    # 9b. Verify the table facts the evaluator specializes on: entries wider than the 25-bit peek,
    #     occupied lower-triangle anti-diagonals, and a truncated basis; plus rate-distortion
    #     optimized levels, which must save bits and respect the per-tile peak error cap.
    smooth_g30 = 45.0 * np.sin(np.deg2rad(2.0 * lat30)) * np.cos(np.deg2rad(3.0 * lon30))
    # Level +/-200 at (v, u) = (9, 8): 15-bit zero run + 15-bit magnitude + sign = 31-bit entries.
    ty, tx = np.divmod(np.arange(360), 15), np.divmod(np.arange(720), 15)
    basis_g30 = (
        (-1.0) ** (ty[0][:, None] + tx[0][None, :])
        * np.cos(np.pi * 9.0 * (2 * ty[1] + 1) / 30.0)[:, None]
        * np.cos(np.pi * 8.0 * (2 * tx[1] + 1) / 30.0)[None, :]
    )
    wide_g30 = 20.0 + (200.0 * 0.05 * 2.0 / 15.0) * basis_g30
    payload = {}
    for tag, grid, q_t, lam, cap, want, max_err in (
        ("wide", wide_g30, 0.05, 0.0, np.inf, "_UPPER_TRI_ONLY 0\n", 0.05),
        ("smooth", smooth_g30, 2.0, 0.0, np.inf, "_UPPER_TRI_ONLY 1\n", 2.0),
        ("plain", rich_g30, 2.0, 0.0, np.inf, "_FORMAT         2U\n", 5.0),
        ("rdo", rich_g30, 2.0, 0.15, 2.5, "_FORMAT         2U\n", 2.5),
    ):
        _, hdr_t = mod.generate_egm2008_dct(
            fn_d, "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15", f"{tag} test.", grid,
            lat_steps=360, B=15, q=q_t, sub_stride=8, npole_m=14.5, spole_m=-29.5,
            rdo_lambda=lam, rdo_peak_m=cap,
        )
        facts = dict(re.findall(r"#define EGM2008_DCT15_(\w+) +(\d+)U?\n", hdr_t))
        assert want in hdr_t, f"{tag}: expected {want!r} in generated header"
        payload[tag] = int(re.search(r"/\* (\d+) packed bits", hdr_t).group(1))
        if tag == "wide":
            assert facts["MAX_ENTRY_BITS"] == "31", facts
        if tag == "smooth":
            assert int(facts["N_BASIS"]) < 15, facts
        ddir = tmp / f"dct_fact_{tag}"
        ddir.mkdir()
        for h in (ROOT / "src" / "data").glob("*.h"):
            shutil.copy2(h, ddir / h.name)
        (ddir / fn_d).write_text(hdr_t, encoding="ascii")
        for fast_le in (0, 1):
            lib = bench_mod.load_shared_lib(
                tmp, no_libm=1, data_dir=ddir, with_helper=True,
                extra_defs=[f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}"],
            )
            grid_out = np.empty((361, 720), dtype=np.float64)
            lib.bench_eval_dct15_grid.argtypes = [f_ptr]
            lib.bench_eval_dct15_grid(grid_out.ctypes.data_as(f_ptr))
            err = float(np.max(np.abs(grid_out[1:360] - grid[1:360])))
            assert err <= max_err + 1e-3, f"{tag} (fast_le={fast_le}): peak node error {err} m > {max_err} m"
    assert payload["rdo"] < payload["plain"], payload
    x_rdo = rng.laplace(scale=0.6, size=400)
    assert np.array_equal(mod.rdo_sparse_levels(x_rdo, 0.0), np.rint(x_rdo).astype(np.int64))
    lev = mod.rdo_sparse_levels(x_rdo, 0.2)
    assert np.all(np.abs(lev) <= np.abs(np.rint(x_rdo))) and np.count_nonzero(lev) < np.count_nonzero(np.rint(x_rdo))
    try:
        mod.generate_egm2008_dct(
            fn_d, "MCU_GEO_EGM2008_DCT15_DATA_H", "egm2008_dct15", "Too wide.",
            20.0 + (3000.0 * 0.05 * 2.0 / 15.0) * basis_g30,
            lat_steps=360, B=15, q=0.05, sub_stride=8, npole_m=14.5, spole_m=-29.5,
        )
        raise AssertionError("DCT entries beyond the 32-bit peek must be rejected")
    except ValueError as exc:
        assert "32-bit peek" in str(exc), exc

    # 10. Verify WMM output is identical for aligned and fast-LE builds and agrees with the
    #     normalization LUT build, reject coefficient pairs beyond the 32-bit peek, and check a
    #     table at exactly 32 bits per pair against the double-precision reference.
    class Mag(ctypes.Structure):
        _fields_ = [("n", ctypes.c_float), ("e", ctypes.c_float), ("d", ctypes.c_float)]

    lib_wmm_aln = bench_mod.load_shared_lib(tmp, no_libm=1, extra_defs=["-DMCU_GEO_FAST_UNALIGNED_LE=0"])
    lib_wmm_fle = bench_mod.load_shared_lib(tmp, no_libm=1, extra_defs=["-DMCU_GEO_FAST_UNALIGNED_LE=1"])
    lib_wmm_lut = bench_mod.load_shared_lib(tmp, no_libm=1, extra_defs=["-DMCU_GEO_WMM_NORM_LUT=1"])
    for fn_name in ("mcu_geo_wmm2025_sweet", "mcu_geo_wmm2025_lossless"):
        f0 = getattr(lib_wmm_aln, fn_name)
        f1 = getattr(lib_wmm_fle, fn_name)
        for f in (f0, f1):
            f.argtypes = [ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.POINTER(Mag)]
            f.restype = None
        m0, m1 = Mag(), Mag()
        for la, lo, alt, yr in zip(
            rng.uniform(-90.0, 90.0, size=100),
            rng.uniform(-360.0, 720.0, size=100),
            rng.uniform(-1000.0, 100000.0, size=100),
            rng.uniform(2025.0, 2030.0, size=100),
        ):
            f0(float(la), float(lo), float(alt), float(yr), ctypes.byref(m0))
            f1(float(la), float(lo), float(alt), float(yr), ctypes.byref(m1))
            assert (m0.n, m0.e, m0.d) == (m1.n, m1.e, m1.d), f"{fn_name} aligned/fast-LE mismatch"
            f2 = getattr(lib_wmm_lut, fn_name)
            f2.argtypes = f0.argtypes
            f2.restype = None
            f2(float(la), float(lo), float(alt), float(yr), ctypes.byref(m1))
            lut_err = max(abs(m0.n - m1.n), abs(m0.e - m1.e), abs(m0.d - m1.d))
            assert lut_err < 0.12, f"{fn_name} NORM_LUT differs by {lut_err} nT"

    wide_dir = tmp / "wide_wmm"
    wide_dir.mkdir()
    for h in (ROOT / "src" / "data").glob("*.h"):
        shutil.copy2(h, wide_dir / h.name)
    gw = np.zeros((13, 13))
    hw = np.zeros((13, 13))
    gdw = np.zeros((13, 13))
    hdw = np.zeros((13, 13))
    for n in range(1, 13):
        gw[n, 0] = -29351.8 if n == 1 else 25.0 / n
        gdw[n, 0] = 30.0 if n == 1 else 1.5 / n
        for m in range(1, n + 1):
            gw[n, m] = 10.0 / n
            hw[n, m] = -8.0 / n
            gdw[n, m] = 1.0 / n
            hdw[n, m] = -0.5 / n
    def wide_wmm(qm: float, qs: float) -> tuple[str, str]:
        return mod.generate_wmm_bitpack(
            "wmm2025_lossless_data.h", "MCU_GEO_WMM2025_LOSSLESS_DATA_H", "wmm2025_lossless",
            "Wide pair test.", gw, hw, gdw, hdw, N=12, Nsv=12, qm=qm, qs=qs, ref_yr=2025.0,
        )

    try:
        wide_wmm(0.02, 0.05)
        raise AssertionError("WMM pairs beyond the 32-bit peek must be rejected")
    except ValueError as exc:
        assert "32-bit peek" in str(exc), exc
    fn_w, hdr_w = wide_wmm(0.05, 0.05)  # 21-bit g(1,0) + 11-bit secular variation
    (wide_dir / fn_w).write_text(hdr_w, encoding="ascii")
    wide_q = [np.rint(c / 0.05) * 0.05 for c in (gw, hw, gdw, hdw)]
    lw0 = bench_mod.load_shared_lib(tmp, no_libm=1, data_dir=wide_dir, extra_defs=["-DMCU_GEO_FAST_UNALIGNED_LE=0"])
    lw1 = bench_mod.load_shared_lib(tmp, no_libm=1, data_dir=wide_dir, extra_defs=["-DMCU_GEO_FAST_UNALIGNED_LE=1"])
    fw0, fw1 = lw0.mcu_geo_wmm2025_lossless, lw1.mcu_geo_wmm2025_lossless
    for f in (fw0, fw1):
        f.argtypes = [ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.c_float, ctypes.POINTER(Mag)]
        f.restype = None
    m0, m1 = Mag(), Mag()
    for la, lo, yr in ((-37.8, 144.9, 2026.5), (80.0, 0.0, 2025.0), (90.0, 45.0, 2029.0)):
        fw0(la, lo, 0.0, yr, ctypes.byref(m0))
        fw1(la, lo, 0.0, yr, ctypes.byref(m1))
        assert (m0.n, m0.e, m0.d) == (m1.n, m1.e, m1.d), f"Wide WMM pair mismatch: {m0} != {m1}"
        # The reference uses the quantized coefficients, so only float32 rounding is left.
        la_ref = min(la, 89.9999)  # the reference divides by cos(latitude)
        ref = bench_mod.eval_wmm_ref_batch(
            np.array([la_ref]), np.array([lo]), np.array([0.0]), np.array([yr]), *wide_q
        )
        wide_err = max(abs(got - float(want[0])) for got, want in zip((m0.n, m0.e, m0.d), ref))
        assert wide_err < 0.25, f"Wide WMM table differs from the reference by {wide_err} nT at ({la}, {lo}, {yr})"

    print(f"[PASS] {'generate_tables':28s}: WMM parser, -O bounds, caller guard, atomic/fallback, DCT v1/v2 & WMM wide verified")


def _write_test_png_rgb(path: Path, rgb: "np.ndarray", filter_types: list[int]) -> None:  # type: ignore[name-defined]
    """Write an uncompressed/zlib 8-bit RGB PNG using the specified per-row filter types (0..4)."""
    import struct
    import zlib

    h, w, _ = rgb.shape
    bpp = 3
    raw_rows = bytearray()
    prev = bytes(w * bpp)
    for y in range(h):
        ft = filter_types[y % len(filter_types)]
        cur = rgb[y].reshape(-1).tobytes()
        raw_rows.append(ft)
        if ft == 0:
            raw_rows.extend(cur)
        elif ft == 1:
            out = bytearray(len(cur))
            for i, v in enumerate(cur):
                a = cur[i - bpp] if i >= bpp else 0
                out[i] = (v - a) & 0xFF
            raw_rows.extend(out)
        elif ft == 2:
            raw_rows.extend((cur[i] - prev[i]) & 0xFF for i in range(len(cur)))
        elif ft == 3:
            out = bytearray(len(cur))
            for i, v in enumerate(cur):
                a = cur[i - bpp] if i >= bpp else 0
                out[i] = (v - ((a + prev[i]) >> 1)) & 0xFF
            raw_rows.extend(out)
        elif ft == 4:
            out = bytearray(len(cur))
            for i, v in enumerate(cur):
                a = cur[i - bpp] if i >= bpp else 0
                b = prev[i]
                c = prev[i - bpp] if i >= bpp else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                out[i] = (v - pr) & 0xFF
            raw_rows.extend(out)
        else:
            raise ValueError(ft)
        prev = cur

    def _chunk(ctype: bytes, body: bytes) -> bytes:
        crc = zlib.crc32(ctype + body) & 0xFFFFFFFF
        return struct.pack(">I", len(body)) + ctype + body + struct.pack(">I", crc)

    ihdr = struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)
    png = (
        b"\x89PNG\r\n\x1a\n"
        + _chunk(b"IHDR", ihdr)
        + _chunk(b"IDAT", zlib.compress(bytes(raw_rows), level=1))
        + _chunk(b"IEND", b"")
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(png)


def _write_test_geoid_pgm(path: Path, grid_m: "np.ndarray", description: str) -> None:  # type: ignore[name-defined]
    """Write a GeographicLib-compatible 16-bit binary P5 PGM geoid grid."""
    import numpy as np

    h, w = grid_m.shape
    offset = float(np.floor(grid_m.min()) - 1.0)
    span = max(1.0, float(grid_m.max()) - offset + 1.0)
    scale = span / 65000.0
    u16 = np.clip(np.rint((grid_m - offset) / scale), 0, 65535).astype(">u2")
    hdr = (
        f"P5\n"
        f"# Description {description}\n"
        f"# Offset {offset:.6f}\n"
        f"# Scale {scale:.9f}\n"
        f"{w} {h}\n65535\n"
    ).encode("ascii")
    path.write_bytes(hdr + u16.tobytes())


def run_terrain_encoder_tests(tmp: Path, cc: str, require: bool) -> None:
    """Verify tools/encode_terrain.py across 300m+30m B=30 pyramid, q=2/q=8, FAST_UNALIGNED_LE
    parity, datum/post-before-max ordering, void & water-mask policies, Terrarium edge-overlap +
    antimeridian + Web Mercator bounds, DTED lon-thin, and python -O guards."""
    try:
        import numpy as np
    except ImportError:
        if require:
            raise RuntimeError("numpy required for --require-generator-tests")
        print("[SKIP] numpy not installed; skipping terrain encoder tests")
        return

    spec = importlib.util.spec_from_file_location("encode_terrain", ROOT / "tools" / "encode_terrain.py")
    assert spec and spec.loader
    et = importlib.util.module_from_spec(spec)
    sys.modules["encode_terrain"] = et
    spec.loader.exec_module(et)

    # Compile src/terrain.c in both aligned (FAST_UNALIGNED_LE=0) and fast-LE (=1) modes
    class TerrainHandle(ctypes.Structure):
        _fields_ = [("opaque", ctypes.c_uint64 * 32)]

    libs = []
    for fast_le in (0, 1):
        so = tmp / f"libterrain_f{fast_le}.so"
        subprocess.check_call([
            cc, *STRICT_FLAGS, "-O2", "-shared", "-fPIC",
            "-DMCU_GEO_NO_LIBM=1", f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_le}",
            str(ROOT / "src" / "terrain.c"), "-o", str(so),
        ])
        lib = ctypes.CDLL(str(so))
        lib.mcu_geo_terrain_verify_crc.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
        lib.mcu_geo_terrain_verify_crc.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p]
        lib.mcu_geo_terrain_open.restype = ctypes.c_bool
        lib.mcu_geo_terrain_open_with_base.argtypes = [
            ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.mcu_geo_terrain_open_with_base.restype = ctypes.c_bool
        lib.mcu_geo_terrain_decode_tile.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_int16)]
        lib.mcu_geo_terrain_decode_tile.restype = ctypes.c_bool
        lib.mcu_geo_terrain_decode_block.argtypes = [
            ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint, ctypes.POINTER(ctypes.c_int16),
        ]
        lib.mcu_geo_terrain_decode_block.restype = ctypes.c_bool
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
        lib.mcu_geo_terrain_box_max_e7_m.argtypes = [
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
            ctypes.POINTER(ctypes.c_float),
        ]
        lib.mcu_geo_terrain_box_max_e7_m.restype = ctypes.c_bool
        libs.append(lib)

    # 1. Standalone round-trip (B=30, 15, 1, q=2m and q=8m, ceil/nearest, HAS_BMAX=0/1, |e|>4095)
    rng = np.random.default_rng(1234)
    yy, xx = np.mgrid[0:360, 0:360]
    synth = (
        -35.0
        + np.where(xx > 90, 900.0 * np.sin(yy / 45.0) * np.sin(xx / 60.0) + 1200.0, 0.0)
        + np.where(xx > 120, rng.normal(0.0, 12.0, size=(360, 360)), 0.0)
    ).astype(np.float32)
    synth[30:60, 30:60] = -35.0
    synth[40, 40] = 8900.0  # residual > 4095 q-steps: verifies encoder guards SPARSE max_abs <= 4095

    cases = [
        (360, 10_000_000, 30, 4, 2000, "ceil", True, True),
        (360, 10_000_000, 30, 4, 8000, "ceil", True, True),
        (360, 1_000_000, 15, 5, 2000, "nearest", False, False),
        (24, 1_000_000, 1, 3, 2000, "ceil", True, False),
    ]
    for side, span_e7, b, stride, q_mm, qmode, inc_bmax, pooled in cases:
        grid = synth[:side, :side]
        blob, rec_hae, _ = et.encode_hae_grid(
            grid, 340_000_000, -1_200_000_000, span_e7,
            q_step_mm=q_mm, quant_mode=qmode, block_size=b, sub_stride=stride,
            include_bmax=inc_bmax, max_pooled=pooled,
        )
        words = np.frombuffer(blob, dtype="<u4").copy()
        handles = []
        for lib in libs:
            h = TerrainHandle()
            assert lib.mcu_geo_terrain_open(words.ctypes.data, words.nbytes, ctypes.byref(h))
            handles.append(h)

        # Verify decode_tile matches decode_block_m and encoder output across FAST_LE=0/1
        full_q = np.empty((side, side), dtype=np.int16)
        assert libs[0].mcu_geo_terrain_decode_tile(
            ctypes.byref(handles[0]), full_q.ctypes.data_as(ctypes.POINTER(ctypes.c_int16))
        )
        assert np.allclose(full_q.astype(np.float32) * (q_mm * 1e-3), rec_hae, atol=1e-4)

        nt = side // b
        buf0 = (ctypes.c_int16 * (b * b))()
        buf1 = (ctypes.c_int16 * (b * b))()
        for tr in range(nt):
            for tc in range(nt):
                assert libs[0].mcu_geo_terrain_decode_block(ctypes.byref(handles[0]), tr, tc, buf0)
                assert libs[1].mcu_geo_terrain_decode_block(ctypes.byref(handles[1]), tr, tc, buf1)
                a0 = np.ctypeslib.as_array(buf0).reshape(b, b)
                a1 = np.ctypeslib.as_array(buf1).reshape(b, b)
                exp = full_q[tr * b : (tr + 1) * b, tc * b : (tc + 1) * b]
                assert np.array_equal(a0, exp) and np.array_equal(a1, exp)

        if qmode == "ceil":
            err = rec_hae.astype(np.float64) - grid.astype(np.float64)
            assert float(err.min()) >= -1e-5 and float(err.max()) <= q_mm * 1e-3 + 1e-4

        lat_n = 340_000_000 + span_e7
        f0, f1 = ctypes.c_float(), ctypes.c_float()
        for _ in range(60):
            la = int(rng.integers(340_000_000, lat_n + 1))
            lo = int(rng.integers(-1_200_000_000, -1_200_000_000 + span_e7 + 1))
            assert libs[0].mcu_geo_terrain_hae_e7_m(ctypes.byref(handles[0]), la, lo, ctypes.byref(f0))
            assert libs[1].mcu_geo_terrain_hae_e7_m(ctypes.byref(handles[1]), la, lo, ctypes.byref(f1))
            assert f0.value == f1.value
            assert libs[0].mcu_geo_terrain_block_max_e7_m(ctypes.byref(handles[0]), la, lo, ctypes.byref(f0))
            assert libs[1].mcu_geo_terrain_block_max_e7_m(ctypes.byref(handles[1]), la, lo, ctypes.byref(f1))
            assert f0.value == f1.value

    # 2. Pyramid 300m base + 30m residual (both q=2m and q=8m, 1 deg + 0.1 deg sub-tile, cached/uncached, FAST_LE=0/1)
    yy_f, xx_f = np.mgrid[0:360, 0:360]
    fine_01 = (
        400.0
        + 350.0 * np.sin(yy_f / 40.0) * np.cos(xx_f / 45.0)
        + np.where(xx_f > 200, 18.0 * np.sin(yy_f / 6.0), 0.0)
        + np.where(yy_f > 240, rng.normal(0.0, 5.0, size=(360, 360)), 0.0)
    ).astype(np.float64)
    # Build matching 360x360 300m base where [0.2..0.3N, 0.3..0.4E] holds area-max of fine_01
    coarse_base = np.full((360, 360), 400.0, dtype=np.float64)
    coarse_base[72:108, 108:144] = et.area_max_pool(fine_01, 10)
    for q_mm in (2000, 8000):
        b_blob, _, _ = et.encode_hae_grid(
            coarse_base, 340_000_000, -1_200_000_000, 10_000_000,
            q_step_mm=q_mm, block_size=30, include_bmax=True, max_pooled=True,
        )
        bm, bq = et.decode_standalone_mgt_tile(b_blob)
        r_blob, r_rec, r_st = et.encode_hae_grid(
            fine_01, 347_000_000, -1_197_000_000, 1_000_000,
            q_step_mm=q_mm, block_size=30, include_bmax=False,
            base_meta=bm, base_q=bq, q_dct_mm=et.default_q_dct_mm(q_mm),
        )
        assert r_st.n_dct_guard > 0 or r_st.n_const > 0, f"Expected DCT/SKIP blocks in residual: {r_st}"
        et.verify_with_c_decoder(r_blob, r_rec, fine_01, "ceil", q_mm, base_blob=b_blob)

        # Verify FAST_LE=0 vs FAST_LE=1 parity on residual queries
        bw = np.frombuffer(b_blob, dtype="<u4").copy()
        rw = np.frombuffer(r_blob, dtype="<u4").copy()
        bh0, bh1, rh0, rh1 = TerrainHandle(), TerrainHandle(), TerrainHandle(), TerrainHandle()
        assert libs[0].mcu_geo_terrain_open(bw.ctypes.data, bw.nbytes, ctypes.byref(bh0))
        assert libs[1].mcu_geo_terrain_open(bw.ctypes.data, bw.nbytes, ctypes.byref(bh1))
        assert libs[0].mcu_geo_terrain_open_with_base(rw.ctypes.data, rw.nbytes, ctypes.byref(bh0), None, ctypes.byref(rh0))
        assert libs[1].mcu_geo_terrain_open_with_base(rw.ctypes.data, rw.nbytes, ctypes.byref(bh1), None, ctypes.byref(rh1))
        f0, f1 = ctypes.c_float(), ctypes.c_float()
        for _ in range(50):
            la = int(rng.integers(347_000_000, 348_000_001))
            lo = int(rng.integers(-1_197_000_000, -1_196_000_000 + 1))
            assert libs[0].mcu_geo_terrain_hae_e7_m(ctypes.byref(rh0), la, lo, ctypes.byref(f0))
            assert libs[1].mcu_geo_terrain_hae_e7_m(ctypes.byref(rh1), la, lo, ctypes.byref(f1))
            assert f0.value == f1.value

    # 2b. DCT bit-cost search.  The size model must equal the real coder, the state after a sweep must
    #     equal a fresh evaluation of its levels, and more effort must give smaller tiles that decode
    #     within the guarantee (B=30/15, ceil/nearest, residual/standalone).
    lev = np.zeros((60, 225), dtype=np.int32)
    for i, row in enumerate(lev):
        at = rng.choice(225, size=i, replace=False)
        row[at] = rng.choice([-1, 1], size=i) * np.minimum(2.0 ** rng.uniform(0.0, 12.5, size=i), 4095.0).astype(np.int32)
    pos = np.flatnonzero(lev)
    bits = et._sparse_row_bits(pos, np.abs(lev.reshape(-1)[pos]), lev.shape)
    assert bits.tolist() == [et._sparse_encode_stream(row)[0] for row in lev]

    def dct_state(lev_i16, want):  # want: surface to approximate, relative to the window centre
        err = np.einsum("ij,jk->ik", lev_i16.astype(np.float32), basis) - want
        nz = np.flatnonzero(lev_i16)
        c_bits = et._sparse_row_bits(nz, np.abs(lev_i16.reshape(-1)[nz]).astype(np.int32), lev_i16.shape)
        f_bits = et._guard_fix_bits(err, 3.99, 0.25)
        return et._DctState(np.arange(len(err)), lev_i16.copy(), err, c_bits, f_bits, et._dct_block_bits(c_bits, f_bits))

    t15 = et._build_dct_basis_f32(15)
    ad_v, ad_u = et._antidiag_order(15)
    basis = (t15[ad_v][:, :, None] * t15[ad_u][:, None, :]).reshape(225, 225) * np.float32(8.8 * 2.0 / 15.0)
    coef = (rng.normal(size=(50, 225)) * 6.0 * np.exp(-np.arange(225) / 40.0)).astype(np.float32)
    want = np.einsum("ij,jk->ik", coef, basis) + rng.normal(0.0, 1.5, size=(50, 225)).astype(np.float32)
    st = dct_state(np.rint(coef).astype(np.int16), want)
    for cand, grow in ((None, False), (np.abs(coef) > 0.25, True), (None, False)):
        before = st.bits.copy()
        away = coef > 0 if grow else st.lev < 0
        et._sweep_dct_levels(st, st.lev != 0 if cand is None else cand, away, basis, 3.99, 0.25)
        ref = dct_state(st.lev, want)
        assert np.array_equal(st.coef_bits, ref.coef_bits) and np.array_equal(st.bits, et._dct_block_bits(st.coef_bits, st.fix_bits))
        assert np.allclose(st.err, ref.err, atol=2e-3)
        assert np.all(st.bits <= before) and st.bits.sum() < before.sum()

    for b, qmode, residual in ((30, "ceil", True), (15, "nearest", True), (30, "nearest", False), (15, "ceil", False)):
        sizes = []
        for effort in range(et.MAX_DCT_EFFORT + 1):
            blob, rec, st_e = et.encode_hae_grid(
                fine_01, 347_000_000, -1_197_000_000, 1_000_000, q_step_mm=8000, quant_mode=qmode, block_size=b,
                include_bmax=not residual, base_meta=bm if residual else None, base_q=bq if residual else None,
                q_dct_mm=et.default_q_dct_mm(8000), dct_effort=effort,
            )
            assert st_e.n_dct_guard > 0, f"No DCT blocks at effort {effort}: {st_e}"
            sizes.append(len(blob))
        assert sizes[2] < sizes[1] < sizes[0], f"B={b} {qmode}: search did not shrink the tile {sizes}"
        et.verify_with_c_decoder(blob, rec, fine_01, qmode, 8000, base_blob=b_blob if residual else None)

    # 3. End-to-end HGT datum, convert-each-post-before-max, void policy, filename coords, and water-mask tests
    #    Build a steep synthetic EGM96 PGM geoid (+20 m/deg gradient) so convert-after-max would fail!
    pgm_egm96 = tmp / "synth_egm96.pgm"
    pgm_egm2008 = tmp / "synth_egm2008.pgm"
    glats = 90.0 - np.arange(181, dtype=np.float64)
    glons = np.arange(360, dtype=np.float64)
    geoid_steep = -40.0 + 0.4 * glats[:, None] + 0.1 * np.sin(np.deg2rad(glons[None, :] * 3.0)) * 50.0
    _write_test_geoid_pgm(pgm_egm96, geoid_steep, "WGS84 EGM96 synthetic test grid")
    _write_test_geoid_pgm(pgm_egm2008, geoid_steep + 5.0, "WGS84 EGM2008 synthetic test grid")

    # Datum mismatch MUST be rejected
    for d_req, p_bad in (("egm96", pgm_egm2008), ("egm2008", pgm_egm96)):
        try:
            et.evaluate_geoid_grid(np.array([34.5]), np.array([-118.5]), d_req, p_bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Expected datum mismatch rejection for {d_req} vs {p_bad.name}")

    # Synthetic 1201x1201 HGT with flat integer MSL (0 m), below-sea-level land (-430 m),
    # ocean bathymetry (-160 m), and a void post (-32768) in a separate copy.
    hgt_clean = tmp / "N34W119.hgt"
    hgt_void = tmp / "void.hgt"
    hgt_fill = tmp / "fill.hgt"
    posts_i16 = np.full((1201, 1201), 100, dtype=np.int16)
    posts_i16[0:300, 0:300] = -430   # Below-sea-level land (Dead Sea)
    posts_i16[900:1201, 900:1201] = -160  # Ocean bathymetry
    hgt_clean.write_bytes(posts_i16.astype(">i2").tobytes())

    # Filename coordinate mismatch MUST be rejected loudly (N34W119.hgt with --lat -10 --lon 100)
    try:
        et.load_hgt_cell_max_hae(hgt_clean, -10.0, -9.0, 100.0, 101.0, "egm96", pgm_egm96)
    except ValueError as exc:
        assert "N34W119.hgt" in str(exc), str(exc)
    else:
        raise AssertionError("Expected HGT filename coordinate mismatch to fail")
    # Explicit override allows mismatched filename when intentional
    et.load_hgt_cell_max_hae(
        hgt_clean, -10.0, -9.0, 100.0, 101.0, "egm96", pgm_egm96, allow_coord_mismatch=True
    )

    posts_v = posts_i16.copy()
    posts_v[500, 500] = -32768  # SRTM void sentinel
    hgt_void.write_bytes(posts_v.astype(">i2").tobytes())

    posts_f = np.full((1201, 1201), 777, dtype=np.int16)
    hgt_fill.write_bytes(posts_f.astype(">i2").tobytes())

    # (a) Default void policy MUST reject voids loudly
    try:
        et.load_hgt_cell_max_hae(hgt_void, 34.0, 35.0, -119.0, -118.0, "egm96", pgm_egm96)
    except ValueError as exc:
        assert "void" in str(exc).lower(), str(exc)
    else:
        raise AssertionError("Expected void post to fail under default void_policy='error'")

    # (b) fill-hgt fills void from secondary HGT; fill-value fills with explicit height
    hae_fh = et.load_hgt_cell_max_hae(
        hgt_void, 34.0, 35.0, -119.0, -118.0, "egm96", pgm_egm96,
        void_policy="fill-hgt", void_fill_hgt=hgt_fill,
    )
    assert hae_fh[499, 499] > 700.0 and hae_fh[500, 500] > 700.0
    hae_fv = et.load_hgt_cell_max_hae(
        hgt_void, 34.0, 35.0, -119.0, -118.0, "egm96", pgm_egm96,
        void_policy="fill-value", void_fill_m=2500.0,
    )
    assert hae_fv[500, 500] > 2400.0

    # (c) Below-sea-level land (-430 m) preserved by default; water_mask clamps ONLY ocean!
    hae_raw = et.load_hgt_cell_max_hae(hgt_clean, 34.0, 35.0, -119.0, -118.0, "egm96", pgm_egm96)
    wmask = np.zeros((1201, 1201), dtype=bool)
    wmask[900:1201, 900:1201] = True
    hae_wm = et.load_hgt_cell_max_hae(
        hgt_clean, 34.0, 35.0, -119.0, -118.0, "egm96", pgm_egm96, water_mask=wmask,
    )
    # Below-sea-level land unchanged by water mask (~-430 + geoid)
    assert abs(float(hae_wm[100, 100]) - float(hae_raw[100, 100])) < 1e-9
    assert float(hae_wm[100, 100]) < -350.0
    # Ocean bathymetry (-160 m) clamped to 0 m MSL (+ geoid) by water mask
    assert float(hae_wm[1050, 1050]) - float(hae_raw[1050, 1050]) > 150.0

    # (d) Independent corner-by-corner check: encoded ceil tile MUST be >= max(4 converted corners)
    post_lats = 35.0 - np.arange(1201, dtype=np.float64) / 1200.0
    post_lons = -119.0 + np.arange(1201, dtype=np.float64) / 1200.0
    indep_n = et.evaluate_geoid_grid(post_lats, post_lons, "egm96", pgm_egm96)
    indep_posts = posts_i16.astype(np.float64) + indep_n
    indep_max = np.maximum(
        np.maximum(indep_posts[:-1, :-1], indep_posts[:-1, 1:]),
        np.maximum(indep_posts[1:, :-1], indep_posts[1:, 1:]),
    )
    h_blob, h_rec, _ = et.encode_hae_grid(
        hae_raw, 340_000_000, -1_190_000_000, 10_000_000,
        q_step_mm=2000, quant_mode="ceil", block_size=30,
    )
    assert float((h_rec.astype(np.float64) - indep_max).min()) >= 0.0, (
        "Decoded tile fell below highest converted corner!"
    )

    # 4. Terrarium ingestion: PNG filters 0..4, edge-overlap peak inclusion, antimeridian split,
    #    Web Mercator +/-85.0511 deg rejection, explicit --source-datum requirement, and C header build.
    tdir = tmp / "terrarium_synth"
    zoom = 9
    for x0, x1, y0, y1 in et.terrarium_tile_bounds(34.0, 35.0, -120.0, -119.0, zoom):
        for tx in range(x0, x1 + 1):
            for ty in range(y0, y1 + 1):
                msl = np.full((256, 256), -500.0, dtype=np.float64)
                msl[:, 128:] = 200.0 + np.arange(128)[None, :] * 3.0
                msl[100, 180] = 1850.0  # Isolated single-pixel spire
                val = np.clip(np.rint((msl + 32768.0) * 256.0).astype(np.int64), 0, (1 << 24) - 1)
                rgb = np.stack([(val >> 16) & 255, (val >> 8) & 255, val & 255], axis=-1).astype(np.uint8)
                png_path = tdir / str(zoom) / str(tx) / f"{ty}.png"
                _write_test_png_rgb(png_path, rgb, filter_types=[0, 1, 2, 3, 4])
                dec_rgb = et._decode_png_rgb_stdlib(png_path.read_bytes())
                assert np.array_equal(dec_rgb, rgb), "PNG stdlib filter 0..4 decode mismatch"

    # (a) Pixel-edge overlap test: construct a coarse z=8 tile where pixel j's center is OUTSIDE
    #     cell c (to its west) while its right edge overlaps cell c, and verify the spire is NOT missed!
    edge_dir = tmp / "terrarium_edge"
    z_edge = 8
    n_world_e = float(1 << z_edge) * 256.0
    # Output grid [0..1N, 0..1E] with 300 cols -> cell 1 covers [1/300, 2/300] deg.
    # Find pixel j whose center < 1/300 deg while its right edge > 1/300 deg!
    c_edge_deg = 1.0 / 300.0
    px_f = (c_edge_deg + 180.0) / 360.0 * n_world_e
    j_px = int(math.floor(px_f))
    # Verify center < c_edge_deg < right edge (pick whichever adjacent boundary has center outside)
    cell_k = 1
    while True:
        c_deg = cell_k / 300.0
        pf = (c_deg + 180.0) / 360.0 * n_world_e
        j_px = int(math.floor(pf))
        if (pf - j_px) > 0.55:  # pixel center (j_px + 0.5) < pf < right edge (j_px + 1.0)
            break
        cell_k += 1
    for x0, x1, y0, y1 in et.terrarium_tile_bounds(0.0, 1.0, 0.0, 1.0, z_edge):
        for tx in range(x0, x1 + 1):
            for ty in range(y0, y1 + 1):
                msl = np.full((256, 256), 10.0, dtype=np.float64)
                local_x = j_px - tx * 256
                if 0 <= local_x < 256:
                    msl[:, local_x] = 3000.0  # Spire pixel overlapping cell_k across its left edge!
                val = np.clip(np.rint((msl + 32768.0) * 256.0).astype(np.int64), 0, (1 << 24) - 1)
                rgb = np.stack([(val >> 16) & 255, (val >> 8) & 255, val & 255], axis=-1).astype(np.uint8)
                _write_test_png_rgb(edge_dir / str(z_edge) / str(tx) / f"{ty}.png", rgb, [0])
    edge_hae = et.stitch_terrarium_hae_max(
        edge_dir, 0.0, 1.0, 0.0, 1.0, 30, 300, source_datum="wgs84", zoom=z_edge,
    )
    assert float(edge_hae[15, cell_k]) >= 2999.0, (
        f"Edge-overlapping spire pixel missed in cell {cell_k}: got {edge_hae[15, cell_k]}"
    )

    # (b) Antimeridian split test: [0..1N, 179.5..180.5E] -> distinct east (400 m) & west (900 m) halves
    anti_dir = tmp / "terrarium_anti"
    z_anti = 8
    n_tiles_a = 1 << z_anti
    for x0, x1, y0, y1 in et.terrarium_tile_bounds(0.0, 1.0, 179.5, 180.5, z_anti):
        for tx in range(x0, x1 + 1):
            for ty in range(y0, y1 + 1):
                elev_val = 400.0 if tx >= n_tiles_a // 2 else 900.0
                msl = np.full((256, 256), elev_val, dtype=np.float64)
                val = np.clip(np.rint((msl + 32768.0) * 256.0).astype(np.int64), 0, (1 << 24) - 1)
                rgb = np.stack([(val >> 16) & 255, (val >> 8) & 255, val & 255], axis=-1).astype(np.uint8)
                _write_test_png_rgb(anti_dir / str(z_anti) / str(tx) / f"{ty}.png", rgb, [0])
    anti_hae = et.stitch_terrarium_hae_max(
        anti_dir, 0.0, 1.0, 179.5, 180.5, 30, 30, source_datum="wgs84", zoom=z_anti,
    )
    assert abs(float(anti_hae[15, 2]) - 400.0) < 0.1 and abs(float(anti_hae[15, 27]) - 900.0) < 0.1, (
        f"Antimeridian split failed: east={anti_hae[15, 2]}, west={anti_hae[15, 27]}"
    )

    # (c) Web Mercator polar bounds MUST be rejected loudly
    for bad_s, bad_n in ((84.5, 85.5), (-86.0, -85.0)):
        try:
            et.terrarium_tile_bounds(bad_s, bad_n, 0.0, 1.0, 10)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Expected Web Mercator rejection for [{bad_s}, {bad_n}]")

    # (d) End-to-end Terrarium CLI with explicit --source-datum egm2008 --egm2008-builtin + --verify
    out_bin = tmp / "socal_synth_300m.mgt"
    out_hdr = tmp / "socal_synth_300m.h"
    subprocess.check_call([
        sys.executable, "-O", str(ROOT / "tools" / "encode_terrain.py"),
        "--lat", "34.0", "--lon", "-120.0", "--tile-deg", "1.0", "--posting", "300m",
        "--terrarium-dir", str(tdir), "--zoom", str(zoom),
        "--source-datum", "egm2008", "--egm2008-builtin", "--clamp-negative-msl",
        "--out-bin", str(out_bin), "--out-header", str(out_hdr), "--symbol", "synth_tile_300m",
        "--verify",
    ], stdout=subprocess.DEVNULL)

    hdr_bytes = out_bin.read_bytes()
    words = np.frombuffer(hdr_bytes, dtype="<u4").copy()
    assert libs[0].mcu_geo_terrain_verify_crc(words.ctypes.data, words.nbytes)
    bad_words = words.copy()
    bad_words[-2] ^= 1
    assert not libs[0].mcu_geo_terrain_verify_crc(bad_words.ctypes.data, bad_words.nbytes)
    # Check header provenance word 10: Mapzen Terrarium (3), EGM2008_DCT32 (6), version 1
    prov_w = int(words[10])
    assert (prov_w & 0xFF) == et.SRC_MAPZEN_TERRARIUM
    assert ((prov_w >> 8) & 0xFF) == et.GEOID_EGM2008_DCT32
    assert (prov_w >> 16) == 1
    h = TerrainHandle()
    assert libs[0].mcu_geo_terrain_open(words.ctypes.data, words.nbytes, ctypes.byref(h))
    tile_max_f = ctypes.c_float()
    assert libs[0].mcu_geo_terrain_box_max_e7_m(
        ctypes.byref(h), 340_000_000, 350_000_000, -1_200_000_000, -1_190_000_000, ctypes.byref(tile_max_f)
    )
    assert 1800.0 <= tile_max_f.value <= 1840.0, f"Area-max spire not preserved: {tile_max_f.value}"

    hdr_check_c = tmp / "check_terrain_hdr.c"
    hdr_check_c.write_text(
        f'#include "mcu_geo.h"\n#include "{out_hdr.name}"\n'
        "int check_hdr(void) {\n"
        "    mcu_geo_terrain_t t;\n"
        "    return (mcu_geo_terrain_verify_crc(synth_tile_300m, sizeof(synth_tile_300m)) &&\n"
        "            mcu_geo_terrain_open(synth_tile_300m, sizeof(synth_tile_300m), &t)) ? 0 : 1;\n"
        "}\n",
        encoding="ascii",
    )
    subprocess.check_call([
        cc, *STRICT_FLAGS, f"-I{tmp}", "-O2", "-c", str(hdr_check_c), "-o", str(tmp / "check_terrain_hdr.o"),
    ])

    # 5. CLI & -O validation guards: reject 90m, 0.1deg@300m, missing --source-datum, HGT coord mismatch, NaN, overflow, bad B
    for bad_cli, desc in [
        (["--lat", "34.4", "--lon", "-119.8", "--tile-deg", "0.1", "--posting", "300m",
          "--terrarium-dir", str(tdir), "--source-datum", "egm96"], "0.1 deg @ 300m"),
        (["--lat", "34.0", "--lon", "-120.0", "--tile-deg", "1.0", "--posting", "90m",
          "--terrarium-dir", str(tdir), "--source-datum", "egm96"], "dropped 90m posting"),
        (["--lat", "34.0", "--lon", "-120.0", "--tile-deg", "1.0", "--posting", "300m",
          "--hgt", str(hgt_clean)], "missing --source-datum"),
        (["--lat", "-10.0", "--lon", "100.0", "--tile-deg", "1.0", "--posting", "300m",
          "--hgt", str(hgt_clean), "--source-datum", "egm96", "--geoid-pgm", str(pgm_egm96)],
         "HGT filename coordinate mismatch"),
    ]:
        r = subprocess.run(
            [sys.executable, "-O", str(ROOT / "tools" / "encode_terrain.py"), *bad_cli],
            capture_output=True, text=True,
        )
        assert r.returncode != 0, f"Expected CLI to reject {desc}"

    for bad_fn, msg in [
        (lambda: et.encode_hae_grid(np.full((30, 30), np.nan, dtype=np.float32), 340_000_000, -1_200_000_000, 10_000_000), "NaN"),
        (lambda: et.encode_hae_grid(np.full((30, 30), 100_000.0, dtype=np.float32), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=2000), "int16 overflow"),
        (lambda: et.encode_hae_grid(np.zeros((30, 30), dtype=np.float32), 340_000_000, -1_200_000_000, 10_000_000, block_size=12), "non-divisible B"),
        # Upward ceil rounding correction overflow (32767 -> 32768 must reject, not wrap to -32768)
        (lambda: et.encode_hae_grid(np.full((30, 30), 3276.7, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=100, quant_mode="ceil", block_size=30), "standalone ceil-correction int16 wrap"),
    ]:
        try:
            bad_fn()
        except ValueError:
            pass
        else:
            raise AssertionError(f"Expected ValueError for {msg}")

    # Positive near-boundary check: 3276.6 m at q_step_mm=100 fits int16 without wrapping
    _, ok_rec, ok_st = et.encode_hae_grid(
        np.full((30, 30), 3276.6, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000,
        q_step_mm=100, quant_mode="ceil", block_size=30,
    )
    assert ok_st.tile_max_q == 32766 and float(ok_rec.min()) >= 3276.6 - 1e-4

    # Residual ceil-correction overflow & unrepresentable pyramid absolute header/block bounds
    base0_blob, _, _ = et.encode_hae_grid(
        np.zeros((30, 30), dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000,
        q_step_mm=2000, quant_mode="ceil", block_size=30,
    )
    base0_meta, base0_q = et.decode_standalone_mgt_tile(base0_blob)
    base4k_blob, _, _ = et.encode_hae_grid(
        np.full((30, 30), 4000.0, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000,
        q_step_mm=2000, quant_mode="ceil", block_size=30,
    )
    base4k_meta, base4k_q = et.decode_standalone_mgt_tile(base4k_blob)
    basen4k_blob, _, _ = et.encode_hae_grid(
        np.full((30, 30), -4000.0, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000,
        q_step_mm=2000, quant_mode="ceil", block_size=30,
    )
    basen4k_meta, basen4k_q = et.decode_standalone_mgt_tile(basen4k_blob)
    for bad_fn, msg in [
        (lambda: et.encode_hae_grid(np.full((30, 30), 3276.7, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=100, quant_mode="ceil", block_size=30, base_meta=base0_meta, base_q=base0_q), "residual ceil-correction int16 wrap"),
        (lambda: et.encode_hae_grid(np.full((30, 30), 4000.0, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=100, quant_mode="ceil", block_size=30, include_bmax=False, base_meta=base4k_meta, base_q=base4k_q), "pyramid header tile_max_q overflow"),
        (lambda: et.encode_hae_grid(np.full((30, 30), 4000.0, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=100, quant_mode="ceil", block_size=30, include_bmax=True, base_meta=base4k_meta, base_q=base4k_q), "pyramid bmax_q overflow"),
        (lambda: et.encode_hae_grid(np.full((30, 30), -4000.0, dtype=np.float64), 340_000_000, -1_200_000_000, 10_000_000, q_step_mm=100, quant_mode="ceil", block_size=30, include_bmax=True, base_meta=basen4k_meta, base_q=basen4k_q), "pyramid negative tile_min_q overflow"),
    ]:
        try:
            bad_fn()
        except ValueError:
            pass
        else:
            raise AssertionError(f"Expected ValueError for {msg}")

    # HGT and NPZ subtile grid-alignment validation (must reject shifted footprints, accept exact slices)
    hgt_align = tmp / "N34W120.hgt"
    posts_al = np.full((1201, 1201), 50, dtype=np.int16)
    posts_al[605, 245] = 1900  # Inside [34.4..34.5] x [-119.8..-119.7] (rows 600..720, cols 240..360)
    hgt_align.write_bytes(posts_al.astype(">i2").tobytes())
    try:
        et.load_hgt_cell_max_hae(
            hgt_align, 34.4, 34.5, -119.7999, -119.6999, "wgs84", slice_subtile=True,
        )
    except ValueError as exc:
        assert "not aligned" in str(exc), str(exc)
    else:
        raise AssertionError("Expected non-aligned HGT subtile to be rejected")
    sub_hgt = et.load_hgt_cell_max_hae(
        hgt_align, 34.4, 34.5, -119.8, -119.7, "wgs84", slice_subtile=True,
    )
    assert sub_hgt.shape == (120, 120) and float(sub_hgt[5, 5]) == 1900.0 and float(sub_hgt[0, 0]) == 50.0

    npz_align = tmp / "socal_align.npz"
    npz_grid = np.arange(600 * 600, dtype=np.float32).reshape(600, 600)
    np.savez(npz_align, hae_30m=npz_grid, lat_south=34.0, lon_west=-120.0, span_deg=1.0)
    try:
        et.load_npz_hae_grid(npz_align, 344_000_000, -1_197_999_000, 1_000_000)
    except ValueError as exc:
        assert "not aligned" in str(exc), str(exc)
    else:
        raise AssertionError("Expected non-aligned NPZ subtile to be rejected")
    sub_npz, _, _ = et.load_npz_hae_grid(npz_align, 344_000_000, -1_198_000_000, 1_000_000)
    assert sub_npz.shape == (60, 60) and np.array_equal(sub_npz, npz_grid[300:360, 120:180].astype(np.float64))

    for bad_align_cli, desc in [
        (["--lat", "34.4", "--lon", "-119.7999", "--tile-deg", "0.1", "--posting", "30m",
          "--hgt", str(hgt_align), "--source-datum", "wgs84"], "non-aligned HGT subtile CLI"),
        (["--lat", "34.4", "--lon", "-119.7999", "--tile-deg", "0.1", "--posting", "30m",
          "--npz", str(npz_align)], "non-aligned NPZ subtile CLI"),
    ]:
        r = subprocess.run(
            [sys.executable, "-O", str(ROOT / "tools" / "encode_terrain.py"), *bad_align_cli],
            capture_output=True, text=True,
        )
        assert r.returncode != 0, f"Expected CLI to reject {desc}"

    print(f"[PASS] {'encode_terrain':28s}: 300m+30m B=30 pyramid, q=2/8, datum/post-max, void/water, Terrarium edges/anti/polar & -O guards verified")


def run_qemu_target(
    tmp: Path, link_gcc: str, compile_cc: str, qemu: str, label: str, machine: str,
    compile_flags: list[str], link_cpu_flags: list[str], no_libm: int, no_hw_sqrt: int,
    fast_unaligned: int = 0, trap_unaligned: bool = False, expect_fault: bool = False,
    wmm_norm_lut: int = 0,
) -> None:
    elf = tmp / f"qemu_{label}.elf"
    extra_defs = [
        f"-DMCU_GEO_NO_LIBM={no_libm}",
        f"-DMCU_GEO_NO_HW_SQRT={no_hw_sqrt}",
        f"-DMCU_GEO_FAST_UNALIGNED_LE={fast_unaligned}",
        f"-DMCU_GEO_WMM_NORM_LUT={wmm_norm_lut}",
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
    readelf = str(arm_bin / "arm-none-eabi-readelf")

    # 0. Verify Makefile ARM_CFLAGS override keeps target/ABI/Thumb/FPU ELF attributes & NO_LIBM=1
    if shutil.which("make") and Path(readelf).exists():
        m7_mk = tmp / "mk_arm_m7"
        m7_base = [
            "make", "--no-print-directory", "-C", str(ROOT),
            f"TOOLCHAIN={arm_bin}", f"ARM_BUILD={m7_mk}",
            "ARM_CPU=cortex-m7", "ARM_CFLAGS=-O2",
        ]
        m7_lib0 = Path(subprocess.check_output(m7_base + ["NO_LIBM=0", "print-arm-config-lib"], text=True).strip())
        m7_lib1 = Path(subprocess.check_output(m7_base + ["NO_LIBM=1", "print-arm-config-lib"], text=True).strip())
        assert m7_lib0 != m7_lib1, f"ARM_CFLAGS override collapsed NO_LIBM=0/1 IDs: {m7_lib0}"
        subprocess.check_call(m7_base + ["NO_LIBM=1", "arm-config-lib"], stdout=subprocess.DEVNULL)
        m7_tiny_o = m7_lib1.parent / "egm2008_tiny.o"
        assert m7_lib1.exists() and m7_tiny_o.exists()
        attrs_m7 = subprocess.check_output([readelf, "-A", str(m7_tiny_o)], text=True)
        assert "Tag_CPU_arch: v7E-M" in attrs_m7, attrs_m7
        assert "Tag_THUMB_ISA_use: Thumb-2" in attrs_m7, attrs_m7
        assert "Tag_ABI_VFP_args: VFP registers" in attrs_m7, attrs_m7
        assert "Tag_ARM_ISA_use: Yes" not in attrs_m7, f"Unexpected ARM-state ISA in Cortex-M7 object:\n{attrs_m7}"
        m7_undefs = [
            ln.strip().split()[-1]
            for ln in subprocess.check_output([nm, "-u", str(m7_lib1)], text=True).splitlines()
            if ln.strip() and not ln.strip().endswith(":")
        ]
        assert not m7_undefs, f"Cortex-M7 ARM_CFLAGS=-O2 NO_LIBM=1 has undefined symbols: {m7_undefs}"

        m0_mk = tmp / "mk_arm_m0"
        m0_cmd = [
            "make", "--no-print-directory", "-C", str(ROOT),
            f"TOOLCHAIN={arm_bin}", f"ARM_BUILD={m0_mk}",
            "ARM_CPU=cortex-m0plus", "ARM_FLOAT_ABI=soft", "ARM_FPU=",
            "ARM_CFLAGS=-O2", "NO_LIBM=1", "NO_HW_SQRT=1",
        ]
        m0_lib = Path(subprocess.check_output(m0_cmd + ["print-arm-config-lib"], text=True).strip())
        subprocess.check_call(m0_cmd + ["arm-config-lib"], stdout=subprocess.DEVNULL)
        attrs_m0 = subprocess.check_output([readelf, "-A", str(m0_lib.parent / "egm2008_tiny.o")], text=True)
        assert "Tag_CPU_arch: v6S-M" in attrs_m0, attrs_m0
        assert "Tag_THUMB_ISA_use: Thumb-1" in attrs_m0, attrs_m0
        assert "Tag_ARM_ISA_use: Yes" not in attrs_m0, attrs_m0
        assert "Tag_ABI_VFP_args" not in attrs_m0, attrs_m0
        print(f"[PASS] {'arm-makefile-elf':28s}: ARM_CFLAGS=-O2 preserves Cortex-M7/M0+ Thumb & VFP ELF attributes + NO_LIBM=1")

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
        print(f"[PASS] {cpu:28s}: all {len(SRCS)} TUs build cleanly with zero undefined symbols (NO_LIBM=1, fast_le=0/1)")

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
    print(f"[PASS] {'cortex-m0plus':28s}: all {len(SRCS)} TUs build cleanly with zero libm symbols")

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
    run_qemu_target(tmp, gcc, gcc, qemu, "m3-softfloat-wmm-lut", "mps2-an385", [*m3_cpu, "-Oz"], m3_cpu, no_libm=1, no_hw_sqrt=1, wmm_norm_lut=1)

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
            run_wgs84_accuracy_tests(tmp, args.cc)
            run_wgs84_geodesic_tests(tmp, args.cc)
            run_makefile_tests(tmp, args.cc)
            run_generator_tests(tmp, args.cc, require=args.require_generator_tests)
            run_terrain_encoder_tests(tmp, args.cc, require=args.require_generator_tests)
        if not args.host_only:
            run_arm_checks(tmp, require_arm=args.arm_only, require_arm_clang=args.require_arm_clang)
    return 0


if __name__ == "__main__":
    sys.exit(main())
