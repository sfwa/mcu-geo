#!/usr/bin/env python3
"""Run Clang source-based code coverage analysis (including MC/DC) for sfwa/mcu-geo.

Instruments only the 9 library translation units (src/*.c) at -O0 -g with:
    -fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc
while keeping the test driver (tests/test_mcu_geo.c) uninstrumented so reported
metrics reflect the mcu-geo library itself.

Each compile-time build configuration (NO_LIBM, FAST_UNALIGNED_LE, NO_HW_SQRT,
WMM_NORM_LUT, NO_BUILTIN_CTZ) is built, executed, merged, and reported in isolation to avoid
LLVM CFG-hash mismatches across conditional compilation (#if) variants.

Per-config outputs written under <out-dir>/<config>/ match the unified SFWA CMake
`coverage` target layout:
    coverage.profdata, report.txt, functions.txt, summary.json, coverage.json,
    mcdc.txt, html/index.html

Usage:
    python3 tools/coverage.py
    python3 tools/coverage.py --configs no-libm --no-html
    python3 tools/coverage.py --suite full
    python3 tools/coverage.py --write-baseline docs/coverage_baseline.json \\
                              --write-baseline-md docs/coverage_baseline.md
    python3 tools/coverage.py --check-baseline docs/coverage_baseline.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
PROJECT_NAME = "sfwa/mcu-geo"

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


@dataclass(frozen=True)
class BuildConfig:
    name: str
    description: str
    defines: tuple[str, ...]
    ldflags: tuple[str, ...] = ()


ALL_CONFIGS: tuple[BuildConfig, ...] = (
    BuildConfig(
        name="no-libm",
        description="Zero-libm default (MCU / CMake default; aligned uint32 bitstream, HW sqrt)",
        defines=("-DMCU_GEO_NO_LIBM=1",),
    ),
    BuildConfig(
        name="libm",
        description="Host/FPU libm (<math.h> trig/sqrt/atan2)",
        defines=("-DMCU_GEO_NO_LIBM=0",),
        ldflags=("-lm",),
    ),
    BuildConfig(
        name="no-libm-fast-le",
        description="Zero-libm + unaligned little-endian bitstream peek (FAST_UNALIGNED_LE=1)",
        defines=("-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_FAST_UNALIGNED_LE=1"),
    ),
    BuildConfig(
        name="no-libm-soft-sqrt",
        description="Zero-libm + software Newton-Raphson sqrtf (NO_HW_SQRT=1)",
        defines=("-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_HW_SQRT=1"),
    ),
    BuildConfig(
        name="no-libm-wmm-lut",
        description="Zero-libm + WMM2025 Schmidt normalization flash LUT (WMM_NORM_LUT=1)",
        defines=("-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_WMM_NORM_LUT=1"),
    ),
    BuildConfig(
        name="no-libm-soft-ctz",
        description="Zero-libm + portable bit-loop ctz32 (NO_BUILTIN_CTZ=1 / Cortex-M0+ path)",
        defines=("-DMCU_GEO_NO_LIBM=1", "-DMCU_GEO_NO_BUILTIN_CTZ=1"),
    ),
)

CONFIG_BY_NAME: dict[str, BuildConfig] = {c.name: c for c in ALL_CONFIGS}


def _run(
    cmd: list[str],
    *,
    env: dict[str, str] | None = None,
    cwd: Path | None = None,
    capture: bool = True,
) -> subprocess.CompletedProcess[str]:
    res = subprocess.run(
        cmd,
        env=env,
        cwd=str(cwd) if cwd is not None else None,
        capture_output=capture,
        text=True,
    )
    if res.returncode != 0:
        detail = ""
        if capture:
            if res.stdout:
                detail += f"\n--- stdout ---\n{res.stdout.strip()}"
            if res.stderr:
                detail += f"\n--- stderr ---\n{res.stderr.strip()}"
        raise RuntimeError(f"Command failed (exit {res.returncode}): {' '.join(cmd)}{detail}")
    return res


def detect_clang(cc: str) -> tuple[str, str, Path | None, str | None]:
    """Verify `cc` is Clang and return (resolved_path, version_line, installed_dir, major_ver)."""
    resolved = shutil.which(cc)
    if resolved is None:
        raise RuntimeError(f"Clang compiler not found: {cc!r}")
    res = _run([resolved, "--version"])
    lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
    version_line = lines[0] if lines else ""
    if "clang" not in res.stdout.lower():
        raise RuntimeError(
            f"Source-based code coverage requires Clang, but {cc!r} reported:\n{res.stdout.strip()}"
        )
    installed_dir: Path | None = None
    for ln in lines:
        if ln.startswith("InstalledDir:"):
            cand = Path(ln.split(":", 1)[1].strip())
            if cand.is_dir():
                installed_dir = cand
            break
    major: str | None = None
    m = re.search(r"version\s+(\d+)\.", version_line)
    if m:
        major = m.group(1)
    return resolved, version_line, installed_dir, major


def find_llvm_tool(
    tool_name: str,
    explicit: str | None,
    cc_path: str,
    installed_dir: Path | None,
    major: str | None,
) -> str:
    """Locate `llvm-profdata` or `llvm-cov` matching the active Clang toolchain."""
    if explicit:
        found = shutil.which(explicit)
        if found is None and Path(explicit).is_file():
            found = str(Path(explicit).resolve())
        if found is None:
            raise RuntimeError(f"Requested {tool_name} not found: {explicit!r}")
        return found

    env_val = os.environ.get(tool_name.upper().replace("-", "_"))
    if env_val:
        found = shutil.which(env_val) or (env_val if Path(env_val).is_file() else None)
        if found:
            return found

    cc_basename = Path(cc_path).name
    cc_suffix = ""
    m = re.search(r"(-\d+)$", cc_basename)
    if m:
        cc_suffix = m.group(1)

    search_dirs: list[Path] = []
    if installed_dir is not None:
        search_dirs.append(installed_dir)
    cc_parent = Path(cc_path).resolve().parent
    if cc_parent not in search_dirs and not (sys.platform == "darwin" and str(cc_parent) == "/usr/bin"):
        search_dirs.append(cc_parent)

    candidate_names = [tool_name]
    if cc_suffix:
        candidate_names.insert(0, f"{tool_name}{cc_suffix}")
    elif major:
        candidate_names.append(f"{tool_name}-{major}")

    for d in search_dirs:
        for name in candidate_names:
            p = d / name
            if p.is_file() and os.access(p, os.X_OK):
                return str(p)

    if sys.platform == "darwin":
        res = subprocess.run(["xcrun", "--find", tool_name], capture_output=True, text=True)
        if res.returncode == 0 and res.stdout.strip():
            return res.stdout.strip()

    for name in candidate_names:
        found = shutil.which(name)
        if found:
            return found

    raise RuntimeError(
        f"Could not find {tool_name} matching {cc_path}. "
        f"Install LLVM coverage tools (e.g. `apt install llvm` on Ubuntu or Xcode CLT on macOS) "
        f"or pass --{tool_name} <path>."
    )


def probe_coverage_flags(cc_path: str, mcdc: bool) -> list[str]:
    """Verify Clang supports source-based coverage (and MC/DC if enabled) end-to-end."""
    flags = ["-fprofile-instr-generate", "-fcoverage-mapping"]
    if mcdc:
        flags.append("-fcoverage-mcdc")
    with tempfile.TemporaryDirectory(prefix="mcu_geo_cov_probe_") as td:
        td_p = Path(td)
        src = td_p / "probe.c"
        exe = td_p / "probe"
        src.write_text("int main(void) { volatile int a = 1, b = 0; return (a && b) ? 1 : 0; }\n", encoding="ascii")
        res = subprocess.run(
            [cc_path, "-std=c11", "-O0", "-g", *flags, str(src), "-o", str(exe)],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            hint = "MC/DC requires Clang >= 18 and libclang_rt.profile." if mcdc else "Check libclang_rt.profile."
            raise RuntimeError(
                f"{cc_path} failed coverage probe with flags {' '.join(flags)}. {hint}\n{res.stderr.strip()}"
            )
    return flags


def get_git_commit() -> str | None:
    res = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    return res.stdout.strip() if res.returncode == 0 and res.stdout.strip() else None


def normalize_rel_path(path_str: str) -> str:
    p = Path(path_str).resolve()
    try:
        return p.relative_to(ROOT).as_posix()
    except ValueError:
        return p.as_posix()


def extract_source_snippet(rel_path: str, ls: int, cs: int, le: int, ce: int, cache: dict[str, list[str]]) -> str:
    lines = cache.get(rel_path)
    if lines is None:
        full = ROOT / rel_path
        lines = full.read_text(encoding="utf-8", errors="replace").splitlines() if full.is_file() else []
        cache[rel_path] = lines
    if ls < 1 or le < ls or le > len(lines):
        return ""
    if ls == le:
        seg = lines[ls - 1][max(0, cs - 1) : max(0, ce - 1)]
    else:
        parts = [lines[ls - 1][max(0, cs - 1) :]]
        for ln in range(ls + 1, le):
            parts.append(lines[ln - 1].strip())
        parts.append(lines[le - 1][: max(0, ce - 1)].strip())
        seg = " ".join(p.strip() for p in parts if p.strip())
    return re.sub(r"\s+", " ", seg).strip()


def clean_metric(m: dict[str, Any] | None) -> dict[str, Any]:
    if not m:
        return {"count": 0, "covered": 0, "missed": 0, "percent": None}
    count = int(m.get("count", 0))
    covered = int(m.get("covered", 0))
    missed = max(0, count - covered)
    pct = round((100.0 * covered / count), 2) if count > 0 else None
    return {"count": count, "covered": covered, "missed": missed, "percent": pct}


def parse_functions_report(text: str) -> dict[str, list[dict[str, Any]]]:
    """Parse `llvm-cov report --show-functions --show-branch-summary [--show-mcdc-summary]`."""
    out: dict[str, list[dict[str, Any]]] = {}
    cur_file: str | None = None
    row_re = re.compile(
        r"^(.+?)\s+"
        r"(\d+)\s+(\d+)\s+([0-9.]+%|-)\s+"
        r"(\d+)\s+(\d+)\s+([0-9.]+%|-)\s+"
        r"(\d+)\s+(\d+)\s+([0-9.]+%|-)"
        r"(?:\s+(\d+)\s+(\d+)\s+([0-9.]+%|-))?\s*$"
    )
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("File '") and line.endswith("':"):
            cur_file = normalize_rel_path(line[6:-2])
            out.setdefault(cur_file, [])
            continue
        if cur_file is None or not line or line.startswith(("Name ", "---", "TOTAL")):
            continue
        m = row_re.match(line)
        if not m:
            continue
        reg_tot, reg_miss = int(m.group(2)), int(m.group(3))
        lin_tot, lin_miss = int(m.group(5)), int(m.group(6))
        br_tot, br_miss = int(m.group(8)), int(m.group(9))
        mcdc_tot = int(m.group(11)) if m.group(11) is not None else 0
        mcdc_miss = int(m.group(12)) if m.group(12) is not None else 0
        out[cur_file].append(
            {
                "name": m.group(1).strip(),
                "regions": clean_metric({"count": reg_tot, "covered": reg_tot - reg_miss}),
                "lines": clean_metric({"count": lin_tot, "covered": lin_tot - lin_miss}),
                "branches": clean_metric({"count": br_tot, "covered": br_tot - br_miss}),
                "mcdc": clean_metric({"count": mcdc_tot, "covered": mcdc_tot - mcdc_miss}),
            }
        )
    return out


def _parse_mcdc_record(rec: Any, rel: str) -> tuple[tuple[int, int, int, int], list[bool]]:
    """Parse an llvm-cov JSON mcdc_records entry across LLVM 18-20 (7-field) and LLVM 21+ (10-field) formats."""
    if not isinstance(rec, list) or len(rec) not in (7, 10):
        got_len = len(rec) if isinstance(rec, list) else "n/a"
        raise RuntimeError(
            f"Unsupported llvm-cov mcdc_records entry in {rel} "
            f"(expected 7- or 10-element list, got {type(rec).__name__} len={got_len}): {rec!r}"
        )
    coords = rec[:4]
    region_kind = rec[-2]
    conds = rec[-1]
    if (
        not all(isinstance(v, int) and not isinstance(v, bool) for v in coords)
        or not isinstance(region_kind, int)
        or isinstance(region_kind, bool)
        or region_kind != 5
        or not isinstance(conds, list)
        or not all(isinstance(c, bool) for c in conds)
    ):
        raise RuntimeError(f"Unsupported llvm-cov mcdc_records entry layout in {rel}: {rec!r}")
    return (coords[0], coords[1], coords[2], coords[3]), list(conds)


def summarize_mcdc_decisions(decisions: list[dict[str, Any]]) -> dict[str, int]:
    total = len(decisions)
    fully_covered = sum(1 for d in decisions if d["missed"] == 0)
    uncovered = sum(1 for d in decisions if d["covered"] == 0)
    partially_covered = total - fully_covered - uncovered
    return {
        "total": total,
        "fully_covered": fully_covered,
        "partially_covered": partially_covered,
        "uncovered": uncovered,
    }


def run_terrain_encoder_suite(
    cc_path: str,
    cov_flags: list[str],
    raw_dir: Path,
) -> tuple[list[Path], list[Path]]:
    """Run tests/test_suite.py:run_terrain_encoder_tests with surgical terrain.c instrumentation.

    Strictly separates FAST_UNALIGNED_LE=0 (no-libm) and FAST_UNALIGNED_LE=1 (no-libm-fast-le)
    raw profiles so merging into per-config .profdata yields zero hash-mismatch warnings.
    """
    try:
        import numpy  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            "--suite full requires numpy (for tests/test_suite.py terrain encoder tests). "
            "Run with a Python environment that has numpy installed, or use --suite unit."
        ) from exc

    raw_dir = raw_dir.resolve()
    nolibm_dir = raw_dir / "terrain_nolibm"
    fastle_dir = raw_dir / "terrain_fastle"
    nolibm_dir.mkdir(parents=True, exist_ok=True)
    fastle_dir.mkdir(parents=True, exist_ok=True)

    wrapper = raw_dir / "clang_terrain_cov.py"
    extra_no_prof = [f for f in cov_flags if not f.startswith("-fprofile-instr-generate")]
    wrapper.write_text(
        f"""#!{sys.executable}
import os, sys

cc = {cc_path!r}
args = sys.argv[1:]
is_terrain = any(a.endswith("/src/terrain.c") or a == "src/terrain.c" for a in args)
if not is_terrain:
    os.execv(cc, [cc, *args])

is_fast_le = "-DMCU_GEO_FAST_UNALIGNED_LE=1" in args
prof_pat = (
    {str(fastle_dir / 'ter_%p_%m.profraw')!r}
    if is_fast_le
    else {str(nolibm_dir / 'ter_%p_%m.profraw')!r}
)
filtered = [a for a in args if not a.startswith("-O")]
cmd = [cc, *filtered, "-O0", "-g", "-DMCU_GEO_ENABLE_TEST_HOOKS=1", f"-fprofile-instr-generate={{prof_pat}}", *{extra_no_prof!r}]
os.execv(cc, cmd)
""",
        encoding="utf-8",
    )
    wrapper.chmod(0o755)

    runner_code = f"""
import importlib.util, pathlib, tempfile
spec = importlib.util.spec_from_file_location("test_suite", {str(ROOT / 'tests' / 'test_suite.py')!r})
ts = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ts)
with tempfile.TemporaryDirectory(prefix="mcu_geo_cov_ter_") as d:
    ts.run_terrain_encoder_tests(pathlib.Path(d), {str(wrapper)!r}, require=True)
"""
    env = os.environ.copy()
    env["CC"] = str(wrapper)
    res = _run([sys.executable, "-c", runner_code], env=env, cwd=ROOT)
    for ln in res.stdout.splitlines():
        if ln.startswith("[PASS]"):
            print(f"  {ln}")
    return sorted(nolibm_dir.glob("*.profraw")), sorted(fastle_dir.glob("*.profraw"))


def run_config(
    cfg: BuildConfig,
    *,
    cc_path: str,
    llvm_profdata: str,
    llvm_cov: str,
    cov_flags: list[str],
    mcdc: bool,
    html: bool,
    out_dir: Path,
    extra_profraws: list[Path],
    src_cache: dict[str, list[str]],
) -> dict[str, Any]:
    cfg_dir = out_dir / cfg.name
    if cfg_dir.exists():
        shutil.rmtree(cfg_dir)
    cfg_dir.mkdir(parents=True, exist_ok=True)

    obj_dir = cfg_dir / "obj"
    obj_dir.mkdir()
    profraw_dir = cfg_dir / "profraw"
    profraw_dir.mkdir()

    objs: list[str] = []
    for src in SRCS:
        obj = obj_dir / f"{src.stem}.o"
        _run(
            [
                cc_path,
                *STRICT_FLAGS,
                "-O0",
                "-g",
                "-DMCU_GEO_ENABLE_TEST_HOOKS=1",
                *cov_flags,
                *cfg.defines,
                "-c",
                str(src),
                "-o",
                str(obj),
            ]
        )
        objs.append(str(obj))

    # Keep test harness uninstrumented so reports cover only the mcu-geo library.
    test_obj = obj_dir / "test_mcu_geo.o"
    _run(
        [
            cc_path,
            *STRICT_FLAGS,
            "-O0",
            "-g",
            "-DMCU_GEO_ENABLE_TEST_HOOKS=1",
            *cfg.defines,
            "-c",
            str(ROOT / "tests" / "test_mcu_geo.c"),
            "-o",
            str(test_obj),
        ]
    )

    exe = cfg_dir / f"test_{cfg.name}"
    _run([cc_path, "-fprofile-instr-generate", *objs, str(test_obj), *cfg.ldflags, "-o", str(exe)])

    profraw = profraw_dir / "mcu_geo.profraw"
    env = os.environ.copy()
    env["LLVM_PROFILE_FILE"] = str(profraw)
    run_res = _run([str(exe)], env=env)
    if "All mcu-geo C tests passed." not in run_res.stdout:
        raise RuntimeError(f"Unexpected test output for {cfg.name}: {run_res.stdout!r}")

    profdata = cfg_dir / "coverage.profdata"
    all_raws = [str(profraw), *[str(p) for p in extra_profraws]]
    _run([llvm_profdata, "merge", "-sparse", *all_raws, "-o", str(profdata)])

    cov_files = sorted(str(p) for pat in ("*.c", "*.h") for p in (ROOT / "src").glob(pat))

    mcdc_summary_flags = ["--show-mcdc-summary"] if mcdc else []
    mcdc_show_flags = ["--show-mcdc"] if mcdc else []

    # 1. File summary report
    rep_res = _run(
        [
            llvm_cov,
            "report",
            f"-instr-profile={profdata}",
            "--show-branch-summary",
            *mcdc_summary_flags,
            str(exe),
            "--",
            *cov_files,
        ]
    )
    if rep_res.stderr.strip():
        raise RuntimeError(f"llvm-cov report emitted warnings for {cfg.name}:\n{rep_res.stderr.strip()}")
    (cfg_dir / "report.txt").write_text(rep_res.stdout, encoding="utf-8")

    # 2. Export summary-only JSON and full JSON (including mcdc_records)
    sum_res = _run(
        [
            llvm_cov,
            "export",
            "-format=text",
            "--summary-only",
            f"-instr-profile={profdata}",
            str(exe),
            "--",
            *cov_files,
        ]
    )
    if sum_res.stderr.strip():
        raise RuntimeError(f"llvm-cov export --summary-only emitted warnings for {cfg.name}:\n{sum_res.stderr.strip()}")
    (cfg_dir / "summary.json").write_text(sum_res.stdout, encoding="utf-8")

    exp_res = _run(
        [
            llvm_cov,
            "export",
            "-format=text",
            f"-instr-profile={profdata}",
            str(exe),
            "--",
            *cov_files,
        ]
    )
    if exp_res.stderr.strip():
        raise RuntimeError(f"llvm-cov export emitted warnings for {cfg.name}:\n{exp_res.stderr.strip()}")
    (cfg_dir / "coverage.json").write_text(exp_res.stdout, encoding="utf-8")
    exported = json.loads(exp_res.stdout)
    d0 = exported["data"][0]

    # Collect active library source files (files with >0 functions or >0 lines)
    files_summary: list[dict[str, Any]] = []
    active_abs_paths: list[str] = []
    mcdc_decisions: list[dict[str, Any]] = []

    for fentry in sorted(d0["files"], key=lambda x: normalize_rel_path(x["filename"])):
        rel = normalize_rel_path(fentry["filename"])
        fs = fentry["summary"]
        line_cnt = int(fs.get("lines", {}).get("count", 0))
        fn_cnt = int(fs.get("functions", {}).get("count", 0))
        if line_cnt == 0 and fn_cnt == 0:
            continue
        active_abs_paths.append(fentry["filename"])

        file_decisions: list[dict[str, Any]] = []
        if mcdc:
            raw_mcdc_records = fentry.get("mcdc_records")
            mcdc_cond_count = int(fs.get("mcdc", {}).get("count", 0))
            if raw_mcdc_records is None:
                if mcdc_cond_count > 0:
                    raise RuntimeError(
                        f"llvm-cov reported {mcdc_cond_count} MC/DC conditions in {rel} "
                        "but exported no 'mcdc_records' field"
                    )
            else:
                if not isinstance(raw_mcdc_records, list):
                    raise RuntimeError(
                        f"Unsupported llvm-cov 'mcdc_records' container in {rel}: "
                        f"expected list, got {type(raw_mcdc_records).__name__}"
                    )
                dedup: dict[tuple[int, int, int, int], list[bool]] = {}
                for rec in raw_mcdc_records:
                    key, conds = _parse_mcdc_record(rec, rel)
                    if key not in dedup:
                        dedup[key] = conds
                    elif len(dedup[key]) == len(conds):
                        dedup[key] = [a or b for a, b in zip(dedup[key], conds)]
                for (ls, cs, le, ce), conds in sorted(dedup.items()):
                    cov_n = sum(1 for b in conds if b)
                    file_decisions.append(
                        {
                            "file": rel,
                            "start_line": ls,
                            "start_col": cs,
                            "end_line": le,
                            "end_col": ce,
                            "conditions": len(conds),
                            "covered": cov_n,
                            "missed": len(conds) - cov_n,
                            "condition_covered": conds,
                            "expression": extract_source_snippet(rel, ls, cs, le, ce, src_cache),
                        }
                    )
                if mcdc_cond_count > 0 and sum(d["conditions"] for d in file_decisions) == 0:
                    raise RuntimeError(
                        f"llvm-cov reported {mcdc_cond_count} MC/DC conditions in {rel} "
                        "but 'mcdc_records' contained no decision conditions"
                    )
        mcdc_decisions.extend(file_decisions)

        files_summary.append(
            {
                "file": rel,
                "regions": clean_metric(fs.get("regions")),
                "functions": clean_metric(fs.get("functions")),
                "instantiations": clean_metric(fs.get("instantiations")),
                "lines": clean_metric(fs.get("lines")),
                "branches": clean_metric(fs.get("branches")),
                "mcdc": clean_metric(fs.get("mcdc")),
                "mcdc_decisions": summarize_mcdc_decisions(file_decisions),
            }
        )

    # 3. Per-function summary report on active files
    fn_res = _run(
        [
            llvm_cov,
            "report",
            f"-instr-profile={profdata}",
            "--show-functions",
            "--show-branch-summary",
            *mcdc_summary_flags,
            str(exe),
            "--",
            *active_abs_paths,
        ]
    )
    if fn_res.stderr.strip():
        raise RuntimeError(f"llvm-cov report --show-functions emitted warnings for {cfg.name}:\n{fn_res.stderr.strip()}")
    (cfg_dir / "functions.txt").write_text(fn_res.stdout, encoding="utf-8")
    functions_by_file = parse_functions_report(fn_res.stdout)

    # 4. Annotated text show (line counts, branches, MC/DC truth tables)
    show_res = _run(
        [
            llvm_cov,
            "show",
            "-format=text",
            "--use-color=false",
            f"-instr-profile={profdata}",
            "--show-line-counts-or-regions",
            "--show-branches=count",
            "--show-branch-summary",
            *mcdc_show_flags,
            *mcdc_summary_flags,
            str(exe),
            "--",
            *active_abs_paths,
        ]
    )
    if show_res.stderr.strip():
        raise RuntimeError(f"llvm-cov show (text) emitted warnings for {cfg.name}:\n{show_res.stderr.strip()}")
    (cfg_dir / "mcdc.txt").write_text(show_res.stdout, encoding="utf-8")

    # 5. Interactive HTML report
    if html:
        html_dir = cfg_dir / "html"
        html_res = _run(
            [
                llvm_cov,
                "show",
                "-format=html",
                f"-output-dir={html_dir}",
                f"-project-title={PROJECT_NAME} ({cfg.name})",
                f"-instr-profile={profdata}",
                "--show-line-counts-or-regions",
                "--show-branches=count",
                "--show-branch-summary",
                *mcdc_show_flags,
                *mcdc_summary_flags,
                str(exe),
                "--",
                *active_abs_paths,
            ]
        )
        if html_res.stderr.strip():
            raise RuntimeError(f"llvm-cov show (html) emitted warnings for {cfg.name}:\n{html_res.stderr.strip()}")

    totals_raw = d0["totals"]
    totals = {
        "regions": clean_metric(totals_raw.get("regions")),
        "functions": clean_metric(totals_raw.get("functions")),
        "instantiations": clean_metric(totals_raw.get("instantiations")),
        "lines": clean_metric(totals_raw.get("lines")),
        "branches": clean_metric(totals_raw.get("branches")),
        "mcdc": clean_metric(totals_raw.get("mcdc")),
    }

    return {
        "name": cfg.name,
        "description": cfg.description,
        "defines": list(cfg.defines),
        "ldflags": list(cfg.ldflags),
        "totals": totals,
        "files": files_summary,
        "functions": functions_by_file,
        "mcdc_decisions": mcdc_decisions,
        "mcdc_decisions_summary": summarize_mcdc_decisions(mcdc_decisions),
    }


def _fmt_metric(m: dict[str, Any]) -> str:
    if m["count"] == 0 or m["percent"] is None:
        return "—"
    return f"{m['covered']} / {m['count']} ({m['percent']:.2f}%)"


def _fmt_compact(m: dict[str, Any]) -> str:
    if m["count"] == 0 or m["percent"] is None:
        return "—"
    return f"{m['covered']}/{m['count']} ({m['percent']:.2f}%)"


def render_markdown(
    summary: dict[str, Any],
    *,
    companion_full: dict[str, Any] | None = None,
) -> str:
    lines: list[str] = []
    lines.append(f"# {PROJECT_NAME} — Code Coverage Baseline (Clang + MC/DC)")
    lines.append("")
    lines.append("## Capture Metadata")
    lines.append("")
    lines.append(f"- **Git commit:** `{summary.get('git_commit') or 'unknown'}`")
    lines.append(f"- **Test suite:** `{summary['suite']}`")
    lines.append(f"- **Compiler & tools:** `{summary['compiler']}` / `{summary['llvm_cov']}`")
    lines.append(
        "- **Instrumentation flags:** `-O0 -g -fprofile-instr-generate -fcoverage-mapping"
        + (" -fcoverage-mcdc`" if summary["mcdc_enabled"] else "`")
    )
    lines.append(
        "- **Scope:** 9 library translation units (`src/*.c`) and internal headers (`src/*.h`); "
        "`tests/test_mcu_geo.c` is compiled uninstrumented."
    )
    lines.append("- **Machine-readable snapshot:** [`docs/coverage_baseline.json`](coverage_baseline.json)")
    lines.append("")
    lines.append("### Reproduction")
    lines.append("")
    lines.append("```sh")
    lines.append("# Multi-configuration matrix (all 6 host build switches) + baseline comparison:")
    lines.append("make coverage")
    lines.append("python3 tools/coverage.py --check-baseline docs/coverage_baseline.json")
    lines.append("")
    lines.append("# Single-configuration CMake target (matching sfwa/protocol):")
    lines.append("cmake -S . -B build-coverage -DCMAKE_C_COMPILER=clang -DMCU_GEO_COVERAGE=ON")
    lines.append("cmake --build build-coverage --target coverage")
    lines.append("```")
    lines.append("")

    lines.append("## Configuration Summary")
    lines.append("")
    lines.append(
        "Each `#if` build-switch configuration is built, executed, and reported in isolation "
        "(zero `llvm-cov` CFG hash mismatches)."
    )
    lines.append("")
    lines.append("| Configuration | Build Switches | Regions | Functions | Lines | Branches | MC/DC Conditions |")
    lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: |")
    for cfg in summary["configs"].values():
        t = cfg["totals"]
        defs = " ".join(f"`{d}`" for d in cfg["defines"])
        lines.append(
            f"| `{cfg['name']}` | {defs} | {_fmt_metric(t['regions'])} | {_fmt_metric(t['functions'])} | "
            f"{_fmt_metric(t['lines'])} | {_fmt_metric(t['branches'])} | {_fmt_metric(t['mcdc'])} |"
        )
    lines.append("")

    if companion_full is not None:
        lines.append("### Companion: Full Host Suite (`--suite full`, adding `run_terrain_encoder_tests`)")
        lines.append("")
        lines.append(
            "When `numpy` is installed and `python3 tools/coverage.py --suite full` is run, "
            "`tests/test_suite.py`'s `run_terrain_encoder_tests` (synthesizing `B=30`/`15`/`1` "
            "standalone and `300m`+`30m` pyramid tiles and verifying `src/terrain.c` in both "
            "`FAST_UNALIGNED_LE=0` and `FAST_UNALIGNED_LE=1`) is merged into the matching configs:"
        )
        lines.append("")
        lines.append("| Configuration (`--suite full`) | Regions | Functions | Lines | Branches | MC/DC Conditions |")
        lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
        for cfg_name in ("no-libm", "no-libm-fast-le"):
            if cfg_name in companion_full["configs"]:
                t = companion_full["configs"][cfg_name]["totals"]
                lines.append(
                    f"| `{cfg_name}` | {_fmt_metric(t['regions'])} | {_fmt_metric(t['functions'])} | "
                    f"{_fmt_metric(t['lines'])} | {_fmt_metric(t['branches'])} | {_fmt_metric(t['mcdc'])} |"
                )
        lines.append("")

    primary_name = summary["primary_config"]
    primary = summary["configs"][primary_name]
    pt = primary["totals"]

    lines.append(f"## Summary Table (`{primary_name}`)")
    lines.append("")
    lines.append("| File | Regions | Functions | Lines | Branches | MC/DC Conditions |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for f in primary["files"]:
        lines.append(
            f"| `{f['file']}` | {_fmt_metric(f['regions'])} | {_fmt_metric(f['functions'])} | "
            f"{_fmt_metric(f['lines'])} | {_fmt_metric(f['branches'])} | {_fmt_metric(f['mcdc'])} |"
        )
    lines.append(
        f"| **TOTAL** | **{_fmt_metric(pt['regions'])}** | **{_fmt_metric(pt['functions'])}** | "
        f"**{_fmt_metric(pt['lines'])}** | **{_fmt_metric(pt['branches'])}** | **{_fmt_metric(pt['mcdc'])}** |"
    )
    lines.append("")

    # Per-file MC/DC Decision Breakdown (unified with sfwa/protocol)
    ds = primary["mcdc_decisions_summary"]
    lines.append(f"## MC/DC Decision Breakdown (`{primary_name}`)")
    lines.append("")
    lines.append(
        f"Clang tracks MC/DC independence pairs on every boolean decision containing 2 or more "
        f"conditions (`&&` / `||`). Across the library there are **{ds['total']}** instrumented "
        f"multi-condition decisions comprising **{pt['mcdc']['count']}** conditions "
        f"(**{ds['fully_covered']}** fully covered, **{ds['partially_covered']}** partially covered, "
        f"**{ds['uncovered']}** at 0%):"
    )
    lines.append("")
    lines.append("| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for f in primary["files"]:
        fd = f["mcdc_decisions"]
        if fd["total"] == 0:
            continue
        lines.append(
            f"| `{f['file']}` | {fd['total']} | {fd['fully_covered']} | "
            f"{fd['partially_covered']} | {fd['uncovered']} | {_fmt_metric(f['mcdc'])} |"
        )
    lines.append(
        f"| **TOTAL** | **{ds['total']}** | **{ds['fully_covered']}** | "
        f"**{ds['partially_covered']}** | **{ds['uncovered']}** | **{_fmt_metric(pt['mcdc'])}** |"
    )
    lines.append("")

    # Per-function gap table for primary config
    lines.append(f"## Functions Below 100% Coverage (`{primary_name}`)")
    lines.append("")
    fn_rows: list[tuple[str, dict[str, Any]]] = []
    for rel_file, fns in sorted(primary["functions"].items()):
        if rel_file == "src/mcu_geo_internal.h":
            continue
        for fn in fns:
            incomplete = any(
                fn[k]["count"] > 0 and fn[k]["missed"] > 0
                for k in ("lines", "regions", "branches", "mcdc")
            )
            if incomplete:
                fn_rows.append((rel_file, fn))

    if fn_rows:
        lines.append("| File | Function | Regions | Lines | Branches | MC/DC Conditions |")
        lines.append("| :--- | :--- | ---: | ---: | ---: | ---: |")
        for rel_file, fn in sorted(
            fn_rows,
            key=lambda x: (-x[1]["mcdc"]["missed"], -x[1]["branches"]["missed"], -x[1]["lines"]["missed"], x[0], x[1]["name"]),
        ):
            lines.append(
                f"| `{rel_file}` | `{fn['name']}` | {_fmt_metric(fn['regions'])} | "
                f"{_fmt_metric(fn['lines'])} | {_fmt_metric(fn['branches'])} | {_fmt_metric(fn['mcdc'])} |"
            )
        lines.append("")
    else:
        lines.append("None — every function is at 100.00% coverage across regions, lines, branches, and MC/DC.")
        lines.append("")

    # Summarize unexecuted/incomplete static helpers in src/mcu_geo_internal.h
    internal_fns = primary["functions"].get("src/mcu_geo_internal.h", [])
    if internal_fns:
        by_helper: dict[str, list[dict[str, Any]]] = {}
        for fn in internal_fns:
            short = fn["name"].split(":", 1)[-1]
            by_helper.setdefault(short, []).append(fn)
        never_called: list[str] = []
        partial_helpers: list[tuple[str, dict[str, Any]]] = []
        for helper, insts in sorted(by_helper.items()):
            used = [i for i in insts if i["lines"]["covered"] > 0]
            if not used:
                never_called.append(helper)
            else:
                best = max(used, key=lambda i: (i["lines"]["covered"], i["branches"]["covered"], i["mcdc"]["covered"]))
                if any(best[k]["count"] > 0 and best[k]["missed"] > 0 for k in ("lines", "branches", "mcdc")):
                    partial_helpers.append((helper, best))
        if never_called or partial_helpers:
            lines.append(f"### `src/mcu_geo_internal.h` Helper Notes (`{primary_name}`)")
            lines.append("")
            if never_called:
                details = [f"`{h}`" for h in never_called]
                lines.append(f"- **Uncalled helpers in `{primary_name}`:** " + "; ".join(details) + ".")
            for helper, best in partial_helpers:
                lines.append(
                    f"- **Partially covered helper `{helper}` (best TU instantiation `{best['name']}`):** "
                    f"Lines {_fmt_metric(best['lines'])}, Branches {_fmt_metric(best['branches'])}, "
                    f"MC/DC {_fmt_metric(best['mcdc'])}."
                )
            lines.append("")

    # Uncovered MC/DC decisions inventory
    uncov_mcdc = [d for d in primary["mcdc_decisions"] if d["missed"] > 0]
    lines.append(f"## Uncovered MC/DC Decisions (`{primary_name}`)")
    lines.append("")
    punct = ":" if uncov_mcdc else "."
    lines.append(
        f"**{len(uncov_mcdc)}** decisions have uncovered MC/DC independence pairs "
        f"(**{pt['mcdc']['missed']}** missed conditions){punct}"
    )
    lines.append("")
    if uncov_mcdc:
        lines.append("| Location | Covered / Total | Vector | Decision Expression |")
        lines.append("| :--- | ---: | :---: | :--- |")
        for d in uncov_mcdc:
            loc = (
                f"`{d['file']}:{d['start_line']}`"
                if d["start_line"] == d["end_line"]
                else f"`{d['file']}:{d['start_line']}-{d['end_line']}`"
            )
            vec = "".join("C" if b else "." for b in d["condition_covered"])
            expr = d["expression"].replace("|", "\\|").replace("`", "'")
            if len(expr) > 100:
                expr = expr[:97] + "..."
            lines.append(f"| {loc} | {d['covered']} / {d['conditions']} | `{vec}` | `{expr}` |")
        lines.append("")
        lines.append("*Vector legend: `C` = independence pair covered, `.` = independence pair not yet covered.*")
        lines.append("")

    lines.append("## Measurement Notes")
    lines.append("")
    lines.append(
        "1. **Macro-instantiated implementation headers:** `src/wmm2025_sweet.c` and "
        "`src/wmm2025_lossless.c` instantiate their functions from `src/wmm2025_bitpack_impl.h`; "
        "`src/egm2008_dct15.c` and `src/egm2008_dct32.c` instantiate theirs from "
        "`src/egm2008_dct_impl.h`. `include/mcu_geo.h` and `src/data/*.h` contain declarations "
        "and `const` lookup tables only (0 executable functions)."
    )
    lines.append(
        "2. **Per-configuration isolation:** Conditional `#if` switches (`NO_LIBM`, "
        "`FAST_UNALIGNED_LE`, `NO_HW_SQRT`, `WMM_NORM_LUT`, `NO_BUILTIN_CTZ`) alter function CFGs, "
        "so each configuration is profiled and reported separately with zero `llvm-cov` hash-mismatch warnings."
    )
    lines.append(
        "3. **MC/DC condition count ceiling:** Every multi-condition decision across `src/` has "
        "≤ 5 conditions, within Clang 18+'s default 6-condition limit (0 skipped expressions)."
    )
    lines.append("")

    return "\n".join(lines)


def check_against_baseline(current: dict[str, Any], baseline_path: Path) -> bool:
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    if current["suite"] == "full" and baseline.get("suite") == "unit" and "companion_full_suite" in baseline:
        base_configs = baseline["companion_full_suite"]
    else:
        if baseline.get("suite") != current.get("suite"):
            print(
                f"WARNING: comparing suite={current.get('suite')!r} against baseline suite={baseline.get('suite')!r}",
                file=sys.stderr,
            )
        base_configs = baseline.get("configs", {})
    ok = True
    if baseline.get("mcdc_enabled") and not current.get("mcdc_enabled"):
        print(
            "ERROR: Baseline requires MC/DC coverage (mcdc_enabled=true), "
            "but current run disabled MC/DC instrumentation (--no-mcdc).",
            file=sys.stderr,
        )
        ok = False
    print(f"\nBaseline comparison against {baseline_path}:")
    print(f"{'Config':18s} | {'Metric':9s} | {'Baseline':>18s} | {'Current':>18s} | {'Delta':>10s}")
    print("-" * 85)
    compared_configs = 0
    for name, cfg in current["configs"].items():
        if name not in base_configs:
            print(f"{name:18s} | (not in baseline)")
            continue
        compared_configs += 1
        b_totals = base_configs[name]["totals"]
        c_totals = cfg["totals"]
        for key in ("regions", "functions", "lines", "branches", "mcdc"):
            bm = b_totals[key]
            cm = c_totals[key]
            bp = bm["percent"]
            cp = cm["percent"]
            if bp is None and cp is None:
                delta_str = "n/a"
            elif bp is None:
                delta_str = "new"
            elif cp is None:
                ok = False
                delta_str = "MISSING"
            else:
                delta = cp - bp
                delta_str = f"{delta:+.2f}%"
                if cp + 1e-9 < bp:
                    ok = False
                    delta_str += " REGR"
            print(f"{name:18s} | {key:9s} | {_fmt_compact(bm):>18s} | {_fmt_compact(cm):>18s} | {delta_str:>10s}")
    if compared_configs == 0:
        print(
            f"ERROR: None of the run configs ({', '.join(current['configs'])}) exist in baseline {baseline_path}.",
            file=sys.stderr,
        )
        ok = False
    return ok


def build_baseline_payload(summary: dict[str, Any], companion_full: dict[str, Any] | None = None) -> dict[str, Any]:
    """Produce a compact, deterministic JSON payload matching the unified SFWA baseline schema."""
    payload: dict[str, Any] = {
        "schema_version": 1,
        "project": PROJECT_NAME,
        "suite": summary["suite"],
        "mcdc_enabled": summary["mcdc_enabled"],
        "git_commit": summary["git_commit"],
        "compiler": summary["compiler"],
        "llvm_cov": summary["llvm_cov"],
        "primary_config": summary["primary_config"],
        "configs": {},
    }
    for name, cfg in summary["configs"].items():
        payload["configs"][name] = {
            "description": cfg["description"],
            "defines": cfg["defines"],
            "ldflags": cfg["ldflags"],
            "totals": cfg["totals"],
            "files": cfg["files"],
            "mcdc_decisions_summary": cfg["mcdc_decisions_summary"],
        }
    if companion_full is not None:
        payload["companion_full_suite"] = {
            name: {
                "totals": cfg["totals"],
                "files": cfg["files"],
                "mcdc_decisions_summary": cfg["mcdc_decisions_summary"],
            }
            for name, cfg in companion_full["configs"].items()
            if name in ("no-libm", "no-libm-fast-le")
        }
    return payload


def run_suite(
    selected: list[BuildConfig],
    *,
    suite: str,
    cc_path: str,
    cc_ver: str,
    llvm_profdata: str,
    llvm_cov: str,
    llvm_cov_ver: str,
    cov_flags: list[str],
    mcdc: bool,
    html: bool,
    out_dir: Path,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    extra_by_cfg: dict[str, list[Path]] = {c.name: [] for c in selected}

    if suite == "full":
        raw_dir = out_dir / "_python_suite_profraw"
        if raw_dir.exists():
            shutil.rmtree(raw_dir)
        raw_dir.mkdir(parents=True)
        print("Running Python terrain encoder integration tests with Clang MC/DC instrumentation...")
        nolibm_raws, fastle_raws = run_terrain_encoder_suite(cc_path, cov_flags, raw_dir)
        if "no-libm" in extra_by_cfg:
            extra_by_cfg["no-libm"].extend(nolibm_raws)
        if "no-libm-fast-le" in extra_by_cfg:
            extra_by_cfg["no-libm-fast-le"].extend(fastle_raws)

    src_cache: dict[str, list[str]] = {}
    configs_out: dict[str, Any] = {}
    for cfg in selected:
        result = run_config(
            cfg,
            cc_path=cc_path,
            llvm_profdata=llvm_profdata,
            llvm_cov=llvm_cov,
            cov_flags=cov_flags,
            mcdc=mcdc,
            html=html,
            out_dir=out_dir,
            extra_profraws=extra_by_cfg[cfg.name],
            src_cache=src_cache,
        )
        configs_out[cfg.name] = result
        t = result["totals"]
        print(
            f"[COV] {cfg.name:18s} | "
            f"Regions {_fmt_compact(t['regions']):>18s} | "
            f"Funcs {_fmt_compact(t['functions']):>14s} | "
            f"Lines {_fmt_compact(t['lines']):>18s} | "
            f"Branches {_fmt_compact(t['branches']):>18s} | "
            f"MC/DC {_fmt_compact(t['mcdc']):>15s}"
        )

    primary = "no-libm" if "no-libm" in configs_out else selected[0].name
    return {
        "schema_version": 1,
        "project": PROJECT_NAME,
        "suite": suite,
        "mcdc_enabled": mcdc,
        "git_commit": get_git_commit(),
        "compiler": cc_ver,
        "llvm_cov": llvm_cov_ver,
        "primary_config": primary,
        "configs": configs_out,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument(
        "--cc",
        default=os.environ.get("COVERAGE_CC", "clang"),
        help="Clang C compiler (default: $COVERAGE_CC or 'clang')",
    )
    ap.add_argument("--llvm-profdata", default=None, help="Explicit path to llvm-profdata")
    ap.add_argument("--llvm-cov", default=None, help="Explicit path to llvm-cov")
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "build" / "coverage",
        help="Directory for coverage artifacts (default: build/coverage)",
    )
    ap.add_argument(
        "--configs",
        default="all",
        help=f"Comma-separated configs or 'all' (available: {', '.join(CONFIG_BY_NAME)})",
    )
    ap.add_argument(
        "--suite",
        choices=("unit", "full"),
        default="unit",
        help="Test suite to measure: 'unit' (C tests/test_mcu_geo.c, zero extra deps) or "
        "'full' (unit + test_suite.py terrain encoder tests; requires numpy)",
    )
    ap.add_argument(
        "--with-companion-full",
        action="store_true",
        help="When capturing --suite unit baseline, also run --suite full on no-libm/no-libm-fast-le "
        "and record companion numbers in baseline outputs (requires numpy)",
    )
    ap.add_argument("--no-mcdc", action="store_true", help="Disable -fcoverage-mcdc instrumentation")
    ap.add_argument("--no-html", action="store_true", help="Skip HTML report generation")
    ap.add_argument("--write-baseline", type=Path, default=None, help="Write JSON baseline to path")
    ap.add_argument("--write-baseline-md", type=Path, default=None, help="Write Markdown baseline report to path")
    ap.add_argument("--check-baseline", type=Path, default=None, help="Fail if any metric regresses below baseline JSON")
    ap.add_argument(
        "--gate-config",
        default="no-libm",
        help="Config name or 'all' used for --min-* threshold checks (default: no-libm)",
    )
    ap.add_argument("--min-region", type=float, default=None, help="Minimum region coverage %% for --gate-config")
    ap.add_argument("--min-function", type=float, default=None, help="Minimum function coverage %% for --gate-config")
    ap.add_argument("--min-line", type=float, default=None, help="Minimum line coverage %% for --gate-config")
    ap.add_argument("--min-branch", type=float, default=None, help="Minimum branch coverage %% for --gate-config")
    ap.add_argument("--min-mcdc", type=float, default=None, help="Minimum MC/DC coverage %% for --gate-config")
    args = ap.parse_args()

    if args.configs == "all":
        selected = list(ALL_CONFIGS)
    else:
        names = [n.strip() for n in args.configs.split(",") if n.strip()]
        unknown = [n for n in names if n not in CONFIG_BY_NAME]
        if unknown:
            ap.error(f"Unknown config(s): {', '.join(unknown)}. Available: {', '.join(CONFIG_BY_NAME)}")
        selected = [CONFIG_BY_NAME[n] for n in names]

    out_dir = args.out_dir.resolve()
    mcdc = not args.no_mcdc
    cc_path, cc_ver, installed_dir, major = detect_clang(args.cc)
    llvm_profdata = find_llvm_tool("llvm-profdata", args.llvm_profdata, cc_path, installed_dir, major)
    llvm_cov = find_llvm_tool("llvm-cov", args.llvm_cov, cc_path, installed_dir, major)
    llvm_cov_ver = _run([llvm_cov, "--version"]).stdout.splitlines()[0].strip()
    cov_flags = probe_coverage_flags(cc_path, mcdc=mcdc)

    print(f"Clang        : {cc_ver} ({cc_path})")
    print(f"llvm-profdata: {llvm_profdata}")
    print(f"llvm-cov     : {llvm_cov_ver} ({llvm_cov})")
    print(f"Flags        : -O0 -g {' '.join(cov_flags)}")
    print(f"Suite        : {args.suite}")
    print(f"Output dir   : {out_dir}")

    summary = run_suite(
        selected,
        suite=args.suite,
        cc_path=cc_path,
        cc_ver=cc_ver,
        llvm_profdata=llvm_profdata,
        llvm_cov=llvm_cov,
        llvm_cov_ver=llvm_cov_ver,
        cov_flags=cov_flags,
        mcdc=mcdc,
        html=not args.no_html,
        out_dir=out_dir,
    )

    companion_full: dict[str, Any] | None = None
    if args.with_companion_full:
        if args.suite != "unit":
            raise RuntimeError("--with-companion-full is only valid with --suite unit")
        full_cfgs = [CONFIG_BY_NAME[n] for n in ("no-libm", "no-libm-fast-le") if n in summary["configs"]]
        companion_full = run_suite(
            full_cfgs,
            suite="full",
            cc_path=cc_path,
            cc_ver=cc_ver,
            llvm_profdata=llvm_profdata,
            llvm_cov=llvm_cov,
            llvm_cov_ver=llvm_cov_ver,
            cov_flags=cov_flags,
            mcdc=mcdc,
            html=not args.no_html,
            out_dir=out_dir / "full",
        )

    baseline_payload = build_baseline_payload(summary, companion_full=companion_full)
    md_text = render_markdown(summary, companion_full=companion_full)

    (out_dir / "summary.json").write_text(json.dumps(baseline_payload, indent=2) + "\n", encoding="utf-8")
    (out_dir / "summary.md").write_text(md_text, encoding="utf-8")

    if args.write_baseline is not None:
        args.write_baseline.parent.mkdir(parents=True, exist_ok=True)
        args.write_baseline.write_text(json.dumps(baseline_payload, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote JSON baseline    : {args.write_baseline}")

    if args.write_baseline_md is not None:
        args.write_baseline_md.parent.mkdir(parents=True, exist_ok=True)
        args.write_baseline_md.write_text(md_text, encoding="utf-8")
        print(f"Wrote Markdown baseline: {args.write_baseline_md}")

    primary_dir = out_dir / summary["primary_config"]
    print(f"\nPrimary report ({summary['primary_config']}):")
    print(f"  Summary table : {primary_dir / 'report.txt'}")
    print(f"  Functions     : {primary_dir / 'functions.txt'}")
    print(f"  Summary JSON  : {primary_dir / 'summary.json'}")
    print(f"  Full JSON     : {primary_dir / 'coverage.json'}")
    print(f"  MC/DC text    : {primary_dir / 'mcdc.txt'}")
    if not args.no_html:
        print(f"  HTML report   : {primary_dir / 'html' / 'index.html'}")

    exit_code = 0
    if args.check_baseline is not None:
        if not check_against_baseline(summary, args.check_baseline):
            print("\nERROR: Coverage baseline check failed.", file=sys.stderr)
            exit_code = 1

    thresholds = (
        ("regions", args.min_region),
        ("functions", args.min_function),
        ("lines", args.min_line),
        ("branches", args.min_branch),
        ("mcdc", args.min_mcdc),
    )
    if any(v is not None for _, v in thresholds):
        if args.gate_config == "all":
            gate_names = list(summary["configs"].keys())
        else:
            if args.gate_config not in summary["configs"]:
                raise RuntimeError(f"--gate-config {args.gate_config!r} was not run")
            gate_names = [args.gate_config]
        for gname in gate_names:
            gt = summary["configs"][gname]["totals"]
            for metric, threshold in thresholds:
                if threshold is None:
                    continue
                pct = gt[metric]["percent"]
                if pct is None or pct + 1e-9 < threshold:
                    print(
                        f"ERROR: {gname} {metric} coverage {pct}% < required {threshold:.2f}%",
                        file=sys.stderr,
                    )
                    exit_code = 1

    return exit_code


if __name__ == "__main__":
    sys.exit(main())
