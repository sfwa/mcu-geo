# sfwa/mcu-geo — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `d94b669`
- **Test suite:** `unit`
- **Compiler & tools:** `Apple clang version 21.0.0 (clang-2100.4.1.1)` / `Apple LLVM version 21.0.0`
- **Instrumentation flags:** `-O0 -g -fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc`
- **Scope:** 9 library translation units (`src/*.c`) and internal headers (`src/*.h`); `tests/test_mcu_geo.c` is compiled uninstrumented.
- **Machine-readable snapshot:** [`docs/coverage_baseline.json`](coverage_baseline.json)

### Reproduction

```sh
# Multi-configuration matrix (all 6 host build switches) + baseline comparison:
make coverage
python3 tools/coverage.py --check-baseline docs/coverage_baseline.json

# Single-configuration CMake target (matching sfwa/protocol):
cmake -S . -B build-coverage -DCMAKE_C_COMPILER=clang -DMCU_GEO_COVERAGE=ON
cmake --build build-coverage --target coverage
```

## Configuration Summary

Each `#if` build-switch configuration is built, executed, and reported in isolation (zero `llvm-cov` CFG hash mismatches).

| Configuration | Build Switches | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `no-libm` | `-DMCU_GEO_NO_LIBM=1` | 2257 / 2257 (100.00%) | 88 / 88 (100.00%) | 2607 / 2607 (100.00%) | 1224 / 1224 (100.00%) | 206 / 206 (100.00%) |
| `libm` | `-DMCU_GEO_NO_LIBM=0` | 2225 / 2225 (100.00%) | 86 / 86 (100.00%) | 2573 / 2573 (100.00%) | 1202 / 1202 (100.00%) | 206 / 206 (100.00%) |
| `no-libm-fast-le` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_FAST_UNALIGNED_LE=1` | 2258 / 2258 (100.00%) | 88 / 88 (100.00%) | 2605 / 2605 (100.00%) | 1224 / 1224 (100.00%) | 206 / 206 (100.00%) |
| `no-libm-soft-sqrt` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_NO_HW_SQRT=1` | 2257 / 2257 (100.00%) | 88 / 88 (100.00%) | 2616 / 2616 (100.00%) | 1224 / 1224 (100.00%) | 206 / 206 (100.00%) |
| `no-libm-wmm-lut` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_WMM_NORM_LUT=1` | 2259 / 2259 (100.00%) | 88 / 88 (100.00%) | 2610 / 2610 (100.00%) | 1224 / 1224 (100.00%) | 206 / 206 (100.00%) |
| `no-libm-soft-ctz` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_NO_BUILTIN_CTZ=1` | 2259 / 2259 (100.00%) | 88 / 88 (100.00%) | 2612 / 2612 (100.00%) | 1226 / 1226 (100.00%) | 206 / 206 (100.00%) |

## Summary Table (`no-libm`)

| File | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 165 / 165 (100.00%) | 4 / 4 (100.00%) | 174 / 174 (100.00%) | 72 / 72 (100.00%) | 9 / 9 (100.00%) |
| `src/egm2008_sh.c` | 28 / 28 (100.00%) | 1 / 1 (100.00%) | 62 / 62 (100.00%) | 20 / 20 (100.00%) | — |
| `src/egm2008_tiny.c` | 18 / 18 (100.00%) | 1 / 1 (100.00%) | 24 / 24 (100.00%) | 6 / 6 (100.00%) | — |
| `src/mcu_geo_internal.h` | 100 / 100 (100.00%) | 18 / 18 (100.00%) | 174 / 174 (100.00%) | 58 / 58 (100.00%) | 6 / 6 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 1 / 1 (100.00%) | 1 / 1 (100.00%) | 10 / 10 (100.00%) | — | — |
| `src/terrain.c` | 1875 / 1875 (100.00%) | 60 / 60 (100.00%) | 1981 / 1981 (100.00%) | 1022 / 1022 (100.00%) | 191 / 191 (100.00%) |
| `src/wmm2025_bitpack_impl.h` | 40 / 40 (100.00%) | 2 / 2 (100.00%) | 103 / 103 (100.00%) | 24 / 24 (100.00%) | — |
| `src/wmm2025_coarse.c` | 30 / 30 (100.00%) | 1 / 1 (100.00%) | 79 / 79 (100.00%) | 22 / 22 (100.00%) | — |
| **TOTAL** | **2257 / 2257 (100.00%)** | **88 / 88 (100.00%)** | **2607 / 2607 (100.00%)** | **1224 / 1224 (100.00%)** | **206 / 206 (100.00%)** |

## MC/DC Decision Breakdown (`no-libm`)

Clang tracks MC/DC independence pairs on every boolean decision containing 2 or more conditions (`&&` / `||`). Across the library there are **88** instrumented multi-condition decisions comprising **206** conditions (**88** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 4 | 4 | 0 | 0 | 9 / 9 (100.00%) |
| `src/mcu_geo_internal.h` | 3 | 3 | 0 | 0 | 6 / 6 (100.00%) |
| `src/terrain.c` | 81 | 81 | 0 | 0 | 191 / 191 (100.00%) |
| **TOTAL** | **88** | **88** | **0** | **0** | **206 / 206 (100.00%)** |

## Functions Below 100% Coverage (`no-libm`)

| File | Function | Regions | Lines | Branches | MC/DC Conditions |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | `egm2008_dct32.c:egm2008_dct32_eval_tile` | 43 / 47 (91.49%) | 57 / 57 (100.00%) | 18 / 20 (90.00%) | — |
| `src/wmm2025_bitpack_impl.h` | `wmm2025_lossless.c:wmm2025_lossless_read_coeff` | 5 / 5 (100.00%) | 13 / 13 (100.00%) | 1 / 2 (50.00%) | — |

## Uncovered MC/DC Decisions (`no-libm`)

**0** decisions have uncovered MC/DC independence pairs (**0** missed conditions).

## Measurement Notes

1. **Macro-instantiated implementation headers:** `src/wmm2025_sweet.c` and `src/wmm2025_lossless.c` instantiate their functions from `src/wmm2025_bitpack_impl.h`; `src/egm2008_dct15.c` and `src/egm2008_dct32.c` instantiate theirs from `src/egm2008_dct_impl.h`. `include/mcu_geo.h` and `src/data/*.h` contain declarations and `const` lookup tables only (0 executable functions).
2. **Per-configuration isolation:** Conditional `#if` switches (`NO_LIBM`, `FAST_UNALIGNED_LE`, `NO_HW_SQRT`, `WMM_NORM_LUT`, `NO_BUILTIN_CTZ`) alter function CFGs, so each configuration is profiled and reported separately with zero `llvm-cov` hash-mismatch warnings.
3. **MC/DC condition count ceiling:** Every multi-condition decision across `src/` has ≤ 5 conditions, within Clang 18+'s default 6-condition limit (0 skipped expressions).
