# sfwa/mcu-geo — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `e9cb20a`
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
| `no-libm` | `-DMCU_GEO_NO_LIBM=1` | 3091 / 3091 (100.00%) | 164 / 164 (100.00%) | 3815 / 3815 (100.00%) | 1656 / 1656 (100.00%) | 306 / 306 (100.00%) |
| `libm` | `-DMCU_GEO_NO_LIBM=0` | 3021 / 3021 (100.00%) | 161 / 161 (100.00%) | 3750 / 3750 (100.00%) | 1610 / 1610 (100.00%) | 304 / 304 (100.00%) |
| `no-libm-fast-le` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_FAST_UNALIGNED_LE=1` | 3092 / 3092 (100.00%) | 164 / 164 (100.00%) | 3813 / 3813 (100.00%) | 1656 / 1656 (100.00%) | 306 / 306 (100.00%) |
| `no-libm-soft-sqrt` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_NO_HW_SQRT=1` | 3091 / 3091 (100.00%) | 164 / 164 (100.00%) | 3824 / 3824 (100.00%) | 1656 / 1656 (100.00%) | 306 / 306 (100.00%) |
| `no-libm-wmm-lut` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_WMM_NORM_LUT=1` | 3093 / 3093 (100.00%) | 164 / 164 (100.00%) | 3818 / 3818 (100.00%) | 1656 / 1656 (100.00%) | 306 / 306 (100.00%) |
| `no-libm-soft-ctz` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_NO_BUILTIN_CTZ=1` | 3093 / 3093 (100.00%) | 164 / 164 (100.00%) | 3820 / 3820 (100.00%) | 1658 / 1658 (100.00%) | 306 / 306 (100.00%) |

## Summary Table (`no-libm`)

| File | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 165 / 165 (100.00%) | 4 / 4 (100.00%) | 174 / 174 (100.00%) | 72 / 72 (100.00%) | 9 / 9 (100.00%) |
| `src/egm2008_sh.c` | 28 / 28 (100.00%) | 1 / 1 (100.00%) | 62 / 62 (100.00%) | 20 / 20 (100.00%) | — |
| `src/egm2008_tiny.c` | 18 / 18 (100.00%) | 1 / 1 (100.00%) | 24 / 24 (100.00%) | 6 / 6 (100.00%) | — |
| `src/gnss_time.c` | 121 / 121 (100.00%) | 9 / 9 (100.00%) | 136 / 136 (100.00%) | 70 / 70 (100.00%) | 12 / 12 (100.00%) |
| `src/isa.c` | 201 / 201 (100.00%) | 18 / 18 (100.00%) | 230 / 230 (100.00%) | 116 / 116 (100.00%) | 42 / 42 (100.00%) |
| `src/mcu_geo_internal.h` | 105 / 105 (100.00%) | 20 / 20 (100.00%) | 186 / 186 (100.00%) | 60 / 60 (100.00%) | 6 / 6 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 49 / 49 (100.00%) | 3 / 3 (100.00%) | 42 / 42 (100.00%) | 30 / 30 (100.00%) | 15 / 15 (100.00%) |
| `src/terrain.c` | 1875 / 1875 (100.00%) | 60 / 60 (100.00%) | 1981 / 1981 (100.00%) | 1022 / 1022 (100.00%) | 191 / 191 (100.00%) |
| `src/wgs84.c` | 463 / 463 (100.00%) | 45 / 45 (100.00%) | 804 / 804 (100.00%) | 218 / 218 (100.00%) | 31 / 31 (100.00%) |
| `src/wmm2025_bitpack_impl.h` | 38 / 38 (100.00%) | 2 / 2 (100.00%) | 100 / 100 (100.00%) | 22 / 22 (100.00%) | — |
| `src/wmm2025_coarse.c` | 28 / 28 (100.00%) | 1 / 1 (100.00%) | 76 / 76 (100.00%) | 20 / 20 (100.00%) | — |
| **TOTAL** | **3091 / 3091 (100.00%)** | **164 / 164 (100.00%)** | **3815 / 3815 (100.00%)** | **1656 / 1656 (100.00%)** | **306 / 306 (100.00%)** |

## MC/DC Decision Breakdown (`no-libm`)

Clang tracks MC/DC independence pairs on every boolean decision containing 2 or more conditions (`&&` / `||`). Across the library there are **128** instrumented multi-condition decisions comprising **306** conditions (**128** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 4 | 4 | 0 | 0 | 9 / 9 (100.00%) |
| `src/gnss_time.c` | 4 | 4 | 0 | 0 | 12 / 12 (100.00%) |
| `src/isa.c` | 18 | 18 | 0 | 0 | 42 / 42 (100.00%) |
| `src/mcu_geo_internal.h` | 3 | 3 | 0 | 0 | 6 / 6 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 6 | 6 | 0 | 0 | 15 / 15 (100.00%) |
| `src/terrain.c` | 81 | 81 | 0 | 0 | 191 / 191 (100.00%) |
| `src/wgs84.c` | 12 | 12 | 0 | 0 | 31 / 31 (100.00%) |
| **TOTAL** | **128** | **128** | **0** | **0** | **306 / 306 (100.00%)** |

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
