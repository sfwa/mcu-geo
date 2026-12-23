# sfwa/mcu-geo — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `5be8641`
- **Test suite:** `unit`
- **Compiler & tools:** `Ubuntu clang version 18.1.3 (1ubuntu1)` / `Ubuntu LLVM version 18.1.3`
- **Instrumentation flags:** `-O0 -g -fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc`
- **Counting rules:** `per-instantiation-v2` (version `2`)
- **Template coverage policy:** `per-instantiation` (every template instantiation must independently satisfy statement (region/line), decision/branch, and MC/DC coverage; compile-time-only `constexpr` functions count as uncovered unless called at runtime)
- **Primary config:** `no-libm` — Zero-libm default (MCU / CMake default; aligned uint32 bitstream, HW sqrt)
- **Machine-readable snapshot:** [`docs/coverage_baseline.json`](coverage_baseline.json)

### Reproduction

```sh
sfwa-qa coverage --no-html
sfwa-qa coverage --write-baseline
```

## Summary Table

| File | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `include/mcu_geo.h` | 189 / 189 (100.00%) | — | — | — | — |
| `src/egm2008_dct15.c` | 12 / 12 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/egm2008_dct32.c` | 12 / 12 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/egm2008_dct_impl.h` | 122 / 122 (100.00%) | 3 / 3 (100.00%) | 203 / 203 (100.00%) | 92 / 92 (100.00%) | 6 / 6 (100.00%) |
| `src/egm2008_sh.c` | 13 / 13 (100.00%) | 1 / 1 (100.00%) | 64 / 64 (100.00%) | 10 / 10 (100.00%) | — |
| `src/egm2008_tiny.c` | 12 / 12 (100.00%) | 1 / 1 (100.00%) | 32 / 32 (100.00%) | 10 / 10 (100.00%) | — |
| `src/gnss_time.c` | 98 / 98 (100.00%) | 9 / 9 (100.00%) | 153 / 153 (100.00%) | 72 / 72 (100.00%) | 12 / 12 (100.00%) |
| `src/isa.c` | 264 / 264 (100.00%) | 27 / 27 (100.00%) | 423 / 423 (100.00%) | 174 / 174 (100.00%) | 55 / 55 (100.00%) |
| `src/mcu_geo_internal.h` | 124 / 124 (100.00%) | 22 / 22 (100.00%) | 178 / 178 (100.00%) | 60 / 60 (100.00%) | 4 / 4 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 36 / 36 (100.00%) | 3 / 3 (100.00%) | 47 / 47 (100.00%) | 30 / 30 (100.00%) | 15 / 15 (100.00%) |
| `src/terrain.c` | 1043 / 1043 (100.00%) | 60 / 60 (100.00%) | 1392 / 1392 (100.00%) | 726 / 726 (100.00%) | 176 / 176 (100.00%) |
| `src/wgs84.c` | 306 / 306 (100.00%) | 64 / 64 (100.00%) | 804 / 804 (100.00%) | 166 / 166 (100.00%) | 29 / 29 (100.00%) |
| `src/wmm2025_bitpack_impl.h` | 36 / 36 (100.00%) | 2 / 2 (100.00%) | 222 / 222 (100.00%) | 20 / 20 (100.00%) | — |
| `src/wmm2025_coarse.c` | 19 / 19 (100.00%) | 1 / 1 (100.00%) | 89 / 89 (100.00%) | 12 / 12 (100.00%) | — |
| `src/wmm2025_lossless.c` | 5 / 5 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/wmm2025_sweet.c` | 5 / 5 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| **TOTAL** | **2296 / 2296 (100.00%)** | **197 / 197 (100.00%)** | **3619 / 3619 (100.00%)** | **1372 / 1372 (100.00%)** | **297 / 297 (100.00%)** |

## MC/DC Decision Breakdown (Per Instantiation)

Across `sfwa/mcu-geo` there are **124** instrumented multi-condition decision instantiation(s) comprising **297** conditions (**124** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 2 | 2 | 0 | 0 | 6 / 6 (100.00%) |
| `src/gnss_time.c` | 4 | 4 | 0 | 0 | 12 / 12 (100.00%) |
| `src/isa.c` | 24 | 24 | 0 | 0 | 55 / 55 (100.00%) |
| `src/mcu_geo_internal.h` | 2 | 2 | 0 | 0 | 4 / 4 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 6 | 6 | 0 | 0 | 15 / 15 (100.00%) |
| `src/terrain.c` | 75 | 75 | 0 | 0 | 176 / 176 (100.00%) |
| `src/wgs84.c` | 11 | 11 | 0 | 0 | 29 / 29 (100.00%) |
| **TOTAL** | **124** | **124** | **0** | **0** | **297 / 297 (100.00%)** |

## Uncovered MC/DC Decisions

**0** decision instantiation(s) have uncovered MC/DC independence pairs (**0** missed conditions).
