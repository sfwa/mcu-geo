# sfwa/mcu-geo — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `e9cb20a`
- **Test suite:** `unit`
- **Compiler & tools:** `Apple clang version 21.0.0 (clang-2100.4.1.1)` / `Apple LLVM version 21.0.0`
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
| `include/mcu_geo.h` | 143 / 143 (100.00%) | — | — | — | — |
| `src/egm2008_dct15.c` | 29 / 29 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/egm2008_dct32.c` | 29 / 29 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/egm2008_dct_impl.h` | 194 / 194 (100.00%) | 4 / 4 (100.00%) | 349 / 349 (100.00%) | 140 / 140 (100.00%) | 18 / 18 (100.00%) |
| `src/egm2008_sh.c` | 26 / 26 (100.00%) | 1 / 1 (100.00%) | 62 / 62 (100.00%) | 20 / 20 (100.00%) | — |
| `src/egm2008_tiny.c` | 8 / 8 (100.00%) | 1 / 1 (100.00%) | 24 / 24 (100.00%) | 6 / 6 (100.00%) | — |
| `src/gnss_time.c` | 115 / 115 (100.00%) | 9 / 9 (100.00%) | 136 / 136 (100.00%) | 70 / 70 (100.00%) | 12 / 12 (100.00%) |
| `src/isa.c` | 165 / 165 (100.00%) | 18 / 18 (100.00%) | 230 / 230 (100.00%) | 116 / 116 (100.00%) | 42 / 42 (100.00%) |
| `src/mcu_geo_internal.h` | 114 / 114 (100.00%) | 20 / 20 (100.00%) | 186 / 186 (100.00%) | 60 / 60 (100.00%) | 6 / 6 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 37 / 37 (100.00%) | 3 / 3 (100.00%) | 36 / 36 (100.00%) | 30 / 30 (100.00%) | 15 / 15 (100.00%) |
| `src/terrain.c` | 1835 / 1835 (100.00%) | 60 / 60 (100.00%) | 1981 / 1981 (100.00%) | 1022 / 1022 (100.00%) | 191 / 191 (100.00%) |
| `src/wgs84.c` | 380 / 380 (100.00%) | 45 / 45 (100.00%) | 727 / 727 (100.00%) | 218 / 218 (100.00%) | 31 / 31 (100.00%) |
| `src/wmm2025_bitpack_impl.h` | 54 / 54 (100.00%) | 2 / 2 (100.00%) | 200 / 200 (100.00%) | 42 / 42 (100.00%) | — |
| `src/wmm2025_coarse.c` | 25 / 25 (100.00%) | 1 / 1 (100.00%) | 76 / 76 (100.00%) | 20 / 20 (100.00%) | — |
| `src/wmm2025_lossless.c` | 5 / 5 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| `src/wmm2025_sweet.c` | 5 / 5 (100.00%) | 1 / 1 (100.00%) | 3 / 3 (100.00%) | — | — |
| **TOTAL** | **3164 / 3164 (100.00%)** | **168 / 168 (100.00%)** | **4019 / 4019 (100.00%)** | **1744 / 1744 (100.00%)** | **315 / 315 (100.00%)** |

## MC/DC Decision Breakdown (Per Instantiation)

Across `sfwa/mcu-geo` there are **132** instrumented multi-condition decision instantiation(s) comprising **315** conditions (**132** fully covered, **0** partially covered, **0** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 8 | 8 | 0 | 0 | 18 / 18 (100.00%) |
| `src/gnss_time.c` | 4 | 4 | 0 | 0 | 12 / 12 (100.00%) |
| `src/isa.c` | 18 | 18 | 0 | 0 | 42 / 42 (100.00%) |
| `src/mcu_geo_internal.h` | 3 | 3 | 0 | 0 | 6 / 6 (100.00%) |
| `src/mcu_geo_mag_elements.c` | 6 | 6 | 0 | 0 | 15 / 15 (100.00%) |
| `src/terrain.c` | 81 | 81 | 0 | 0 | 191 / 191 (100.00%) |
| `src/wgs84.c` | 12 | 12 | 0 | 0 | 31 / 31 (100.00%) |
| **TOTAL** | **132** | **132** | **0** | **0** | **315 / 315 (100.00%)** |

## Uncovered MC/DC Decisions

**0** decision instantiation(s) have uncovered MC/DC independence pairs (**0** missed conditions).
