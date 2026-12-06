# sfwa/mcu-geo — Code Coverage Baseline (Clang + MC/DC)

## Capture Metadata

- **Git commit:** `1c7bafe`
- **Test suite:** `unit`
- **Compiler & tools:** `Apple clang version 21.0.0 (clang-2100.4.1.1)` / `Apple LLVM version 21.0.0`
- **Instrumentation flags:** `-O0 -g -fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc`
- **Scope:** 9 library translation units (`src/*.c`) and internal headers (`src/*.h`); `tests/test_mcu_geo.c` is compiled uninstrumented.
- **Machine-readable snapshot:** [`docs/coverage_baseline.json`](coverage_baseline.json)

### Reproduction

```sh
# Multi-configuration matrix (all 5 host build switches) + baseline comparison:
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
| `no-libm` | `-DMCU_GEO_NO_LIBM=1` | 1888 / 2302 (82.02%) | 80 / 85 (94.12%) | 2192 / 2684 (81.67%) | 942 / 1256 (75.00%) | 77 / 212 (36.32%) |
| `libm` | `-DMCU_GEO_NO_LIBM=0` | 1857 / 2272 (81.73%) | 79 / 85 (92.94%) | 2160 / 2631 (82.10%) | 920 / 1234 (74.55%) | 77 / 212 (36.32%) |
| `no-libm-fast-le` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_FAST_UNALIGNED_LE=1` | 1889 / 2303 (82.02%) | 81 / 85 (95.29%) | 2195 / 2681 (81.87%) | 942 / 1256 (75.00%) | 76 / 212 (35.85%) |
| `no-libm-soft-sqrt` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_NO_HW_SQRT=1` | 1888 / 2302 (82.02%) | 80 / 85 (94.12%) | 2201 / 2684 (82.00%) | 942 / 1256 (75.00%) | 77 / 212 (36.32%) |
| `no-libm-wmm-lut` | `-DMCU_GEO_NO_LIBM=1` `-DMCU_GEO_WMM_NORM_LUT=1` | 1890 / 2304 (82.03%) | 80 / 85 (94.12%) | 2195 / 2687 (81.69%) | 942 / 1256 (75.00%) | 77 / 212 (36.32%) |

## Summary Table (`no-libm`)

| File | Regions | Functions | Lines | Branches | MC/DC Conditions |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 169 / 181 (93.37%) | 4 / 4 (100.00%) | 175 / 186 (94.09%) | 73 / 80 (91.25%) | 9 / 9 (100.00%) |
| `src/egm2008_sh.c` | 28 / 28 (100.00%) | 1 / 1 (100.00%) | 62 / 62 (100.00%) | 20 / 20 (100.00%) | — |
| `src/egm2008_tiny.c` | 18 / 18 (100.00%) | 1 / 1 (100.00%) | 24 / 24 (100.00%) | 6 / 6 (100.00%) | — |
| `src/mcu_geo_internal.h` | 92 / 100 (92.00%) | 16 / 20 (80.00%) | 161 / 235 (68.51%) | 53 / 58 (91.38%) | 5 / 6 (83.33%) |
| `src/mcu_geo_mag_elements.c` | 1 / 1 (100.00%) | 1 / 1 (100.00%) | 10 / 10 (100.00%) | — | — |
| `src/terrain.c` | 1510 / 1904 (79.31%) | 54 / 55 (98.18%) | 1578 / 1985 (79.50%) | 744 / 1046 (71.13%) | 63 / 197 (31.98%) |
| `src/wmm2025_bitpack_impl.h` | 40 / 40 (100.00%) | 2 / 2 (100.00%) | 103 / 103 (100.00%) | 24 / 24 (100.00%) | — |
| `src/wmm2025_coarse.c` | 30 / 30 (100.00%) | 1 / 1 (100.00%) | 79 / 79 (100.00%) | 22 / 22 (100.00%) | — |
| **TOTAL** | **1888 / 2302 (82.02%)** | **80 / 85 (94.12%)** | **2192 / 2684 (81.67%)** | **942 / 1256 (75.00%)** | **77 / 212 (36.32%)** |

## MC/DC Decision Breakdown (`no-libm`)

Clang tracks MC/DC independence pairs on every boolean decision containing 2 or more conditions (`&&` / `||`). Across the library there are **91** instrumented multi-condition decisions comprising **212** conditions (**24** fully covered, **20** partially covered, **47** at 0%):

| File | Decisions | Fully Covered | Partially Covered | 0% Covered | Conditions Covered |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `src/egm2008_dct_impl.h` | 4 | 4 | 0 | 0 | 9 / 9 (100.00%) |
| `src/mcu_geo_internal.h` | 3 | 2 | 1 | 0 | 5 / 6 (83.33%) |
| `src/terrain.c` | 84 | 18 | 19 | 47 | 63 / 197 (31.98%) |
| **TOTAL** | **91** | **24** | **20** | **47** | **77 / 212 (36.32%)** |

## Functions Below 100% Coverage (`no-libm`)

| File | Function | Regions | Lines | Branches | MC/DC Conditions |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `src/terrain.c` | `terrain.c:terrain_parse_header_words` | 91 / 103 (88.35%) | 96 / 108 (88.89%) | 33 / 52 (63.46%) | 5 / 23 (21.74%) |
| `src/terrain.c` | `mcu_geo_terrain_box_max_e7_m` | 99 / 125 (79.20%) | 84 / 105 (80.00%) | 48 / 72 (66.67%) | 3 / 15 (20.00%) |
| `src/terrain.c` | `terrain.c:terrain_decode_block_max_m` | 133 / 169 (78.70%) | 145 / 180 (80.56%) | 76 / 100 (76.00%) | 9 / 20 (45.00%) |
| `src/terrain.c` | `terrain.c:terrain_base_pred_m` | 13 / 43 (30.23%) | 31 / 64 (48.44%) | 5 / 28 (17.86%) | 0 / 10 (0.00%) |
| `src/terrain.c` | `mcu_geo_terrain_decode_block_m` | 67 / 92 (72.83%) | 53 / 79 (67.09%) | 34 / 50 (68.00%) | 0 / 8 (0.00%) |
| `src/terrain.c` | `mcu_geo_terrain_decode_tile` | 47 / 63 (74.60%) | 35 / 51 (68.63%) | 20 / 32 (62.50%) | 0 / 7 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_open_reader_common` | 45 / 54 (83.33%) | 32 / 42 (76.19%) | 18 / 28 (64.29%) | 3 / 10 (30.00%) |
| `src/terrain.c` | `terrain.c:terrain_read_block_hdr` | 37 / 51 (72.55%) | 33 / 47 (70.21%) | 18 / 28 (64.29%) | 0 / 6 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_bind_base` | 28 / 34 (82.35%) | 26 / 30 (86.67%) | 11 / 18 (61.11%) | 1 / 7 (14.29%) |
| `src/terrain.c` | `terrain.c:terrain_sparse_advance` | 36 / 54 (66.67%) | 43 / 59 (72.88%) | 18 / 30 (60.00%) | 0 / 4 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_decode_dct_block_m` | 99 / 113 (87.61%) | 126 / 140 (90.00%) | 61 / 72 (84.72%) | 0 / 4 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_decode_dpcm_q` | 80 / 95 (84.21%) | 68 / 88 (77.27%) | 49 / 58 (84.48%) | 7 / 11 (63.64%) |
| `src/terrain.c` | `terrain.c:terrain_decode_dpcm_m` | 43 / 54 (79.63%) | 47 / 58 (81.03%) | 23 / 30 (76.67%) | 2 / 5 (40.00%) |
| `src/terrain.c` | `terrain.c:terrain_dct_parse_hdr` | 20 / 30 (66.67%) | 22 / 32 (68.75%) | 9 / 16 (56.25%) | 0 / 3 (0.00%) |
| `src/terrain.c` | `mcu_geo_terrain_decode_block` | 34 / 40 (85.00%) | 19 / 25 (76.00%) | 14 / 20 (70.00%) | 2 / 5 (40.00%) |
| `src/terrain.c` | `terrain.c:terrain_float_to_e7` | 22 / 26 (84.62%) | 26 / 28 (92.86%) | 12 / 18 (66.67%) | 3 / 6 (50.00%) |
| `src/terrain.c` | `terrain.c:terrain_base_patch_init` | 39 / 43 (90.70%) | 33 / 37 (89.19%) | 18 / 22 (81.82%) | 1 / 4 (25.00%) |
| `src/terrain.c` | `mcu_geo_terrain_verify_crc` | 24 / 26 (92.31%) | 22 / 24 (91.67%) | 9 / 12 (75.00%) | 2 / 5 (40.00%) |
| `src/terrain.c` | `terrain.c:terrain_open_common` | 29 / 29 (100.00%) | 21 / 21 (100.00%) | 11 / 14 (78.57%) | 3 / 6 (50.00%) |
| `src/terrain.c` | `terrain.c:terrain_read_urice` | 30 / 40 (75.00%) | 36 / 50 (72.00%) | 13 / 20 (65.00%) | 2 / 4 (50.00%) |
| `src/terrain.c` | `terrain.c:terrain_read_rice_fast` | 14 / 20 (70.00%) | 20 / 25 (80.00%) | 6 / 12 (50.00%) | 0 / 2 (0.00%) |
| `src/terrain.c` | `mcu_geo_terrain_block_max_e7_m` | 17 / 23 (73.91%) | 15 / 21 (71.43%) | 6 / 10 (60.00%) | 0 / 2 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_win_peek25` | 19 / 23 (82.61%) | 19 / 24 (79.17%) | 11 / 14 (78.57%) | 3 / 5 (60.00%) |
| `src/terrain.c` | `mcu_geo_terrain_verify_crc_reader` | 38 / 42 (90.48%) | 34 / 38 (89.47%) | 19 / 22 (86.36%) | 4 / 6 (66.67%) |
| `src/terrain.c` | `terrain.c:terrain_seek_block` | 11 / 15 (73.33%) | 13 / 17 (76.47%) | 5 / 8 (62.50%) | 0 / 2 (0.00%) |
| `src/terrain.c` | `mcu_geo_terrain_hae_e7_m` | 16 / 18 (88.89%) | 15 / 17 (88.24%) | 6 / 8 (75.00%) | 0 / 2 (0.00%) |
| `src/terrain.c` | `terrain.c:terrain_read_chk` | 16 / 18 (88.89%) | 18 / 20 (90.00%) | 6 / 8 (75.00%) | 1 / 2 (50.00%) |
| `src/terrain.c` | `terrain.c:terrain_slope_pred` | 29 / 30 (96.67%) | 25 / 27 (92.59%) | 18 / 20 (90.00%) | 3 / 4 (75.00%) |
| `src/terrain.c` | `terrain.c:terrain_base_fill_subblock` | 41 / 63 (65.08%) | 42 / 63 (66.67%) | 24 / 36 (66.67%) | 5 / 5 (100.00%) |
| `src/terrain.c` | `terrain.c:terrain_decode_dct_cell_m` | 35 / 48 (72.92%) | 56 / 68 (82.35%) | 17 / 26 (65.38%) | — |
| `src/terrain.c` | `terrain.c:terrain_decode_cell_m` | 44 / 58 (75.86%) | 51 / 65 (78.46%) | 21 / 28 (75.00%) | — |
| `src/terrain.c` | `terrain.c:terrain_dpcm_init` | 25 / 37 (67.57%) | 35 / 47 (74.47%) | 10 / 16 (62.50%) | — |
| `src/terrain.c` | `terrain.c:terrain_scale_index` | 8 / 14 (57.14%) | 11 / 20 (55.00%) | 4 / 10 (40.00%) | — |
| `src/terrain.c` | `terrain.c:terrain_base_fetch_win` | 15 / 23 (65.22%) | 13 / 21 (61.90%) | 5 / 10 (50.00%) | — |
| `src/egm2008_dct_impl.h` | `egm2008_dct15.c:egm2008_dct15_eval_tile` | 51 / 60 (85.00%) | 60 / 65 (92.31%) | 21 / 26 (80.77%) | — |
| `src/egm2008_dct_impl.h` | `egm2008_dct32.c:egm2008_dct32_eval_tile` | 51 / 60 (85.00%) | 60 / 65 (92.31%) | 21 / 26 (80.77%) | — |
| `src/terrain.c` | `terrain.c:terrain_base_fetch_cell` | 0 / 6 (0.00%) | 0 / 11 (0.00%) | 0 / 2 (0.00%) | — |
| `src/egm2008_dct_impl.h` | `mcu_geo_egm2008_dct15` | 105 / 108 (97.22%) | 79 / 85 (92.94%) | 48 / 50 (96.00%) | 9 / 9 (100.00%) |
| `src/egm2008_dct_impl.h` | `mcu_geo_egm2008_dct32` | 105 / 108 (97.22%) | 79 / 85 (92.94%) | 48 / 50 (96.00%) | 9 / 9 (100.00%) |
| `src/terrain.c` | `terrain.c:terrain_base_coords` | 19 / 21 (90.48%) | 31 / 35 (88.57%) | 14 / 16 (87.50%) | — |
| `src/terrain.c` | `terrain.c:terrain_dpcm_next_err` | 10 / 14 (71.43%) | 12 / 16 (75.00%) | 6 / 8 (75.00%) | — |
| `src/terrain.c` | `terrain.c:terrain_fill_cos_n` | 18 / 20 (90.00%) | 24 / 28 (85.71%) | 10 / 12 (83.33%) | — |
| `src/terrain.c` | `mcu_geo_terrain_block_max_m` | 3 / 5 (60.00%) | 5 / 7 (71.43%) | 1 / 2 (50.00%) | — |
| `src/terrain.c` | `mcu_geo_terrain_open_reader` | 9 / 11 (81.82%) | 7 / 9 (77.78%) | 3 / 4 (75.00%) | — |
| `src/terrain.c` | `mcu_geo_terrain_open_with_base` | 3 / 5 (60.00%) | 4 / 6 (66.67%) | 1 / 2 (50.00%) | — |
| `src/terrain.c` | `mcu_geo_terrain_open_with_base_reader` | 3 / 5 (60.00%) | 4 / 6 (66.67%) | 1 / 2 (50.00%) | — |
| `src/wmm2025_bitpack_impl.h` | `wmm2025_lossless.c:wmm2025_lossless_read_coeff` | 5 / 5 (100.00%) | 13 / 13 (100.00%) | 1 / 2 (50.00%) | — |

### `src/mcu_geo_internal.h` Helper Notes (`no-libm`)

- **Uncalled helpers in `no-libm`:** `mcu_geo_cos_ht` (currently has no callers in `src/*.c`); `mcu_geo_read_eg0` (currently has no callers in `src/*.c`); `mcu_geo_read_sbits` (used only when `FAST_UNALIGNED_LE=1`); `mcu_geo_read_ubits` (only reached on the `mcu_geo_read_urice` slow path).
- **Partially covered helper `mcu_geo_read_urice` (best TU instantiation `egm2008_dct32.c:mcu_geo_read_urice`):** Lines 22 / 27 (81.48%), Branches 4 / 6 (66.67%), MC/DC —.
- **Partially covered helper `mcu_geo_wrap_lon_360_large` (best TU instantiation `wmm2025_coarse.c:mcu_geo_wrap_lon_360_large`):** Lines 35 / 39 (89.74%), Branches 11 / 14 (78.57%), MC/DC 1 / 2 (50.00%).

## Uncovered MC/DC Decisions (`no-libm`)

**67** decisions have uncovered MC/DC independence pairs (**135** missed conditions):

| Location | Covered / Total | Vector | Decision Expression |
| :--- | ---: | :---: | :--- |
| `src/mcu_geo_internal.h:191` | 1 / 2 | `C.` | `sign != 0U && r > 0.0f` |
| `src/terrain.c:133` | 0 / 2 | `..` | `lat_deg < -90.0f \|\| lat_deg > 90.0f` |
| `src/terrain.c:136` | 1 / 2 | `.C` | `lon_deg < -180.0f \|\| lon_deg >= 180.0f` |
| `src/terrain.c:220` | 1 / 2 | `C.` | `x == 1U && x + 1U < b` |
| `src/terrain.c:291` | 1 / 2 | `.C` | `meta[5] != 0U && meta[3] == (uint32_t)idx` |
| `src/terrain.c:323` | 0 / 2 | `..` | `load_w < 2U \|\| !tile->read_fn(tile->read_ctx, byte_off, data, (size_t)load_w * 4U)` |
| `src/terrain.c:371` | 1 / 2 | `C.` | `total > limit - p \|\| qv > (MCU_GEO_MAX_URICE >> k)` |
| `src/terrain.c:395` | 1 / 2 | `C.` | `avail >= limit - p \|\| qv > (MCU_GEO_MAX_URICE >> k)` |
| `src/terrain.c:439` | 0 / 2 | `..` | `total <= avail && total <= limit - p` |
| `src/terrain.c:481` | 0 / 2 | `..` | `gbits + 2U > end_pos - p \|\| step >= slot_limit - *nz_slot` |
| `src/terrain.c:494` | 0 / 2 | `..` | `vz >= 12U \|\| 2U * vz + 2U > rem_avail` |
| `src/terrain.c:538` | 0 / 2 | `..` | `dc < -32768 \|\| dc > 32767` |
| `src/terrain.c:549` | 0 / 2 | `..` | `bmax_d > 65535U \|\| dc + (int32_t)bmax_d > 32767` |
| `src/terrain.c:560` | 0 / 2 | `..` | `bmax_q < -32768 \|\| bmax_q > 32767` |
| `src/terrain.c:587-588` | 0 / 2 | `..` | `!terrain_read_chk(tile, (size_t)tr * tile->sub_count + sub, &pos) \|\| pos >= tile->max_bits` |
| `src/terrain.c:725` | 0 / 4 | `....` | `!full_block && !has_base && ly1 == 0U && lx1 == 0U` |
| `src/terrain.c:921` | 0 / 2 | `..` | `tr0 == tr1 && tc0 == tc1` |
| `src/terrain.c:933-936` | 0 / 2 | `..` | `!terrain_base_fetch_win(base, tr0, tc0, r0 - tr0 * bb, c0 - tc0 * bb, r1 - tr0 * bb, c0 - tc0 * b...` |
| `src/terrain.c:945-948` | 0 / 2 | `..` | `!terrain_base_fetch_win(base, tr0, tc0, r0 - tr0 * bb, c0 - tc0 * bb, r0 - tr0 * bb, c1 - tc0 * b...` |
| `src/terrain.c:956-959` | 0 / 4 | `....` | `!terrain_base_fetch_cell(base, r0, c0, &q00) \|\| !terrain_base_fetch_cell(base, r0, c1, &q01) \|...` |
| `src/terrain.c:1060` | 1 / 2 | `.C` | `(tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U \|\| tile->base_cache_q != NULL` |
| `src/terrain.c:1071-1072` | 0 / 2 | `..` | `r_hi1 - r_lo0 + 1U > MCU_GEO_BASE_PATCH_MAX \|\| c_hi1 - c_lo0 + 1U > MCU_GEO_BASE_PATCH_MAX` |
| `src/terrain.c:1140` | 0 / 3 | `...` | `y == 0U && x == 0U && !st.has_base` |
| `src/terrain.c:1189` | 0 / 3 | `...` | `tile->q_dct_m <= 0.0f \|\| (b != 15U && b != 30U)` |
| `src/terrain.c:1413` | 0 / 2 | `..` | `(col_mask & ubit) == 0U \|\| v + 1U > col_max_v[u]` |
| `src/terrain.c:1520` | 0 / 2 | `..` | `has_base && !terrain_base_patch_pred_m(bp, r0 + y, c0 + x, &base_m)` |
| `src/terrain.c:1545` | 0 / 2 | `..` | `hdr->ac_bits == 0U && !has_base` |
| `src/terrain.c:1549` | 0 / 2 | `..` | `hdr->ac_bits > 0U && hdr->ac_bits < 2U` |
| `src/terrain.c:1563` | 1 / 2 | `C.` | `!has_base && mode <= MCU_GEO_MODE_DPCM_SLOPE` |
| `src/terrain.c:1621` | 0 / 2 | `..` | `hdr->ac_bits > 0U && pos != end_pos` |
| `src/terrain.c:1711` | 0 / 2 | `..` | `has_base && !terrain_base_patch_pred_m(&bp, r0 + y, c0 + x, &base_m)` |
| `src/terrain.c:1729` | 0 / 2 | `..` | `has_out && out_pos != end_pos` |
| `src/terrain.c:1767` | 0 / 3 | `...` | `b == 0U \|\| b > MCU_GEO_TERRAIN_MAX_BLOCK_SIZE \|\| sub_stride == 0U` |
| `src/terrain.c:1770` | 2 / 4 | `..CC` | `rows == 0U \|\| cols == 0U \|\| (rows % b) != 0U \|\| (cols % b) != 0U` |
| `src/terrain.c:1773` | 0 / 3 | `...` | `k_dc > MCU_GEO_MAX_K \|\| k_ac > MCU_GEO_MAX_K \|\| k_max > MCU_GEO_MAX_K` |
| `src/terrain.c:1776` | 0 / 2 | `..` | `span == 0U \|\| span > MCU_GEO_DEG180_E7` |
| `src/terrain.c:1779-1780` | 0 / 3 | `...` | `lat_s < -MCU_GEO_DEG90_E7 \|\| lat_s >= MCU_GEO_DEG90_E7 \|\| (uint32_t)(MCU_GEO_DEG90_E7 - lat_s...` |
| `src/terrain.c:1783` | 1 / 2 | `.C` | `lon_w < -(int32_t)MCU_GEO_DEG180_E7 \|\| lon_w >= (int32_t)MCU_GEO_DEG180_E7` |
| `src/terrain.c:1786-1787` | 2 / 4 | `..CC` | `tile_min_q > tile_max_q \|\| q_step_mm == 0U \|\| q_step_mm > 1000000U \|\| q_dct_mm > 1000000U` |
| `src/terrain.c:1790` | 0 / 2 | `..` | `bit_words < 2U \|\| bit_words > 0x07ffffffU` |
| `src/terrain.c:1861` | 1 / 2 | `C.` | `buf == NULL \|\| out == NULL` |
| `src/terrain.c:1864` | 1 / 2 | `C.` | `((uintptr_t)buf & 3U) != 0U \|\| size_bytes < MCU_GEO_TERRAIN_HEADER_WORDS * 4U` |
| `src/terrain.c:1877` | 1 / 2 | `C.` | `bits[out->bit_words - 1U] != 0U \|\| chk_off[0] != 0U` |
| `src/terrain.c:1891` | 2 / 3 | `CC.` | `read_fn == NULL \|\| win_buf == NULL \|\| out == NULL` |
| `src/terrain.c:1894-1895` | 1 / 3 | `.C.` | `((uintptr_t)win_buf & 3U) != 0U \|\| win_bytes < MCU_GEO_TERRAIN_MIN_WINDOW_BYTES \|\| size_bytes...` |
| `src/terrain.c:1912` | 0 / 2 | `..` | `!read_fn(read_ctx, MCU_GEO_TERRAIN_HEADER_WORDS * 4U, &chk0, 4U) \|\| chk0 != 0U` |
| `src/terrain.c:1915` | 0 / 2 | `..` | `!read_fn(read_ctx, tile_bytes - 4U, &guard, 4U) \|\| guard != 0U` |
| `src/terrain.c:1944-1945` | 0 / 3 | `...` | `base == NULL \|\| (base->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U \|\| base->q_dct_m != 0.0f` |
| `src/terrain.c:1951` | 1 / 2 | `.C` | `out->lat_south_e7 < base->lat_south_e7 \|\| out->lat_north_e7 > base->lat_north_e7` |
| `src/terrain.c:1957` | 0 / 2 | `..` | `dlon_w > base->span_e7 \|\| out->span_e7 > base->span_e7 - dlon_w` |
| `src/terrain.c:1979-1980` | 0 / 3 | `...` | `buf == NULL \|\| ((uintptr_t)buf & 3U) != 0U \|\| size_bytes < MCU_GEO_TERRAIN_HEADER_WORDS * 4U` |
| `src/terrain.c:2006` | 0 / 2 | `..` | `read_fn == NULL \|\| size_bytes < MCU_GEO_TERRAIN_HEADER_WORDS * 4U` |
| `src/terrain.c:2093` | 0 / 2 | `..` | `tile == NULL \|\| hae_m_out == NULL` |
| `src/terrain.c:2124` | 0 / 2 | `..` | `tile == NULL \|\| max_hae_m_out == NULL` |
| `src/terrain.c:2159` | 0 / 2 | `..` | `tile == NULL \|\| max_hae_m_out == NULL` |
| `src/terrain.c:2162` | 1 / 3 | `C..` | `lat_s_e7 > lat_n_e7 \|\| lat_n_e7 < tile->lat_south_e7 \|\| lat_s_e7 > tile->lat_north_e7` |
| `src/terrain.c:2217` | 2 / 4 | `CC..` | `tr0 == 0U && tr1 + 1U == tile->nt_r && tc0 == 0U && tc1 + 1U == tile->nt_c` |
| `src/terrain.c:2229-2230` | 0 / 2 | `..` | `!terrain_read_chk(tile, (size_t)tr * tile->sub_count + sub, &pos) \|\| pos >= tile->max_bits` |
| `src/terrain.c:2246-2247` | 0 / 2 | `..` | `!terrain_read_chk(tile, (size_t)tr * tile->sub_count + sub, &pos) \|\| pos >= tile->max_bits` |
| `src/terrain.c:2262` | 0 / 2 | `..` | `!have_best \|\| bmax_m > best_m` |
| `src/terrain.c:2277-2278` | 2 / 5 | `..C.C` | `tile == NULL \|\| out_q == NULL \|\| tr >= tile->nt_r \|\| tc >= tile->nt_c \|\| (tile->flags & M...` |
| `src/terrain.c:2307` | 0 / 4 | `....` | `tile == NULL \|\| out_hae_m == NULL \|\| tr >= tile->nt_r \|\| tc >= tile->nt_c` |
| `src/terrain.c:2320` | 0 / 2 | `..` | `hdr.ac_bits == 0U && !has_base` |
| `src/terrain.c:2327` | 0 / 2 | `..` | `hdr.ac_bits > 0U && hdr.ac_bits < 2U` |
| `src/terrain.c:2397` | 0 / 3 | `...` | `tile == NULL \|\| out_q == NULL \|\| (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U` |
| `src/terrain.c:2406` | 0 / 2 | `..` | `!terrain_read_chk(tile, (size_t)tr * tile->sub_count, &pos) \|\| pos >= tile->max_bits` |
| `src/terrain.c:2414-2415` | 0 / 2 | `..` | `!terrain_read_chk(tile, (size_t)tr * tile->sub_count + sub, &pos) \|\| pos >= tile->max_bits` |

*Vector legend: `C` = independence pair covered, `.` = independence pair not yet covered.*

## Measurement Notes

1. **Macro-instantiated implementation headers:** `src/wmm2025_sweet.c` and `src/wmm2025_lossless.c` instantiate their functions from `src/wmm2025_bitpack_impl.h`; `src/egm2008_dct15.c` and `src/egm2008_dct32.c` instantiate theirs from `src/egm2008_dct_impl.h`. `include/mcu_geo.h` and `src/data/*.h` contain declarations and `const` lookup tables only (0 executable functions).
2. **Per-configuration isolation:** Conditional `#if` switches (`NO_LIBM`, `FAST_UNALIGNED_LE`, `NO_HW_SQRT`, `WMM_NORM_LUT`) alter function CFGs, so each configuration is profiled and reported separately with zero `llvm-cov` hash-mismatch warnings.
3. **MC/DC condition count ceiling:** Every multi-condition decision across `src/` has ≤ 5 conditions, within Clang 18+'s default 6-condition limit (0 skipped expressions).
