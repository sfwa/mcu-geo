# Changelog

User-facing changes to mcu-geo, newest first. Each release has a section named
for its version; [RELEASING.md](RELEASING.md) says what a version promises and
how numerical changes are reported. Changes on `main` that are not yet
released are under **Unreleased**.

Sections within a release: **Added**, **Changed**, **Deprecated**,
**Removed**, **Fixed**, and **Numerical changes** (anything that can move an
evaluator's output or safety margin, with affected configurations, error
deltas, regression evidence, and re-validation advice).

## [Unreleased]

### Added

- `CITATION.cff` with Zenodo Concept DOI (`10.5281/zenodo.25484924`), CI
  version sync check, and Shields.io DOI badge in `README.md`.
- `tools/encode_terrain.py --dct-effort {0,1,2}` searches each DCT block for
  the levels that take the fewest bits. With the default, 1, a 30 m residual
  tile at `q = 8 m` is about 9% smaller than one from `1.0.0` and takes about
  1.5 times as long to encode. With 2 it is about 11% smaller and takes 3 to 6
  times as long. `1.0.0` can read the new tiles ([#15]).

### Changed

Every module except `mcu_geo_mag_elements` is smaller, and most calls take
fewer instructions. The API and the tile format do not change ([#15], [#16],
[#18]). These figures are for Cortex-M7 with Arm GNU 15.2, `-Oz` and
`MCU_GEO_NO_LIBM=1`. `tools/benchmark.py` counted the instructions, except for
terrain, where both versions read the same tile in a separate run:

| Module | Flash, B | Call | Average instructions |
| --- | ---: | --- | ---: |
| `wmm2025_coarse` | 1,088 → 908 | Magnetic field | 1,585 → 1,182 |
| `wmm2025_sweet` | 1,430 → 1,227 | Magnetic field | 8,225 → 4,875 |
| `wmm2025_lossless` | 1,628 → 1,453 | Magnetic field | 12,826 → 7,582 |
| `egm2008_tiny` | 764 → 696 | Geoid height | 86 → 92 |
| `egm2008_sh` | 2,478 → 1,816 | Geoid height | 166,387 → 88,639 |
| `egm2008_dct15` | 14,892 → 13,662 | Geoid height | 2,042 → 1,958 |
| `egm2008_dct32` | 166,272 → 149,452 | Geoid height | 3,045 → 2,458 |
| `terrain` | 11,804 → 8,394 | Height from a 30 m residual tile, base cached | 36,821 → 20,061 |
| `wgs84` | 9,190 → 7,858 | ECEF to LLA e8 | 2,256 → 740 |
| | | Distance and bearing, 10 km | 3,025 → 993 |
| `isa` | 4,124 → 2,900 | Barometric altitude | 121 → 109 |
| | | `mcu_geo_isa76_bounds` | 645 → 428 |
| `gnss_time` | 1,052 → 828 | GNSS time to UTC | 48 → 47 |

- `mcu_geo_egm2008_tiny`, `mcu_geo_isa76_density_gradient` and true and
  indicated airspeed take 4 to 7 instructions more than before. The worst case
  of `mcu_geo_egm2008_dct15` rises from 15,160 to 16,040 instructions.
- Most functions use less stack. `mcu_geo_wmm2025_coarse`,
  `mcu_geo_egm2008_sh`, `mcu_geo_isa76_at`, `mcu_geo_isa76_density_gradient`
  and true and indicated airspeed use 4 to 16 B more.
- `MCU_GEO_WMM_NORM_LUT=1` takes its square roots from one 96 B table instead
  of 256 B for `wmm2025_sweet` and 356 B for `wmm2025_lossless`.
  `MCU_GEO_FAST_UNALIGNED_LE=1` no longer changes the WMM2025 models or
  `egm2008_sh` ([#15]).
- `tools/generate_tables.py` weighs squared error against coded size when it
  chooses EGM2008 coefficients, and has new default steps for `wmm2025_sweet`
  and for every EGM2008 model except `egm2008_tiny`. `--no-rdo` rounds the DCT
  coefficients to the nearest level, as in `1.0.0` ([#15]).
- The header and the safety manual say how functions treat NaN, infinite and
  out-of-range inputs, and where long-range bearings become unreliable ([#16],
  [#18]). MISRA deviation `DEV-MISRA-008` is retired, which leaves nine
  ([#15]).

### Fixed

- `mcu_geo_wgs84_distance_bearing_e7` returned the bearing on a sphere for legs
  beyond 50 km. It was up to 0.19° off for legs to 10,000 km, stepped as a
  target crossed 50 km, and did not agree with `mcu_geo_wgs84_destination_e7`.
  It now returns the initial geodesic bearing at every range ([#16]).
- For legs of up to 50 km from an exact pole,
  `mcu_geo_wgs84_distance_bearing_e7` and `mcu_geo_wgs84_destination_e7`
  counted the bearing from the 0° meridian instead of from `lon1` ([#16]).
- WGS84 conversions between LLA and ECEF were up to 20 mm off at ordinary
  heights and up to 84 mm off at 220 km. They now meet their documented limits
  of 3 mm (e8) and 10 mm (e7) ([#15]).
- `mcu_geo_wgs84_great_circle_interp_q10` returned latitude 0, longitude 0 when
  the given heights put the point outside the valid ECEF shell. It now returns
  the interpolated point ([#15]).
- A NaN latitude, an NED offset that is not finite or is very long, and a very
  long distance no longer reach a float-to-integer conversion that C leaves
  undefined ([#16]):
  - The WMM2025 and EGM2008 models and `mcu_geo_wgs84_radii_m` return NaN for a
    NaN latitude.
  - An NED offset that is not finite, or is 2e9 m or longer, gives a point
    outside the ECEF shell. `mcu_geo_wgs84_lla_e8_offset_ned_m` gives zeros.
  - `mcu_geo_wgs84_destination_e7` returns the start point for a distance
    beyond 1e9 m.
- Terrain queries for a single cell reject some corrupt DPCM payloads that they
  used to accept ([#15]).
- `mcu_geo_isa_pressure_to_alt_m` was up to 9 mm off, where its requirement
  allows 3 mm, and 23% off for a pressure one float32 step from the reference
  ([#18]).
- `mcu_geo_airspeed_variance_mps2` returned a value near its minimum for a NaN
  or infinite differential-pressure variance, and the minimum itself when the
  result overflowed. Both now give 1000 (m/s)², the least confident value. A
  static pressure above 120 kPa or a temperature above 350 K now counts as
  invalid, as in the airspeed functions ([#18]).
- `mcu_geo_isa_pressure_pa` and `mcu_geo_isa_density_ratio` fell to 0 above
  565 km. They now keep their 500 km value above that altitude ([#18]).
- `mcu_geo_eas_to_tas_mps` and `mcu_geo_tas_to_eas_mps` use sea-level density
  for a subnormal density, as for other invalid densities ([#18]).
- `mcu_geo_civil_to_utc_us` returns 0 for a day that the month does not have.
  It used to turn 31 February into 3 March. `mcu_geo_civil_from_days` and
  `mcu_geo_days_from_civil` no longer overflow near the ends of the int32 range
  ([#18]).
- `mcu_geo_gnss_to_utc_us` returns false for a time equal to its leap-second
  offset. It used to return true with a UTC time of 0, which means "no time"
  ([#18]).

### Numerical changes

These changes apply to every build-switch configuration. The host and Cortex-M
QEMU suites pass with 100% MC/DC coverage, and no `.mgt` tile needs
regenerating. The table gives RMS errors, with maxima in brackets, against
double-precision references. For EGM2008 the reference is the 1′ grid.

| Output | `1.0.0` | This version |
| --- | ---: | ---: |
| `wmm2025_sweet` field | 79.0 (203) nT | 50.5 (143) nT |
| `wmm2025_sweet` declination where H ≥ 2,000 nT | 0.122° (1.01°) | 0.083° (0.99°) |
| `egm2008_sh` geoid height | 1.690 (22.07) m | 1.655 (21.16) m |
| `egm2008_dct15` geoid height | 0.527 (7.21) m | 0.526 (5.61) m |
| `egm2008_dct32` geoid height | 0.107 (1.39) m | 0.106 (1.31) m |
| LLA to ECEF | 5.6 (18) mm | 0.9 (2.4) mm |
| ECEF to LLA e8, to 12 km height | 5.6 (19) mm | 0.5 (1.5) mm |
| ECEF to LLA e7, to 12 km height | 6.9 (20) mm | 4.2 (9.4) mm |
| NED offsets of up to 10 km from an LLA e8 origin | 7.1 (24) mm | 1.2 (4.0) mm |
| Bearing, 50 to 10,000 km | 0.10° (0.19°) | 0.00006° (0.0004°) |
| Bearing, 10,000 to 18,000 km | 0.17° (0.78°) | 0.002° (0.02°) |
| Distance, 1 to 50 km | 3.8 (19) mm | 1.8 (11) mm |
| Destination, 50 to 1,000 km | 0.70 (2.5) m | 0.39 (2.4) m |
| Barometric altitude, 15 to 125 kPa | 2.4 (9.2) mm | 0.3 (2.7) mm |
| Two-layer ISA pressure, 11 to 80 km | 4.2 (9.2) ppm | 0.3 (1.9) ppm |
| Three-layer ISA pressure, −2 to 32 km | 1.0 (5.2) ppm | 0.2 (1.9) ppm |
| True airspeed, subsonic | 0.07 (0.53) ppm | 0.05 (0.31) ppm |

- `mcu_geo_wmm2025_sweet` (`src/wmm2025_sweet.c`) stores 5 degrees of secular
  variation instead of 4, in finer steps. Its results move by up to 210 nT, so
  regenerate any expected values that came from `1.0.0`.
  `mcu_geo_wmm2025_coarse` and `mcu_geo_wmm2025_lossless` move by less than
  0.1 nT and are as accurate as before. Checked at 20,000 random points with
  `tools/benchmark.py` ([#15]).
- `mcu_geo_egm2008_sh`, `mcu_geo_egm2008_dct15` and `mcu_geo_egm2008_dct32`
  (`src/egm2008_*.c`) use new coefficients. Results move by up to about 7 m,
  5 m and 1 m. The 99th percentile error of `mcu_geo_egm2008_sh` rises from
  5.36 m to 6.48 m, so check any error budget that depends on it again.
  `mcu_geo_egm2008_tiny` does not change. RMS errors are over 20,000 random
  points, and maxima over all 233.3 million nodes of the grid ([#15]).
- MGT1 terrain (`src/terrain.c`): decoded `int16` blocks and all results from a
  base tile are bit-identical. Heights and clearance maxima from a residual
  tile move by less than 1 mm, and the maxima are still never below the
  terrain. Checked against the `1.0.0` decoder on real and corrupted tiles. No
  re-validation is needed ([#15]).
- WGS84 conversions (`src/wgs84.c`): the error of ECEF to LLA no longer grows
  with height, and a latitude within 2 mm of a pole no longer rounds to exactly
  ±90°. Great-circle interpolation improves from 5.6 (16) mm to 1.0 (2.8) mm on
  legs below 600 m, and is as accurate as before on longer ones.
  `mcu_geo_wgs84_rot_ned_from_ecef_q10` is within 0.07 arcsec instead of 0.06.
  Checked at a million random points, and the host suite now tests the 3 mm and
  10 mm limits. No re-validation is needed ([#15]).
- `mcu_geo_wgs84_distance_bearing_e7` and `mcu_geo_wgs84_destination_e7`
  (`src/wgs84.c`): up to 50 km, distances and destinations move by less than
  3 cm, except destinations from an exact pole. From there to 18,000 km they
  move by up to 5 m and 7 m, and are about as accurate as before or better. The
  bearing is still only a rough direction within 200 km of the antipode.
  Checked against GeographicLib over 75,000 legs and a double-precision
  Vincenty solution over 2.5 million. Validate again if you use bearings beyond
  50 km, or either function at a pole ([#15], [#16]).
- ISA (`src/isa.c`): results move by up to 12 mm in altitude, 10 ppm in
  pressure and density up to 80 km, and 0.0002 m/s in airspeed. Checked at
  every float32 pressure from 15 to 125 kPa and at 600 million three-layer
  states. Validate again if you compare results bit for bit, use one of the
  three changed macros, or pass a differential-pressure variance that can be
  NaN or infinite ([#18]).
  - The three-layer model uses the ICAO gas constant throughout, so its
    pressure is 1.1 ppm below the 1976 tables at 11 km and 3.4 ppm below at
    32 km. `MCU_GEO_ISA_TROPOPAUSE_PA`, `MCU_GEO_ISA76_TROP_PA` and
    `MCU_GEO_ISA76_STRAT_PA` change by up to 2.1 ppm to match.
  - `mcu_geo_isa76_bounds` widens pressure and density by 5 ppm instead of
    20 ppm. `mcu_geo_isa76_gradient_bounds` can be up to 24% wider for an
    interval that ends 1 to 3 cm from a layer change.
  - `mcu_geo_pow_two_sevenths_m1` is within 5 ppm for u above 64, where it was
    up to 840 ppm off.
  - Between neighbouring float32 altitudes, two-layer pressure can now rise by
    up to 0.22 ppm and density ratio by up to 0.36 ppm. In `1.0.0` they never
    rose.
- `mcu_geo_wmm2025_utc_us_to_decimal_year` (`src/gnss_time.c`) moves by at most
  one float32 step, 1.1 hours. UTC and GPS times do not change for valid
  inputs. No re-validation is needed ([#18]).

## [1.0.0] - 2026-12-21

First stable release of `mcu-geo`, building on `1.0.0-rc.1` with geometric
ISA-76 interval bounds, WGS84 height and local tangent helpers, embedded
registry packaging, and `sfwa/qa` v0.3.0 verification.

### Added

- Three-layer geometric US Standard Atmosphere 1976 (`mcu_geo_isa76_at`,
  `mcu_geo_isa76_bounds`, `mcu_geo_isa76_density_gradient`,
  `mcu_geo_isa76_gradient_bounds`, `mcu_geo_isa_state_t`,
  `mcu_geo_isa_offsets_t`) with componentwise float32 interval enclosures and
  log-density derivative bounds ([#12]).
- WGS84 ellipsoid height and local tangent-plane curvature helpers
  (`mcu_geo_wgs84_ecef_q10_to_hae_mm`, `mcu_geo_wgs84_tangent_correction_m`,
  `mcu_geo_wgs84_tangent_bound_m`) ([#12]).
- Embedded registry metadata for ESP-IDF (`idf_component.yml`, `Kconfig`, and
  dual-mode `CMakeLists.txt`), PlatformIO (`library.json`), and Zephyr
  (`zephyr/module.yml`, `zephyr/Kconfig`, `zephyr/CMakeLists.txt`), plus
  automated `sfwa/mcu-geo` release publishing (`.github/workflows/publish.yml`)
  ([#11]).
- ESP-IDF v5.4 CI builds (`esp32s3` and `esp32c6`) and `compote` component
  packaging checks, plus CI version synchronization checks for `library.json`
  and `idf_component.yml` ([#11]).
- Live `sfwa/qa` status badges in `README.md` published via GitHub OIDC
  ([#11]).

### Changed

- Upgraded the `sfwa/qa` verification workflow from `v0.2.0` to `v0.3.0`
  ([#11]).
- Amended `RELEASING.md` so post-release `-dev` version bumps are folded into
  the first post-release pull request rather than opened as a standalone PR.

### Numerical changes

- `mcu_geo_wgs84_great_circle_interp_q10` (`src/wgs84.c`, all build-switch
  configurations): intersects the interpolated unit ray with the WGS84
  ellipsoid at the interpolated HAE (adding the displacement relative to `p0`
  to retain short-leg Q10 precision) before geodetic refinement instead of
  projecting from the equatorial sphere `a`, eliminating sideways mid-latitude
  projection drift on off-equator arcs ([#12]). Verified across off-equator
  and short-leg traced unit tests at 100% MC/DC coverage and Cortex-M7 QEMU
  (`3,493` avg `-Oz` / `3,445` avg `-O2` instructions); no `.mgt` tile
  regeneration is required.

## [1.0.0-rc.1] - 2026-12-08

The first candidate for `1.0.0`, the first numbered release of mcu-geo.

### Added

- Bit-packed C11 WMM2025 evaluators (`wmm2025_coarse`, `wmm2025_sweet`,
  `wmm2025_lossless`) and derived geomagnetic elements / validity helpers
  (`mcu_geo_mag_elements*`).
- EGM2008 geoid undulation evaluators (`egm2008_tiny`, `egm2008_sh`,
  `egm2008_dct15`, `egm2008_dct32`).
- Random-access compressed WGS84 HAE terrain elevation tile decoder (`MGT1`:
  300 m area-max TAWS base + 30 m residual/standalone tiles, memory-mapped
  and windowed reader APIs, O(1) TAWS clearance queries).
- Zero-double WGS84 ellipsoid / ECEF / NED / gravity / geodesic math
  (`src/wgs84.c`), zero-`powf` ISA atmosphere & compressible airspeed
  (`src/isa.c`), and pure-integer GNSS/UTC/TAI/GPS time conversions
  (`src/gnss_time.c`).
- Optional zero-`libm` / zero-libc build (`MCU_GEO_NO_LIBM=1`) with built-in
  minimax trig, hardware or software `sqrtf`, and optional WMM normalization
  LUT and unaligned bitstream reader switches.
- `sfwa/qa` v0.2.0 pre-qualification suite with 100% region/line/branch/MC/DC
  coverage across all 6 build configurations, strict MISRA-C:2012 compliance,
  requirements traceability, and Cortex-M7 QEMU target verification.
- SemVer version macros (`MCU_GEO_VERSION_*`) in `include/mcu_geo.h`, CMake
  package install rules (`find_package(mcu_geo)`), consumer tests, and
  tag-checked release workflow (`RELEASING.md`, `CONTRIBUTING.md`).

[#11]: https://github.com/sfwa/mcu-geo/pull/11
[#12]: https://github.com/sfwa/mcu-geo/pull/12
[#15]: https://github.com/sfwa/mcu-geo/pull/15
[#16]: https://github.com/sfwa/mcu-geo/pull/16
[#18]: https://github.com/sfwa/mcu-geo/pull/18
