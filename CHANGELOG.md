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
