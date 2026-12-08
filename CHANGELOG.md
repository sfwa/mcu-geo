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

- Embedded registry metadata for ESP-IDF (`idf_component.yml`, `Kconfig`, and
  dual-mode `CMakeLists.txt`), PlatformIO (`library.json`), and Zephyr
  (`zephyr/module.yml`, `zephyr/Kconfig`, `zephyr/CMakeLists.txt`), plus
  automated `sfwa/mcu-geo` release publishing (`.github/workflows/publish.yml`).
- ESP-IDF v5.4 CI builds (`esp32s3` and `esp32c6`) and `compote` component
  packaging checks, plus CI version synchronization checks for `library.json`
  and `idf_component.yml`.
- Live `sfwa/qa` status badges in `README.md` published via GitHub OIDC.

### Changed

- Upgraded the `sfwa/qa` verification workflow from `v0.2.0` to `v0.3.0`.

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
