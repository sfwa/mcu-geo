# Releases and compatibility

mcu-geo follows [Semantic Versioning](https://semver.org), sharing the same
release process as [UKF](https://github.com/sfwa/ukf/blob/master/RELEASING.md)
and [NMPC](https://github.com/sfwa/nmpc/blob/master/RELEASING.md). This file
says what a version number promises, what is and is not covered by that
promise, and how a release is made. [CONTRIBUTING.md](CONTRIBUTING.md) says
what a contributor needs to do. User-facing changes are listed in
[CHANGELOG.md](CHANGELOG.md).

## The compatibility contract

From `1.0.0`, the maintainers support the interfaces and behaviour listed
here. mcu-geo is a compiled C11 library (consumed either as CMake static
archives or by copying individual `src/*.c` translation units into firmware),
so the promise is **source compatibility**: C11 or C++ code that compiles and
behaves as documented against one release of a major version compiles and
behaves as documented against every later release of that major version, in a
supported configuration. There is **no promise of binary/ABI compatibility**
between releases: recompile the library translation units against the matching
`include/mcu_geo.h` on upgrade, and do not assume fixed struct sizes or field
offsets across releases (for example `mcu_geo_terrain_t`). There is also no
promise of bitwise-identical floating-point results (see
[Numerical changes](#numerical-changes)).

### Covered

- **Public C11 API** in [`include/mcu_geo.h`](include/mcu_geo.h):
  - WMM2025 evaluators (`mcu_geo_wmm2025_coarse`, `mcu_geo_wmm2025_sweet`,
    `mcu_geo_wmm2025_lossless`) and derived elements / validity helpers
    (`mcu_geo_mag_elements*`, `mcu_geo_wmm2025_params_valid`).
  - EGM2008 geoid undulation evaluators (`mcu_geo_egm2008_tiny`,
    `mcu_geo_egm2008_sh`, `mcu_geo_egm2008_dct15`, `mcu_geo_egm2008_dct32`).
  - MGT1 compressed WGS84 HAE terrain decoder (`mcu_geo_terrain_*`), including
    on-disk binary compatibility for **MGT1 v1** `.mgt` tile blobs produced by
    releases within the same major version.
  - WGS84 ellipsoid, `e7`/`e8` coordinate, ECEF/NED, gravity and geodesic
    functions (`mcu_geo_wgs84_*`).
  - ISA atmosphere, geometric ISA-76 bounds, barometric altitude and
    compressible airspeed functions (`mcu_geo_isa_*`, `mcu_geo_isa76_*`,
    `mcu_geo_airspeed_*`).
  - Pure-integer civil date, GPS week/iTOW/fTOW, DroneCAN GNSS/UTC/TAI leap
    second, and WMM decimal-year time functions (`mcu_geo_civil_*`,
    `mcu_geo_gps_*`, `mcu_geo_gnss_*`, `mcu_geo_wmm2025_utc_us_to_decimal_year`).
  - Version macros (`MCU_GEO_VERSION_MAJOR`, `_MINOR`, `_PATCH`,
    `_PRERELEASE`, `_STRING`, and `MCU_GEO_VERSION`).
- **Build switches and isolation guarantees:** `MCU_GEO_NO_LIBM`,
  `MCU_GEO_NO_HW_SQRT`, `MCU_GEO_FAST_UNALIGNED_LE`, `MCU_GEO_WMM_NORM_LUT`,
  and `MCU_GEO_NO_BUILTIN_CTZ`; zero static mutable RAM (`.data == 0`,
  `.bss == 0`), zero heap allocation, zero undefined symbols on Cortex-M4F and
  Cortex-M7 when built with `MCU_GEO_NO_LIBM=1`, and independent per-model
  translation units under `src/`.
- **Build interface:** the CMake targets `mcu_geo::mcu_geo` (`mcu_geo`),
  `mcu_geo::nav`, `mcu_geo::terrain`, `mcu_geo::wgs84`, `mcu_geo::isa`, and
  `mcu_geo::gnss_time`; the installed package `find_package(mcu_geo)`; and the
  documented CMake options (`MCU_GEO_NO_LIBM`, `MCU_GEO_NO_HW_SQRT`,
  `MCU_GEO_FAST_UNALIGNED_LE`, `MCU_GEO_WMM_NORM_LUT`,
  `MCU_GEO_NO_BUILTIN_CTZ`, `MCU_GEO_BUILD_TESTS`, `MCU_GEO_INSTALL`).
- **Supported configurations**, below.

### Not covered

- Internal helpers and data headers under `src/` (`src/mcu_geo_internal.h`,
  `src/*_impl.h`, `src/data/*.h`), except the documented list of files needed
  when copying individual translation units into firmware.
- Binary ABI or struct layout stability across releases.
- Offline Python data-generation scripts and benchmark tools under `tools/`.
- Exact flash size, stack high-water marks, and QEMU instruction counts to the
  last byte or instruction. They are measured and checked against CI bounds,
  not promised unchanged.
- Configurations outside the supported list.

### Experimental interfaces

None currently. Any interface added as experimental in a future release will
be listed here and marked in `include/mcu_geo.h`.

### Supported configurations

What CI tests is what is supported. A newer compiler or architecture is not
supported until CI tests it, and a release notes when one is added.

| | Supported |
| --- | --- |
| Language | C11 (also C++-includable via `extern "C"`) |
| Host compilers | GCC and Clang on Ubuntu 24.04 (`x86_64` and `arm64`) |
| Embedded targets | ARM Cortex-M7, Cortex-M4F, Cortex-M3, and Cortex-M0+ with `arm-none-eabi-gcc` and Arm Clang (tested under QEMU including `DIV_0_TRP` and `UNALIGN_TRP`); ESP32-S3 and ESP32-C6 with ESP-IDF v5.4 |
| CMake | 3.16 or newer |
| QA & static analysis | `sfwa/qa` v0.3.0: 100% region/line/branch/MC/DC coverage across all 6 coverage configs, strict MISRA-C:2012, bidirectional requirements traceability, DO-332, live status badges, and DAL A scorecard |

Raising a minimum in this table is a major change; adding a compiler or target
is a minor change.

## What each part of the version means

| Release | Policy | Example |
| --- | --- | --- |
| **Patch: `1.0.1`** | Compatible bug fixes, accuracy corrections, and size/speed improvements | Fix a corner-case terrain seam bug or polar discontinuity; shrink a lookup table while keeping accuracy and API unchanged |
| **Minor: `1.1.0`** | Compatible features, new evaluators, and deprecations | Add a new optional model TU or CMake subset target; add a new epoch model (e.g. WMM2030); support a new compiler |
| **Major: `2.0.0`** | Changes that need downstream code or tile-format adaptation | Change a function signature, coordinate convention, default build switch, or incompatible MGT wire format; raise a supported minimum |

The maintainers classify every change and choose each version.

### Numerical changes

Every change that can alter an evaluator's numerical output (magnetic vector,
geoid undulation, terrain height/clearance bound, WGS84 conversion, ISA
altitude/airspeed, or GNSS time conversion) or safety-margin guarantees (such
as MGT1 conservative TAWS area-max bounds) gets its own entry under
**Numerical changes** in the changelog and release notes, whatever kind of
release it is in. The entry says:

- which evaluators and build-switch configurations (`MCU_GEO_NO_LIBM`, etc.)
  are affected;
- the expected RMS and maximum error delta against double-precision references;
- the regression evidence (test suite, exhaustive seam/grid checks, Cortex-M7
  QEMU benchmarks);
- whether downstream users need to re-validate accuracy or regenerate `.mgt`
  tiles.

### Deprecation

1. A replacement arrives in a minor release, with migration notes in the
   changelog.
2. The old interface is documented as deprecated and keeps working.
3. It is removed only in the next major release, and no sooner than six
   months after it was first marked deprecated.

### Support

The latest minor release of the current major version gets fixes. A previous
major version gets fixes only for a maintenance window announced in the
release notes of the major release that replaces it; without such an
announcement there is none.

## Cadence and branches

- A patch release follows when useful fixes are ready. A minor release follows
  when new models or features are ready. A major release follows a
  compatibility change that justifies it, not the calendar.
- `main` holds the next release. Contributions arrive via pull requests on
  short-lived branches. Immediately after a release, `main` stays at the
  released commit until the next change lands; the first pull request after a
  release bumps the version to the next planned version with
  `MCU_GEO_VERSION_PRERELEASE` set to `"dev"`, so an unreleased build of
  `main` is never mistaken for a release.
- When a fix must ship without what is on `main`, a maintenance branch
  `release/X.Y` is cut from the tag `vX.Y.Z` and the fix is cherry-picked to
  it.

## Release gates

A release candidate or release is made from a commit on which all of these
have passed:

- the full [CI workflow](.github/workflows/ci.yml):
  - `sfwa/qa` pre-qualification gates (100% region/line/branch/MC/DC coverage
    across all 6 configurations, strict MISRA-C:2012 with zero stale
    deviations, requirements traceability, Cortex-M7 QEMU target tests with
    `DIV_0_TRP` and `UNALIGN_TRP`, zero static RAM, zero forbidden symbols,
    and DAL A scorecard with zero missing objectives);
  - host GCC/Clang unit, Makefile, CMake subset target, and Python generator
    tests on `x86_64` and `arm64`;
  - Cortex-M7, Cortex-M4F, Cortex-M3 and Cortex-M0+ cross-compile and QEMU
    tests;
  - the `version` job verifying subdirectory and installed CMake consumer
    builds and `LICENSE` installation;
- for changes affecting accuracy, flash size, stack usage, or instruction
  counts, updated benchmark figures (`make bench`) compared with the previous
  release in the release notes.

## Making a release

1. Check the gates above on the commit to release.
2. In one pull request:
   - set the version in [`include/mcu_geo.h`](include/mcu_geo.h):
     `MCU_GEO_VERSION_MAJOR`, `_MINOR`, `_PATCH`, `MCU_GEO_VERSION_PRERELEASE`
     (`"rc.1"` for a candidate, `""` for a release) and
     `MCU_GEO_VERSION_STRING` to match, and update `"version"` in
     [`library.json`](library.json), `version:` in
     [`idf_component.yml`](idf_component.yml), and `version:` (plus
     `date-released:` for a release) in [`CITATION.cff`](CITATION.cff) to the
     same string. CMake reads the version from the header and refuses to
     configure if the string and numbers disagree, and CI checks that the
     registry manifests and citation metadata agree;
   - rename `## [Unreleased]` in [CHANGELOG.md](CHANGELOG.md) to
     `## [X.Y.Z] - YYYY-MM-DD` (or `X.Y.Z-rc.N`) and start a new empty
     `## [Unreleased]`;
   - check that the README describes this release.
3. After it merges, tag that commit with an annotated tag and push the tag:

   ```sh
   git tag -a vX.Y.Z -m "mcu-geo X.Y.Z"
   git push origin vX.Y.Z
   ```

   The tag push runs CI again, including checking that the tag matches
   `MCU_GEO_VERSION_STRING` and that `CHANGELOG.md` has its section.
4. Create a GitHub Release from the tag. Mark a candidate as a pre-release.
   Curate the release notes from the changelog section, adding numerical
   changes, Cortex-M benchmark deltas, known limitations, migration guidance,
   and contributors. Publishing a non-prerelease GitHub Release automatically
   runs [`.github/workflows/publish.yml`](.github/workflows/publish.yml) to
   publish `sfwa/mcu-geo` to the ESP-IDF Component Registry (OIDC) and
   PlatformIO Registry, and triggers Zenodo archiving under the permanent
   Concept DOI (`10.5281/zenodo.25484924`).
5. Leave `main` at the released commit — do not open a standalone `-dev` bump
   PR. Instead, include the bump to the next planned version with
   `MCU_GEO_VERSION_PRERELEASE "dev"` (updating `include/mcu_geo.h`,
   `library.json`, `idf_component.yml`, and `CITATION.cff`, and removing
   `date-released` from `CITATION.cff`) in the first pull request merged after
   the release.

A published tag is never moved, deleted and re-created, or force-pushed. A
mistake in a release is fixed by the next release.

### Release notes template

```markdown
## mcu-geo X.Y.Z

One paragraph: what this release is for and who should upgrade.

### Changes
(From CHANGELOG.md.)

### Numerical changes
(Affected evaluators/switches, RMS/max error delta, regression evidence, re-validation advice. "None" if none.)

### Size and performance
(Flash, stack, and Cortex-M7 QEMU instruction changes vs previous release, or "Unchanged".)

### Migration
(What a user must change, if anything.)

### Known limitations

### Contributors
Thanks to @... for ...
```

## Using a release

Pin a release by its tag. With CMake `FetchContent`:

```cmake
include(FetchContent)
FetchContent_Declare(mcu_geo GIT_REPOSITORY https://github.com/sfwa/mcu-geo.git GIT_TAG v1.0.0)
FetchContent_MakeAvailable(mcu_geo)
target_link_libraries(my_firmware PRIVATE mcu_geo::mcu_geo) # or mcu_geo::nav, mcu_geo::terrain, ...
```

From an installed copy, ask for the major version you were written against:

```cmake
find_package(mcu_geo 1.0 REQUIRED CONFIG)
target_link_libraries(my_firmware PRIVATE mcu_geo::mcu_geo)
```

As in SemVer, a pre-release (`1.0.0-rc.1`) does not satisfy a request for
`1.0` or `1.0.0`; find the package without a version and inspect
`mcu_geo_VERSION_PRERELEASE` to test a release candidate. Note that the
installed package contains architecture-specific static archives, so install
separately for each target toolchain.

Alternatively, copy `include/mcu_geo.h`, `src/mcu_geo_internal.h`, and only
the `src/<model>.c` + `src/data/<model>_data.h` files you need from a tagged
release directly into your firmware build.

In code, `MCU_GEO_VERSION` is `MAJOR * 10000 + MINOR * 100 + PATCH`, and
`MCU_GEO_VERSION_STRING` includes any pre-release:

```c
#include "mcu_geo.h"
#if MCU_GEO_VERSION < 10100
/* Before 1.1.0. */
#endif
```
