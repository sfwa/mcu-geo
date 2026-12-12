# sfwa/mcu-geo

[![sfwa/qa](https://sfwa-qa.e76.ch/v1/sfwa/mcu-geo/qa.svg)](https://github.com/sfwa/qa)
[![MC/DC](https://sfwa-qa.e76.ch/v1/sfwa/mcu-geo/mcdc.svg)](https://sfwa-qa.e76.ch/sfwa/mcu-geo)
[![Traceability](https://sfwa-qa.e76.ch/v1/sfwa/mcu-geo/trace.svg)](https://sfwa-qa.e76.ch/sfwa/mcu-geo)
[![RAM](https://sfwa-qa.e76.ch/v1/sfwa/mcu-geo/ram.svg)](https://sfwa-qa.e76.ch/sfwa/mcu-geo)
[![Stack](https://sfwa-qa.e76.ch/v1/sfwa/mcu-geo/stack.svg)](https://sfwa-qa.e76.ch/sfwa/mcu-geo)

Compact, dependency-free C11 evaluators for the **World Magnetic Model 2025 (WMM2025)**, the **Earth Gravitational Model 2008 (EGM2008)** geoid undulation, **compressed WGS84 HAE terrain elevation tiles (MGT1)**, **WGS84 ellipsoid / ECEF / NED / gravity / geodesic math**, **ISA atmosphere & compressible airspeed**, and **pure-integer GNSS/UTC time conversions**, written for Cortex-M and ESP32 microcontrollers. MIT licence.

Every implementation lives in its own translation unit (`src/*.c`) with zero static RAM, zero heap allocation, and bounded stack usage. It needs only `<stdbool.h>`, `<stddef.h>` and `<stdint.h>`, plus `<math.h>` by default — or **zero `libm` and zero libc calls** when built with `-DMCU_GEO_NO_LIBM=1` (tested with `arm-none-eabi-nm -u` returning no undefined symbols on Cortex-M4F and Cortex-M7).

## Integration

**CMake `FetchContent`** (or [`CPM.cmake`](https://github.com/cpm-cmake/CPM.cmake): `CPMAddPackage("gh:sfwa/mcu-geo@1.0.0")`):

```cmake
include(FetchContent)
FetchContent_Declare(mcu_geo GIT_REPOSITORY https://github.com/sfwa/mcu-geo.git GIT_TAG v1.0.0)
FetchContent_MakeAvailable(mcu_geo)
target_link_libraries(my_firmware PRIVATE mcu_geo::mcu_geo) # or mcu_geo::nav, mcu_geo::terrain, ...
```

**ESP-IDF** (`idf_component.yml` / `Kconfig` included):

```sh
idf.py add-dependency "sfwa/mcu-geo"
```

**PlatformIO** (`library.json` included):

```ini
lib_deps = sfwa/mcu-geo
```

**Zephyr** (`zephyr/module.yml` + `Kconfig` included — add to `west.yml` and enable `CONFIG_SFWA_MCU_GEO=y`):

```yaml
- name: sfwa_mcu_geo
  url: https://github.com/sfwa/mcu-geo.git
  revision: v1.0.0
```

**Zero-dependency file copy** (e.g. lossless WMM2025 only): copy `include/mcu_geo.h`, `src/mcu_geo_internal.h`, `src/wmm2025_bitpack_impl.h`, `src/wmm2025_lossless.c`, and `src/data/wmm2025_lossless_data.h` into your project and compile as C11 (see [Usage](#usage) for every model's exact file list).

## Contents

- [Integration](#integration)
- [Releases](#releases)
- [Models](#models)
- [Usage](#usage)
- [Benchmarks](#benchmarks)
  - [WMM2025](#wmm2025-benchmarks)
  - [EGM2008](#egm2008-benchmarks)
  - [Terrain elevation tiles (MGT1)](#terrain-elevation-tiles-mgt1)
  - [WGS84, ISA atmosphere & GNSS time](#wgs84-isa-atmosphere--gnss-time)
  - [Optional unaligned little-endian bit reader](#optional-unaligned-little-endian-bit-reader)
  - [Cross-architecture footprint](#cross-architecture-footprint)
- [How the encodings work](#how-the-encodings-work)
- [Building, testing and regenerating](#building-testing-and-regenerating)

## Releases

[![Latest release](https://img.shields.io/github/v/release/sfwa/mcu-geo?include_prereleases&sort=semver)](https://github.com/sfwa/mcu-geo/releases)

`mcu-geo` uses [Semantic Versioning](https://semver.org), sharing the same
release process as [UKF](https://github.com/sfwa/ukf) and
[NMPC](https://github.com/sfwa/nmpc). `1.0.0-rc.1` is the first candidate for
the first release, `1.0.0`. A candidate is for trying against your own project
before the release: pin it by its tag, `v1.0.0-rc.1`, and report anything that
breaks. Blockers found are fixed in a further candidate, and `1.0.0` is made
from the last candidate without one
([the path to 1.0.0](RELEASING.md#the-path-to-100)). `main` is `1.0.0-dev`,
the work towards that release, and is not a version to pin. Once there is a
release, use the [latest release](https://github.com/sfwa/mcu-geo/releases/latest)
and [pin it by its tag](RELEASING.md#using-a-release).

- [RELEASING.md](RELEASING.md): the compatibility contract (C11 source
  compatibility, MGT1 tile format compatibility, build switches, and
  supported targets), numerical-change policy, and how releases are made.
- [CHANGELOG.md](CHANGELOG.md): what has changed in each release.
- [CONTRIBUTING.md](CONTRIBUTING.md): what a pull request needs.

## Models

| Function | Translation unit | Description |
| --- | --- | --- |
| `mcu_geo_wmm2025_coarse` | `src/wmm2025_coarse.c` | WMM2025 spherical ($N=5$), no SV (centred at 2027.5), `int8_t` + $g_1^0$ pre-init |
| `mcu_geo_wmm2025_sweet` | `src/wmm2025_sweet.c` | WMM2025 bit-packed sweet spot ($N=10$, $N_{\text{sv}}=4$ centred at 2027.5), WGS84 |
| `mcu_geo_wmm2025_lossless` | `src/wmm2025_lossless.c` | WMM2025 bit-exact `0.1 nT` / `0.1 nT/yr` ($N=12$, $N_{\text{sv}}=12$), WGS84 |
| `mcu_geo_mag_elements*` | `src/mcu_geo_mag_elements.c` | Optional helper: derives `(H, F, D, I)` + WMM2025 validity & polar-blackout checks |
| `mcu_geo_egm2008_tiny` | `src/egm2008_tiny.c` | EGM2008 15° × 15° `uint8_t` bilinear grid (zero trig, zero `sqrt`) |
| `mcu_geo_egm2008_sh` | `src/egm2008_sh.c` | EGM2008 bit-packed geodetic spherical harmonics ($L=106, M=83$, $q=0.0625\text{ m}$) |
| `mcu_geo_egm2008_dct15` | `src/egm2008_dct15.c` | EGM2008 random-access 15×15 2D-DCT tiles on a 30′ grid ($q=4.0\text{ m}$, sparse v2) |
| `mcu_geo_egm2008_dct32` | `src/egm2008_dct32.c` | EGM2008 random-access 32×32 2D-DCT tiles on a 5′ grid ($q=1.45\text{ m}$, sparse v2) |
| `mcu_geo_terrain_*` | `src/terrain.c` | Random-access compressed WGS84 HAE terrain decoder (MGT1: `300 m` area-max TAWS base + `30 m` `B=30` residual/standalone, `q=2/8 m`, O(1) TAWS block/box max) |
| `mcu_geo_wgs84_*` | `src/wgs84.c` | Zero-double WGS84 `e7`/`e8` coords, Q30/Bowring LLA↔ECEF↔NED, curvature radii, Somigliana gravity, great-circle SLERP & Lambert/Vincenty geodesics |
| `mcu_geo_isa_*` / `mcu_geo_isa76_*` / `mcu_geo_airspeed_*` | `src/isa.c` | Zero-`powf` ISA atmosphere, barometric altitude / QNH offset, dry-air density, compressible Saint-Venant IAS/TAS, variance & EAS/Mach helpers |
| `mcu_geo_civil_*` / `mcu_geo_gps_*` / `mcu_geo_gnss_*` | `src/gnss_time.c` | Pure-integer proleptic Gregorian, GPS week/iTOW/fTOW, DroneCAN TAI/GPS/UTC leap-second normalization & WMM2025 decimal-year conversion |

## Usage

Either build `libmcu_geo.a` (or an isolated per-configuration archive via `make config-lib`) and link with `-ffunction-sections -fdata-sections -Wl,--gc-sections`, or copy the source files for only the model(s) you need:

- Always include `include/mcu_geo.h` and `src/mcu_geo_internal.h`.
- Copy your chosen `src/<model>.c` and its matching `src/data/<model>_data.h` (except `src/mcu_geo_mag_elements.c`, `src/terrain.c`, `src/wgs84.c`, `src/isa.c`, and `src/gnss_time.c`, which have no compiled-in data header).
- `src/wmm2025_sweet.c` and `src/wmm2025_lossless.c` also require `src/wmm2025_bitpack_impl.h`.
- `src/egm2008_dct15.c` and `src/egm2008_dct32.c` also require `src/egm2008_dct_impl.h`.

```c
#include "mcu_geo.h"

mcu_geo_mag_t b;
mcu_geo_mag_elements_t el;
mcu_geo_wmm2025_lossless(-37.8f, 144.9f, 50.0f, 2026.5f, &b);
mcu_geo_mag_elements(&b, &el);          /* declination_deg, inclination_deg, H, F */

float undulation_m = mcu_geo_egm2008_dct32(-37.8f, 144.9f);
float alt_msl_m = alt_hae_m - undulation_m;   /* HAE = MSL + N */

/* Compressed WGS84 HAE terrain tiles (4-byte-aligned .mgt blobs in flash/RAM, or windowed storage) */
mcu_geo_terrain_t taws_300m, fine_30m;
if (mcu_geo_terrain_verify_crc(base_300m_blob, base_300m_bytes) &&
    mcu_geo_terrain_open(base_300m_blob, base_300m_bytes, &taws_300m)) {
    float bmax_hae_m, corridor_max_m;
    /* O(1) TAWS clearance queries directly on the 300 m area-max base tile */
    mcu_geo_terrain_block_max_e7_m(&taws_300m, 344500000, -1197500000, &bmax_hae_m);
    mcu_geo_terrain_box_max_e7_m(&taws_300m, 344200000, 344800000, -1197800000, -1197200000,
                                 &corridor_max_m);

    /* Optional: bind a 30 m residual tile (from memory-mapped flash, or windowed SD/QSPI via
     * mcu_geo_terrain_open_with_base_reader() using a small caller scratch window >= 64 B) */
    if (mcu_geo_terrain_open_with_base(res_30m_blob, res_30m_bytes, &taws_300m, NULL, &fine_30m)) {
        float terrain_hae_m;
        mcu_geo_terrain_hae_e7_m(&fine_30m, 344500000, -1197500000, &terrain_hae_m);
    }
}
```

Build switches (define via `-D` or before `#include "mcu_geo.h"`):

- `MCU_GEO_NO_LIBM=0` (default): uses `<math.h>` `sinf`, `cosf`, `sqrtf` and `atan2f`.
- `MCU_GEO_NO_LIBM=1`: no `<math.h>`, no `-lm`. Uses a built-in degree-9 minimax $\sin(\pi x)$ (compiled float32 peak error `≤ 1.9 × 10⁻⁷` on reduced inputs — `1.87 × 10⁻⁷` exhaustive non-FMA, `1.56 × 10⁻⁷` with FMA), single-instruction hardware `vsqrt.f32` / `fsqrt` / `sqrtss` / `f32.sqrt`, and a degree-7 minimax `atan2` (`0.0047°` peak / `0.0033°` RMS error) in `mcu_geo_mag_elements`.
- `MCU_GEO_NO_HW_SQRT=1`: with `MCU_GEO_NO_LIBM=1`, replaces the hardware `sqrt` instruction with a 4-iteration float32 Newton-Raphson `sqrt` for FPU-less cores such as Cortex-M0+.
- `MCU_GEO_FAST_UNALIGNED_LE=1`: opt-in speedup (defaults to `0`). By default, all packed bitstreams are stored as 4-byte-aligned `uint32_t` arrays and read via naturally aligned 32-bit word loads (tested in QEMU under both ARM GCC and ARM Clang at `-Oz` and `-O2` with `CCR.UNALIGN_TRP=1` enabled). Firmware that enables `CCR.UNALIGN_TRP=1` should still pass `-mno-unaligned-access` to the compiler (since compilers may otherwise synthesize unaligned accesses outside the bit reader) and must keep `MCU_GEO_FAST_UNALIGNED_LE=0`. On little-endian targets with `CCR.UNALIGN_TRP=0` (or x86/ARM64/WASM), enabling `MCU_GEO_FAST_UNALIGNED_LE=1` cuts QEMU `-Oz` instructions by a further 1–17% (see [below](#optional-unaligned-little-endian-bit-reader)); verify your target's alignment policy and measure on physical flash before enabling.
- `MCU_GEO_WMM_NORM_LUT=1`: opt-in speedup for FPU-less cores such as Cortex-M0+/M3 (defaults to `0`). Precomputes the WMM2025 Schmidt normalization square roots in flash (`+256 B` LUT / `+208 B` net for `wmm2025_sweet`, `+356 B` LUT / `+308 B` net for `wmm2025_lossless`), cutting Cortex-M3 soft-float `-Oz` instructions by **39.2%** (`150,674 → 91,681`) and **36.6%** (`228,310 → 144,690`). Keep `0` on hardware-FPU targets (`vsqrt.f32`).

## Benchmarks

All numbers below are produced by `tools/benchmark.py` (`make bench`):

- **Flash size:** `arm-none-eabi-gcc 15.2.1` (`-mcpu=cortex-m7 -mthumb -mfpu=fpv5-sp-d16 -mfloat-abi=hard -Oz -fno-math-errno -fno-trapping-math`), exact `.text` + `.rodata` per translation unit (`data` and `bss` are `0` for every `mcu-geo` model).
- **Evaluation cost:** executed instructions per query on bare-metal Cortex-M7 under QEMU `mps2-an500 -icount shift=0` (25 MHz SysTick at 1 ns/instruction = 40 instructions/tick). Average and sample-max counts use 64 globally distributed coordinates covering oceans, mountain belts, trenches, poles and tile seams; for DCT15 and DCT32, exhaustive QEMU instruction maxima are also measured across **every** horizontal seam, **every** vertical seam (including the final tile row), and **every** 4-tile corner on Earth (1,104 corners / 2,256 seams for DCT15; 9,045 corners / 18,225 seams for DCT32). Physical-board wall-clock latency is not measured here; as rough guidance, dual-issue Cortex-M7 typically runs at ~0.9–1.2× executed instructions (`vdiv.f32`/`vsqrt.f32` take 14 cycles) and single-issue Cortex-M4F at ~1.1–1.4×.
- **Stack:** zero-floor QEMU stack-painting high-water marks (`-Oz`, `MCU_GEO_NO_LIBM=1` for `mcu-geo` TUs, `libm` for the reference baselines). For the 8 WMM2025/EGM2008 zero-`libm` translation units, GCC `-fstack-usage` static call-chain bounds match the QEMU dynamic high-water marks down to the byte on 7 of 8 TUs (and within 4 bytes on `egm2008_sh`: `56 B` static vs. `52 B` dynamic); for the two `libm`-calling reference baselines, dynamic marks (`2,976 B` / `92 B`) include external `libm` frames omitted from local static analysis (`2,864 B` / `80 B`).
- **WMM2025 accuracy:** 20,000 evaluations (2,000 equal-area Fibonacci-sphere points × 10 midpoint epochs across `[2025.0, 2030.0]`, `h = 0`) against double-precision WMM2025, computing inclination ($I$) and declination ($D$) through the public `mcu_geo_mag_elements()` C helper in both `libm` and `zero-libm` configurations. $D_{2k}$ excludes the NOAA polar blackout zone ($H < 2000\text{ nT}$); $D_{6k}$ excludes the caution zone ($H < 6000\text{ nT}$). At the exact geographic poles ($\pm 90^\circ$), `wmm2025_lossless` stays within `0.015 nT` (`libm`) / `0.027 nT` (zero `libm`) across 73 meridians, 3 altitudes, and 3 epochs. For context, NOAA/BGS's published $1\sigma$ uncertainty for base WMM2025 against the real geomagnetic field is **216 nT** 3D RMS ($X=137, Y=89, Z=141\text{ nT}$), $I = 0.20^\circ$, and $D = \sqrt{0.262^2 + (5417/H)^2}^\circ$.
- **EGM2008 accuracy:** RMS, p99, and 20k sample max are measured on 20,000 continuous off-grid equal-area global points against GeographicLib's 1-arcminute `egm2008-1.pgm` (which itself matches exact degree-2190 EGM2008 to `0.8 mm` RMS bilinear / `0.7 mm` RMS cubic). **Global Max** is derived directly from the compiled evaluators and encoded tables across all **233,301,600 nodes** (`10801 × 21600`) of `egm2008-1.pgm` and verified with the public C functions. For context, EGM2008's own real-world accuracy vs. the true geoid is **~0.05–0.15 m** RMS (~6 cm ocean, ~10–18 cm land).

### WMM2025 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | 3D $\Delta\mathbf{B}$ RMS (Max) | $\Delta I$ RMS (`libm` / zero `libm`) | $\Delta D$ RMS $H\!\ge\!2\text{k}$ / $6\text{k}$ (zero `libm`) | Cortex-M7 Inst `-Oz` avg / 64-pt max | Cortex-M7 Inst `-O2` avg | Stack (dyn) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `float64` ref*\* | `868 + 3,600` = **4,468 B** | *uses `libm`* | 0.00 (0.0) nT | 0.0000° | 0.0000° / 0.0000° | 45,770 / 47,760 | 45,497 | 2,976 B |
| *Uncompressed `float32` ref* | `664 + 1,344` = **2,008 B** | *uses `libm`* | 0.01 (0.1) nT | 0.0000° | 0.0000° / 0.0000° | 5,393 / 5,440 | 6,236 | 92 B |
| **`wmm2025_coarse`** ($N=5$, Sph) | `908 + 40` = **948 B** | `1,044 + 40` = **1,084 B** | **781** (1,997) nT | **0.754° / 0.753°** | **1.483° / 1.133°** | **1,570 / 1,600** | **1,579** | **80 B** |
| **`wmm2025_sweet`** ($N=10$, SV=4) | `1,148 + 102` = **1,250 B** | `1,328 + 102` = **1,430 B** | **79.0** (203) nT | **0.081° / 0.081°** | **0.122° / 0.108°** | **8,225 / 8,240** | **8,206** | **124 B** |
| **`wmm2025_lossless`** ($N=12$, SV=12) | `1,148 + 312` = **1,460 B** | `1,328 + 312` = **1,640 B** | **0.013** (0.05) nT | **0.00001° / 0.0033°** | **0.0033° / 0.0033°**† | **12,993 / 13,000** | **13,109** | **124 B** |

*\*Textbook `double` evaluator (`geo.cpp`-style: 90 structs = 3,600 B, `P[13][13]` + `dP[13][13]` on stack, `pow`/`asin`/`hypot`/`sin`/`cos`); flash excludes linked double-precision `libm`. On Cortex-M7 it was compiled and timed with hardware double FPU (`fpv5-d16`); on Cortex-M4F (`fpv4-sp-d16`, single-precision FPU only, QEMU `mps2-an386`), software double emulation increases the reference cost to **1,278,268** instructions at `-Oz` (**27.9×** M7) and **1,278,539** at `-O2` (**28.1×** M7), whereas single-precision `wmm2025_lossless` stays at **12,998** (`-Oz`) / **13,116** (`-O2`) — **97–98× faster** than the `float64` reference on Cortex-M4F.*
*†With `MCU_GEO_NO_LIBM=0` (`libm`), `wmm2025_lossless` + `mcu_geo_mag_elements` achieves `0.00001°` RMS (`0.00013°` max) on $D_{2k}$ and `0.00001°` RMS (`0.00005°` max) on $I$. With `MCU_GEO_NO_LIBM=1`, the degree-7 minimax `atan2` bounds peak angle error to `0.0047°` (`0.0033°` RMS).*

Optional derived elements & validity helper (`src/mcu_geo_mag_elements.c`): `mcu_geo_mag_elements()` alone is **100 B** (`libm`) or **320 B** (zero `libm`) with `--gc-sections` (**392 B** `libm` / **612 B** zero `libm` for all 3 functions including `mcu_geo_mag_elements_valid` and `mcu_geo_wmm2025_params_valid`), **8 B** stack, **138 avg / 160 max** instructions at `-Oz` (`132` avg at `-O2`, vs. `255` avg with `libm`).

Takeaways:

- **`wmm2025_lossless`** fits the entire bit-exact WMM2025 model (exact at $\pm 90^\circ$ with exact arbitrary-float32 longitude reduction) in **1.43 KiB** (`libm`) / **1.60 KiB** (zero `libm`) — **2.7–3.1× smaller**, **3.5× faster** on Cortex-M7 (**97–98× faster** on Cortex-M4F), and **24× less stack** (`124 B`) than the uncompressed `float64` reference, with **0.013 nT RMS** loss.
- **`wmm2025_sweet`** fits in **1,250 B** (`libm`) / **1,430 B** (zero `libm`) and evaluates in **8.2k instructions** (`124 B` stack), adding only ~14 nT in quadrature to WMM2025's own 216 nT uncertainty (optional `--wmm-sweet-qm 6.0 --wmm-sweet-qs 6.25` keeps the same `102 B` table while lowering 20k 3D RMS to `70.2 nT` / `194.8 nT` max, trading higher blackout-edge $D_{2k}$ max).
- **`wmm2025_coarse`** fits in **948–1,084 B** and evaluates in **1,570 instructions** for ~1.1–1.5° declination RMS.

### EGM2008 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | Off-Grid RMS | p99 | 20k Sample Max | Global Max (233.3M nodes) | Cortex-M7 Inst `-Oz` avg / 64-pt max (corner max) | Cortex-M7 Inst `-O2` avg (corner max) | Stack (dyn) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `egm2008-1` (1′ PGM)*† | `304 + 466,603,200` = **445.0 MiB** | **445.0 MiB** | 0.0008 m | — | — | 0.025 m (bilin) | *~93 / 120*‡ | *~100*‡ | 8 B |
| *Uncompressed `egm2008-2_5` (2.5′ PGM)*† | `304 + 74,666,880` = **71.2 MiB** | **71.2 MiB** | 0.0032 m | — | — | 0.135 m (bilin) | *~93 / 120*‡ | *~100*‡ | 8 B |
| *Uncompressed `egm2008-5` (5′ PGM)* | `304 + 18,671,040` = **17.8 MiB** | **17.8 MiB** | 0.0117 m | 0.049 m | 0.168 m | **0.465 m** | *~93 / 120*‡ | *~100*‡ | 8 B |
| *Uncompressed `egm2008-15` (15′ PGM)* | `304 + 2,076,480` = **1.98 MiB** | **1.98 MiB** | 0.0785 m | 0.327 m | 1.155 m | **2.712 m** | 93 / 120 | 100 | 8 B |
| **`egm2008_tiny`** (15° `u8` grid)§ | `452 + 312` = **764 B** | `452 + 312` = **764 B** | **4.668 m** | 14.85 m | 24.76 m | **30.54 m** | **85 / 120** | **97** | **8 B** |
| **`egm2008_sh`** (SH bitpack, $L=106, M=83$) | `776 + 1,534` = **2,310 B** | `944 + 1,534` = **2,478 B** | **1.690 m** | 5.36 m | 14.01 m | **22.07 m** | **166,386 / 166,400** | **175,823** | **52 B** |
| **`egm2008_dct15`** (30′ 15×15, $q=4$)‖ | `1,544 + 13,348` = **14.5 KiB** | `1,544 + 13,348` = **14.5 KiB** | **0.527 m** | 1.64 m | 4.52 m | **7.21 m** | **2,045 / 6,800** (**15,160**) | **1,754** (**12,520**) | **248 B** |
| **`egm2008_dct32`** (5′ 32×32, $q=1.45$) | `1,552 + 164,748` = **162.4 KiB** | `1,552 + 164,748` = **162.4 KiB** | **0.107 m** | 0.32 m | 0.73 m | **1.39 m** | **3,166 / 9,600** (**23,520**) | **2,779** (**19,960**) | **392 B** |

*†`egm2008-1` and `egm2008-2_5` accuracy figures are GeographicLib's published bilinear errors vs. exact degree-2190 EGM2008 (cubic: `0.7 mm / 2.2 mm max` for `1'`, `0.8 mm / 31 mm max` for `2.5'`, `4.5 mm / 294 mm max` for `5'`).*
*‡Identical O(1) bilinear lookup function as `egm2008-15` (measured in QEMU at 93 avg / 120 max instructions); larger PGM grids exceed QEMU `mps2-an500`'s 4 MiB ROM.*
*§The checked-in `egm2008_tiny_data.h` uses exact 15° node sampling (`0.375 m` max error on the 15° nodes). Regenerating with `--tiny-mode fitted` fits the same 312-byte bilinear table via latitude-weighted least squares with fixed poles, lowering off-grid RMS from `4.668 m → 3.678 m`, p99 from `14.85 m → 11.93 m`, and 1′ global max from `30.54 m → 28.91 m` (at the trade-off of up to `11.57 m` error on the original 15° grid nodes).*
*‖Optional `--dct15-mode fitted` fits the 30′ lattice before DCT quantization: at `q=4.0`, global max drops from `7.21 m → 5.99 m` (`0.514 m` RMS); at `q=4.5`, global max is `5.99 m` (`0.549 m` RMS). Regenerating with `--dct-format dense` selects v1 dense EG0 tables (decoded with `ctz` zero-run skipping).*

Exhaustive 2-tile single-axis seam QEMU instruction maxima (sweeping every horizontal seam and every vertical seam across all tile rows and columns, including the final tile row): `7,920` (`-Oz`) / `6,600` (`-O2`) for `egm2008_dct15`, and `12,760` (`-Oz`) / `10,840` (`-O2`) for `egm2008_dct32`.

Takeaways:

- **`egm2008_tiny`** needs **764 B total**, **8 B** stack, zero `libm`, and **85 instructions** for coarse ~4.7 m RMS (or ~3.7 m RMS with `--tiny-mode fitted`).
- **`egm2008_sh`** reaches **1.69 m RMS** in **2.42 KiB** (zero `libm`) and **52 B** stack; per-order truncation (`2,377` vs. `5,778` steps), 1-sqrt recurrence (`b = a / a_prev`), and paired single-peek coefficient decoding cut runtime to **166.4k instructions** at `-Oz`.
- **`egm2008_dct15`** hits **0.53 m RMS** (`7.21 m` global max across 233.3M nodes) with zero trig calls in **14.5 KiB** (**139× smaller** than 15′ PGM, **1,254× smaller** than 5′ PGM), **248 B** stack, and **1.75k avg instructions** at `-O2` (`12.5k` exhaustive 4-tile corner max).
- **`egm2008_dct32`** hits **10.7 cm RMS** (`1.39 m` global max across 233.3M nodes) — matching EGM2008's own real-world ~10 cm land accuracy — with zero trig calls in **162.4 KiB** (**112× smaller** than 5′ `egm2008-5.pgm` and **2,806× smaller** than 1′ `egm2008-1.pgm`), **392 B** stack, and **2.78k avg instructions** at `-O2` (`20.0k` exhaustive 4-tile corner max across all 9,045 tile corners; the 4-tile corner path triggers on only ~0.1% of random queries).

### Terrain elevation tiles (MGT1)

`tools/encode_terrain.py` encodes terrain grids (SRTM/Skadi/Copernicus `.hgt` / `.hgt.gz`, Mapzen Terrarium PNGs, or cached `.npz` grids) into random-access **MGT1** binary tiles decoded by `src/terrain.c` (`11,810 B` flash on Cortex-M7, `11,832 B` on Cortex-M4F, `12,434 B` on Cortex-M0+, `0 B` static RAM, `888–1,096 B` dynamic stack, zero `libm`, safe under `CCR.UNALIGN_TRP=1`):

- **Two-tier `300 m` TAWS base + `30 m` (`B=30`) pyramid:**
  - **`1° × 1° @ 300 m` TAWS base (`360 × 360`, `10×10` area-max):** standalone DPCM tile (`CONST` / `DPCM_MED` / 6-neighbor `DPCM_SLOPE` with `SPARSE` or `RICE` coding) embedding per-block `block_max_q - dc_q` deltas (`HAS_BMAX=1`) so `mcu_geo_terrain_block_max_e7_m()` and `mcu_geo_terrain_box_max_e7_m()` return conservative clearance maxima in O(1) (~920–1,630 instructions) without decoding any pixels.
  - **`1° × 1°` or `0.1° × 0.1° @ 30 m` detail (`B=30`, `q=2 m` or `q=8 m`):** binds to the `300 m` base tile via `mcu_geo_terrain_open_with_base()` (passing `NULL` for zero-RAM on-the-fly base decoding, or a caller-decoded `int16_t[360*360]` cache from `mcu_geo_terrain_decode_tile()` for O(1) bilinear base lookups). Each `30 × 30` residual block picks the smallest strictly bounded encoding among **SKIP** (`0` payload bits), **SPARSE_FIX** (half-step outlier fixes), **DCT_GUARD** (Chebyshev 2D-DCT with sparse half-step guard fixes guaranteeing `[0, +q)` strictly, with direct $O(\text{nnz})$ single-cell evaluation), **DPCM_MED**, and **DPCM_SLOPE**.
- **Integrity, provenance, and windowed storage:**
  - Every tile carries a **12-word (`48 B`) header** including source DEM / geoid model / dataset version provenance (`source_model`, `geoid_model`, `source_version` in word 10) and an **IEEE 802.3 CRC-32** (word 11) verified at provisioning, boot, or mount time via `mcu_geo_terrain_verify_crc()` or streaming `mcu_geo_terrain_verify_crc_reader()` (`256 B` stack, zero heap).
  - For SD/NAND/SPI-flash global tilesets that do not fit whole in MCU SRAM, `mcu_geo_terrain_open_reader()` and `mcu_geo_terrain_open_with_base_reader()` stream random-access queries through a caller-provided read callback and scratch window (`>= 64 B`; `512 B–4 KiB` recommended so consecutive queries in a checkpoint run hit in RAM with zero storage reads).
- **Explicit datum, conservative ordering, and void/water separation:**
  - Requires explicit `--source-datum {egm96,egm2008,wgs84}` for MSL inputs (`egm96` for SRTM/Mapzen Skadi/Terrarium, `egm2008` for Copernicus GLO-30), rejects mismatched geoid PGM headers, and cross-checks standard `.hgt` filenames (e.g. `N34W119.hgt`) against `--lat`/`--lon`.
  - Converts **every valid source post/pixel** to WGS84 HAE (`HAE = MSL + N`) *before* taking 4-corner cell maxima, pixel-edge overlap maxima (Terrarium), `10×10` area-max pooling, and upward `ceil` quantization — guaranteeing **0.00 m under-prediction** (`[0, +q)` error for both `q=2 m` and `q=8 m`) against every converted corner post.
  - Preserves below-sea-level land by default (no silent negative clamping; use `--water-mask` for sea-surface clamping without altering below-sea-level land, or explicit `--clamp-negative-msl`), rejects `.hgt` voids loudly by default (`--void-policy {error,fill-hgt,fill-value}`), splits antimeridian-crossing Terrarium requests, and rejects Terrarium requests beyond Web Mercator latitude bounds (`±85.0511°`).
  - Optional `--dted-lon-thin` applies conservative MIL-PRF-89020B area-max column thinning at `≥ 50°` latitude (`÷2/3/4/6`, all evenly divisible by `B=30`) with zero decoder changes.

Measured on a real **1° × 1° Southern California coastal + mountain tile** (`N34W120.hgt.gz` from AWS Skadi, `34°N–35°N, 120°W–119°W` — Mt. Pinos up to `2,687 m` MSL with raw ocean bathymetry down to `-657 m` preserved, `--source-datum egm96 --geoid-pgm egm96-5.pgm`, `B=30, s=4`, `ceil` quantization, verified CRC-32 + `0.0000 m` under-prediction on **100% of cells** across every tile):

| Tile profile (SoCal `N34W120`, `B=30, s=4`) | Grid | Raw `int16` | MGT1 Size | bpp (Ratio) | M7 `-Oz` `hae_e7` avg / max | M7 `-O2` `hae_e7` avg (`+FAST_LE`) | M7 `-Oz` `block_max` | M7 `-Oz` 5×5 km `box_max` | M7 `-Oz` `decode_block_m` | Stack |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`q=2 m`: `1° @ 300 m` TAWS base** | `360 × 360` | 253.1 KiB | **75.5 KiB** | 4.77 (`3.35×`) | **69,911** / 139,720 | **53,706** (`51,976`) | **919** | **1,630** | 131,391 | 904 B |
| **`q=2 m`: `0.1° @ 30 m` coast** (cached / 0-RAM) | `360 × 360` | 253.1 KiB | **37.7 KiB** | 2.39 (`6.71×`) | **61,797** / 139,600 *(132,307)* | **47,379** (`45,771`) *(103,418)* | **1,220** | **2,037** | 283,468 | 904 B *(1,080 B)* |
| **`q=2 m`: `0.1° @ 30 m` mtn** (cached / 0-RAM) | `360 × 360` | 253.1 KiB | **47.4 KiB** | 3.00 (`5.33×`) | **71,934** / 139,880 *(142,026)* | **57,023** (`55,167`) *(112,776)* | **1,339** | **2,168** | 274,821 | 904 B *(1,080 B)* |
| **`q=2 m`: `1° @ 30 m` residual** (cached / 0-RAM) | `3600 × 3600` | 24.7 MiB | **3.20 MiB** | 2.07 (`7.73×`) | **42,435** / 140,480 *(119,111)* | **33,252** (`32,182`) *(92,219)* | **922** | **1,627** | 278,975 | 904 B *(1,096 B)* |
| **`q=8 m`: `1° @ 300 m` TAWS base** | `360 × 360` | 253.1 KiB | **50.9 KiB** | 3.22 (`4.97×`) | **66,235** / 139,720 | **49,961** (`48,434`) | **921** | **1,630** | 125,403 | 888 B |
| **`q=8 m`: `0.1° @ 30 m` coast** (cached / 0-RAM) | `360 × 360` | 253.1 KiB | **18.2 KiB** | 1.15 (`13.94×`) | **30,332** / 134,520 *(100,222)* | **23,880** (`22,994`) *(79,222)* | **1,220** | **2,034** | 325,838 | 888 B *(1,080 B)* |
| **`q=8 m`: `0.1° @ 30 m` mtn** (cached / 0-RAM) | `360 × 360` | 253.1 KiB | **25.9 KiB** | 1.64 (`9.78×`) | **49,470** / 138,400 *(119,560)* | **38,162** (`36,723`) *(93,910)* | **1,340** | **2,168** | 330,630 | 904 B *(1,080 B)* |
| **`q=8 m`: `1° @ 30 m` residual** (cached / 0-RAM) | `3600 × 3600` | 24.7 MiB | **1.70 MiB** | 1.10 (`14.54×`) | **32,736** / 139,440 *(105,572)* | **24,583** (`23,696`) *(79,639)* | **921** | **1,628** | 280,207 | 904 B *(1,080 B)* |

*For residual rows, `block_max` and `5×5 km box_max` are queried directly on the bound `300 m` TAWS base tile; parenthesized values show zero-RAM (`base_cache_q = NULL`) uncached base lookup costs. Pairing `mcu_geo_terrain_decode_block_m()` with a small caller-owned LRU cache of decoded `float[900]` blocks amortizes decode cost across ~900 adjacent `30 m` cells (`900 m × 900 m`) along a flight track.*

#### Prebuilt global `q=8 m` terrain tilesets

Prebuilt global 1° × 1° land tilesets (`26,475` tiles, WGS84 HAE via `egm96-5.pgm`, DTED Level-2 longitude thinning, frozen 12-word MGT1 header with IEEE 802.3 CRC-32 and provenance, `[0, +8) m` zero under-prediction) are hosted at **https://terrain.e76.ch/**:

| Tileset | Role & Coverage | Tiles | Archive Size | SHA-256 | Download |
| --- | --- | ---: | ---: | --- | --- |
| **`mgt1-300m-q8`** | Global `300 m` area-max TAWS base (standalone) | 26,475 | `480.2 MiB` (`503,531,131 B`) | `300327da52554428ac45069df89f70439637986ce907c2491e4d02f0097bd44c` | [mcu-geo-mgt1-300m-q8.tar.gz](https://terrain.e76.ch/mcu-geo-mgt1-300m-q8.tar.gz) |
| **`mgt1-30m-q8`** | Global `30 m` pyramid residual (requires matching `300m-q8` base) | 26,475 | `8.865 GiB` (`9,518,735,591 B`) | `f83f35f808368071ae469d4ac58d49787e116c8082774fa608a506115037558c` | [mcu-geo-mgt1-30m-q8.tar.gz](https://terrain.e76.ch/mcu-geo-mgt1-30m-q8.tar.gz) |

```bash
curl -fLO https://terrain.e76.ch/SHA256SUMS.txt
curl -fLO https://terrain.e76.ch/mcu-geo-mgt1-300m-q8.tar.gz
curl -fLO https://terrain.e76.ch/mcu-geo-mgt1-30m-q8.tar.gz   # optional 30 m detail (requires 300m-q8)
shasum -a 256 -c SHA256SUMS.txt
tar -xzf mcu-geo-mgt1-300m-q8.tar.gz
tar -xzf mcu-geo-mgt1-30m-q8.tar.gz
```

Each archive includes a `README.md` with usage examples and full upstream attribution (also hosted at [terrain.e76.ch/README.md](https://terrain.e76.ch/README.md)). Source terrain data is derived from [Mapzen / Tilezen Terrain Tiles](https://registry.opendata.aws/terrain-tiles/) (`skadi`, inheriting upstream attributions per [`tilezen/joerd/docs/attribution.md`](https://github.com/tilezen/joerd/blob/master/docs/attribution.md): USGS 3DEP/NED/GMTED2010/SRTM, NOAA ETOPO1, Copernicus EU-DEM, ArcticDEM [NSF 1043681/1559691/1542736, DigitalGlobe], Geoscience Australia, Austria DGM, Open Government Licence – Canada, INEGI Mexico, LINZ New Zealand [CC BY 3.0 NZ], Kartverket Norway, UK Environment Agency) and converted to WGS84 HAE with NGA/NASA EGM96 via [GeographicLib](https://geographiclib.sourceforge.io/) (`egm96-5.pgm`, MIT). Provided as-is; **not** certified aviation terrain data. Below-sea-level land and source coastal ocean bathymetry are preserved without clamping.

### WGS84, ISA atmosphere & GNSS time

Use `mcu_geo::isa` for the existing two-layer ISA functions or the three-layer
`mcu_geo_isa76_*` profile. The latter converts **geometric** altitude to
geopotential height before applying the 11 km and 20 km layer boundaries.
At 30 km geometric altitude the third layer gives about 226.51 K. The
two-layer `mcu_geo_isa_temperature_k` still gives 216.65 K.

```c
const mcu_geo_isa_offsets_t day = {5.0f, -400.0f}; /* K, Pa relative to standard */
mcu_geo_isa_state_t sample, lo, hi;
mcu_geo_isa76_at(12000.0f, &day, &sample);
mcu_geo_isa76_bounds(10000.0f, 23000.0f, &day, &lo, &hi);
float k, dk, k_min, k_max;
mcu_geo_isa76_density_gradient(12000.0f, day.temperature_offset_k, &k, &dk);
mcu_geo_isa76_gradient_bounds(10000.0f, 23000.0f, day.temperature_offset_k, &k_min, &k_max);
```

Pass `NULL` for the standard day. The pressure offset scales density uniformly,
so it drops out of the derivatives of log density. See the
[safety manual](docs/safety_manual.md) for input limits and interval semantics.

In `mcu_geo::wgs84`, `mcu_geo_wgs84_ecef_q10_to_hae_mm` returns the same
ellipsoid height as the full inverse while skipping the final angular refinement.
For short local offsets, estimate height in metres as origin HAE minus Down
plus `mcu_geo_wgs84_tangent_correction_m(north, east)`. Use
`mcu_geo_wgs84_tangent_bound_m` with absolute component maxima to bound the
second-order curvature term. Great-circle interpolation projects the
interpolated ray onto the ellipsoid at the requested height before geodetic
refinement. This keeps off-equator legs in the plane of the two endpoints
and the Earth's centre to within the numerical accuracy of the projection.

Measured on bare-metal Cortex-M7 (`arm-none-eabi-gcc 15.2.1`, `MCU_GEO_NO_LIBM=1`, QEMU `mps2-an500 -icount shift=0`, zero `libm`, zero double soft-float, zero static RAM):

| Function | Module | Cortex-M7 Inst `-Oz` avg / max | Cortex-M7 Inst `-O2` avg / max | Stack (`-Oz` / `-O2` dyn) |
| --- | --- | ---: | ---: | ---: |
| `mcu_geo_wgs84_lla_e8_to_ecef_q10` | `src/wgs84.c` | **658** / 720 | **650** / 720 | 148 B / 120 B |
| `mcu_geo_wgs84_ecef_q10_to_lla_e8` | `src/wgs84.c` | **2,256** / 2,360 | **2,170** / 2,280 | 300 B / 304 B |
| `mcu_geo_wgs84_ecef_q10_to_hae_mm` | `src/wgs84.c` | **2,141** / 2,240 | **2,092** / 2,200 | 324 B / 320 B |
| `mcu_geo_wgs84_rot_ned_from_ecef_q10` | `src/wgs84.c` | **598** / 640 | **606** / 640 | 104 B / 96 B |
| `mcu_geo_wgs84_great_circle_interp_q10` (0.2° leg) | `src/wgs84.c` | **3,493** / 3,640 | **3,445** / 3,600 | 476 B / 464 B |
| `mcu_geo_wgs84_distance_bearing_e7` (10 km / global) | `src/wgs84.c` | **3,119** / **3,042** avg | **2,999** / **2,833** avg | 396 B / 384 B |
| `mcu_geo_wgs84_destination_e7` (10 km / 714 km Vincenty) | `src/wgs84.c` | **5,168** / **2,308** avg | **4,942** / **2,019** avg | 484 B / 220 B |
| `mcu_geo_isa76_at` (standard day) | `src/isa.c` | **167** / 200 | **173** / 200 | 12 B / 20 B |
| `mcu_geo_isa76_at` (with offsets) | `src/isa.c` | **275** / 400 | **308** / 440 | 12 B / 20 B |
| `mcu_geo_isa76_bounds` | `src/isa.c` | **632** / 800 | **703** / 920 | 76 B / 92 B |
| `mcu_geo_isa76_density_gradient` | `src/isa.c` | **85** / 120 | **93** / 120 | 8 B / 8 B |
| `mcu_geo_isa76_gradient_bounds` | `src/isa.c` | **250** / 280 | **299** / 320 | 32 B / 28 B |
| `mcu_geo_isa_pressure_to_alt_m` | `src/isa.c` | **123** / 160 | **133** / 160 | 16 B / 12 B |
| `mcu_geo_airspeed_tas_mps` | `src/isa.c` | **105** / 120 | **115** / 120 | 8 B / 8 B |
| `mcu_geo_gnss_to_utc_us` | `src/gnss_time.c` | **55** / 80 | **60** / 80 | 12 B / 8 B |
| `mcu_geo_wmm2025_utc_us_to_decimal_year` | `src/gnss_time.c` | **70** / 80 | **61** / 80 | 8 B / 8 B |

### Optional unaligned little-endian bit reader (`MCU_GEO_FAST_UNALIGNED_LE=1`)

On little-endian targets where unaligned 32-bit loads are permitted (e.g. Cortex-M7/M4F with `CCR.UNALIGN_TRP=0`), compiling with `-DMCU_GEO_FAST_UNALIGNED_LE=1` replaces the aligned 2-word `uint32_t` peek in `mcu_geo_peek25` with a single 4-byte `__builtin_memcpy` (zero `libc` dependency). Measured QEMU Cortex-M7 (`-Oz`, `MCU_GEO_NO_LIBM=1`) instruction counts:

| Model | Default aligned `uint32_t` (`FAST_UNALIGNED_LE=0`) | `FAST_UNALIGNED_LE=1` | Change | Flash delta |
| --- | ---: | ---: | ---: | ---: |
| `wmm2025_sweet` | 8,225 avg | **7,721 avg** | **-6.1%** | -12 B |
| `wmm2025_lossless` | 12,993 avg | **12,826 avg** | **-1.3%** | -16 B |
| `egm2008_sh` | 166,386 avg | **154,634 avg** | **-7.1%** | -36 B |
| `egm2008_dct15` | 2,045 avg (15,160 corner max) | **1,768 avg** (**12,560** corner max) | **-13.5%** | -20 B |
| `egm2008_dct32` | 3,166 avg (23,520 corner max) | **2,771 avg** (**19,520** corner max) | **-12.5%** | -20 B |

### Cross-architecture footprint (`MCU_GEO_NO_LIBM=1`, `-Oz`)

| Model / Module | Cortex-M7 (`fpv5-sp-d16`) | Cortex-M4F (`fpv4-sp-d16`) | WASM32 (stripped `.wasm`) | ARM64 (Apple Clang) |
| --- | ---: | ---: | ---: | ---: |
| `wmm2025_coarse` | 1,084 B | 1,088 B | 1,425 B | 1,184 B |
| `wmm2025_sweet` | 1,430 B | 1,426 B | 1,822 B | 1,680 B |
| `wmm2025_lossless` | 1,640 B | 1,632 B | 2,027 B | 1,896 B |
| `mcu_geo_mag_elements` (all 3 fns)* | 612 B | 624 B | 770 B | 668 B |
| `egm2008_tiny` | 764 B | 768 B | 1,030 B | 816 B |
| `egm2008_sh` | 2,478 B | 2,482 B | 2,883 B | 2,636 B |
| `egm2008_dct15` | 14,892 B | 14,896 B | 15,860 B | 15,408 B |
| `egm2008_dct32` | 166,300 B | 166,300 B | 167,222 B | 166,776 B |
| `terrain` (all 14 API fns) | 11,810 B | 11,832 B | 19,204 B | 16,352 B |
| `wgs84` (original 29 API fns, before height and tangent helpers) | 8,942 B | 8,962 B | 12,013 B | 9,760 B |
| `isa` (original 13 API fns, before ISA-76) | 2,144 B | 2,156 B | 2,779 B | 2,788 B |
| `gnss_time` (all 8 API fns) | 1,052 B | 1,060 B | 1,310 B | 1,140 B |

*\*With `--gc-sections`, linking only `mcu_geo_mag_elements()` (without `_valid` / `params_valid`) uses **320 B** on Cortex-M7 (`369 B` WASM32).*

On FPU-less cores (e.g. Cortex-M0+/M3 with `-DMCU_GEO_NO_LIBM=1 -DMCU_GEO_NO_HW_SQRT=1`), all 12 translation units build cleanly with zero `libm` symbols (linking IEEE-754 soft-float `__aeabi_*` helpers from `libgcc` adds ~4.5 KiB once), and optional `-DMCU_GEO_WMM_NORM_LUT=1` cuts Cortex-M3 `-Oz` instructions by 37–39% (`wmm2025_sweet` `150,674 → 91,681`, `wmm2025_lossless` `228,310 → 144,690`).

## How the encodings work

- **Exact longitude reduction (`mcu_geo_wrap_lon_360`):** All evaluators share one range reducer into $[0, 360)$: a branch-minimal fast path handles $[-360, 720)$, and a cold exact path reduces any finite float32 up to $\pm\texttt{FLT\_MAX}$ without float-to-int overflow (exact integer+fraction mod 360 below $2^{23}$, and exact IEEE-754 mantissa $\times 2^e \bmod 360$ via shift-and-subtract above $2^{23}$).
- **Aligned `uint32_t` bitstreams:** All packed bitstreams store LSB-first `uint32_t` words with one trailing zero guard word, enabling branchless, endian-independent, naturally 4-byte-aligned 32-bit peeks `(lo >> sh) | ((hi << (31 - sh)) << 1)` (safe even under `CCR.UNALIGN_TRP=1` on GCC and Clang).
- **WMM2025 zero-RAM, singularity-free recurrence:** Looping order $m$ outside and degree $n$ inside keeps only scalar recurrence state in FPU registers (no `P[13][13]` or `dP[13][13]` stack arrays). Angle-addition updates $(\cos m\lambda, \sin m\lambda)$ and $(a/r)^{n+2}$ eliminate loop `sin`/`cos`/`pow`, and geocentric rotation uses $(\cos\psi, \sin\psi) = (\sin\theta\cos\phi + \cos\theta\sin\phi,\; \cos\theta\cos\phi - \sin\theta\sin\phi)$ to eliminate `asin`. For $m \ge 1$, factoring $\sin\theta$ out of the associated Legendre functions ($\tilde{Q}_n^m = \tilde{P}_n^m/\sin\theta$, seeded at $\tilde{Q}_1^1 = 1$) removes all divisions by $\sin\theta$ and turns the Schmidt derivative identity into $\mathrm{d}\tilde{P}_n^m/\mathrm{d}\theta = n\cos\theta\,\tilde{Q}_n^m - \sqrt{n^2-m^2}\,\tilde{Q}_{n-1}^m$; for $m = 0$, a dedicated derivative recurrence avoids $O(1)-O(1)$ cancellation near $\pm 90^\circ$. Together these evaluate accurately all the way to the exact poles $\pm 90^\circ$ (`< 0.03 nT` peak error).
- **WMM2025 packing:** `wmm2025_lossless` and `wmm2025_sweet` pack signed per-degree variable-width integers (from 20 bits at $n=1$ down to 6 bits at $n=12$; SV from 10 bits down to 2 bits) in $(m,n)$ traversal order with a 1-byte-per-degree nibble width table. On the default aligned 32-bit reader, every shipped `(main, SV)` pair (`≤ 29 bits` for lossless, `≤ 17 bits` for sweet) is decoded from a single aligned peek (falling back automatically on `FAST_UNALIGNED_LE=1` or wider custom tables). `wmm2025_coarse` pre-initializes the accumulators with the axial dipole $g_1^0$ (removing the 6.5× dynamic-range outlier from $n=1$) so every remaining coefficient fits in one `int8_t` array scaled per degree by an IEEE-754 exponent `((uint32_t)exp[n-1] << 23)`.
- **EGM2008 spherical harmonics (`egm2008_sh`):** Projects geoid height directly onto 4π-orthonormal geodetic harmonics $Y_n^m(\phi,\lambda)$ from the 5′ subgrid (avoiding WGS84 conversion, normal gravity $\gamma(\phi)$, and `CORRCOEF`), quantized with a single global step $q = 0.0625\text{ m}$ (optimal under Parseval's theorem). A per-order last-nonzero-degree table `egm2008_sh_end[m]` ($M=83$) trims trailing zero tails from both flash and the inner loop (`2,377` recurrence steps vs. `5,778`), the algebraic identity $b_{n,m} = a_{n,m} / a_{n-1,m}$ eliminates the second square root per recurrence step, and each $(C_{n,m}, S_{n,m})$ coefficient pair ($w \le 12$, $2w \le 24$) is decoded from a single 25-bit aligned peek.
- **EGM2008 random-access 2D-DCT tiles (`egm2008_dct15`, `egm2008_dct32`):** Divides the 30′ (`360×720`) or 5′ (`2161×4320`, smoothly pole-reflected to `2176×4320`) grid into $15\times 15$ or $32\times 32$ tiles, transforms each with an orthonormal 2D-DCT, quantizes uniformly by $q$, and entropy-codes per tile-row with Golomb-Rice DC deltas, an unsigned Golomb-Rice AC payload bit-length (`K_AC`), and versioned AC payloads: **v2 sparse** (default: unsigned Exp-Golomb-0 zero-gap + unsigned Exp-Golomb-0 `|v| - 1` + 1 sign bit, decoding most `(gap, value)` pairs in a single peek) or **v1 dense** (`--dct-format dense`: LSB-first Exp-Golomb-0 coefficients up to the last nonzero anti-diagonal, skipping runs of up to 32 consecutive 1-bit zeros via `ctz`). Sub-row `uint16_t` checkpoints every 8 (`dct15`) or 9 (`dct32`) tiles bound tile-seeking to at most 7–8 tiles, jumping past each intervening tile's AC payload in a single addition (`pos += ac_bits`). Exact single-valued north and south pole constants guarantee longitude-independent pole heights and continuous polar-band interpolation. Precomputed 15- or 32-entry starting cosines $\cos((i + \tfrac{1}{2})\pi/B)$ drive 2-term Chebyshev recurrences $T_k(c) = 2c\,T_{k-1}(c) - T_{k-2}(c)$ with zero trig calls, zero 2D DCT matrix LUT, and zero 2D tile buffer: queries strictly inside a tile (~87% for `dct15`, ~93.7% for `dct32`) blend both 1D bases in 1 tile pass; single-axis seam queries blend along the shared axis in 2 tile passes (1 pass in polar bands), falling back to 4 tiles only on tile corners.

- **Terrain tiles (`src/terrain.c`, `tools/encode_terrain.py`, MGT1 format):** Stores a 12-word (`48 B`) header (`"MGT1"` magic, exact `int32_t` `1e-7°` bounds, grid dimensions, block size $B \in [1, 30]$, checkpoint stride, Rice parameters, flags `HAS_BMAX | CEIL_QUANT | MAX_POOLED | HAS_BASE`, global `tile_min_q`/`tile_max_q`, quantization step in mm, bitstream word count, optional DCT quantization step `q_dct_mm`, source/geoid/version provenance word, and IEEE 802.3 CRC-32 over words 0..10 + payload), a `uint32_t` checkpoint bit-offset table, and an aligned `uint32_t` bitstream ending in a zero guard word. Both memory-mapped flash/RAM buffers (`mcu_geo_terrain_open*`) and windowed storage callbacks (`mcu_geo_terrain_open*_reader` with a caller scratch window `>= 64 B`) share the same decoder. Standalone tiles (`!HAS_BASE`, e.g. `300 m` area-max TAWS tiles) store checkpoint-reset Rice DC deltas, optional unsigned Rice `block_max_q - dc_q` deltas for O(1) TAWS clearance queries, `ac_bits` (`0` = `CONST`), and per-block optimal **DPCM_MED** or 6-neighbor **DPCM_SLOPE** (`SPARSE` or `RICE`) residuals decoded in a rolling 3-row `int16_t[3][30]` stack buffer (`180 B`). Pyramid residual tiles (`HAS_BASE`) bind to a standalone `300 m` base tile using bit-exact FMA-invariant 1/128-weight integer bilinear interpolation (`base_cache_q` for O(1) lookups, or zero-RAM on-the-fly base block decoding) and choose per `30×30` block among `SKIP` (`ac_bits = 0`), `SPARSE_FIX` (half-step sparse corrections), `DCT_GUARD` (Chebyshev 2D-DCT using 88 B of cosine seeds + sparse half-step guard fixes, with direct $O(\text{nnz})$ single-cell evaluation and in-place symmetric separable full-block IDCT), `DPCM_MED`, and `DPCM_SLOPE`. Float degree queries keep longitudes already in `[-180, 180)` intact without wrapping through `[0, 360)` to preserve full 24-bit float32 precision near cell boundaries, and millimeter-to-meter scaling uses exact IEEE-754 `/ 1000.0f`.

## Building, testing and regenerating

The `Makefile` keeps immutable target/ABI flags (`ARM_TARGET_CFLAGS`: `-mcpu`, `-mthumb`, `-mfpu`, `-mfloat-abi`) and model switches (`MODEL_CFLAGS`: `-Iinclude`, `NO_LIBM`/`NO_HW_SQRT`/`FAST_UNALIGNED_LE`/`WMM_NORM_LUT`/`NO_BUILTIN_CTZ`) separate from overridable `CFLAGS`/`ARM_CFLAGS`, hashes compiler and flags verbatim (preserving quotes and repeated whitespace inside quoted names), isolates objects, `.d` header dependencies (`-MMD -MP` in compile recipes), and per-configuration archives under `cfg-<cksum>/libmcu_geo.a`, and publishes the shared top-level `libmcu_geo.a` and `.active` marker atomically via `tools/publish_archive.py` under a process-lifetime kernel `flock` (released immediately by the OS if interrupted).

```bash
make                        # build & publish host build/host/libmcu_geo.a (uses libm)
make NO_LIBM=1              # build & publish zero-libm host library
make config-lib NO_LIBM=1   # build only the isolated per-config archive (path via `make -s print-config-lib NO_LIBM=1`)
make arm NO_LIBM=1          # build Cortex-M7 zero-libm archive and print sizes
make arm NO_LIBM=1 FAST_UNALIGNED_LE=1   # opt-in unaligned little-endian bit reader
make arm ARM_CPU=cortex-m4 ARM_FPU=fpv4-sp-d16 ARM_FLOAT_ABI=hard NO_LIBM=1
make arm ARM_CPU=cortex-m0plus ARM_FLOAT_ABI=soft ARM_FPU= NO_LIBM=1 NO_HW_SQRT=1 WMM_NORM_LUT=1
make test                   # host (libm, zero-libm, fast-LE, soft-sqrt, WMM LUT, ASan/UBSan), Makefile, generator + ARM GCC/Clang QEMU tests
make coverage               # Clang source-based code coverage + MC/DC across all 6 host build configs (build/coverage/)
make COVERAGE=1 NO_LIBM=1 CC=clang config-lib   # isolated coverage-instrumented archive (-O0 -g + MC/DC)
```

CMake (`CMakeLists.txt`, defaulting to `MCU_GEO_NO_LIBM=ON`) provides `mcu_geo::mcu_geo` (all 12 modules), `mcu_geo::nav` (lossless WMM2025 + derived elements + EGM2008 DCT-15), `mcu_geo::terrain` (standalone MGT1 terrain decoder), `mcu_geo::wgs84` (WGS84 ellipsoid, coordinates, ECEF/NED, gravity & geodesics), `mcu_geo::isa` (ISA atmosphere, barometric altitude & compressible airspeed), and `mcu_geo::gnss_time` (pure-integer GNSS/UTC/civil/WMM-year time conversions), plus opt-in Clang source-based code coverage (including MC/DC) via `MCU_GEO_COVERAGE=ON` (`MCU_GEO_COVERAGE_MCDC=ON` by default, `-O0 -g`, propagating `-fprofile-instr-generate` link flags to consumers) and a native CMake `coverage` target matching `sfwa/protocol`.

### Verification, QA & MC/DC coverage (`sfwa/qa` v0.3.0)

`sfwa/mcu-geo` uses the centralized [`sfwa/qa`](https://github.com/sfwa/qa) `v0.3.0` verification and DO-178C / FAA AC 20-148 pre-qualification workflow declared in [`.sfwa-qa.toml`](.sfwa-qa.toml) and [`.github/workflows/ci.yml`](.github/workflows/ci.yml):

- **Requirements & bidirectional traceability:** 88 requirements (15 HLRs, 70 LLRs, 3 CONs) under [`spec/reqs/`](spec/reqs/) traced to all source/header files via `@implements` and verified against passing CTest cases via `@verifies` (`sfwa-qa trace --svr-dir`).
- **Pre-qualification documentation:** [`docs/safety_manual.md`](docs/safety_manual.md) (AC 20-148 integration & safety manual), [`docs/deactivated_code.toml`](docs/deactivated_code.toml) (DO-178C §6.4.4.3.d compile-switch registry), and [`docs/misra_deviations.toml`](docs/misra_deviations.toml) (strict MISRA-C:2012 compliance with 0 undeviated findings and 10 audited deviations).
- **100% structural coverage (`per-instantiation-v2`):** Clang `-fprofile-instr-generate -fcoverage-mapping -fcoverage-mcdc` across all 6 compile-time switch configurations (`no-libm`, `libm`, `no-libm-fast-le`, `no-libm-soft-sqrt`, `no-libm-wmm-lut`, `no-libm-soft-ctz`), plus static resource/call-graph stack bounds (`resources`), bare-metal Cortex-M7 QEMU execution with `DIV_0_TRP=1` and `UNALIGN_TRP=1` (`target-test`), LLVM IR Data & Control Coupling (`coupling`), DO-332 / deactivated-code audit (`do332`), MISRA-C:2012 (`misra`), 71-objective DAL A `scorecard`, live OIDC status badges (`publish-badges.yml`), and hashed QDP assembly (`release-pack`).

```bash
# Run sfwa-qa gates locally (or via ghcr.io/sfwa/qa-toolchain:0.3.0):
sfwa-qa validate && sfwa-qa check-sync
sfwa-qa coverage --no-html                                             # all 6 configs at 100.00% MC/DC
sfwa-qa test-report --out-dir build-svr/svr
sfwa-qa trace --svr-dir build-svr/svr --out-dir build-trace/trace
sfwa-qa embedded && sfwa-qa resources && sfwa-qa target-test
sfwa-qa coupling --coverage-dir build-coverage-no-libm/coverage
sfwa-qa do332 --coverage-dir build-coverage-no-libm/coverage

# Single-configuration CMake coverage target:
cmake -S . -B build-coverage -DCMAKE_C_COMPILER=clang -DMCU_GEO_COVERAGE=ON
cmake --build build-coverage --target coverage
```

Baseline snapshot (`sfwa-qa` `per-instantiation-v2`, Apple Clang 21.0.0; full per-file and MC/DC decision breakdown tables in [`docs/coverage_baseline.md`](docs/coverage_baseline.md) and [`docs/coverage_baseline.json`](docs/coverage_baseline.json)):

| Suite / Configuration | Regions | Functions | Lines | Branches | MC/DC Conditions |
| --- | ---: | ---: | ---: | ---: | ---: |
| `unit` / `no-libm` (primary) | 3,153 / 3,153 (**100.00%**) | 170 / 170 (**100.00%**) | 4,407 / 4,407 (**100.00%**) | 1,746 / 1,746 (**100.00%**) | 316 / 316 (**100.00%**) |
| `unit` / `libm` | 3,082 / 3,082 (**100.00%**) | 167 / 167 (**100.00%**) | 4,334 / 4,334 (**100.00%**) | 1,700 / 1,700 (**100.00%**) | 314 / 314 (**100.00%**) |
| `unit` / `no-libm-fast-le` | 3,155 / 3,155 (**100.00%**) | 170 / 170 (**100.00%**) | 4,402 / 4,402 (**100.00%**) | 1,746 / 1,746 (**100.00%**) | 316 / 316 (**100.00%**) |
| `unit` / `no-libm-soft-sqrt` | 3,153 / 3,153 (**100.00%**) | 170 / 170 (**100.00%**) | 4,411 / 4,411 (**100.00%**) | 1,746 / 1,746 (**100.00%**) | 316 / 316 (**100.00%**) |
| `unit` / `no-libm-wmm-lut` | 3,157 / 3,157 (**100.00%**) | 170 / 170 (**100.00%**) | 4,413 / 4,413 (**100.00%**) | 1,746 / 1,746 (**100.00%**) | 316 / 316 (**100.00%**) |
| `unit` / `no-libm-soft-ctz` | 3,155 / 3,155 (**100.00%**) | 170 / 170 (**100.00%**) | 4,413 / 4,413 (**100.00%**) | 1,748 / 1,748 (**100.00%**) | 316 / 316 (**100.00%**) |

Regenerating the checked-in `src/data/*.h` headers from source data (requires Python 3, `numpy`, `scipy`, NOAA `WMM.COF` or `wmm2025_coefficients.inc`, and GeographicLib `egm2008-1.pgm`; validates all 90 unique WMM2025 degree/order pairs, COF model/epoch, positive finite float32 scales, coefficient integer bounds, and bit-stream/index limits even under `python3 -O`; refuses to overwrite destinations containing unrecognized/caller-owned files; serializes publication under a process-lifetime `flock` and publishes atomically via kernel directory exchange or symlink switch — point `--out-dir` at a symlink on filesystems lacking `RENAME_EXCHANGE`/`RENAME_SWAP` for single-syscall cross-file switching):

```bash
python3 tools/generate_tables.py \
    --wmm path/to/WMM.COF \
    --egm2008 path/to/egm2008-1.pgm
# Optional: --wmm-sweet-qm 6.0 --wmm-sweet-qs 6.25  (70.2 nT RMS vs. 79.0 nT, same 102 B table)
# Optional: --tiny-mode fitted  (lower RMS 3.68 m vs. 4.67 m, same 312 B table)
# Optional: --dct15-mode fitted --dct15-q 4.5  (5.99 m global max)
# Optional: --dct-format dense --dct15-q 4.0 --dct32-q 1.5 --out-dir src/data
```

Running the full accuracy, flash size, stack and QEMU Cortex-M7/M4F/M3 benchmark suite:

```bash
make bench WMM=path/to/WMM.COF EGM2008=path/to/egm2008-1.pgm
# or directly:
python3 tools/benchmark.py --wmm path/to/WMM.COF --egm2008 path/to/egm2008-1.pgm
```

Encoding and benchmarking compressed WGS84 HAE terrain tiles from SRTM/Skadi/Copernicus `.hgt` / `.hgt.gz` or Mapzen Terrarium (requires Python 3 and `numpy`; `--source-datum` is explicit for MSL inputs):

```bash
# Encode 1 deg @ 300 m area-max TAWS base (B=30, q=2 m or q=8 m ceil HAE from Skadi EGM96):
python3 tools/encode_terrain.py \
    --lat 34.0 --lon -120.0 --tile-deg 1.0 --posting 300m \
    --hgt /path/to/N34W120.hgt.gz --source-datum egm96 --geoid-pgm /path/to/egm96-15.pgm \
    --quant-m 2 --out-bin socal_300m_q2.mgt --verify

# Encode 1 deg @ 30 m (or 0.1 deg @ 30 m) residual over the 300 m TAWS base (q=2 m or q=8 m):
python3 tools/encode_terrain.py \
    --lat 34.0 --lon -120.0 --tile-deg 1.0 --posting 30m \
    --hgt /path/to/N34W120.hgt.gz --source-datum egm96 --geoid-pgm /path/to/egm96-15.pgm \
    --quant-m 2 --base-tile socal_300m_q2.mgt --out-bin socal_30m_q2.mgt --verify
python3 tools/encode_terrain.py \
    --lat 34.4 --lon -119.8 --tile-deg 0.1 --posting 30m \
    --hgt /path/to/N34W120.hgt.gz --source-datum egm96 --geoid-pgm /path/to/egm96-15.pgm \
    --quant-m 8 --base-tile socal_300m_q8.mgt --out-bin sb_30m_q8.mgt --verify

# Run Cortex-M7 QEMU compression & instruction benchmarks (q=2 m & q=8 m, cached & 0-RAM):
python3 tools/bench_terrain.py --hgt /path/to/N34W120.hgt.gz \
    --source-datum egm96 --geoid-pgm /path/to/egm96-15.pgm
```
