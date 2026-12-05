# sfwa/mcu-geo

Compact, dependency-free C11 evaluators for the **World Magnetic Model 2025 (WMM2025)** and the **Earth Gravitational Model 2008 (EGM2008)** geoid undulation, written for Cortex-M microcontrollers. MIT licence.

Every implementation lives in its own translation unit (`src/*.c`) with zero static RAM, zero heap allocation, and bounded stack usage. It needs only `<stdbool.h>`, `<stddef.h>` and `<stdint.h>`, plus `<math.h>` by default — or **zero `libm` and zero libc calls** when built with `-DMCU_GEO_NO_LIBM=1` (tested with `arm-none-eabi-nm -u` returning no undefined symbols on Cortex-M4F and Cortex-M7).

## Contents

- [Models](#models)
- [Usage](#usage)
- [Benchmarks](#benchmarks)
  - [WMM2025](#wmm2025-benchmarks)
  - [EGM2008](#egm2008-benchmarks)
  - [Cross-architecture footprint](#cross-architecture-footprint)
- [How the encodings work](#how-the-encodings-work)
- [Building, testing and regenerating](#building-testing-and-regenerating)

## Models

| Function | Translation unit | Description |
| --- | --- | --- |
| `mcu_geo_wmm2025_coarse` | `src/wmm2025_coarse.c` | WMM2025 spherical ($N=5$), no SV (centred at 2027.5), `int8_t` + $g_1^0$ pre-init |
| `mcu_geo_wmm2025_sweet` | `src/wmm2025_sweet.c` | WMM2025 bit-packed sweet spot ($N=10$, $N_{\text{sv}}=4$ centred at 2027.5), WGS84 |
| `mcu_geo_wmm2025_lossless` | `src/wmm2025_lossless.c` | WMM2025 bit-exact `0.1 nT` / `0.1 nT/yr` ($N=12$, $N_{\text{sv}}=12$), WGS84 |
| `mcu_geo_mag_elements` | `src/mcu_geo_mag_elements.c` | Optional helper: derives `(H, F, D, I)` from a NED vector |
| `mcu_geo_egm2008_tiny` | `src/egm2008_tiny.c` | EGM2008 15° × 15° `uint8_t` bilinear grid (zero trig, zero `sqrt`) |
| `mcu_geo_egm2008_sh` | `src/egm2008_sh.c` | EGM2008 bit-packed geodetic spherical harmonics ($L=106$, $q=0.0625\text{ m}$) |
| `mcu_geo_egm2008_dct15` | `src/egm2008_dct15.c` | EGM2008 random-access 15×15 2D-DCT tiles on a 30′ grid ($q=4.0\text{ m}$) |
| `mcu_geo_egm2008_dct32` | `src/egm2008_dct32.c` | EGM2008 random-access 32×32 2D-DCT tiles on a 5′ grid ($q=1.5\text{ m}$) |

## Usage

Copy `include/mcu_geo.h`, `src/mcu_geo_internal.h`, and whichever `src/<model>.c` + `src/data/<model>_data.h` pair(s) your firmware needs, or build `libmcu_geo.a` and link with `-ffunction-sections -fdata-sections -Wl,--gc-sections`.

```c
#include "mcu_geo.h"

mcu_geo_mag_t b;
mcu_geo_mag_elements_t el;
mcu_geo_wmm2025_lossless(-37.8f, 144.9f, 50.0f, 2026.5f, &b);
mcu_geo_mag_elements(&b, &el);          /* declination_deg, inclination_deg, H, F */

float undulation_m = mcu_geo_egm2008_dct32(-37.8f, 144.9f);
float alt_msl_m = alt_hae_m - undulation_m;   /* HAE = MSL + N */
```

Build switches (define via `-D` or before `#include "mcu_geo.h"`):

- `MCU_GEO_NO_LIBM=0` (default): uses `<math.h>` `sinf`, `cosf`, `sqrtf` and `atan2f`.
- `MCU_GEO_NO_LIBM=1`: no `<math.h>`, no `-lm`. Uses a built-in degree-9 minimax $\sin(\pi x)$ (max error $< 10^{-8}$), single-instruction hardware `vsqrt.f32` / `fsqrt` / `sqrtss` / `f32.sqrt`, and a degree-7 minimax `atan2` (~0.01° error) in `mcu_geo_mag_elements`.
- `MCU_GEO_NO_HW_SQRT=1`: with `MCU_GEO_NO_LIBM=1`, replaces the hardware `sqrt` instruction with a 4-iteration float32 Newton-Raphson `sqrt` for FPU-less cores such as Cortex-M0+.

## Benchmarks

All numbers below are produced by `tools/benchmark.py` (`make bench`):

- **Flash size:** `arm-none-eabi-gcc 15.2.1` (`-mcpu=cortex-m7 -mthumb -mfpu=fpv5-sp-d16 -mfloat-abi=hard -Oz -fno-math-errno -fno-trapping-math`), exact `.text` + `.rodata` per translation unit (`data` and `bss` are `0` for every `mcu-geo` model).
- **Evaluation cost:** executed instructions per query on bare-metal Cortex-M7 under QEMU `mps2-an500 -icount shift=0` (25 MHz SysTick at 1 ns/instruction = 40 instructions/tick), measured across 64 globally distributed coordinates covering oceans, mountain belts, trenches, poles and tile boundaries. On dual-issue Cortex-M7, wall-clock cycles are roughly 0.9–1.2× executed instructions (with `vdiv.f32`/`vsqrt.f32` taking 14 cycles); on single-issue Cortex-M4F, roughly 1.1–1.4×.
- **Stack:** worst-case static stack from GCC `-fstack-usage` (`-Oz`, `MCU_GEO_NO_LIBM=1`), confirmed by stack-painting high-water marks in QEMU.
- **WMM2025 accuracy:** 20,000 evaluations (2,000 equal-area Fibonacci-sphere points × 10 midpoint epochs across `[2025.0, 2030.0]`, `h = 0`) against double-precision WMM2025. $D_{2k}$ excludes the NOAA polar blackout zone ($H < 2000\text{ nT}$); $D_{6k}$ excludes the caution zone ($H < 6000\text{ nT}$). For context, NOAA/BGS's published $1\sigma$ uncertainty for base WMM2025 against the real geomagnetic field is **216 nT** 3D RMS ($X=137, Y=89, Z=141\text{ nT}$), $I = 0.20^\circ$, and $D = \sqrt{0.262^2 + (5417/H)^2}^\circ$.
- **EGM2008 accuracy:** 20,000 continuous off-grid equal-area global points against GeographicLib's 1-arcminute `egm2008-1.pgm` (which itself matches exact degree-2190 EGM2008 to `0.8 mm` RMS bilinear / `0.7 mm` RMS cubic). For context, EGM2008's own real-world accuracy vs. the true geoid is **~0.05–0.15 m** RMS (~6 cm ocean, ~10–18 cm land).

### WMM2025 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | 3D $\Delta\mathbf{B}$ RMS (Max) | $\Delta I$ RMS | $\Delta D$ RMS ($H\!\ge\!2\text{k}$ / $6\text{k}$) | Cortex-M7 Inst `-Oz` avg / max | Cortex-M7 Inst `-O2` avg | Stack |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `float64` ref*\* | `868 + 3,600` = **4,468 B** | *uses `libm`* | 0.00 (0.0) nT | 0.000° | 0.000° / 0.000° | 45,770 / 47,760 | 45,502 | 2,968 B |
| *Uncompressed `float32` ref* | `664 + 1,344` = **2,008 B** | *uses `libm`* | 0.01 (0.1) nT | 0.000° | 0.000° / 0.000° | 5,391 / 5,440 | 6,240 | 128 B |
| **`wmm2025_coarse`** ($N=5$, Sph) | `568 + 40` = **608 B** | `712 + 40` = **752 B** | **781** (1,997) nT | **0.754°** | **1.483° / 1.132°** | **1,421 / 1,440** | **1,494** | **64 B** |
| **`wmm2025_sweet`** ($N=10$, SV=4) | `794 + 100` = **894 B** | `974 + 100` = **1,074 B** | **79.0** (203) nT | **0.081°** | **0.123° / 0.108°** | **9,340 / 9,360** | **8,758** | **132 B** |
| **`wmm2025_lossless`** ($N=12$, SV=12) | `792 + 309` = **1,101 B** | `972 + 309` = **1,281 B** | **0.01** (0.1) nT | **0.000°** | **0.000° / 0.000°** | **17,648 / 17,680** | **16,011** | **132 B** |

*\*Textbook `double` evaluator (`geo.cpp`-style: 90 structs = 3,600 B, `P[13][13]` + `dP[13][13]` on stack, `pow`/`asin`/`hypot`/`sin`/`cos`); flash excludes linked double-precision `libm`. On Cortex-M7 it was timed with hardware double FPU (`fpv5-d16`); on Cortex-M4F (single-precision FPU only), software double emulation adds several kilobytes of flash and ~3–5× more cycles.*

Optional derived elements helper (`mcu_geo_mag_elements`): **100 B** (`libm`) or **320 B** (zero `libm`), **8 B** stack.

Takeaways:

- **`wmm2025_lossless`** fits the entire bit-exact WMM2025 model in **1.08 KiB** (`libm`) / **1.25 KiB** (zero `libm`) — **3.5–4.1× smaller**, **2.6–2.8× faster**, and **22× less stack** than the uncompressed `float64` reference, with **0.01 nT RMS** loss.
- **`wmm2025_sweet`** drops flash below 1 KiB (`894 B` with `libm`, `1,074 B` standalone) and nearly halves runtime to **8.8k instructions** (~22 µs at 400 MHz), adding only ~14 nT in quadrature to WMM2025's own 216 nT uncertainty.
- **`wmm2025_coarse`** fits in **608–752 B** and evaluates in **1,421 instructions** (~3.5 µs at 400 MHz) for ~1.1–1.5° declination RMS.

### EGM2008 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | Off-Grid RMS | p99 | Worst-Case Max | Cortex-M7 Inst `-Oz` avg / max | Cortex-M7 Inst `-O2` avg | Stack |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `egm2008-1` (1′ PGM)*† | `300 + 466,603,200` = **445.0 MiB** | **445.0 MiB** | 0.0008 m | — | 0.025 m (bilin) | *~95 / 120*‡ | *~110*‡ | 12 B |
| *Uncompressed `egm2008-2_5` (2.5′ PGM)*† | `300 + 74,666,880` = **71.2 MiB** | **71.2 MiB** | 0.0032 m | — | 0.135 m (bilin) | *~95 / 120*‡ | *~110*‡ | 12 B |
| *Uncompressed `egm2008-5` (5′ PGM)* | `300 + 18,671,040` = **17.8 MiB** | **17.8 MiB** | 0.0117 m | 0.049 m | 0.168 m | *~95 / 120*‡ | *~110*‡ | 12 B |
| *Uncompressed `egm2008-15` (15′ PGM)* | `300 + 2,076,480` = **1.98 MiB** | **1.98 MiB** | 0.0785 m | 0.327 m | 1.155 m | 95 / 120 | 110 | 12 B |
| **`egm2008_tiny`** (15° `u8` grid) | `284 + 312` = **596 B** | `284 + 312` = **596 B** | **4.668 m** | 14.85 m | 24.76 m | **93 / 120** | **111** | **12 B** |
| **`egm2008_sh`** (SH bitpack, $L=106$) | `552 + 2,029` = **2,581 B** | `720 + 2,029` = **2,749 B** | **1.690 m** | 5.36 m | 14.01 m | **544,063 / 544,080** | **479,671** | **68 B** |
| **`egm2008_dct15`** (30′ 15×15, $q=4$) | `1,118 + 14,291` = **15.0 KiB** | `1,196 + 14,291` = **15.1 KiB** | **0.527 m** | 1.64 m | 4.52 m | **11,781 / 71,520** | **7,513** | **360 B** |
| **`egm2008_dct32`** (5′ 32×32, $q=1.5$) | `1,088 + 173,051` = **170.1 KiB** | `1,166 + 173,051` = **170.1 KiB** | **0.109 m** | 0.32 m | **0.70 m** | **20,304 / 140,200** | **12,538** | **632 B** |

*†`egm2008-1` and `egm2008-2_5` accuracy figures are GeographicLib's published bilinear errors vs. exact degree-2190 EGM2008 (cubic: `0.7 mm / 2.2 mm max` for `1'`, `0.8 mm / 31 mm max` for `2.5'`, `4.5 mm / 294 mm max` for `5'`).*
*‡Identical O(1) bilinear lookup function as `egm2008-15` (measured in QEMU at 95 avg / 120 max instructions); larger PGM grids exceed QEMU `mps2-an500`'s 4 MiB ROM.*

Takeaways:

- **`egm2008_tiny`** needs **596 B total**, zero `libm`, and **93 instructions** (~0.25 µs at 400 MHz) for coarse ~4.7 m RMS geoid separation.
- **`egm2008_sh`** reaches **1.69 m RMS** in **2.5 KiB** — ~5× smaller than an equivalent uncompressed grid — at the cost of $O(L^2)$ evaluation (~480k instructions at `-O2`, ~1.2 ms at 400 MHz).
- **`egm2008_dct15`** hits **0.53 m RMS** in **15.1 KiB** (**134× smaller** than 15′ PGM, **1,206× smaller** than 5′ PGM) and evaluates in **7.5k instructions** at `-O2` (~19 µs at 400 MHz — **64× faster** than `egm2008_sh`).
- **`egm2008_dct32`** hits **10.9 cm RMS / 0.70 m max** — matching EGM2008's own real-world ~10 cm land accuracy — in **170 KiB** (**107× smaller** than 5′ `egm2008-5.pgm` and **2,678× smaller** than 1′ `egm2008-1.pgm`) in **12.5k instructions** at `-O2` (~31 µs at 400 MHz). Worst-case cost (`140k` `-Oz`) occurs only on the ~6% of queries that land directly on a tile seam in rugged mountain/trench tiles.

### Cross-architecture footprint (`MCU_GEO_NO_LIBM=1`, `-Oz`)

| Model | Cortex-M7 (`fpv5-sp-d16`) | Cortex-M4F (`fpv4-sp-d16`) | WASM32 (stripped `.wasm`) | ARM64 (Apple Clang) |
| --- | ---: | ---: | ---: | ---: |
| `wmm2025_coarse` | 752 B | 752 B | 966 B | 856 B |
| `wmm2025_sweet` | 1,074 B | 1,078 B | 1,313 B | 1,324 B |
| `wmm2025_lossless` | 1,281 B | 1,285 B | 1,522 B | 1,533 B |
| `egm2008_tiny` | 596 B | 596 B | 764 B | 600 B |
| `egm2008_sh` | 2,749 B | 2,753 B | 3,016 B | 2,953 B |
| `egm2008_dct15` | 15,487 B | 15,491 B | 16,250 B | 16,095 B |
| `egm2008_dct32` | 174,217 B | 174,225 B | 174,973 B | 174,795 B |

On FPU-less cores (e.g. Cortex-M0+ with `-DMCU_GEO_NO_LIBM=1 -DMCU_GEO_NO_HW_SQRT=1`), all 8 translation units build cleanly with zero `libm` symbols, but linking IEEE-754 soft-float `__aeabi_*` helpers from `libgcc` adds ~4.5 KiB once to the final image.

## How the encodings work

- **WMM2025 zero-RAM recurrence:** Looping order $m$ outside and degree $n$ inside keeps only scalar recurrence state in FPU registers (no `P[13][13]` or `dP[13][13]` stack arrays). Angle-addition updates $(\cos m\lambda, \sin m\lambda)$ and $(a/r)^{n+2}$ eliminate loop `sin`/`cos`/`pow`, geocentric rotation uses $(\cos\psi, \sin\psi) = (\sin\theta\cos\phi + \cos\theta\sin\phi,\; \cos\theta\cos\phi - \sin\theta\sin\phi)$ to eliminate `asin`, and the Schmidt identity $\sin\theta\,\mathrm{d}\tilde{P}_n^m/\mathrm{d}\theta = n\cos\theta\,\tilde{P}_n^m - \sqrt{n^2-m^2}\,\tilde{P}_{n-1}^m$ eliminates the derivative recurrence while reusing $\sqrt{n^2-m^2}$ from the previous $n$ step.
- **WMM2025 packing:** `wmm2025_lossless` and `wmm2025_sweet` pack signed per-degree variable-width integers (from 20 bits at $n=1$ down to 6 bits at $n=12$; SV from 10 bits down to 2 bits) in $(m,n)$ traversal order with a 1-byte-per-degree nibble width table and 3 trailing guard bytes for branchless O(1) 32-bit word peeks. `wmm2025_coarse` pre-initializes the accumulators with the axial dipole $g_1^0$ (removing the 6.5× dynamic-range outlier from $n=1$) so every remaining coefficient fits in one `int8_t` array scaled per degree by an IEEE-754 exponent `((uint32_t)exp[n-1] << 23)`.
- **EGM2008 spherical harmonics (`egm2008_sh`):** Projects geoid height directly onto 4π-orthonormal geodetic harmonics $Y_n^m(\phi,\lambda)$ from the 5′ subgrid (avoiding WGS84 conversion, normal gravity $\gamma(\phi)$, and `CORRCOEF`), quantized with a single global step $q = 0.0625\text{ m}$ (optimal under Parseval's theorem) and packed identically to WMM.
- **EGM2008 random-access 2D-DCT tiles (`egm2008_dct15`, `egm2008_dct32`):** Divides the 30′ (`360×720`) or 5′ (`2161×4320`, smoothly pole-reflected to `2176×4320`) grid into $15\times 15$ or $32\times 32$ tiles, transforms each with an orthonormal 2D-DCT, quantizes uniformly by $q$, and entropy-codes per tile-row with Golomb-Rice DC deltas and LSB-first Exp-Golomb-0 AC coefficients up to the last nonzero anti-diagonal. Sub-row `uint16_t` checkpoints every 8 (`dct15`) or 9 (`dct32`) tiles bound tile-skipping to at most 7–8 tiles. Instead of materializing a $B\times B$ tile buffer or storing a DCT matrix, the decoder generates the 1D cosine basis on the fly via recurrence; for queries strictly inside a tile (87% for `dct15`, 93.8% for `dct32`), it linearly blends the two adjacent 1D cosine vectors so all four bilinear corners evaluate in a single tile pass.

## Building, testing and regenerating

```bash
make                        # build host build/host/libmcu_geo.a (uses libm)
make NO_LIBM=1              # build zero-libm host library
make arm NO_LIBM=1          # build Cortex-M7 zero-libm archive and print sizes
make arm ARM_CPU=cortex-m4 ARM_FPU=fpv4-sp-d16 NO_LIBM=1
make test                   # host (libm, zero-libm, soft-sqrt, ASan/UBSan) + ARM M4F/M7/M0+ checks + QEMU M7/M4F/M3 tests
```

Regenerating the checked-in `src/data/*.h` headers from source data (requires Python 3, `numpy`, `scipy`, NOAA `WMM.COF` or `wmm2025_coefficients.inc`, and GeographicLib `egm2008-1.pgm`):

```bash
python3 tools/generate_tables.py \
    --wmm path/to/WMM.COF \
    --egm2008 path/to/egm2008-1.pgm
```

Running the full accuracy, flash size, stack and QEMU Cortex-M7 benchmark suite:

```bash
python3 tools/benchmark.py
```
