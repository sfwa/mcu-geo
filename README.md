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
| `mcu_geo_egm2008_sh` | `src/egm2008_sh.c` | EGM2008 bit-packed geodetic spherical harmonics ($L=106, M=83$, $q=0.0625\text{ m}$) |
| `mcu_geo_egm2008_dct15` | `src/egm2008_dct15.c` | EGM2008 random-access 15×15 2D-DCT tiles on a 30′ grid ($q=4.0\text{ m}$) |
| `mcu_geo_egm2008_dct32` | `src/egm2008_dct32.c` | EGM2008 random-access 32×32 2D-DCT tiles on a 5′ grid ($q=1.5\text{ m}$) |

## Usage

Either build `libmcu_geo.a` and link with `-ffunction-sections -fdata-sections -Wl,--gc-sections`, or copy the source files for only the model(s) you need:

- Always include `include/mcu_geo.h` and `src/mcu_geo_internal.h`.
- Copy your chosen `src/<model>.c` and its matching `src/data/<model>_data.h` (except `src/mcu_geo_mag_elements.c`, which has no data header).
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
```

Build switches (define via `-D` or before `#include "mcu_geo.h"`):

- `MCU_GEO_NO_LIBM=0` (default): uses `<math.h>` `sinf`, `cosf`, `sqrtf` and `atan2f`.
- `MCU_GEO_NO_LIBM=1`: no `<math.h>`, no `-lm`. Uses a built-in degree-9 minimax $\sin(\pi x)$ (max error $< 10^{-8}$), single-instruction hardware `vsqrt.f32` / `fsqrt` / `sqrtss` / `f32.sqrt`, and a degree-7 minimax `atan2` (`0.0047°` peak / `0.0033°` RMS error) in `mcu_geo_mag_elements`.
- `MCU_GEO_NO_HW_SQRT=1`: with `MCU_GEO_NO_LIBM=1`, replaces the hardware `sqrt` instruction with a 4-iteration float32 Newton-Raphson `sqrt` for FPU-less cores such as Cortex-M0+.

## Benchmarks

All numbers below are produced by `tools/benchmark.py` (`make bench`):

- **Flash size:** `arm-none-eabi-gcc 15.2.1` (`-mcpu=cortex-m7 -mthumb -mfpu=fpv5-sp-d16 -mfloat-abi=hard -Oz -fno-math-errno -fno-trapping-math`), exact `.text` + `.rodata` per translation unit (`data` and `bss` are `0` for every `mcu-geo` model).
- **Evaluation cost:** executed instructions per query on bare-metal Cortex-M7 under QEMU `mps2-an500 -icount shift=0` (25 MHz SysTick at 1 ns/instruction = 40 instructions/tick). Average and sample-max counts use 64 globally distributed coordinates covering oceans, mountain belts, trenches, poles and tile seams; for DCT15 and DCT32, worst-case deadline bounds are also measured across **every** 4-tile corner on Earth (1,104 corners for DCT15; 9,045 corners for DCT32) and worst-seek 2-tile seams. Physical-board wall-clock latency is not measured here; as rough guidance, dual-issue Cortex-M7 typically runs at ~0.9–1.2× executed instructions (`vdiv.f32`/`vsqrt.f32` take 14 cycles) and single-issue Cortex-M4F at ~1.1–1.4×.
- **Stack:** exact worst-case static call-chain stack from GCC `-fstack-usage` (`-Oz`, `MCU_GEO_NO_LIBM=1`), confirmed down to 4-byte resolution by zero-floor stack painting in QEMU (`static == dynamic` on all 8 `mcu-geo` translation units).
- **WMM2025 accuracy:** 20,000 evaluations (2,000 equal-area Fibonacci-sphere points × 10 midpoint epochs across `[2025.0, 2030.0]`, `h = 0`) against double-precision WMM2025, computing inclination ($I$) and declination ($D$) through the public `mcu_geo_mag_elements()` C helper in both `libm` and `zero-libm` configurations. $D_{2k}$ excludes the NOAA polar blackout zone ($H < 2000\text{ nT}$); $D_{6k}$ excludes the caution zone ($H < 6000\text{ nT}$). For context, NOAA/BGS's published $1\sigma$ uncertainty for base WMM2025 against the real geomagnetic field is **216 nT** 3D RMS ($X=137, Y=89, Z=141\text{ nT}$), $I = 0.20^\circ$, and $D = \sqrt{0.262^2 + (5417/H)^2}^\circ$.
- **EGM2008 accuracy:** RMS, p99, and 20k sample max are measured on 20,000 continuous off-grid equal-area global points against GeographicLib's 1-arcminute `egm2008-1.pgm` (which itself matches exact degree-2190 EGM2008 to `0.8 mm` RMS bilinear / `0.7 mm` RMS cubic). **Global Max** is the exhaustive maximum across all **233,301,600 nodes** (`10801 × 21600`) of `egm2008-1.pgm`, verified with the public C functions. For context, EGM2008's own real-world accuracy vs. the true geoid is **~0.05–0.15 m** RMS (~6 cm ocean, ~10–18 cm land).

### WMM2025 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | 3D $\Delta\mathbf{B}$ RMS (Max) | $\Delta I$ RMS (`libm` / zero `libm`) | $\Delta D$ RMS $H\!\ge\!2\text{k}$ / $6\text{k}$ (zero `libm`) | Cortex-M7 Inst `-Oz` avg / 64-pt max | Cortex-M7 Inst `-O2` avg | Stack |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `float64` ref*\* | `868 + 3,600` = **4,468 B** | *uses `libm`* | 0.00 (0.0) nT | 0.0000° | 0.0000° / 0.0000° | 45,770 / 47,760 | 45,496 | 2,864 B |
| *Uncompressed `float32` ref* | `664 + 1,344` = **2,008 B** | *uses `libm`* | 0.01 (0.1) nT | 0.0000° | 0.0000° / 0.0000° | 5,394 / 5,440 | 6,236 | 80 B |
| **`wmm2025_coarse`** ($N=5$, Sph) | `880 + 40` = **920 B** | `1,024 + 40` = **1,064 B** | **781** (1,997) nT | **0.754° / 0.753°** | **1.483° / 1.133°** | **1,553 / 1,560** | **1,588** | **80 B** |
| **`wmm2025_sweet`** ($N=10$, SV=4) | `1,114 + 100` = **1,214 B** | `1,294 + 100` = **1,394 B** | **79.0** (203) nT | **0.081° / 0.081°** | **0.122° / 0.108°** | **9,793 / 9,800** | **9,075** | **136 B** |
| **`wmm2025_lossless`** ($N=12$, SV=12) | `1,112 + 309` = **1,421 B** | `1,288 + 309` = **1,597 B** | **0.01** (0.1) nT | **0.00001° / 0.0033°** | **0.0033° / 0.0033°**† | **18,280 / 18,320** | **16,453** | **136 B** |

*\*Textbook `double` evaluator (`geo.cpp`-style: 90 structs = 3,600 B, `P[13][13]` + `dP[13][13]` on stack, `pow`/`asin`/`hypot`/`sin`/`cos`); flash excludes linked double-precision `libm`. On Cortex-M7 it was compiled and timed with hardware double FPU (`fpv5-d16`); on Cortex-M4F (single-precision FPU only), software double emulation adds several kilobytes of flash and ~3–5× more instructions.*
*†With `MCU_GEO_NO_LIBM=0` (`libm`), `wmm2025_lossless` + `mcu_geo_mag_elements` achieves `0.00001°` RMS (`0.00021°` max) on $D_{2k}$ and `0.00001°` RMS (`0.00005°` max) on $I$. With `MCU_GEO_NO_LIBM=1`, the degree-7 minimax `atan2` bounds peak angle error to `0.0047°` (`0.0033°` RMS).*

Optional derived elements helper (`mcu_geo_mag_elements`): **100 B** (`libm`) or **320 B** (zero `libm`), **8 B** stack, **138 avg / 160 max** instructions at `-Oz` (`131` avg at `-O2`, vs. `254` avg with `libm`).

Takeaways:

- **`wmm2025_lossless`** fits the entire bit-exact WMM2025 model (with exact arbitrary-float32 longitude reduction and polar-stable order-0 derivative recurrence) in **1.39 KiB** (`libm`) / **1.56 KiB** (zero `libm`) — **2.8–3.1× smaller**, **2.5–2.8× faster**, and **21× less stack** than the uncompressed `float64` reference, with **0.014 nT RMS** loss.
- **`wmm2025_sweet`** fits in **1,214 B** (`libm`) / **1,394 B** (zero `libm`) and nearly halves runtime to **9.1k instructions** (`-O2`), adding only ~14 nT in quadrature to WMM2025's own 216 nT uncertainty.
- **`wmm2025_coarse`** fits in **920–1,064 B** and evaluates in **1,553 instructions** for ~1.1–1.5° declination RMS.

### EGM2008 benchmarks

| Implementation | Flash (`libm`) Code + Data | Flash (zero `libm`) Code + Data | Off-Grid RMS | p99 | 20k Sample Max | Global Max (233.3M nodes) | Cortex-M7 Inst `-Oz` avg / 64-pt max (corner max) | Cortex-M7 Inst `-O2` avg (corner max) | Stack |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Uncompressed `egm2008-1` (1′ PGM)*† | `304 + 466,603,200` = **445.0 MiB** | **445.0 MiB** | 0.0008 m | — | — | 0.025 m (bilin) | *~93 / 120*‡ | *~105*‡ | 8 B |
| *Uncompressed `egm2008-2_5` (2.5′ PGM)*† | `304 + 74,666,880` = **71.2 MiB** | **71.2 MiB** | 0.0032 m | — | — | 0.135 m (bilin) | *~93 / 120*‡ | *~105*‡ | 8 B |
| *Uncompressed `egm2008-5` (5′ PGM)* | `304 + 18,671,040` = **17.8 MiB** | **17.8 MiB** | 0.0117 m | 0.049 m | 0.168 m | **0.465 m** | *~93 / 120*‡ | *~105*‡ | 8 B |
| *Uncompressed `egm2008-15` (15′ PGM)* | `304 + 2,076,480` = **1.98 MiB** | **1.98 MiB** | 0.0785 m | 0.327 m | 1.155 m | **2.712 m** | 93 / 120 | 105 | 8 B |
| **`egm2008_tiny`** (15° `u8` grid) | `452 + 312` = **764 B** | `452 + 312` = **764 B** | **4.668 m** | 14.85 m | 24.76 m | **30.54 m** | **85 / 120** | **97** | **8 B** |
| **`egm2008_sh`** (SH bitpack, $L=106, M=83$) | `788 + 1,530` = **2,318 B** | `940 + 1,530` = **2,470 B** | **1.690 m** | 5.36 m | 14.01 m | **22.07 m** | **275,889 / 275,920** | **241,524** | **56 B** |
| **`egm2008_dct15`** (30′ 15×15, $q=4$) | `1,690 + 14,291` = **15.6 KiB** | `1,758 + 14,291` = **15.7 KiB** | **0.527 m** | 1.64 m | 4.52 m | **7.21 m** | **7,788 / 28,360** (**98,240**) | **6,290** (**72,240**) | **248 B** |
| **`egm2008_dct32`** (5′ 32×32, $q=1.5$) | `1,702 + 173,051` = **170.7 KiB** | `1,770 + 173,051` = **170.7 KiB** | **0.109 m** | 0.32 m | 0.70 m | **1.58 m** | **13,348 / 51,440** (**166,720**) | **10,510** (**113,800**) | **392 B** |

*†`egm2008-1` and `egm2008-2_5` accuracy figures are GeographicLib's published bilinear errors vs. exact degree-2190 EGM2008 (cubic: `0.7 mm / 2.2 mm max` for `1'`, `0.8 mm / 31 mm max` for `2.5'`, `4.5 mm / 294 mm max` for `5'`).*
*‡Identical O(1) bilinear lookup function as `egm2008-15` (measured in QEMU at 93 avg / 120 max instructions); larger PGM grids exceed QEMU `mps2-an500`'s 4 MiB ROM.*

DCT single-axis 2-tile seam worst-case instructions (across worst-seek sub-row tails globally): `51,480` (`-Oz`) / `37,360` (`-O2`) for `egm2008_dct15`, and `87,200` (`-Oz`) / `58,960` (`-O2`) for `egm2008_dct32`.

Takeaways:

- **`egm2008_tiny`** needs **764 B total**, **8 B** stack, zero `libm`, and **85 instructions** for coarse ~4.7 m RMS geoid separation.
- **`egm2008_sh`** reaches **1.69 m RMS** in **2.4 KiB** (zero `libm`) and **56 B** stack; stopping each order $m$ at its last nonzero degree (`2,377` steps vs. `5,778`) cuts runtime to **241.5k instructions** at `-O2`.
- **`egm2008_dct15`** hits **0.53 m RMS** (`7.21 m` global max across 233.3M nodes) in **15.7 KiB** (**129× smaller** than 15′ PGM, **1,163× smaller** than 5′ PGM), **248 B** stack, and **6.3k avg instructions** at `-O2` (`72.2k` exhaustive 4-tile corner max).
- **`egm2008_dct32`** hits **10.9 cm RMS** (`1.58 m` global max across 233.3M nodes) — matching EGM2008's own real-world ~10 cm land accuracy — in **170.7 KiB** (**107× smaller** than 5′ `egm2008-5.pgm` and **2,669× smaller** than 1′ `egm2008-1.pgm`), **392 B** stack, and **10.5k avg instructions** at `-O2` (`113.8k` exhaustive 4-tile corner max across all 9,045 tile corners; the 4-tile corner path triggers on only ~0.1% of random queries).

### Cross-architecture footprint (`MCU_GEO_NO_LIBM=1`, `-Oz`)

| Model | Cortex-M7 (`fpv5-sp-d16`) | Cortex-M4F (`fpv4-sp-d16`) | WASM32 (stripped `.wasm`) | ARM64 (Apple Clang) |
| --- | ---: | ---: | ---: | ---: |
| `wmm2025_coarse` | 1,064 B | 1,064 B | 1,422 B | 1,188 B |
| `wmm2025_sweet` | 1,394 B | 1,394 B | 1,771 B | 1,676 B |
| `wmm2025_lossless` | 1,597 B | 1,601 B | 1,976 B | 1,889 B |
| `mcu_geo_mag_elements` | 320 B | 332 B | 369 B | 304 B |
| `egm2008_tiny` | 764 B | 768 B | 1,030 B | 816 B |
| `egm2008_sh` | 2,470 B | 2,474 B | 2,901 B | 2,734 B |
| `egm2008_dct15` | 16,049 B | 16,049 B | 17,046 B | 16,587 B |
| `egm2008_dct32` | 174,821 B | 174,821 B | 175,785 B | 175,303 B |

On FPU-less cores (e.g. Cortex-M0+ with `-DMCU_GEO_NO_LIBM=1 -DMCU_GEO_NO_HW_SQRT=1`), all 8 translation units build cleanly with zero `libm` symbols, but linking IEEE-754 soft-float `__aeabi_*` helpers from `libgcc` adds ~4.5 KiB once to the final image.

## How the encodings work

- **Exact longitude reduction (`mcu_geo_wrap_lon_360`):** All evaluators share one range reducer into $[0, 360)$: a branch-minimal fast path handles $[-360, 720)$, and a cold exact path reduces any finite float32 up to $\pm\texttt{FLT\_MAX}$ without float-to-int overflow (exact integer+fraction mod 360 below $2^{23}$, and exact IEEE-754 mantissa $\times 2^e \bmod 360$ via shift-and-subtract above $2^{23}$).
- **WMM2025 zero-RAM recurrence:** Looping order $m$ outside and degree $n$ inside keeps only scalar recurrence state in FPU registers (no `P[13][13]` or `dP[13][13]` stack arrays). Angle-addition updates $(\cos m\lambda, \sin m\lambda)$ and $(a/r)^{n+2}$ eliminate loop `sin`/`cos`/`pow`, and geocentric rotation uses $(\cos\psi, \sin\psi) = (\sin\theta\cos\phi + \cos\theta\sin\phi,\; \cos\theta\cos\phi - \sin\theta\sin\phi)$ to eliminate `asin`. For $m \ge 1$, the Schmidt identity $\sin\theta\,\mathrm{d}\tilde{P}_n^m/\mathrm{d}\theta = n\cos\theta\,\tilde{P}_n^m - \sqrt{n^2-m^2}\,\tilde{P}_{n-1}^m$ avoids a derivative recurrence; for $m = 0$, a dedicated derivative recurrence avoids $O(1)-O(1)$ cancellation near $\pm 90^\circ$ (keeping polar error $< 0.02\text{ nT}$ at $\pm 89.98^\circ$).
- **WMM2025 packing:** `wmm2025_lossless` and `wmm2025_sweet` pack signed per-degree variable-width integers (from 20 bits at $n=1$ down to 6 bits at $n=12$; SV from 10 bits down to 2 bits) in $(m,n)$ traversal order with a 1-byte-per-degree nibble width table and 3 trailing guard bytes for branchless O(1) 32-bit word peeks. `wmm2025_coarse` pre-initializes the accumulators with the axial dipole $g_1^0$ (removing the 6.5× dynamic-range outlier from $n=1$) so every remaining coefficient fits in one `int8_t` array scaled per degree by an IEEE-754 exponent `((uint32_t)exp[n-1] << 23)`.
- **EGM2008 spherical harmonics (`egm2008_sh`):** Projects geoid height directly onto 4π-orthonormal geodetic harmonics $Y_n^m(\phi,\lambda)$ from the 5′ subgrid (avoiding WGS84 conversion, normal gravity $\gamma(\phi)$, and `CORRCOEF`), quantized with a single global step $q = 0.0625\text{ m}$ (optimal under Parseval's theorem). A per-order last-nonzero-degree table `egm2008_sh_end[m]` ($M=83$) trims trailing zero tails from both flash and the inner loop (`2,377` recurrence steps vs. `5,778` for the full triangle), producing bit-for-bit identical values in 499 fewer bytes and half the instructions.
- **EGM2008 random-access 2D-DCT tiles (`egm2008_dct15`, `egm2008_dct32`):** Divides the 30′ (`360×720`) or 5′ (`2161×4320`, smoothly pole-reflected to `2176×4320`) grid into $15\times 15$ or $32\times 32$ tiles, transforms each with an orthonormal 2D-DCT, quantizes uniformly by $q$, and entropy-codes per tile-row with Golomb-Rice DC deltas and LSB-first Exp-Golomb-0 AC coefficients up to the last nonzero anti-diagonal. Sub-row `uint16_t` checkpoints every 8 (`dct15`) or 9 (`dct32`) tiles bound tile-seeking to at most 7–8 tiles, skipping intermediate AC values by bit length (`mcu_geo_skip_eg0`) without decoding their signed integers. Exact single-valued north and south pole constants guarantee longitude-independent pole heights and continuous polar-band interpolation. On-the-fly 1D cosine recurrences require zero DCT matrix LUT and zero 2D tile buffer: queries strictly inside a tile (~87% for `dct15`, ~93.7% for `dct32`) blend both 1D cosine bases with zero extra stack arrays to evaluate in 1 tile pass; single-axis seam queries blend along the shared axis to evaluate in 2 tile passes (1 pass in polar bands), falling back to 4 tiles only on tile corners.

## Building, testing and regenerating

The `Makefile` tracks compiler flags (`.flags`) and header dependencies (`-MMD -MP`), so switching `NO_LIBM=0` ↔ `NO_LIBM=1` or editing any header rebuilds cleanly without `make clean`.

```bash
make                        # build host build/host/libmcu_geo.a (uses libm)
make NO_LIBM=1              # rebuild zero-libm host library (tracks flag change automatically)
make arm NO_LIBM=1          # build Cortex-M7 zero-libm archive and print sizes
make arm ARM_CPU=cortex-m4 ARM_FPU=fpv4-sp-d16 ARM_FLOAT_ABI=hard NO_LIBM=1
make arm ARM_CPU=cortex-m0plus ARM_FLOAT_ABI=soft ARM_FPU= NO_LIBM=1 NO_HW_SQRT=1
make test                   # host (libm, zero-libm, soft-sqrt, ASan/UBSan), Makefile, parser + ARM/QEMU tests
```

Regenerating the checked-in `src/data/*.h` headers from source data (requires Python 3, `numpy`, `scipy`, NOAA `WMM.COF` or `wmm2025_coefficients.inc`, and GeographicLib `egm2008-1.pgm`; validates all 90 unique WMM2025 degree/order pairs and COF model/epoch):

```bash
python3 tools/generate_tables.py \
    --wmm path/to/WMM.COF \
    --egm2008 path/to/egm2008-1.pgm
```

Running the full accuracy, flash size, stack and QEMU Cortex-M7 benchmark suite:

```bash
make bench WMM=path/to/WMM.COF EGM2008=path/to/egm2008-1.pgm
# or directly:
python3 tools/benchmark.py --wmm path/to/WMM.COF --egm2008 path/to/egm2008-1.pgm
```
