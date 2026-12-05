/*
 * sfwa/mcu-geo: compact, dependency-free C11 evaluators for WMM2025 and EGM2008.
 * MIT licence.
 *
 * Needs only <stdbool.h>, <stddef.h> and <stdint.h>, plus <math.h> unless built with
 * -DMCU_GEO_NO_LIBM=1 (which eliminates all libm and libc calls).
 *
 * Each model lives in its own translation unit under src/ with zero static RAM and no heap
 * allocation, so an application can compile only the source file(s) it calls or link with
 * -ffunction-sections -fdata-sections -Wl,--gc-sections.
 */
#ifndef MCU_GEO_H
#define MCU_GEO_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MCU_GEO_VERSION_MAJOR 0
#define MCU_GEO_VERSION_MINOR 1

/* ---- Build switches ---------------------------------------------------------------------- */

/* Set to 1 for zero libm/libc dependency: uses a built-in degree-9 minimax sin/cos and
 * single-instruction hardware sqrt (or software Newton-Raphson sqrt if MCU_GEO_NO_HW_SQRT=1). */
#ifndef MCU_GEO_NO_LIBM
#define MCU_GEO_NO_LIBM 0
#endif

/* Set to 1 with MCU_GEO_NO_LIBM=1 on cores without a hardware float32 sqrt instruction. */
#ifndef MCU_GEO_NO_HW_SQRT
#define MCU_GEO_NO_HW_SQRT 0
#endif

/* Set to 1 on little-endian targets that permit unaligned 32-bit loads (e.g. Cortex-M7/M4F
 * with CCR.UNALIGN_TRP=0, x86, ARM64) to load packed bitstream words via a fixed 4-byte copy
 * instead of aligned uint32_t word loads.  Defaults to 0 (4-byte-aligned uint32_t loads;
 * firmware with CCR.UNALIGN_TRP=1 should still compile with -mno-unaligned-access). */
#ifndef MCU_GEO_FAST_UNALIGNED_LE
#define MCU_GEO_FAST_UNALIGNED_LE 0
#endif

/* Set to 1 on FPU-less cores (e.g. Cortex-M0+/M3) to precompute WMM2025 Schmidt normalization
 * square roots in flash (256 B for sweet, 356 B for lossless), cutting soft-float instruction
 * count by ~40%.  Defaults to 0 (computed on the fly, preferred on hardware-FPU cores). */
#ifndef MCU_GEO_WMM_NORM_LUT
#define MCU_GEO_WMM_NORM_LUT 0
#endif

/* ---- WMM2025 geomagnetic field (epoch 2025.0–2030.0) ------------------------------------- */

/* Geodetic North-East-Down magnetic field vector in nanotesla (nT). */
typedef struct {
    float north_nt; /* X: geodetic North */
    float east_nt;  /* Y: geodetic East  */
    float down_nt;  /* Z: geodetic Down  */
} mcu_geo_mag_t;

/* Derived geomagnetic elements from a NED magnetic field vector. */
typedef struct {
    float horizontal_nt;   /* H: horizontal intensity (nT) */
    float total_nt;        /* F: total field intensity (nT) */
    float declination_deg; /* D: magnetic declination, East positive (deg) */
    float inclination_deg; /* I: magnetic inclination/dip, Down positive (deg) */
} mcu_geo_mag_elements_t;

/*
 * WMM2025 evaluators.
 *
 * Inputs:
 *   lat_deg : WGS84 geodetic latitude in degrees (clamped to [-90, 90]; exact at the poles).
 *   lon_deg : WGS84 geodetic longitude in degrees (any finite value; wrapped modulo 360).
 *   alt_m   : Height above the WGS84 ellipsoid (HAE) in metres.
 *   year    : Decimal year in [2025.0, 2030.0] (ignored by coarse, which is centred at 2027.5).
 *   out     : Output NED magnetic field vector in nT (must be non-NULL).
 */

/* Coarse spherical N=5, no secular variation (centred at 2027.5), int8 + g10 pre-init. */
void mcu_geo_wmm2025_coarse(float lat_deg, float lon_deg, float alt_m, float year,
                            mcu_geo_mag_t *out);

/* Bit-packed sweet spot: N=10 main / N_sv=4 secular variation (centred at 2027.5), WGS84. */
void mcu_geo_wmm2025_sweet(float lat_deg, float lon_deg, float alt_m, float year,
                           mcu_geo_mag_t *out);

/* Lossless bit-packed WMM2025: exact 0.1 nT / 0.1 nT/yr coefficients (N=12, N_sv=12), WGS84. */
void mcu_geo_wmm2025_lossless(float lat_deg, float lon_deg, float alt_m, float year,
                              mcu_geo_mag_t *out);

/* Compute derived elements (H, F, D, I) from a NED magnetic field vector. */
void mcu_geo_mag_elements(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out);

/* ---- EGM2008 geoid undulation ------------------------------------------------------------ */

/*
 * EGM2008 geoid height evaluators.
 *
 * Return the geoid undulation N in metres above the WGS84 ellipsoid:
 *   HAE = MSL + N,   MSL = HAE - N.
 *
 * Inputs:
 *   lat_deg : WGS84 geodetic latitude in degrees (clamped to [-90, 90]).
 *   lon_deg : WGS84 geodetic longitude in degrees (any finite value; wrapped modulo 360).
 */

/* Ultra-tiny 15 deg x 15 deg uint8 bilinear grid (~764 B total; zero trig, zero sqrt). */
float mcu_geo_egm2008_tiny(float lat_deg, float lon_deg);

/* Bit-packed geodetic spherical harmonics (L=106, M=83, q=0.0625 m; ~2.4 KiB total). */
float mcu_geo_egm2008_sh(float lat_deg, float lon_deg);

/* Random-access 15x15 2D-DCT tiles on a 30' grid (q=4.0 m; ~15 KiB total, ~0.53 m RMS). */
float mcu_geo_egm2008_dct15(float lat_deg, float lon_deg);

/* Random-access 32x32 2D-DCT tiles on a 5' grid (q=1.5 m; ~170 KiB total, ~0.11 m RMS). */
float mcu_geo_egm2008_dct32(float lat_deg, float lon_deg);

#ifdef __cplusplus
}
#endif

#endif /* MCU_GEO_H */
