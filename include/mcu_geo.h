/*
 * sfwa/mcu-geo: compact, dependency-free C11 evaluators for WMM2025, EGM2008, and terrain DEMs.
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

/*
 * The library version, under Semantic Versioning (https://semver.org).
 * RELEASING.md says what each part of the version promises.
 *
 * This header is the one place the version is written. CMake reads it for the
 * mcu_geo package version (find_package(mcu_geo 1.0)), and a configure fails
 * if MCU_GEO_VERSION_STRING disagrees with the numbers. MCU_GEO_VERSION_PRERELEASE
 * is empty in a release and otherwise names the pre-release, such as "rc.1".
 * Once post-release changes land on main, it carries the next planned version
 * with "dev".
 */
#define MCU_GEO_VERSION_MAJOR 1
#define MCU_GEO_VERSION_MINOR 0
#define MCU_GEO_VERSION_PATCH 1
#define MCU_GEO_VERSION_PRERELEASE "dev"
#define MCU_GEO_VERSION_STRING "1.0.1-dev"

/* One number for comparisons in the preprocessor: 10000 for 1.0.0, 10203 for 1.2.3. */
#define MCU_GEO_VERSION \
    ((MCU_GEO_VERSION_MAJOR * 10000) + (MCU_GEO_VERSION_MINOR * 100) + MCU_GEO_VERSION_PATCH)

/* ---- Build switches ---------------------------------------------------------------------- */
/* @implements REQ-CORE-HLR-001, REQ-CORE-HLR-002, REQ-CORE-HLR-003 */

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

/* Set to 1 to take the WMM2025 (sweet, lossless) Schmidt normalization square roots from a 96 B
 * flash table, for 110-140 B more flash in total.  Cuts instructions on FPU-less cores (e.g.
 * Cortex-M0+/M3) by ~39%.  On hardware-FPU cores it executes more instructions but avoids almost
 * every vsqrt.f32 / vdiv.f32.  Defaults to 0 (computed on the fly, smallest flash). */
#ifndef MCU_GEO_WMM_NORM_LUT
#define MCU_GEO_WMM_NORM_LUT 0
#endif

/* Set to 1 to force the portable bit-loop trailing-zero counter instead of __builtin_ctz
 * (automatically selected on ARMv6-M / Cortex-M0+ or non-GCC/Clang compilers). */
#ifndef MCU_GEO_NO_BUILTIN_CTZ
#define MCU_GEO_NO_BUILTIN_CTZ 0
#endif

/* ---- WMM2025 geomagnetic field (epoch 2025.0–2030.0) ------------------------------------- */
/* @implements REQ-WMM-HLR-001, REQ-WMM-HLR-002 */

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
 *             NaN gives a NaN field, which mcu_geo_mag_elements_valid() rejects.
 *   lon_deg : WGS84 geodetic longitude in degrees (any finite value; wrapped modulo 360).
 *   alt_m   : Height above the WGS84 ellipsoid (HAE) in metres.
 *   year    : Decimal year in [2025.0, 2030.0] (ignored by coarse, which is centred at 2027.5).
 *   out     : Output NED magnetic field vector in nT (must be non-NULL).
 */

/* Coarse spherical N=5, no secular variation (centred at 2027.5), int8 + g10 pre-init. */
void mcu_geo_wmm2025_coarse(float lat_deg, float lon_deg, float alt_m, float year,
                            mcu_geo_mag_t *out);

/* Bit-packed sweet spot: N=10 main / N_sv=5 secular variation (centred at 2027.5), WGS84. */
void mcu_geo_wmm2025_sweet(float lat_deg, float lon_deg, float alt_m, float year,
                           mcu_geo_mag_t *out);

/* Lossless bit-packed WMM2025: exact 0.1 nT / 0.1 nT/yr coefficients (N=12, N_sv=12), WGS84. */
void mcu_geo_wmm2025_lossless(float lat_deg, float lon_deg, float alt_m, float year,
                              mcu_geo_mag_t *out);

/* Official WMM2025 validity bounds and polar blackout/caution horizontal intensity thresholds. */
#define MCU_GEO_WMM2025_MIN_YEAR      2025.0f
#define MCU_GEO_WMM2025_MAX_YEAR      2030.0f
#define MCU_GEO_WMM2025_FALLBACK_YEAR 2026.0f
#define MCU_GEO_WMM2025_MIN_ALT_M     (-1000.0f)
#define MCU_GEO_WMM2025_MAX_ALT_M     850000.0f
#define MCU_GEO_WMM2025_BLACKOUT_H_NT 2000.0f
#define MCU_GEO_WMM2025_CAUTION_H_NT  6000.0f

/* Compute derived elements (H, F, D, I) from a NED magnetic field vector. */
void mcu_geo_mag_elements(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out);

/* Compute derived elements and return true iff all inputs/outputs are finite and
 * horizontal intensity H >= MCU_GEO_WMM2025_BLACKOUT_H_NT (2000 nT, outside polar blackout). */
bool mcu_geo_mag_elements_valid(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out);

/* Return true iff (lat_deg, lon_deg, alt_m, year) are finite and inside WMM2025 validity bounds. */
bool mcu_geo_wmm2025_params_valid(float lat_deg, float lon_deg, float alt_m, float year);

/* ---- EGM2008 geoid undulation ------------------------------------------------------------ */
/* @implements REQ-EGM-HLR-001 */

/*
 * EGM2008 geoid height evaluators.
 *
 * Return the geoid undulation N in metres above the WGS84 ellipsoid:
 *   HAE = MSL + N,   MSL = HAE - N.
 *
 * Inputs:
 *   lat_deg : WGS84 geodetic latitude in degrees (clamped to [-90, 90]; NaN gives NaN).
 *   lon_deg : WGS84 geodetic longitude in degrees (any finite value; wrapped modulo 360).
 */

/* Ultra-tiny 15 deg x 15 deg uint8 bilinear grid (~0.7 KiB total; zero trig, zero sqrt). */
float mcu_geo_egm2008_tiny(float lat_deg, float lon_deg);

/* Sparse geodetic spherical harmonics (L=70, M=47; ~1.8 KiB total, ~1.7 m RMS). */
float mcu_geo_egm2008_sh(float lat_deg, float lon_deg);

/* Random-access 15x15 2D-DCT tiles on a 30' grid (q=3.15 m; ~13.3 KiB total, ~0.53 m RMS). */
float mcu_geo_egm2008_dct15(float lat_deg, float lon_deg);

/* Random-access 32x32 2D-DCT tiles on a 5' grid (q=1.2 m; ~146 KiB total, ~0.11 m RMS). */
float mcu_geo_egm2008_dct32(float lat_deg, float lon_deg);

/* ---- Compressed WGS84 HAE terrain elevation tiles (MGT1 format) -------------------------- */
/* @implements REQ-TER-HLR-001, REQ-TER-HLR-002, REQ-TER-HLR-003 */

#define MCU_GEO_TERRAIN_MAGIC            0x3154474DU /* "MGT1" little-endian word */
#define MCU_GEO_TERRAIN_HEADER_WORDS     12U
#define MCU_GEO_TERRAIN_MAX_BLOCK_SIZE   30U
#define MCU_GEO_TERRAIN_MIN_WINDOW_BYTES 64U

#define MCU_GEO_TERRAIN_FLAG_HAS_BMAX   0x01U /* Per-block inline max for O(1) TAWS queries */
#define MCU_GEO_TERRAIN_FLAG_CEIL_QUANT 0x02U /* Quantized for [0, +q_step) zero under-prediction */
#define MCU_GEO_TERRAIN_FLAG_MAX_POOLED 0x04U /* Downsampled via area-max pooling (e.g. 300 m TAWS) */
#define MCU_GEO_TERRAIN_FLAG_HAS_BASE   0x08U /* Residual tile predicted by a coarse base tile */

/* Source DEM dataset identifiers (stored in header word 10 bits 0..7). */
#define MCU_GEO_TERRAIN_SRC_UNKNOWN          0U
#define MCU_GEO_TERRAIN_SRC_SRTM_V3          1U
#define MCU_GEO_TERRAIN_SRC_MAPZEN_SKADI     2U
#define MCU_GEO_TERRAIN_SRC_MAPZEN_TERRARIUM 3U
#define MCU_GEO_TERRAIN_SRC_COPERNICUS_GLO30 4U
#define MCU_GEO_TERRAIN_SRC_COPERNICUS_GLO90 5U
#define MCU_GEO_TERRAIN_SRC_USGS_3DEP        6U

/* Vertical datum / geoid model used to produce WGS84 HAE (stored in header word 10 bits 8..15). */
#define MCU_GEO_TERRAIN_GEOID_UNKNOWN       0U
#define MCU_GEO_TERRAIN_GEOID_WGS84_NATIVE  1U
#define MCU_GEO_TERRAIN_GEOID_EGM96_5       2U
#define MCU_GEO_TERRAIN_GEOID_EGM96_15      3U
#define MCU_GEO_TERRAIN_GEOID_EGM2008_1     4U
#define MCU_GEO_TERRAIN_GEOID_EGM2008_5     5U
#define MCU_GEO_TERRAIN_GEOID_EGM2008_DCT32 6U
#define MCU_GEO_TERRAIN_GEOID_EGM96_OTHER   7U
#define MCU_GEO_TERRAIN_GEOID_EGM2008_OTHER 8U

/*
 * Random-access storage read callback for windowed MGT1 tiles (e.g. SD card, SPI/QSPI flash, or
 * host file).  Must copy `len_bytes` little-endian bytes starting at byte offset `offset_bytes`
 * into `dst` and return true on success.
 */
typedef bool (*mcu_geo_terrain_read_fn)(void *ctx, size_t offset_bytes, void *dst,
                                        size_t len_bytes);

/*
 * Handle to an opened MGT1 terrain elevation tile, backed either by a contiguous 4-byte-aligned
 * buffer in flash/RAM (mcu_geo_terrain_open*) or by a windowed storage callback
 * (mcu_geo_terrain_open*_reader).
 *
 * Elevations are stored directly as height above the WGS84 ellipsoid (HAE), eliminating runtime
 * geoid conversion.  Supports standalone tiles (300 m TAWS area-max or 30 m) and multi-resolution
 * pyramid residual tiles (30 m predicted by bilinear upsampling of a 300 m TAWS base tile).
 * Zero heap allocation, zero static RAM, and zero libm calls.
 */
typedef struct mcu_geo_terrain mcu_geo_terrain_t;

struct mcu_geo_terrain {
    const uint32_t *chk_off;         /* Checkpoint bit offsets (NULL in windowed reader mode) */
    const uint32_t *bits;            /* Bitstream words incl. zero guard (NULL in reader mode) */
    uint32_t bits_byte_off;          /* Byte offset of bits[0] from start of tile */
    uint32_t bit_words;              /* Bitstream word count (including trailing zero guard word) */
    mcu_geo_terrain_read_fn read_fn; /* Optional windowed storage callback (NULL if memory-mapped) */
    void *read_ctx;                  /* Caller context passed to read_fn */
    uint32_t max_bits;               /* Exclusive bit-offset upper bound: (bit_words - 1) * 32 */
    uint32_t crc32;                  /* IEEE 802.3 CRC-32 stored in header word 11 */
    uint32_t *win_buf;               /* Caller scratch window buffer (NULL if memory-mapped) */
    const mcu_geo_terrain_t *base;   /* Optional coarse base tile (non-NULL iff HAS_BASE) */
    int32_t lat_south_e7;            /* South tile boundary in 1e-7 deg */
    int32_t lat_north_e7;            /* North tile boundary in 1e-7 deg (lat_south_e7 + span_e7) */
    const int16_t *base_cache_q;     /* Optional caller-decoded base grid [base->rows*base->cols] */
    int32_t lon_west_e7;             /* West tile boundary in 1e-7 deg */
    uint32_t lon_west_u;             /* West tile boundary normalized to [0, 3600000000) */
    uint32_t span_e7;                /* Tile angular span (height & width) in 1e-7 deg */
    uint32_t row_num;                /* Reduced rows / gcd(rows, span_e7) */
    uint32_t row_den;                /* Reduced span_e7 / gcd(rows, span_e7) */
    uint32_t col_num;                /* Reduced cols / gcd(cols, span_e7) */
    uint32_t col_den;                /* Reduced span_e7 / gcd(cols, span_e7) */
    float q_step_m;                  /* Quantization step in metres (q_step_mm / 1000.0f) */
    float base_r_scale;              /* Base row step per residual row (0 when standalone) */
    float base_r_off;                /* Base row offset for residual row 0 */
    float q_dct_m;                   /* DCT quantization step in metres (q_dct_mm / 1000.0f) */
    float base_c_scale;              /* Base col step per residual col (0 when standalone) */
    float base_c_off;                /* Base col offset for residual col 0 */
    uint16_t rows;                   /* Grid rows (north to south) */
    uint16_t cols;                   /* Grid columns (west to east) */
    uint16_t nt_r;                   /* Block rows (rows / block_size) */
    uint16_t nt_c;                   /* Block columns (cols / block_size) */
    int16_t tile_min_q;              /* Minimum quantized elevation across tile */
    int16_t tile_max_q;              /* Maximum quantized elevation across tile */
    uint16_t sub_count;              /* Checkpoints per block row: ceil(nt_c / sub_stride) */
    uint16_t source_version;         /* Source dataset/package version (header word 10 bits 16..31) */
    uint8_t k_dc;                    /* Rice parameter for block DC/bmax deltas [0, 13] */
    uint8_t k_ac;                    /* Rice parameter for block payload bit lengths [0, 13] */
    uint8_t k_max;                   /* Rice parameter for block max deltas [0, 13] */
    uint8_t flags;                   /* MCU_GEO_TERRAIN_FLAG_* bitmask */
    uint8_t block_size;              /* Block side length B in [1, 30] */
    uint8_t sub_stride;              /* Blocks per checkpoint in [1, 255] */
    uint8_t source_model;            /* MCU_GEO_TERRAIN_SRC_* (header word 10 bits 0..7) */
    uint8_t geoid_model;             /* MCU_GEO_TERRAIN_GEOID_* (header word 10 bits 8..15) */
};

/*
 * Verify the header layout and IEEE 802.3 CRC-32 of a contiguous MGT1 terrain tile buffer.
 * Call at provisioning, boot, or mount time to detect flash/storage corruption before trusting
 * O(1) point queries (which stop early inside a block).
 */
bool mcu_geo_terrain_verify_crc(const void *buf, size_t size_bytes);

/*
 * Streaming CRC-32 verifier for windowed storage (uses 256 B of stack, zero heap, zero caller
 * scratch buffer).  Validates header layout, sentinel words, and IEEE 802.3 CRC-32.
 */
bool mcu_geo_terrain_verify_crc_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx,
                                       size_t size_bytes);

/*
 * Validate and open a standalone MGT1 terrain tile buffer (4-byte aligned little-endian
 * uint32_t words).  Rejects HAS_BASE residual tiles (use mcu_geo_terrain_open_with_base).
 */
bool mcu_geo_terrain_open(const void *buf, size_t size_bytes, mcu_geo_terrain_t *out);

/*
 * Validate and open a standalone MGT1 terrain tile backed by a windowed storage callback.
 * `win_buf` must be a dedicated, 4-byte-aligned caller buffer of at least
 * MCU_GEO_TERRAIN_MIN_WINDOW_BYTES (64 B; 512 B..4 KiB recommended to amortize storage reads)
 * that remains valid and unshared for the lifetime of `out`.
 */
bool mcu_geo_terrain_open_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx, size_t size_bytes,
                                 uint32_t *win_buf, size_t win_bytes, mcu_geo_terrain_t *out);

/*
 * Validate and open an MGT1 residual terrain tile (MCU_GEO_TERRAIN_FLAG_HAS_BASE) bound to an
 * already-opened standalone coarse base tile (e.g. 1 deg 300 m TAWS tile).  The residual tile's
 * footprint (1 deg or 0.1 deg) must lie within `base`.  If `base_cache_q` is non-NULL, it must
 * point to a caller-decoded buffer filled by mcu_geo_terrain_decode_tile(base, base_cache_q) for
 * O(1) base lookups; pass NULL for zero-RAM on-the-fly base decoding.
 */
bool mcu_geo_terrain_open_with_base(const void *buf, size_t size_bytes,
                                    const mcu_geo_terrain_t *base, const int16_t *base_cache_q,
                                    mcu_geo_terrain_t *out);

/*
 * Validate and open a windowed-storage MGT1 residual tile bound to an already-opened standalone
 * coarse base tile (which may itself be memory-mapped or windowed with its own separate win_buf).
 */
bool mcu_geo_terrain_open_with_base_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx,
                                           size_t size_bytes, uint32_t *win_buf, size_t win_bytes,
                                           const mcu_geo_terrain_t *base,
                                           const int16_t *base_cache_q, mcu_geo_terrain_t *out);

/*
 * Query terrain HAE (metres above WGS84 ellipsoid) at exact 1e-7 deg coordinates.
 * Preferred for GNSS/avionics callers (no float32 coordinate rounding).  Returns false if
 * (lat_e7, lon_e7) lies outside the tile or if the bitstream is corrupted.
 */
bool mcu_geo_terrain_hae_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                              float *hae_m_out);

/* Float32 degree convenience wrapper around mcu_geo_terrain_hae_e7_m(). */
bool mcu_geo_terrain_hae_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                           float *hae_m_out);

/*
 * Query the maximum HAE (metres) of the B x B terrain block containing (lat_e7, lon_e7).
 * When MCU_GEO_TERRAIN_FLAG_HAS_BMAX is set, runs in O(1) without decoding any pixels.
 */
bool mcu_geo_terrain_block_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                                    float *max_hae_m_out);

/* Float32 degree convenience wrapper around mcu_geo_terrain_block_max_e7_m(). */
bool mcu_geo_terrain_block_max_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                                 float *max_hae_m_out);

/*
 * Query a conservative upper bound on maximum HAE (metres) across the geographic bounding box
 * [lat_s_e7, lat_n_e7] x [lon_w_e7, lon_e_e7] (the exact max over all overlapping B x B blocks).
 * Clips to the tile footprint (supporting antimeridian-crossing boxes up to 180 deg wide) and
 * returns false if the box is invalid or does not intersect the tile.
 */
bool mcu_geo_terrain_box_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_s_e7,
                                  int32_t lat_n_e7, int32_t lon_w_e7, int32_t lon_e_e7,
                                  float *max_hae_m_out);

/*
 * Decode an entire B x B block (tr in [0, nt_r), tc in [0, nt_c)) into out_q[B * B] in row-major
 * north-to-south, west-to-east order (quantized int16_t units; multiply by tile->q_step_m for
 * metres HAE).  Valid for standalone DPCM tiles (e.g. 300 m TAWS tiles); returns false if the
 * block uses DCT_GUARD or HAS_BASE (use mcu_geo_terrain_decode_block_m instead).
 */
bool mcu_geo_terrain_decode_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                  int16_t *out_q);

/*
 * Decode an entire B x B block of any MGT1 tile (standalone or pyramid residual, including
 * DCT_GUARD and SPARSE_FIX modes) into out_hae_m[B * B] in metres HAE.
 */
bool mcu_geo_terrain_decode_block_m(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                    float *out_hae_m);

/*
 * Decode an entire standalone DPCM tile (e.g. a 360 x 360 300 m TAWS base tile) into a caller
 * buffer out_q[rows * cols], which may then be passed as `base_cache_q` to
 * mcu_geo_terrain_open_with_base() for O(1) bilinear base lookups.
 */
bool mcu_geo_terrain_decode_tile(const mcu_geo_terrain_t *tile, int16_t *out_q);

/* ---- WGS84 ellipsoid, fixed-point coordinates, ECEF/NED, gravity & geodesics ------------- */
/* @implements REQ-WGS-HLR-001, REQ-WGS-HLR-002, REQ-WGS-HLR-003 */

#define MCU_GEO_WGS84_A_M        6378137.0f
#define MCU_GEO_WGS84_B_M        6356752.314245f
#define MCU_GEO_WGS84_INV_F      298.257223563f
#define MCU_GEO_WGS84_E2         0.00669437999f
#define MCU_GEO_WGS84_EP2        0.00673949674f
#define MCU_GEO_WGS84_B_OVER_A   0.99664718934f
#define MCU_GEO_EARTH_MEAN_R_M   6371008.8f
#define MCU_GEO_STD_GRAVITY_MPS2 9.80665f
/* Equatorial meridional radius, the smallest principal radius on the ellipsoid. */
#define MCU_GEO_WGS84_MIN_CURVATURE_RADIUS_M (MCU_GEO_WGS84_A_M * (1.0f - MCU_GEO_WGS84_E2))

#define MCU_GEO_LAT_MAX_E7 900000000L
#define MCU_GEO_LON_MAX_E7 1800000000L
#define MCU_GEO_LAT_MAX_E8 9000000000LL
#define MCU_GEO_LON_MAX_E8 18000000000LL

/* Fixed-point WGS84 geodetic coordinates at 1e-7 deg (~11 mm) and mm HAE (MAVLink / Refiner). */
typedef struct {
    int32_t lat_e7;
    int32_t lon_e7;
    int32_t hae_mm;
} mcu_geo_lla_e7_t;

/* Fixed-point WGS84 geodetic coordinates at 1e-8 deg (~1.1 mm) and mm HAE (DroneCAN / SFWP). */
typedef struct {
    int64_t lat_e8;
    int64_t lon_e8;
    int32_t hae_mm;
} mcu_geo_lla_e8_t;

/* Fixed-point ECEF coordinates in millimetres (DroneCAN ECEFPositionVelocity native). */
typedef struct {
    int64_t x_mm;
    int64_t y_mm;
    int64_t z_mm;
} mcu_geo_ecef_mm_t;

/* Fixed-point ECEF coordinates in 2^-10 m ticks (~0.977 mm; SFWP / Refiner PosQ native). */
typedef struct {
    int64_t x_q10;
    int64_t y_q10;
    int64_t z_q10;
} mcu_geo_ecef_q10_t;

/* Local North-East-Down displacement vector in metres (float32). */
typedef struct {
    float north_m;
    float east_m;
    float down_m;
} mcu_geo_ned_t;

/* Row-major 3x3 rotation matrix: rows 0, 1, 2 are North, East, Down unit vectors in ECEF. */
typedef struct {
    float m[9];
} mcu_geo_mat3_t;

/* Rigid frame transform from one local NED origin to another: p_to = rot * p_from + trans_m. */
typedef struct {
    mcu_geo_mat3_t rot;
    mcu_geo_ned_t trans_m;
} mcu_geo_ned_transform_t;

/* Fixed-point geodetic validation, antimeridian-safe deltas, and zero-double degree conversions. */
bool mcu_geo_lla_e7_valid(int32_t lat_e7, int32_t lon_e7);
bool mcu_geo_lla_e8_valid(int64_t lat_e8, int64_t lon_e8);
int32_t mcu_geo_dlon_e7(int32_t lon_e7, int32_t origin_lon_e7);
int64_t mcu_geo_dlon_e8(int64_t lon_e8, int64_t origin_lon_e8);
float mcu_geo_e7_to_deg(int32_t deg_e7);
float mcu_geo_e8_to_deg(int64_t deg_e8);
int32_t mcu_geo_deg_to_e7(float deg);
float mcu_geo_wrap_lon_180(float lon_deg);
float mcu_geo_wrap_bearing_360(float deg);

/* Coarse ECEF shell check (~6,250 km to ~6,600 km radius). Each signed axis is rounded
 * down to a multiple of 1,024 m by arithmetic shift before the squared-radius test. */
bool mcu_geo_wgs84_is_ecef_q10(const mcu_geo_ecef_q10_t *p);

/* Integer Q36 trigonometry + float32 Bowring WGS84 geodetic <-> ECEF (zero double, zero 64-bit
 * division, <= 10 mm global accuracy for e7 and <= 3 mm for e8). */
void mcu_geo_wgs84_lla_e7_to_ecef_q10(const mcu_geo_lla_e7_t *lla, mcu_geo_ecef_q10_t *out);
void mcu_geo_wgs84_lla_e8_to_ecef_q10(const mcu_geo_lla_e8_t *lla, mcu_geo_ecef_q10_t *out);
bool mcu_geo_wgs84_ecef_q10_to_lla_e7(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e7_t *out);
bool mcu_geo_wgs84_ecef_q10_to_lla_e8(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e8_t *out);
void mcu_geo_wgs84_lla_e7_to_ecef_mm(const mcu_geo_lla_e7_t *lla, mcu_geo_ecef_mm_t *out);
void mcu_geo_wgs84_lla_e8_to_ecef_mm(const mcu_geo_lla_e8_t *lla, mcu_geo_ecef_mm_t *out);
bool mcu_geo_wgs84_ecef_mm_to_lla_e7(const mcu_geo_ecef_mm_t *p, mcu_geo_lla_e7_t *out);

/* Same millimetre height as the e7/e8 inverse, skipping the final latitude/longitude
 * refinement and conversion. Outside the ECEF shell, write zero and return false. */
bool mcu_geo_wgs84_ecef_q10_to_hae_mm(const mcu_geo_ecef_q10_t *p, int32_t *out);

/* Closed-form Bowring R_ned_from_ecef (<= 0.07 arcsec) and local Down unit vector in ECEF axes.
 * Return identity / (0, 0, 1) when outside the ECEF shell. */
void mcu_geo_wgs84_rot_ned_from_ecef_q10(const mcu_geo_ecef_q10_t *anchor, mcu_geo_mat3_t *out);
void mcu_geo_wgs84_down_ecef_q10(const mcu_geo_ecef_q10_t *p, float out_xyz[3]);

/* Local NED displacement and offset in ECEF Q10 or direct fixed-point LLA e8 coordinates.
 * An offset that is not finite, or is 2e9 m or longer, gives a point far outside the ECEF shell.  The
 * LLA form writes zero for any end point outside the shell. */
void mcu_geo_wgs84_ecef_q10_delta_ned_m(const mcu_geo_ecef_q10_t *origin,
                                        const mcu_geo_ecef_q10_t *p, mcu_geo_ned_t *out);
void mcu_geo_wgs84_ecef_q10_offset_ned_m(const mcu_geo_ecef_q10_t *origin,
                                         const mcu_geo_ned_t *ned, mcu_geo_ecef_q10_t *out);
void mcu_geo_wgs84_lla_e8_delta_ned_m(const mcu_geo_lla_e8_t *origin, const mcu_geo_lla_e8_t *p,
                                      mcu_geo_ned_t *out);
void mcu_geo_wgs84_lla_e8_offset_ned_m(const mcu_geo_lla_e8_t *origin, const mcu_geo_ned_t *ned,
                                       mcu_geo_lla_e8_t *out);

/* Rigid local NED frame transform from `from_origin` to `to_origin` via ECEF. */
void mcu_geo_wgs84_ned_transform(const mcu_geo_lla_e7_t *from_origin,
                                 const mcu_geo_lla_e7_t *to_origin,
                                 mcu_geo_ned_transform_t *out);

/* WGS84 meridional (rm_out) and prime-vertical (rn_out) radii of curvature in metres.  The latitude
 * is clamped to [-90, 90]; NaN gives NaN. */
void mcu_geo_wgs84_radii_m(float lat_deg, float *rm_out, float *rn_out);

/* Local second-order height correction for NED offsets in metres. Add this term to
 * origin HAE minus Down. The nominal approximation uses the mean Earth radius. */
float mcu_geo_wgs84_tangent_correction_m(float north_m, float east_m);

/* Upper bound on the second-order term at the WGS84 surface for a rectangle of local
 * offsets. Supply finite absolute component maxima in metres. This bounds curvature
 * only, excluding higher-order terms, datum uncertainty and coordinate quantisation. */
float mcu_geo_wgs84_tangent_bound_m(float max_abs_north_m, float max_abs_east_m);

/* WGS84 Somigliana normal gravity with free-air altitude correction (m/s^2). */
float mcu_geo_wgs84_gravity_mps2(float lat_deg, float hae_m);

/* Great-circle / ellipsoidal normal-section interpolation between ECEF Q10 points at fraction
 * num / den with linearly interpolated HAE (falls back to linear lerp if non-ECEF). */
void mcu_geo_wgs84_great_circle_interp_q10(const mcu_geo_ecef_q10_t *p0,
                                           const mcu_geo_ecef_q10_t *p1, int32_t hae0_mm,
                                           int32_t hae1_mm, int64_t num, int64_t den,
                                           mcu_geo_ecef_q10_t *out);

/* WGS84 surface distance (metres; Andoyer-Lambert beyond 50 km) and initial geodesic bearing in
 * [0, 360) deg (`bearing_deg_out` may be NULL).  The bearing is within 0.0005 deg from 1 km to
 * 10,000 km and 0.02 deg to 18,000 km, but only a rough direction within 200 km of the antipode.
 * At a pole, bearings here and in the function below count from the lon1 meridian. */
float mcu_geo_wgs84_distance_bearing_e7(int32_t lat1_e7, int32_t lon1_e7, int32_t lat2_e7,
                                        int32_t lon2_e7, float *bearing_deg_out);

/* Move from (lat1_e7, lon1_e7) along initial bearing (deg) by `distance_m` on WGS84.  Return the
 * start point for a non-finite input or a distance beyond 1e9 m (25 laps of the Earth). */
void mcu_geo_wgs84_destination_e7(int32_t lat1_e7, int32_t lon1_e7, float bearing_deg,
                                  float distance_m, int32_t *lat2_e7_out, int32_t *lon2_e7_out);

/* ---- ISA atmosphere, barometric altitude & compressible airspeed ------------------------- */
/* @implements REQ-ISA-HLR-001, REQ-ISA-HLR-002 */

#define MCU_GEO_ISA_PRESSURE_PA       101325.0f
#define MCU_GEO_ISA_TEMP_K            288.15f
#define MCU_GEO_ISA_LAPSE_K_PER_M     0.0065f
#define MCU_GEO_ISA_TROPOPAUSE_M      11000.0f
#define MCU_GEO_ISA_TROPOPAUSE_K      216.65f
#define MCU_GEO_ISA_TROPOPAUSE_PA     22632.04f
#define MCU_GEO_ISA_R_AIR             287.05287f
#define MCU_GEO_ISA_GAMMA_AIR         1.4f
#define MCU_GEO_ISA_DENSITY_KG_M3     1.22500002f
#define MCU_GEO_ISA_MIN_STATIC_PA     10000.0f
#define MCU_GEO_ISA_MAX_STATIC_PA     120000.0f
#define MCU_GEO_ISA_MIN_STATIC_TEMP_K 180.0f
#define MCU_GEO_ISA_MAX_STATIC_TEMP_K 350.0f

/* ISA standard atmosphere (troposphere <= 11 km and lower stratosphere > 11 km), zero powf/libm.
 * Altitudes are geopotential metres.  Pressure and density ratio stay finite and above zero for
 * every input: they keep their 500 km value above that, and NaN and infinities mean sea level. */
float mcu_geo_isa_temperature_k(float alt_m);
float mcu_geo_isa_pressure_pa(float alt_m);
float mcu_geo_isa_density_ratio(float alt_m);

/* @implements REQ-ISA-HLR-003 */
/* Three-layer US Standard Atmosphere 1976. Altitudes are geometric metres.
 * This profile is separate from the two-layer ISA functions above. It uses the
 * same gas constant, so pressure is up to 3.4 ppm below the 1976 tables. */
#define MCU_GEO_ISA76_MIN_ALT_M      (-2000.0f)
#define MCU_GEO_ISA76_MAX_ALT_M      32000.0f
#define MCU_GEO_ISA76_EARTH_R_M      6356766.0f
#define MCU_GEO_ISA76_STRAT_M        20000.0f
#define MCU_GEO_ISA76_TROP_PA        22632.04f
#define MCU_GEO_ISA76_STRAT_PA       5474.8774f
#define MCU_GEO_ISA76_GAMMA_R        401.87402f

typedef struct {
    float temperature_k;
    float pressure_pa;
    float density_kg_m3;
    float speed_of_sound_mps;
} mcu_geo_isa_state_t;

typedef struct {
    float temperature_offset_k;
    float pressure_offset_pa;
} mcu_geo_isa_offsets_t;

/* Clamp altitude to [-2000, 32000] m, temperature offset to +/-50 K and
 * adjusted sea-level pressure to [50000, 120000] Pa. NULL offsets select the
 * standard day. Each nonfinite input defaults to zero. All outputs required. */
void mcu_geo_isa76_at(float geometric_alt_m, const mcu_geo_isa_offsets_t *offsets,
                      mcu_geo_isa_state_t *out);

/* Componentwise enclosures over a closed interval in either order, with margins
 * of 2 ppm for temperature and sound speed and 5 ppm for pressure and density.
 * Nonfinite endpoints are individually replaced by zero. Use distinct output
 * objects. */
void mcu_geo_isa76_bounds(float alt_lo_m, float alt_hi_m, const mcu_geo_isa_offsets_t *offsets,
                          mcu_geo_isa_state_t *minimum, mcu_geo_isa_state_t *maximum);

/* Natural log density derivatives in 1/m and 1/m^2. At a layer boundary use
 * the lower layer. Outside the domain or for nonfinite altitude return zeros. */
void mcu_geo_isa76_density_gradient(float geometric_alt_m, float temperature_offset_k,
                                    float *dln_rho_dh, float *d2ln_rho_dh2);

/* Enclose d(ln rho)/dh including both sides of transitions and clamped tails.
 * Either nonfinite endpoint selects the whole domain including the tails. */
void mcu_geo_isa76_gradient_bounds(float alt_lo_m, float alt_hi_m, float temperature_offset_k,
                                   float *minimum, float *maximum);

/* ISA troposphere barometric altitude (m) for `static_pa` referenced to datum `ref_pa`
 * (< 3 mm worst-case error over 15..125 kPa, zero powf/double), and QNH height offset. */
float mcu_geo_isa_pressure_to_alt_m(float static_pa, float ref_pa);
float mcu_geo_isa_qnh_offset_m(float qnh_pa);

/* Dry-air ideal gas density (kg/m^3), falling back to ISA sea-level density on invalid input. */
float mcu_geo_air_density_kg_m3(float static_pressure_pa, float static_temp_k);

/* (1 + u)^(2/7) - 1 for u >= 0 without powf/logf or double precision, within 5 ulp up to u = 64
 * and 6 ppm above.  Returns 0 for negative, subnormal and non-finite u. */
float mcu_geo_pow_two_sevenths_m1(float u);

/* Compressible subsonic Saint-Venant TAS/IAS (m/s), propagated variance ((m/s)^2), EAS<->TAS,
 * and dry-air speed of sound (m/s).
 * The propagated variance is between 1e-4 and 1000. It is 1000, the least confident value, if the
 * differential-pressure variance is NaN or infinite. One below 0.25 Pa^2, such as 0, counts as
 * 0.25 Pa^2. The static pressure and temperature variances are optional: values that are not
 * positive and finite count as 0. */
float mcu_geo_airspeed_tas_mps(float diff_pressure_pa, float static_pressure_pa,
                               float static_temp_k);
float mcu_geo_airspeed_ias_mps(float diff_pressure_pa);
float mcu_geo_airspeed_variance_mps2(float airspeed_mps, float diff_pressure_var_pa2,
                                     float static_pressure_pa, float static_pressure_var_pa2,
                                     float static_temp_k, float static_temp_var_k2);
float mcu_geo_eas_to_tas_mps(float eas_mps, float air_density_kg_m3);
float mcu_geo_tas_to_eas_mps(float tas_mps, float air_density_kg_m3);
float mcu_geo_speed_of_sound_mps(float static_temp_k);

/* ---- Pure-integer GNSS / UTC / TAI / GPS-week / civil-date & WMM decimal-year time ------- */
/* @implements REQ-TIME-HLR-001 */

#define MCU_GEO_GNSS_TIME_NONE 0U
#define MCU_GEO_GNSS_TIME_TAI  1U
#define MCU_GEO_GNSS_TIME_UTC  2U
#define MCU_GEO_GNSS_TIME_GPS  3U

/* Proleptic Gregorian civil date <-> days since 1970-01-01, for every int32 year and day number
 * (pure 32-bit division). */
int64_t mcu_geo_days_from_civil(int32_t year, uint32_t month, uint32_t day);
void mcu_geo_civil_from_days(int32_t days, int32_t *year_out, uint32_t *month_out,
                             uint32_t *day_out);

/* UBX/DroneCAN civil UTC and GPS week/iTOW/fTOW -> microseconds since 1970-01-01T00:00:00Z.
 * Return 0 for a date or time that does not exist, such as 31 April, and for GPS week 0, iTOW 0. */
uint64_t mcu_geo_civil_to_utc_us(uint16_t year, uint8_t month, uint8_t day, uint8_t hour,
                                 uint8_t min, uint8_t sec, int32_t nano);
uint64_t mcu_geo_gps_to_gps_epoch_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns);
uint64_t mcu_geo_gps_to_utc_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns,
                               int8_t gps_utc_leap_s);

/* Convert UBX GPS-UTC leap seconds (e.g. 18) to DroneCAN Fix2 since-1972 convention (e.g. 27). */
uint8_t mcu_geo_ubx_leap_to_dronecan(int8_t gps_utc_leap_s, bool valid);

/* Normalize DroneCAN gnss_time_us (TAI/UTC/GPS + since-1972 leap seconds) to UTC microseconds.
 * Returns false, leaving the output alone, without a usable time, standard or leap-second count. */
bool mcu_geo_gnss_to_utc_us(uint64_t gnss_time_us, uint8_t time_standard, uint8_t num_leap_seconds,
                            uint64_t *utc_us_out);

/* Convert Unix UTC microseconds to decimal year clamped to WMM2025 [2025.0, 2030.0]
 * (returns MCU_GEO_WMM2025_FALLBACK_YEAR when utc_us == 0; zero 64-bit division). */
float mcu_geo_wmm2025_utc_us_to_decimal_year(uint64_t utc_us);

#ifdef __cplusplus
}
#endif

#endif /* MCU_GEO_H */
