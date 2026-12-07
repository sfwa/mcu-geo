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

/* Set to 1 to force the portable bit-loop trailing-zero counter instead of __builtin_ctz
 * (automatically selected on ARMv6-M / Cortex-M0+ or non-GCC/Clang compilers). */
#ifndef MCU_GEO_NO_BUILTIN_CTZ
#define MCU_GEO_NO_BUILTIN_CTZ 0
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

/* ---- Compressed WGS84 HAE terrain elevation tiles (MGT1 format) -------------------------- */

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

#ifdef __cplusplus
}
#endif

#endif /* MCU_GEO_H */
