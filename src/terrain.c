/*
 * Random-access compressed WGS84 HAE terrain elevation decoder (MGT1 format) for sfwa/mcu-geo.
 * MIT licence.
 *
 * Format overview:
 *   - 12-word (48-byte) little-endian uint32_t header (magic "MGT1", exact degE7 bounds, grid
 *     dimensions, block size B in [1, 30], checkpoint stride, Rice parameters, flags, tile
 *     min/max, quantization step in mm, bitstream word count, optional DCT step in mm, source/
 *     geoid/version provenance word, and IEEE 802.3 CRC-32 over words 0..10 + payload).
 *   - Checkpoint table: uint32_t chk_off[nt_r * sub_count] giving absolute bit offsets into bits[].
 *   - Bitstream: uint32_t bits[bit_words] ending with a zero guard word.
 *   - Standalone tile (!HAS_BASE, e.g. 300 m area-max TAWS tile or standalone 30 m tile):
 *       1. dc_diff    : signed Rice(k_dc) delta from previous block DC (reset to 0 at checkpoints).
 *       2. bmax_delta : [if HAS_BMAX] unsigned Rice(k_max) (block_max_q - dc_q) for O(1) TAWS max.
 *       3. ac_bits    : unsigned Rice(k_ac) payload length in bits (0 => CONST block == dc).
 *   - Pyramid residual tile (HAS_BASE, e.g. 30 m residual over 300 m TAWS base tile):
 *       1. bmax_diff  : [if HAS_BMAX] signed Rice(k_dc) delta of block max (reset at checkpoints).
 *       2. ac_bits    : unsigned Rice(k_ac) payload length in bits (0 => SKIP == base_pred).
 *   - Payload [if ac_bits > 0], 2-bit mode:
 *       mode 0 (DPCM_MED)   : 1-bit enc (0=SPARSE, 1=RICE+4-bit k) with JPEG-LS MED predictor.
 *       mode 1 (DPCM_SLOPE) : 1-bit enc (0=SPARSE, 1=RICE+4-bit k) with 6-neighbor slope predictor.
 *       mode 2 (SPARSE_FIX) : [HAS_BASE] sparse (slot, dq) half-step fixes over base_pred.
 *       mode 3 (DCT_GUARD)  : [q_dct_mm > 0, B in {15, 30}] 1-bit has_outliers (+ urice(8) dct_bits
 *                             if 1) + sparse anti-diagonal 2D DCT-II coeffs + sparse half-step
 *                             guard fixes.
 *
 * Zero heap allocation, zero static RAM, zero libm/libc calls, naturally 4-byte-aligned loads
 * (safe under Cortex-M7 CCR.UNALIGN_TRP=1), and small rolling-row stack buffers.
 */
#include "mcu_geo_internal.h"

#define MCU_GEO_DEG360_E7      3600000000U
#define MCU_GEO_DEG180_E7      1800000000U
#define MCU_GEO_DEG90_E7       900000000
#define MCU_GEO_MAX_K          13U
#define MCU_GEO_MAX_URICE      0x001fffffU
#define MCU_GEO_INV_SQRT2      0.707106769f
#define MCU_GEO_INV_16384      6.103515625e-5f /* exact 2^-14 */
#define MCU_GEO_BASE_PATCH_MAX 8U
#define MCU_GEO_WIN_META_WORDS 6U /* {base_w, valid_w, cap_w, chk_idx, chk_val, chk_valid} */

/* @implements REQ-TER-LLR-001 */
static uint32_t terrain_crc32_update(uint32_t crc, const uint8_t *data, size_t len)
{
    /* 16-entry nibble table for IEEE 802.3 CRC-32 (polynomial 0xEDB88320): 64 B ROM, 0 B RAM. */
    static const uint32_t terrain_crc32_tab[16] = {
        0x00000000U, 0x1db71064U, 0x3b6e20c8U, 0x26d930acU,
        0x76dc4190U, 0x6b6b51f4U, 0x4db26158U, 0x5005713cU,
        0xedb88320U, 0xf00f9344U, 0xd6d6a3e8U, 0xcb61b38cU,
        0x9b64c2b0U, 0x86d3d2d4U, 0xa00ae278U, 0xbdbdf21cU,
    };
    uint32_t c = crc;
    for (size_t i = 0U; i < len; ++i) {
        c ^= (uint32_t)data[i];
        c = (c >> 4U) ^ terrain_crc32_tab[c & 0x0fU];
        c = (c >> 4U) ^ terrain_crc32_tab[c & 0x0fU];
    }
    return c;
}

#define MCU_GEO_MODE_DPCM_MED   0U
#define MCU_GEO_MODE_DPCM_SLOPE 1U
#define MCU_GEO_MODE_SPARSE_FIX 2U
#define MCU_GEO_MODE_DCT_GUARD  3U

/* @implements REQ-TER-LLR-002 */
static uint32_t terrain_gcd(uint32_t a, uint32_t b)
{
    uint32_t x = a;
    uint32_t y = b;
    while (y != 0U) {
        uint32_t t = x % y;
        x = y;
        y = t;
    }
    return x;
}

/* Map any int32_t longitude in 1e-7 deg ([-214.748, +214.748] deg) into [0, 3600000000). */
/* @implements REQ-TER-LLR-006 */
static inline uint32_t terrain_norm_lon_e7(int32_t lon_e7)
{
    return (lon_e7 >= 0) ? (uint32_t)lon_e7 : ((uint32_t)lon_e7 + MCU_GEO_DEG360_E7);
}

/* Exact floor(delta * num / den) clamped to [0, limit - 1] with zero 64-bit division calls. */
/* @implements REQ-TER-LLR-006 */
static uint32_t terrain_scale_index(uint32_t delta, uint32_t num, uint32_t den, uint32_t limit)
{
    uint32_t res;
    if (delta == 0U) {
        res = 0U;
    } else {
        uint64_t prod = (uint64_t)delta * (uint64_t)num;
        uint32_t q;
        if (prod <= 0xffffffffULL) {
            q = (uint32_t)prod / den;
        } else {
            /* Exact 16-bit restoring division (quotient < limit <= 65535); avoids __aeabi_uldivmod. */
            q = 0U;
            for (unsigned sh = 16U; sh > 0U; --sh) {
                unsigned bit = sh - 1U;
                uint64_t sub = (uint64_t)den << bit;
                if (prod >= sub) {
                    prod -= sub;
                    q |= ((uint32_t)1U) << bit;
                }
            }
        }
        res = (q >= limit) ? (limit - 1U) : q;
    }
    return res;
}

/* Reject NaN / Inf and convert float32 degrees to 1e-7 deg without losing precision on
 * longitudes already in [-180, 180). */
/* @implements REQ-TER-LLR-006 */
static bool terrain_float_to_e7(float lat_deg, float lon_deg, int32_t *lat_e7, int32_t *lon_e7)
{
    bool ok;
    if ((!mcu_geo_isfinite(lat_deg)) || (!mcu_geo_isfinite(lon_deg))) {
        ok = false;
    } else if ((lat_deg < -90.0f) || (lat_deg > 90.0f)) {
        ok = false;
    } else {
        float lon = lon_deg;
        if ((lon < -180.0f) || (lon >= 180.0f)) {
            lon = mcu_geo_wrap_lon_360(lon);
            if (lon >= 180.0f) {
                lon -= 360.0f;
            }
        }
        /* Split integer degrees so the fractional part retains full 24-bit float32 precision. */
        int32_t la_w = (int32_t)lat_deg;
        float la_s = (lat_deg - (float)la_w) * 1e7f;
        float la_rnd = la_s + ((la_s >= 0.0f) ? 0.5f : -0.5f);
        int32_t la_f = (int32_t)la_rnd;
        *lat_e7 = (la_w * 10000000) + la_f;

        int32_t lo_w = (int32_t)lon;
        float lo_s = (lon - (float)lo_w) * 1e7f;
        float lo_rnd = lo_s + ((lo_s >= 0.0f) ? 0.5f : -0.5f);
        int32_t lo_f = (int32_t)lo_rnd;
        *lon_e7 = (lo_w * 10000000) + lo_f;
        ok = true;
    }
    return ok;
}

/* Map (lat_e7, lon_e7) to grid cell (r, c), returning false if outside the tile footprint. */
/* @implements REQ-TER-LLR-006 */
static bool terrain_locate_cell(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                                unsigned *r_out, unsigned *c_out)
{
    if ((lat_e7 < tile->lat_south_e7) || (lat_e7 > tile->lat_north_e7)) {
        return false;
    }
    uint32_t u_lon = terrain_norm_lon_e7(lon_e7);
    uint32_t dlon = (u_lon >= tile->lon_west_u)
                        ? (u_lon - tile->lon_west_u)
                        : ((MCU_GEO_DEG360_E7 - tile->lon_west_u) + u_lon);
    if (dlon > tile->span_e7) {
        return false;
    }
    int32_t dlat_i = tile->lat_north_e7 - lat_e7;
    uint32_t dlat_n = (uint32_t)dlat_i;
    uint32_t r = (dlat_n >= tile->span_e7)
                     ? ((uint32_t)tile->rows - 1U)
                     : terrain_scale_index(dlat_n, tile->row_num, tile->row_den, tile->rows);
    uint32_t c = (dlon >= tile->span_e7)
                     ? ((uint32_t)tile->cols - 1U)
                     : terrain_scale_index(dlon, tile->col_num, tile->col_den, tile->cols);
    *r_out = (unsigned)r;
    *c_out = (unsigned)c;
    return true;
}

/* JPEG-LS / LOCO-I Median Edge Detector (MED) causal predictor. */
/* @implements REQ-TER-LLR-007 */
static inline int32_t terrain_med(int32_t w, int32_t n, int32_t nw)
{
    int32_t mn = (w < n) ? w : n;
    int32_t mx = (w < n) ? n : w;
    int32_t res;
    if (nw >= mx) {
        res = mn;
    } else if (nw <= mn) {
        res = mx;
    } else {
        res = (w + n) - nw;
    }
    return res;
}

/* Symmetric round-to-nearest division by 4 (matches encoder slope predictor). */
/* @implements REQ-TER-LLR-007 */
static inline int32_t terrain_round_div4(int32_t num)
{
    int32_t res;
    if (num >= 0) {
        uint32_t u = ((uint32_t)num + 2U) >> 2U;
        res = (int32_t)u;
    } else {
        int32_t neg_num = -num;
        uint32_t u = ((uint32_t)neg_num + 2U) >> 2U;
        res = -(int32_t)u;
    }
    return res;
}

/* 6-neighbor causal slope predictor W + round((2*N - NW - NN - WW + NE) / 4). */
/* @implements REQ-TER-LLR-007 */
static inline int32_t terrain_slope_pred(const int16_t *r_p2, const int16_t *r_p1,
                                         const int16_t *r_cur, unsigned y, unsigned x, unsigned b)
{
    if (y == 0U) {
        return (x == 1U) ? (int32_t)r_cur[0]
                         : ((2 * (int32_t)r_cur[x - 1U]) - (int32_t)r_cur[x - 2U]);
    }
    if (x == 0U) {
        return (y == 1U) ? (int32_t)r_p1[0] : ((2 * (int32_t)r_p1[0]) - (int32_t)r_p2[0]);
    }
    int32_t w = r_cur[x - 1U];
    int32_t n = r_p1[x];
    int32_t nw = r_p1[x - 1U];
    int32_t nn = (y >= 2U) ? (int32_t)r_p2[x] : ((n + nw) - w);
    int32_t ww;
    int32_t ne;
    if ((x >= 2U) && ((x + 1U) < b)) {
        ww = r_cur[x - 2U];
        ne = r_p1[x + 1U];
    } else if ((x == 1U) && ((x + 1U) < b)) {
        ne = r_p1[x + 1U];
        ww = w - (ne - n);
    } else if (x >= 2U) {
        ww = r_cur[x - 2U];
        ne = n + (w - ww);
    } else {
        return (w + n) - nw;
    }
    return w + terrain_round_div4((((((2 * n) - nw) - nn) - ww) + ne));
}

/* Compute causal DPCM prediction at (y, x) for either MED or Slope mode. */
/* @implements REQ-TER-LLR-007 */
static inline int32_t terrain_dpcm_pred(const int16_t *r_p2, const int16_t *r_p1,
                                        const int16_t *r_cur, unsigned y, unsigned x, unsigned b,
                                        bool is_slope)
{
    int32_t res;
    if ((y == 0U) && (x == 0U)) {
        res = 0;
    } else if (is_slope) {
        res = terrain_slope_pred(r_p2, r_p1, r_cur, y, x, b);
    } else if (y == 0U) {
        res = (int32_t)r_cur[x - 1U];
    } else if (x == 0U) {
        res = (int32_t)r_p1[0];
    } else {
        res = terrain_med(r_cur[x - 1U], r_p1[x], r_p1[x - 1U]);
    }
    return res;
}

/* Fill cvec[0..n-1] with orthonormal-scaled DCT-II cosines T_k(idx) via Chebyshev recurrence. */
/* @implements REQ-TER-LLR-007 */
static void terrain_fill_cos_n(unsigned b, unsigned idx, unsigned n, float *cvec)
{
    /* First half of cos(pi * (i + 0.5) / B) for B=15 and B=30 (second half is antisymmetric). */
    static const float terrain_cos1_15[7] = {
        0.994521916f, 0.95105654f,  0.866025388f, 0.74314481f,
        0.587785244f, 0.406736642f, 0.207911685f,
    };
    static const float terrain_cos1_30[15] = {
        0.99862951f,  0.987688363f, 0.965925813f, 0.933580399f, 0.891006529f,
        0.838670552f, 0.777145982f, 0.707106769f, 0.629320383f, 0.544639051f,
        0.453990489f, 0.35836795f,  0.258819044f, 0.156434461f, 0.0523359552f,
    };
    float c1;
    if (b == 30U) {
        c1 = (idx < 15U) ? terrain_cos1_30[idx] : (-terrain_cos1_30[29U - idx]);
    } else {
        if (idx < 7U) {
            c1 = terrain_cos1_15[idx];
        } else if (idx == 7U) {
            c1 = 0.0f;
        } else {
            c1 = -terrain_cos1_15[14U - idx];
        }
    }
    cvec[0] = MCU_GEO_INV_SQRT2;
    if (n > 1U) {
        float two_c1 = 2.0f * c1;
        float prev = 1.0f;
        float cur = c1;
        cvec[1] = c1;
        for (unsigned k = 2U; k < n; ++k) {
            float next = (two_c1 * cur) - prev;
            prev = cur;
            cur = next;
            cvec[k] = cur;
        }
    }
}

/* Read one checkpoint word (direct pointer or 1-entry cached windowed storage read). */
/* @implements REQ-TER-LLR-008 */
static inline bool terrain_read_chk(const mcu_geo_terrain_t *tile, size_t idx, uint32_t *off_out)
{
    if (tile->read_fn == NULL) {
        *off_out = tile->chk_off[idx];
        return true;
    }
    uint32_t *meta = tile->win_buf;
    if ((meta[5] != 0U) && (meta[3] == (uint32_t)idx)) {
        *off_out = meta[4];
        return true;
    }
    uint32_t val = 0U;
    size_t byte_off = ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U) + (idx * 4U);
    if (!tile->read_fn(tile->read_ctx, byte_off, &val, 4U)) {
        return false;
    }
    meta[3] = (uint32_t)idx;
    meta[4] = val;
    meta[5] = 1U;
    *off_out = val;
    return true;
}

/* Sliding-window bitstream peek for windowed storage handles (tile->read_fn != NULL). */
/* @implements REQ-TER-LLR-008 */
static bool terrain_win_peek25(const mcu_geo_terrain_t *tile, uint32_t bit_pos, uint32_t *w_out)
{
    if (bit_pos >= tile->max_bits) {
        return false;
    }
    uint32_t *meta = tile->win_buf;
    uint32_t *data = &meta[MCU_GEO_WIN_META_WORDS];
    uint32_t w = bit_pos >> 5U;
    uint32_t base_w = meta[0];
    uint32_t valid_w = meta[1];
    if ((valid_w < 2U) || (w < base_w) || ((w - base_w) >= (valid_w - 1U))) {
        uint32_t cap_w = meta[2];
        uint32_t avail_w = tile->bit_words - w;
        uint32_t load_w = (avail_w < cap_w) ? avail_w : cap_w;
        size_t byte_off = (size_t)tile->bits_byte_off + ((size_t)w * 4U);
        if ((load_w < 2U) || (!tile->read_fn(tile->read_ctx, byte_off, data, (size_t)load_w * 4U))) {
            meta[1] = 0U;
            return false;
        }
        base_w = w;
        meta[0] = base_w;
        meta[1] = load_w;
    }
    *w_out = mcu_geo_peek25(data, bit_pos - (base_w << 5U));
    return true;
}

/* Peek >= 25 LSB-first bits at `bit_pos` from either memory-mapped or windowed storage. */
/* @implements REQ-TER-LLR-008 */
static inline bool terrain_peek25(const mcu_geo_terrain_t *tile, uint32_t bit_pos, uint32_t *w_out)
{
    bool ok;
    if (tile->read_fn == NULL) {
        *w_out = mcu_geo_peek25(tile->bits, bit_pos);
        ok = true;
    } else {
        ok = terrain_win_peek25(tile, bit_pos, w_out);
    }
    return ok;
}

/* Bounds-checked single-peek unsigned Golomb-Rice reader (0 <= k <= 13). */
/* @implements REQ-TER-LLR-009 */
static bool terrain_read_urice(const mcu_geo_terrain_t *tile, uint32_t *pos, uint32_t limit,
                               unsigned k, uint32_t *val_out)
{
#if MCU_GEO_USE_UNALIGNED_LE
    const unsigned avail = 25U;
    const uint32_t valid_mask = 0x01ffffffU;
#else
    const unsigned avail = 32U;
    const uint32_t valid_mask = 0xffffffffU;
#endif
    uint32_t p = *pos;
    uint32_t qv = 0U;
    for (;;) {
        if (p >= limit) {
            return false;
        }
        uint32_t w;
        if (!terrain_peek25(tile, p, &w)) {
            return false;
        }
        uint32_t inv = (~w) & valid_mask;
        if (inv != 0U) {
            unsigned z = mcu_geo_ctz32(inv);
            qv += z;
            uint32_t total = z + 1U + k;
            if ((total > (limit - p)) || (qv > (MCU_GEO_MAX_URICE >> k))) {
                return false;
            }
            if (k == 0U) {
                *pos = p + z + 1U;
                *val_out = qv;
                return true;
            }
            if (total <= avail) {
                uint32_t rem = (w >> (z + 1U)) & ((((uint32_t)1U) << k) - 1U);
                *pos = p + total;
                *val_out = (qv << k) | rem;
                return true;
            }
            p += z + 1U;
            uint32_t w2;
            if (!terrain_peek25(tile, p, &w2)) {
                return false;
            }
            uint32_t rem = w2 & ((((uint32_t)1U) << k) - 1U);
            *pos = p + k;
            *val_out = (qv << k) | rem;
            return true;
        }
        if ((avail >= (limit - p)) || (qv > (MCU_GEO_MAX_URICE >> k))) {
            return false;
        }
        qv += avail;
        p += avail;
    }
}

/* Bounds-checked signed zigzag Golomb-Rice reader (0 <= k <= 13). */
/* @implements REQ-TER-LLR-009 */
static inline bool terrain_read_rice(const mcu_geo_terrain_t *tile, uint32_t *pos, uint32_t limit,
                                     unsigned k, int32_t *val_out)
{
    uint32_t u;
    bool ok = terrain_read_urice(tile, pos, limit, k, &u);
    if (ok) {
        *val_out = mcu_geo_unzigzag(u);
    }
    return ok;
}

/* Fast inline signed Rice(k) reader for inner pixel loops. */
/* @implements REQ-TER-LLR-009 */
static inline bool terrain_read_rice_fast(const mcu_geo_terrain_t *tile, uint32_t *pos,
                                          uint32_t limit, unsigned k, uint32_t rmask,
                                          int32_t *val_out)
{
#if MCU_GEO_USE_UNALIGNED_LE
    const unsigned avail = 25U;
    const uint32_t valid_mask = 0x01ffffffU;
#else
    const unsigned avail = 32U;
    const uint32_t valid_mask = 0xffffffffU;
#endif
    uint32_t p = *pos;
    if (p >= limit) {
        return false;
    }
    uint32_t w;
    if (!terrain_peek25(tile, p, &w)) {
        return false;
    }
    uint32_t inv = (~w) & valid_mask;
    if (inv != 0U) {
        unsigned z = mcu_geo_ctz32(inv);
        uint32_t total = z + 1U + k;
        if ((total <= avail) && (total <= (limit - p))) {
            uint32_t rem = (k != 0U) ? ((w >> (z + 1U)) & rmask) : 0U;
            *pos = p + total;
            *val_out = mcu_geo_unzigzag((((uint32_t)z) << k) | rem);
            return true;
        }
    }
    return terrain_read_rice(tile, pos, limit, k, val_out);
}

/* Read one (gap, signed residual) entry in SPARSE mode and advance *nz_slot (< slot_limit). */
/* @implements REQ-TER-LLR-009 */
static bool terrain_sparse_advance(const mcu_geo_terrain_t *tile, uint32_t *pos, uint32_t end_pos,
                                   unsigned slot_limit, unsigned *nz_slot, int32_t *err_out)
{
    uint32_t p = *pos;
    if (p >= end_pos) {
        *nz_slot = slot_limit;
        return true;
    }

#if MCU_GEO_USE_UNALIGNED_LE
    const unsigned avail = 25U;
#else
    const unsigned avail = 32U;
#endif
    uint32_t w;
    if (!terrain_peek25(tile, p, &w)) {
        return false;
    }
    unsigned gbits;
    unsigned step;
    if ((w & 1U) != 0U) {
        gbits = 1U;
        step = 1U;
    } else {
        if ((w & 0x00000fffU) == 0U) {
            return false;
        }
        unsigned gz = mcu_geo_ctz32(w);
        gbits = (2U * gz) + 1U;
        step = (((uint32_t)1U) << gz) | ((w >> (gz + 1U)) & ((((uint32_t)1U) << gz) - 1U));
    }
    if (((gbits + 2U) > (end_pos - p)) || (step >= (slot_limit - *nz_slot))) {
        return false;
    }
    p += gbits;

    uint32_t vw = w >> gbits;
    int32_t err;
    if ((vw & 1U) != 0U) {
        if ((vw & 2U) != 0U) {
            err = -1;
        } else {
            err = 1;
        }
        p += 2U;
    } else {
        unsigned rem_avail = avail - gbits;
        unsigned vz = (vw != 0U) ? mcu_geo_ctz32(vw) : 16U;
        if ((vz >= 12U) || (((2U * vz) + 2U) > rem_avail)) {
            if (!terrain_peek25(tile, p, &vw)) {
                return false;
            }
            if ((vw & 0x00000fffU) == 0U) {
                return false;
            }
            vz = mcu_geo_ctz32(vw);
        }
        unsigned vbits = (2U * vz) + 2U;
        if (vbits > (end_pos - p)) {
            return false;
        }
        uint32_t mag =
            (((uint32_t)1U) << vz) | ((vw >> (vz + 1U)) & ((((uint32_t)1U) << vz) - 1U));
        uint32_t neg = (vw >> ((2U * vz) + 1U)) & 1U;
        p += vbits;
        err = (neg != 0U) ? (-(int32_t)mag) : (int32_t)mag;
    }

    *pos = p;
    *nz_slot += step;
    *err_out = err;
    return true;
}

typedef struct {
    uint32_t pos;
    uint32_t ac_bits;
    int32_t dc;
    int32_t bmax_q;
} terrain_block_hdr_t;

/* Read one block header at *pos, updating running state (dc or bmax) and advancing *pos. */
/* @implements REQ-TER-LLR-010 */
static bool terrain_read_block_hdr(const mcu_geo_terrain_t *tile, uint32_t *pos, int32_t *run_io,
                                   terrain_block_hdr_t *hdr)
{
    int32_t dc = 0;
    int32_t bmax_q = 0;
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U) {
        int32_t d;
        if (!terrain_read_rice(tile, pos, tile->max_bits, tile->k_dc, &d)) {
            return false;
        }
        dc = *run_io + d;
        if ((dc < -32768) || (dc > 32767)) {
            return false;
        }
        *run_io = dc;

        bmax_q = dc;
        if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
            uint32_t bmax_d;
            if (!terrain_read_urice(tile, pos, tile->max_bits, tile->k_max, &bmax_d)) {
                return false;
            }
            if ((bmax_d > 65535U) || ((dc + (int32_t)bmax_d) > 32767)) {
                return false;
            }
            bmax_q = dc + (int32_t)bmax_d;
        }
    } else if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
        int32_t d;
        if (!terrain_read_rice(tile, pos, tile->max_bits, tile->k_dc, &d)) {
            return false;
        }
        bmax_q = *run_io + d;
        if ((bmax_q < -32768) || (bmax_q > 32767)) {
            return false;
        }
        *run_io = bmax_q;
    } else {
        /* Residual tile without HAS_BMAX: no per-block DC/bmax header field. */
    }

    uint32_t ac_bits;
    if (!terrain_read_urice(tile, pos, tile->max_bits, tile->k_ac, &ac_bits)) {
        return false;
    }
    if (ac_bits > (tile->max_bits - *pos)) {
        return false;
    }

    hdr->pos = *pos;
    hdr->ac_bits = ac_bits;
    hdr->dc = dc;
    hdr->bmax_q = bmax_q;
    return true;
}

/* Seek from the nearest checkpoint in block row tr to block (tr, tc) and parse its header. */
/* @implements REQ-TER-LLR-010 */
static bool terrain_seek_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                               terrain_block_hdr_t *hdr)
{
    unsigned sub = tc / tile->sub_stride;
    uint32_t pos;
    if ((!terrain_read_chk(tile, ((size_t)tr * tile->sub_count) + sub, &pos)) ||
        (pos >= tile->max_bits)) {
        return false;
    }
    int32_t run = 0;
    unsigned start_tc = sub * tile->sub_stride;
    for (unsigned t = start_tc; t < tc; ++t) {
        if (!terrain_read_block_hdr(tile, &pos, &run, hdr)) {
            return false;
        }
        pos += hdr->ac_bits;
    }
    return terrain_read_block_hdr(tile, &pos, &run, hdr);
}

/* Shared DPCM stream state (modes 0=DPCM_MED and 1=DPCM_SLOPE, SPARSE or RICE). */
typedef struct {
    const mcu_geo_terrain_t *tile;
    uint32_t pos;
    uint32_t end_pos;
    unsigned k;
    uint32_t rmask;
    unsigned slot_limit;
    unsigned slot;
    unsigned nz_slot;
    int32_t nz_err;
    bool is_rice;
    bool is_slope;
    bool has_base;
} terrain_dpcm_st_t;

/* @implements REQ-TER-LLR-011 */
static bool terrain_dpcm_init(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                              unsigned mode, terrain_dpcm_st_t *st)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;
    uint32_t pos = hdr->pos + 2U;
    uint32_t end_pos = hdr->pos + hdr->ac_bits;
    if (pos >= end_pos) {
        return false;
    }
    uint32_t w;
    if (!terrain_peek25(tile, pos, &w)) {
        return false;
    }
    bool is_rice = (w & 1U) != 0U;
    pos += 1U;

    st->tile = tile;
    st->end_pos = end_pos;
    st->k = 0U;
    st->rmask = 0U;
    st->slot_limit = has_base ? (total + 1U) : total;
    st->slot = 1U;
    st->nz_slot = 0U;
    st->nz_err = 0;
    st->is_rice = is_rice;
    st->is_slope = (mode == MCU_GEO_MODE_DPCM_SLOPE);
    st->has_base = has_base;

    if (is_rice) {
        if ((end_pos - pos) < 4U) {
            return false;
        }
        uint32_t kw;
        if (!terrain_peek25(tile, pos, &kw)) {
            return false;
        }
        unsigned k = (unsigned)(kw & 0x0fU);
        pos += 4U;
        if (k > MCU_GEO_MAX_K) {
            return false;
        }
        st->k = k;
        st->rmask = (((uint32_t)1U) << k) - 1U;
    } else if (!terrain_sparse_advance(tile, &pos, end_pos, st->slot_limit, &st->nz_slot,
                                       &st->nz_err)) {
        return false;
    } else {
        /* Initial sparse entry loaded. */
    }
    st->pos = pos;
    return true;
}

/* @implements REQ-TER-LLR-011 */
static inline bool terrain_dpcm_next_err(terrain_dpcm_st_t *st, int32_t *err_out)
{
    int32_t err = 0;
    if (st->is_rice) {
        if (!terrain_read_rice_fast(st->tile, &st->pos, st->end_pos, st->k, st->rmask, &err)) {
            return false;
        }
    } else if (st->slot == st->nz_slot) {
        err = st->nz_err;
        if (!terrain_sparse_advance(st->tile, &st->pos, st->end_pos, st->slot_limit, &st->nz_slot,
                                    &st->nz_err)) {
            return false;
        }
    } else {
        /* Zero residual at current sparse slot. */
    }
    ++st->slot;
    *err_out = err;
    return true;
}

/*
 * Core integer DPCM block decoder (modes 0=DPCM_MED and 1=DPCM_SLOPE, SPARSE and RICE).
 *
 * Output selector:
 *   - out_q != NULL : writes full B x B int16_t values with row stride `out_stride`.
 *   - full_block && out_q == NULL : writes block max into q_win[0].
 *   - !full_block : decodes through (ly1, lx1) (with ly1 in [ly0, ly0+1]) and stores the 2x2
 *     window {(ly0,lx0), (ly0,lx1), (ly1,lx0), (ly1,lx1)} into q_win[0..3].
 */
/* @implements REQ-TER-LLR-011 */
static bool terrain_decode_dpcm_q(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  unsigned mode, unsigned ly0, unsigned lx0, unsigned ly1,
                                  unsigned lx1, bool full_block, int16_t *out_q,
                                  size_t out_stride, int16_t q_win[4])
{
    unsigned b = tile->block_size;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;

    if (hdr->ac_bits == 0U) {
        int16_t cval = has_base ? 0 : (int16_t)hdr->dc;
        if (out_q != NULL) {
            for (unsigned y = 0U; y < b; ++y) {
                int16_t *dst = &out_q[(size_t)y * out_stride];
                for (unsigned x = 0U; x < b; ++x) {
                    dst[x] = cval;
                }
            }
        } else if (q_win != NULL) {
            q_win[0] = cval;
            q_win[1] = cval;
            q_win[2] = cval;
            q_win[3] = cval;
        } else {
            /* No output buffer requested. */
        }
        return true;
    }

    if ((!full_block) && (!has_base) && (ly1 == 0U) && (lx1 == 0U)) {
        int16_t cval = (int16_t)hdr->dc;
        q_win[0] = cval;
        q_win[1] = cval;
        q_win[2] = cval;
        q_win[3] = cval;
        return true;
    }

    terrain_dpcm_st_t st;
    if (!terrain_dpcm_init(tile, hdr, mode, &st)) {
        return false;
    }

    int16_t rows_buf[3][MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    int16_t *r_p2 = rows_buf[0];
    int16_t *r_p1 = rows_buf[1];
    int16_t *r_cur = rows_buf[2];

    unsigned end_y = full_block ? (b - 1U) : ly1;
    int32_t max_q = -32768;

    for (unsigned y = 0U; y <= end_y; ++y) {
        unsigned x_lim = ((!full_block) && (y == end_y)) ? (lx1 + 1U) : b;
        int16_t *dst_row = (out_q != NULL) ? (&out_q[(size_t)y * out_stride]) : NULL;

        for (unsigned x = 0U; x < x_lim; ++x) {
            int32_t v;
            if ((y == 0U) && (x == 0U) && (!has_base)) {
                v = hdr->dc;
            } else {
                int32_t err;
                if (!terrain_dpcm_next_err(&st, &err)) {
                    return false;
                }
                v = terrain_dpcm_pred(r_p2, r_p1, r_cur, y, x, b, st.is_slope) + err;
                int32_t v_off = v + 32768;
                if ((uint32_t)v_off > 65535U) {
                    return false;
                }
            }

            r_cur[x] = (int16_t)v;
            if (dst_row != NULL) {
                dst_row[x] = (int16_t)v;
            } else if (v > max_q) {
                max_q = v;
            } else {
                /* max_q unchanged. */
            }
        }

        if ((!full_block) && (y == end_y)) {
            if (ly0 == ly1) {
                q_win[0] = r_cur[lx0];
                q_win[1] = r_cur[lx1];
                q_win[2] = r_cur[lx0];
                q_win[3] = r_cur[lx1];
            } else {
                q_win[0] = r_p1[lx0];
                q_win[1] = r_p1[lx1];
                q_win[2] = r_cur[lx0];
                q_win[3] = r_cur[lx1];
            }
            return true;
        }

        int16_t *rot = r_p2;
        r_p2 = r_p1;
        r_p1 = r_cur;
        r_cur = rot;
    }

    if (st.pos != st.end_pos) {
        return false;
    }
    if (q_win != NULL) {
        q_win[0] = (int16_t)max_q;
    }
    return true;
}

/* Decode one cell or 2x2 same-block window from a standalone DPCM base tile. */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_fetch_win(const mcu_geo_terrain_t *base, unsigned tr, unsigned tc,
                                   unsigned ly0, unsigned lx0, unsigned ly1, unsigned lx1,
                                   int16_t q_win[4])
{
    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(base, tr, tc, &hdr)) {
        return false;
    }
    unsigned mode = MCU_GEO_MODE_DPCM_MED;
    if (hdr.ac_bits != 0U) {
        if (hdr.ac_bits < 2U) {
            return false;
        }
        uint32_t mw;
        if (!terrain_peek25(base, hdr.pos, &mw)) {
            return false;
        }
        mode = (unsigned)(mw & 3U);
        if (mode > MCU_GEO_MODE_DPCM_SLOPE) {
            return false;
        }
    }
    return terrain_decode_dpcm_q(base, &hdr, mode, ly0, lx0, ly1, lx1, false, NULL, 0U, q_win);
}

/* @implements REQ-TER-LLR-012 */
static bool terrain_base_fetch_cell(const mcu_geo_terrain_t *base, unsigned r, unsigned c,
                                    int16_t *q_out)
{
    unsigned bb = base->block_size;
    unsigned tr = r / bb;
    unsigned tc = c / bb;
    unsigned ly = r - (tr * bb);
    unsigned lx = c - (tc * bb);
    int16_t q_win[4];
    bool ok = terrain_base_fetch_win(base, tr, tc, ly, lx, ly, lx, q_win);
    if (ok) {
        *q_out = q_win[0];
    }
    return ok;
}

/* Exact, FMA-invariant fixed-weight bilinear interpolation over four int16_t base corners. */
/* @implements REQ-TER-LLR-012 */
static inline float terrain_bilerp_q(int16_t q00, int16_t q01, int16_t q10, int16_t q11, int32_t ui,
                                     int32_t vi, float q_step_m)
{
    int32_t d01 = (int32_t)q01 - (int32_t)q00;
    int32_t d10 = (int32_t)q10 - (int32_t)q00;
    int32_t d11 = (int32_t)q11 - (int32_t)q00;
    int32_t r0d = d01 * ui;
    int32_t r1d = (d10 * (128 - ui)) + (d11 * ui);
    int32_t num = (r0d * (128 - vi)) + (r1d * vi);
    return ((float)q00 + ((float)num * MCU_GEO_INV_16384)) * q_step_m;
}

/* Map residual cell (r, c) to base grid corners (r0..r1, c0..c1) and weights (vi, ui in [0, 128]). */
/* @implements REQ-TER-LLR-012 */
static inline void terrain_base_coords(const mcu_geo_terrain_t *tile, unsigned r, unsigned c,
                                       unsigned *r0_out, unsigned *r1_out, int32_t *vi_out,
                                       unsigned *c0_out, unsigned *c1_out, int32_t *ui_out)
{
    const mcu_geo_terrain_t *base = tile->base;
    float fy = ((float)r * tile->base_r_scale) + tile->base_r_off;
    float fx = ((float)c * tile->base_c_scale) + tile->base_c_off;
    unsigned max_r = (unsigned)base->rows - 1U;
    unsigned max_c = (unsigned)base->cols - 1U;
    float max_y = (float)max_r;
    float max_x = (float)max_c;
    if (fy < 0.0f) {
        fy = 0.0f;
    } else if (fy > max_y) {
        fy = max_y;
    } else {
        /* fy already within [0, max_y]. */
    }
    if (fx < 0.0f) {
        fx = 0.0f;
    } else if (fx > max_x) {
        fx = max_x;
    } else {
        /* fx already within [0, max_x]. */
    }
    unsigned r0 = (unsigned)fy;
    unsigned c0 = (unsigned)fx;
    unsigned r1 = ((r0 + 1U) < base->rows) ? (r0 + 1U) : r0;
    unsigned c1 = ((c0 + 1U) < base->cols) ? (c0 + 1U) : c0;
    /* fy, fx <= 65534 < 2^24 => r0, c0 are exact integers, so (fy - r0) < 1 and vi, ui <= 128. */
    float vi_f = ((fy - (float)r0) * 128.0f) + 0.5f;
    float ui_f = ((fx - (float)c0) * 128.0f) + 0.5f;
    int32_t vi = (int32_t)vi_f;
    int32_t ui = (int32_t)ui_f;
    *r0_out = r0;
    *r1_out = r1;
    *vi_out = vi;
    *c0_out = c0;
    *c1_out = c1;
    *ui_out = ui;
}

/* Compute bilinear base surface prediction (metres HAE) for residual cell (r, c). */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_pred_m(const mcu_geo_terrain_t *tile, unsigned r, unsigned c,
                                float *pred_out)
{
    const mcu_geo_terrain_t *base = tile->base;
    unsigned r0;
    unsigned r1;
    unsigned c0;
    unsigned c1;
    int32_t vi;
    int32_t ui;
    terrain_base_coords(tile, r, c, &r0, &r1, &vi, &c0, &c1, &ui);

    int16_t q00;
    int16_t q01;
    int16_t q10;
    int16_t q11;
    if (tile->base_cache_q != NULL) {
        size_t bcols = base->cols;
        const int16_t *bc = tile->base_cache_q;
        q00 = bc[((size_t)r0 * bcols) + c0];
        q01 = bc[((size_t)r0 * bcols) + c1];
        q10 = bc[((size_t)r1 * bcols) + c0];
        q11 = bc[((size_t)r1 * bcols) + c1];
    } else {
        unsigned bb = base->block_size;
        unsigned tr0 = r0 / bb;
        unsigned tr1 = r1 / bb;
        unsigned tc0 = c0 / bb;
        unsigned tc1 = c1 / bb;
        if ((tr0 == tr1) && (tc0 == tc1)) {
            int16_t w[4];
            if (!terrain_base_fetch_win(base, tr0, tc0, r0 - (tr0 * bb), c0 - (tc0 * bb),
                                        r1 - (tr0 * bb), c1 - (tc0 * bb), w)) {
                return false;
            }
            q00 = w[0];
            q01 = w[1];
            q10 = w[2];
            q11 = w[3];
        } else if (tr0 == tr1) {
            int16_t wl[4];
            int16_t wr[4];
            if ((!terrain_base_fetch_win(base, tr0, tc0, r0 - (tr0 * bb), c0 - (tc0 * bb),
                                         r1 - (tr0 * bb), c0 - (tc0 * bb), wl)) ||
                (!terrain_base_fetch_win(base, tr0, tc1, r0 - (tr0 * bb), c1 - (tc1 * bb),
                                         r1 - (tr0 * bb), c1 - (tc1 * bb), wr))) {
                return false;
            }
            q00 = wl[0];
            q10 = wl[2];
            q01 = wr[0];
            q11 = wr[2];
        } else if (tc0 == tc1) {
            int16_t wt[4];
            int16_t wb[4];
            if ((!terrain_base_fetch_win(base, tr0, tc0, r0 - (tr0 * bb), c0 - (tc0 * bb),
                                         r0 - (tr0 * bb), c1 - (tc0 * bb), wt)) ||
                (!terrain_base_fetch_win(base, tr1, tc0, r1 - (tr1 * bb), c0 - (tc0 * bb),
                                         r1 - (tr1 * bb), c1 - (tc0 * bb), wb))) {
                return false;
            }
            q00 = wt[0];
            q01 = wt[1];
            q10 = wb[0];
            q11 = wb[1];
        } else {
            if ((!terrain_base_fetch_cell(base, r0, c0, &q00)) ||
                (!terrain_base_fetch_cell(base, r0, c1, &q01)) ||
                (!terrain_base_fetch_cell(base, r1, c0, &q10)) ||
                (!terrain_base_fetch_cell(base, r1, c1, &q11))) {
                return false;
            }
        }
    }

    *pred_out = terrain_bilerp_q(q00, q01, q10, q11, ui, vi, base->q_step_m);
    return true;
}

/*
 * Optional 8x8 stack patch of decoded base cells for zero-RAM full-block decoding.
 * For 300 m -> 30 m (B=30), a residual block spans at most 5x5 base cells so every pixel
 * lookup runs in O(1) after decoding only the 1..4 overlapping base blocks once.
 */
typedef struct {
    const mcu_geo_terrain_t *tile;
    unsigned r_origin;
    unsigned c_origin;
    bool use_patch;
    int16_t patch[MCU_GEO_BASE_PATCH_MAX][MCU_GEO_BASE_PATCH_MAX];
} terrain_base_patch_t;

/* Populate a small sub-window of a standalone base block directly into a patch buffer. */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_fill_subblock(const mcu_geo_terrain_t *base, unsigned btr, unsigned btc,
                                       unsigned y_lo, unsigned y_hi, unsigned x_lo, unsigned x_hi,
                                       unsigned r_origin, unsigned c_origin,
                                       int16_t patch[MCU_GEO_BASE_PATCH_MAX][MCU_GEO_BASE_PATCH_MAX])
{
    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(base, btr, btc, &hdr)) {
        return false;
    }
    unsigned bb = base->block_size;
    unsigned base_r0 = btr * bb;
    unsigned base_c0 = btc * bb;

    if (hdr.ac_bits == 0U) {
        for (unsigned y = y_lo; y <= y_hi; ++y) {
            for (unsigned x = x_lo; x <= x_hi; ++x) {
                patch[base_r0 + y - r_origin][base_c0 + x - c_origin] = (int16_t)hdr.dc;
            }
        }
        return true;
    }
    if (hdr.ac_bits < 2U) {
        return false;
    }
    uint32_t mw;
    if (!terrain_peek25(base, hdr.pos, &mw)) {
        return false;
    }
    unsigned mode = (unsigned)(mw & 3U);
    if (mode > MCU_GEO_MODE_DPCM_SLOPE) {
        return false;
    }

    terrain_dpcm_st_t st;
    if (!terrain_dpcm_init(base, &hdr, mode, &st)) {
        return false;
    }

    int16_t rows_buf[3][MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    int16_t *r_p2 = rows_buf[0];
    int16_t *r_p1 = rows_buf[1];
    int16_t *r_cur = rows_buf[2];

    for (unsigned y = 0U; y <= y_hi; ++y) {
        unsigned x_lim = (y == y_hi) ? (x_hi + 1U) : bb;
        for (unsigned x = 0U; x < x_lim; ++x) {
            int32_t v;
            if ((y == 0U) && (x == 0U)) {
                v = hdr.dc;
            } else {
                int32_t err;
                if (!terrain_dpcm_next_err(&st, &err)) {
                    return false;
                }
                v = terrain_dpcm_pred(r_p2, r_p1, r_cur, y, x, bb, st.is_slope) + err;
                int32_t v_off = v + 32768;
                if ((uint32_t)v_off > 65535U) {
                    return false;
                }
            }
            r_cur[x] = (int16_t)v;
            if ((y >= y_lo) && (x >= x_lo) && (x <= x_hi)) {
                patch[(base_r0 + y) - r_origin][(base_c0 + x) - c_origin] = (int16_t)v;
            }
        }
        int16_t *rot = r_p2;
        r_p2 = r_p1;
        r_p1 = r_cur;
        r_cur = rot;
    }
    return true;
}

/* @implements REQ-TER-LLR-012 */
static bool terrain_base_patch_init(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                    terrain_base_patch_t *bp)
{
    bp->tile = tile;
    bp->use_patch = false;
    if (((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U) || (tile->base_cache_q != NULL)) {
        return true;
    }
    unsigned b = tile->block_size;
    unsigned r_lo0;
    unsigned r_lo1;
    unsigned c_lo0;
    unsigned c_lo1;
    unsigned r_hi0;
    unsigned r_hi1;
    unsigned c_hi0;
    unsigned c_hi1;
    int32_t dummy;
    terrain_base_coords(tile, tr * b, tc * b, &r_lo0, &r_lo1, &dummy, &c_lo0, &c_lo1, &dummy);
    terrain_base_coords(tile, ((tr * b) + b) - 1U, ((tc * b) + b) - 1U, &r_hi0, &r_hi1, &dummy,
                        &c_hi0, &c_hi1, &dummy);

    if ((((r_hi1 - r_lo0) + 1U) > MCU_GEO_BASE_PATCH_MAX) ||
        (((c_hi1 - c_lo0) + 1U) > MCU_GEO_BASE_PATCH_MAX)) {
        return true; /* Fall back to per-cell base lookup. */
    }

    const mcu_geo_terrain_t *base = tile->base;
    unsigned bb = base->block_size;
    bp->r_origin = r_lo0;
    bp->c_origin = c_lo0;
    unsigned btr_end = r_hi1 / bb;
    unsigned btc_end = c_hi1 / bb;
    for (unsigned btr = r_lo0 / bb; btr <= btr_end; ++btr) {
        unsigned br_s = btr * bb;
        unsigned y_lo = (r_lo0 > br_s) ? (r_lo0 - br_s) : 0U;
        unsigned y_hi = (r_hi1 < ((br_s + bb) - 1U)) ? (r_hi1 - br_s) : (bb - 1U);
        for (unsigned btc = c_lo0 / bb; btc <= btc_end; ++btc) {
            unsigned bc_s = btc * bb;
            unsigned x_lo = (c_lo0 > bc_s) ? (c_lo0 - bc_s) : 0U;
            unsigned x_hi = (c_hi1 < ((bc_s + bb) - 1U)) ? (c_hi1 - bc_s) : (bb - 1U);
            if (!terrain_base_fill_subblock(base, btr, btc, y_lo, y_hi, x_lo, x_hi, r_lo0, c_lo0,
                                            bp->patch)) {
                return false;
            }
        }
    }
    bp->use_patch = true;
    return true;
}

/* @implements REQ-TER-LLR-012 */
static inline bool terrain_base_patch_pred_m(const terrain_base_patch_t *bp, unsigned r, unsigned c,
                                             float *pred_out)
{
    const mcu_geo_terrain_t *tile = bp->tile;
    bool ok;
    if (bp->use_patch) {
        unsigned r0;
        unsigned r1;
        unsigned c0;
        unsigned c1;
        int32_t vi;
        int32_t ui;
        terrain_base_coords(tile, r, c, &r0, &r1, &vi, &c0, &c1, &ui);
        int16_t q00 = bp->patch[r0 - bp->r_origin][c0 - bp->c_origin];
        int16_t q01 = bp->patch[r0 - bp->r_origin][c1 - bp->c_origin];
        int16_t q10 = bp->patch[r1 - bp->r_origin][c0 - bp->c_origin];
        int16_t q11 = bp->patch[r1 - bp->r_origin][c1 - bp->c_origin];
        *pred_out = terrain_bilerp_q(q00, q01, q10, q11, ui, vi, tile->base->q_step_m);
        ok = true;
    } else {
        ok = terrain_base_pred_m(tile, r, c, pred_out);
    }
    return ok;
}

/* Full-block DPCM decoder outputting metres HAE (to out_hae_m[] or tracking max into *max_out). */
/* @implements REQ-TER-LLR-011 */
static bool terrain_decode_dpcm_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  const terrain_base_patch_t *bp, unsigned mode, unsigned tr,
                                  unsigned tc, float *out_hae_m, float *max_out)
{
    terrain_dpcm_st_t st;
    if (!terrain_dpcm_init(tile, hdr, mode, &st)) {
        return false;
    }

    unsigned b = tile->block_size;
    unsigned r0 = tr * b;
    unsigned c0 = tc * b;
    int16_t rows_buf[3][MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    int16_t *r_p2 = rows_buf[0];
    int16_t *r_p1 = rows_buf[1];
    int16_t *r_cur = rows_buf[2];
    bool have_max = false;
    float best_m = 0.0f;
    unsigned idx = 0U;

    for (unsigned y = 0U; y < b; ++y) {
        for (unsigned x = 0U; x < b; ++x) {
            int32_t v;
            if ((y == 0U) && (x == 0U) && (!st.has_base)) {
                v = hdr->dc;
            } else {
                int32_t err;
                if (!terrain_dpcm_next_err(&st, &err)) {
                    return false;
                }
                v = terrain_dpcm_pred(r_p2, r_p1, r_cur, y, x, b, st.is_slope) + err;
                int32_t v_off = v + 32768;
                if ((uint32_t)v_off > 65535U) {
                    return false;
                }
            }
            r_cur[x] = (int16_t)v;
            float val_m = (float)v * tile->q_step_m;
            if (st.has_base) {
                float pred_m;
                if (!terrain_base_patch_pred_m(bp, r0 + y, c0 + x, &pred_m)) {
                    return false;
                }
                val_m += pred_m;
            }
            if (out_hae_m != NULL) {
                out_hae_m[idx] = val_m;
            } else if ((!have_max) || (val_m > best_m)) {
                best_m = val_m;
                have_max = true;
            } else {
                /* best_m unchanged. */
            }
            idx += 1U;
        }
        int16_t *rot = r_p2;
        r_p2 = r_p1;
        r_p1 = r_cur;
        r_cur = rot;
    }

    if (st.pos != st.end_pos) {
        return false;
    }
    if (max_out != NULL) {
        *max_out = best_m;
    }
    return true;
}

/* Parse DCT_GUARD header (has_outliers flag and dct_end bit offset). */
/* @implements REQ-TER-LLR-013 */
static bool terrain_dct_parse_hdr(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  uint32_t *pos_out, uint32_t *dct_end_out, uint32_t *end_pos_out,
                                  bool *has_outliers_out)
{
    unsigned b = tile->block_size;
    if ((tile->q_dct_m <= 0.0f) || ((b != 15U) && (b != 30U))) {
        return false;
    }
    uint32_t pos = hdr->pos + 2U;
    uint32_t end_pos = hdr->pos + hdr->ac_bits;
    if (pos >= end_pos) {
        return false;
    }
    uint32_t ow;
    if (!terrain_peek25(tile, pos, &ow)) {
        return false;
    }
    bool has_out = (ow & 1U) != 0U;
    pos += 1U;
    uint32_t dct_end = end_pos;
    if (has_out) {
        uint32_t dct_bits;
        if (!terrain_read_urice(tile, &pos, end_pos, 8U, &dct_bits)) {
            return false;
        }
        if (dct_bits > (end_pos - pos)) {
            return false;
        }
        dct_end = pos + dct_bits;
    }
    *pos_out = pos;
    *dct_end_out = dct_end;
    *end_pos_out = end_pos;
    *has_outliers_out = has_out;
    return true;
}

/* Decode a single cell (ly, lx) of a DCT_GUARD block in metres HAE (separate frame keeps DPCM stack small). */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_dct_cell_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                      unsigned tr, unsigned tc, unsigned ly, unsigned lx,
                                      float *hae_m_out)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;

    uint32_t pos;
    uint32_t dct_end;
    uint32_t end_pos;
    bool has_out;
    if (!terrain_dct_parse_hdr(tile, hdr, &pos, &dct_end, &end_pos, &has_out)) {
        return false;
    }
    float cy[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    float cx[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    terrain_fill_cos_n(b, ly, b, cy);
    terrain_fill_cos_n(b, lx, b, cx);

    unsigned nz_slot = 0U;
    int32_t nz_val = 0;
    unsigned cur_d = 0U;
    unsigned cur_off = 0U;
    unsigned cur_len = 1U;
    unsigned prev_slot = 1U;
    float acc = 0.0f;

    for (;;) {
        if (!terrain_sparse_advance(tile, &pos, dct_end, total + 1U, &nz_slot, &nz_val)) {
            return false;
        }
        if (nz_slot > total) {
            break;
        }
        unsigned adv = nz_slot - prev_slot;
        prev_slot = nz_slot;
        cur_off += adv;
        while (cur_off >= cur_len) {
            cur_off -= cur_len;
            cur_d++;
            cur_len = (cur_d < b) ? (cur_d + 1U) : (((2U * b) - 1U) - cur_d);
        }
        unsigned v0 = (cur_d < b) ? 0U : (cur_d - (b - 1U));
        unsigned v = v0 + cur_off;
        unsigned u = cur_d - v;
        acc += (float)nz_val * cy[v] * cx[u];
    }

    float base_m;
    if (has_base) {
        if (!terrain_base_pred_m(tile, (tr * b) + ly, (tc * b) + lx, &base_m)) {
            return false;
        }
    } else {
        base_m = (float)hdr->dc * tile->q_step_m;
    }

    float scale = tile->q_dct_m * (2.0f / (float)b);
    float val_m = base_m + (acc * scale);

    if (has_out) {
        unsigned target_slot = (ly * b) + lx + 1U;
        unsigned out_slot = 0U;
        int32_t out_dq = 0;
        while (out_slot < target_slot) {
            if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &out_slot, &out_dq)) {
                return false;
            }
        }
        if (out_slot == target_slot) {
            val_m += (float)out_dq * (0.5f * tile->q_step_m);
        }
    }

    *hae_m_out = val_m;
    return true;
}

/* Decode a single cell (ly, lx) of a block (tr, tc) in metres HAE across all 4 modes. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_cell_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  unsigned tr, unsigned tc, unsigned ly, unsigned lx,
                                  float *hae_m_out)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;
    unsigned r = (tr * b) + ly;
    unsigned c = (tc * b) + lx;

    if (hdr->ac_bits == 0U) {
        if (has_base) {
            return terrain_base_pred_m(tile, r, c, hae_m_out);
        }
        *hae_m_out = (float)hdr->dc * tile->q_step_m;
        return true;
    }
    if (hdr->ac_bits < 2U) {
        return false;
    }
    uint32_t mw;
    if (!terrain_peek25(tile, hdr->pos, &mw)) {
        return false;
    }
    unsigned mode = (unsigned)(mw & 3U);

    if (mode <= MCU_GEO_MODE_DPCM_SLOPE) {
        int16_t q_win[4];
        if (!terrain_decode_dpcm_q(tile, hdr, mode, ly, lx, ly, lx, false, NULL, 0U, q_win)) {
            return false;
        }
        float delta_m = (float)q_win[0] * tile->q_step_m;
        if (has_base) {
            float pred_m;
            if (!terrain_base_pred_m(tile, r, c, &pred_m)) {
                return false;
            }
            *hae_m_out = pred_m + delta_m;
        } else {
            *hae_m_out = delta_m;
        }
        return true;
    }

    if (mode == MCU_GEO_MODE_SPARSE_FIX) {
        if (!has_base) {
            return false;
        }
        uint32_t pos = hdr->pos + 2U;
        uint32_t end_pos = hdr->pos + hdr->ac_bits;
        unsigned target_slot = (ly * b) + lx + 1U;
        unsigned nz_slot = 0U;
        int32_t nz_err = 0;
        int32_t dq = 0;
        while (nz_slot < target_slot) {
            if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &nz_slot, &nz_err)) {
                return false;
            }
        }
        if (nz_slot == target_slot) {
            dq = nz_err;
        }
        float pred_m;
        if (!terrain_base_pred_m(tile, r, c, &pred_m)) {
            return false;
        }
        *hae_m_out = pred_m + ((float)dq * (0.5f * tile->q_step_m));
        return true;
    }

    /* Mode 3: DCT_GUARD — direct O(nnz) single-cell IDCT without decoding the other B*B - 1 cells. */
    return terrain_decode_dct_cell_m(tile, hdr, tr, tc, ly, lx, hae_m_out);
}

/* Full-block in-place separable 2D IDCT + base + guard outliers into caller's out_hae_m[B*B]. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_dct_block_m(const mcu_geo_terrain_t *tile,
                                       const terrain_block_hdr_t *hdr,
                                       const terrain_base_patch_t *bp, unsigned tr, unsigned tc,
                                       float *out_hae_m)
{
    uint32_t pos;
    uint32_t dct_end;
    uint32_t end_pos;
    bool has_out;
    if (!terrain_dct_parse_hdr(tile, hdr, &pos, &dct_end, &end_pos, &has_out)) {
        return false;
    }

    unsigned b = tile->block_size;
    unsigned total = b * b;

    /* Bitmask tracks populated columns with zero memset. */
    uint32_t col_mask = 0U;
    uint8_t col_max_v[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    unsigned max_u_cnt = 0U;

    /* Fill out_hae_m in anti-diagonal order (avoids separate zero-fill / memset emission). */
    unsigned nz_slot = 0U;
    int32_t nz_val = 0;
    if (!terrain_sparse_advance(tile, &pos, dct_end, total + 1U, &nz_slot, &nz_val)) {
        return false;
    }
    unsigned slot = 1U;
    unsigned d_lim = (2U * b) - 1U;
    for (unsigned d = 0U; d < d_lim; ++d) {
        unsigned v0 = (d < b) ? 0U : (d - (b - 1U));
        unsigned v1 = (d < b) ? d : (b - 1U);
        for (unsigned v = v0; v <= v1; ++v) {
            unsigned u = d - v;
            float cval = 0.0f;
            if (slot == nz_slot) {
                cval = (float)nz_val;
                /* Anti-diagonal order visits each column u with strictly increasing v = d - u. */
                col_max_v[u] = (uint8_t)(v + 1U);
                col_mask |= ((uint32_t)1U) << u;
                if ((u + 1U) > max_u_cnt) {
                    max_u_cnt = u + 1U;
                }
                if (!terrain_sparse_advance(tile, &pos, dct_end, total + 1U, &nz_slot, &nz_val)) {
                    return false;
                }
            }
            out_hae_m[(v * b) + u] = cval;
            slot += 1U;
        }
    }

    if (max_u_cnt > 0U) {
        float line[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
        float cvec[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
        unsigned half = b >> 1U;
        float scale = tile->q_dct_m * (2.0f / (float)b);

        /* Pass 1: 1D vertical IDCT on non-empty columns using even/odd symmetry. */
        for (unsigned u = 0U; u < max_u_cnt; ++u) {
            if ((col_mask & (((uint32_t)1U) << u)) == 0U) {
                continue;
            }
            unsigned mv = col_max_v[u];
            for (unsigned v = 0U; v < mv; ++v) {
                line[v] = out_hae_m[(v * b) + u];
            }
            for (unsigned y = 0U; y < half; ++y) {
                terrain_fill_cos_n(b, y, mv, cvec);
                float even_s = 0.0f;
                float odd_s = 0.0f;
                for (unsigned v = 0U; v < mv; v += 2U) {
                    even_s += line[v] * cvec[v];
                }
                for (unsigned v = 1U; v < mv; v += 2U) {
                    odd_s += line[v] * cvec[v];
                }
                out_hae_m[(y * b) + u] = even_s + odd_s;
                out_hae_m[(((b - 1U) - y) * b) + u] = even_s - odd_s;
            }
            if ((b & 1U) != 0U) {
                float mid = line[0] * MCU_GEO_INV_SQRT2;
                float sgn = -1.0f;
                for (unsigned v = 2U; v < mv; v += 2U) {
                    mid += sgn * line[v];
                    sgn = -sgn;
                }
                out_hae_m[(half * b) + u] = mid;
            }
        }

        /* Pass 2: 1D horizontal IDCT on every row, pre-scaling line[] (avoids memcpy). */
        for (unsigned y = 0U; y < b; ++y) {
            float *row = &out_hae_m[y * b];
            for (unsigned u = 0U; u < max_u_cnt; ++u) {
                line[u] = row[u] * scale;
            }
            for (unsigned x = 0U; x < half; ++x) {
                terrain_fill_cos_n(b, x, max_u_cnt, cvec);
                float even_s = 0.0f;
                float odd_s = 0.0f;
                for (unsigned u = 0U; u < max_u_cnt; u += 2U) {
                    even_s += line[u] * cvec[u];
                }
                for (unsigned u = 1U; u < max_u_cnt; u += 2U) {
                    odd_s += line[u] * cvec[u];
                }
                row[x] = even_s + odd_s;
                row[(b - 1U) - x] = even_s - odd_s;
            }
            if ((b & 1U) != 0U) {
                float mid = line[0] * MCU_GEO_INV_SQRT2;
                float sgn = -1.0f;
                for (unsigned u = 2U; u < max_u_cnt; u += 2U) {
                    mid += sgn * line[u];
                    sgn = -sgn;
                }
                row[half] = mid;
            }
        }
    }

    /* Pass 3: add base surface (or standalone DC) and optional sparse guard fixes. */
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;
    float const_base = (float)hdr->dc * tile->q_step_m;
    float gstep = 0.5f * tile->q_step_m;
    unsigned out_slot = total + 1U;
    int32_t out_dq = 0;
    if (has_out) {
        out_slot = 0U;
        if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &out_slot, &out_dq)) {
            return false;
        }
    }

    unsigned r0 = tr * b;
    unsigned c0 = tc * b;
    unsigned idx = 0U;
    for (unsigned y = 0U; y < b; ++y) {
        for (unsigned x = 0U; x < b; ++x) {
            float base_m = const_base;
            if (has_base && (!terrain_base_patch_pred_m(bp, r0 + y, c0 + x, &base_m))) {
                return false;
            }
            float fix_m = 0.0f;
            if ((idx + 1U) == out_slot) {
                fix_m = (float)out_dq * gstep;
                if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &out_slot, &out_dq)) {
                    return false;
                }
            }
            out_hae_m[idx] += base_m + fix_m;
            idx += 1U;
        }
    }
    return true;
}

/* Compute exact block maximum (metres HAE) without HAS_BMAX using bounded (~400 B) stack. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_block_max_m(const mcu_geo_terrain_t *tile,
                                       const terrain_block_hdr_t *hdr, unsigned tr, unsigned tc,
                                       float *max_hae_m_out)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;

    if ((hdr->ac_bits == 0U) && (!has_base)) {
        *max_hae_m_out = (float)hdr->dc * tile->q_step_m;
        return true;
    }
    if ((hdr->ac_bits > 0U) && (hdr->ac_bits < 2U)) {
        return false;
    }

    unsigned mode = MCU_GEO_MODE_SPARSE_FIX;
    if (hdr->ac_bits > 0U) {
        uint32_t mw;
        if (!terrain_peek25(tile, hdr->pos, &mw)) {
            return false;
        }
        mode = (unsigned)(mw & 3U);
    }

    /* Fast path: standalone DPCM block max uses only rolling 3-row integer buffer. */
    if ((!has_base) && (mode <= MCU_GEO_MODE_DPCM_SLOPE)) {
        int16_t q_win[4];
        if (!terrain_decode_dpcm_q(tile, hdr, mode, 0U, 0U, 0U, 0U, true, NULL, 0U, q_win)) {
            return false;
        }
        *max_hae_m_out = (float)q_win[0] * tile->q_step_m;
        return true;
    }

    terrain_base_patch_t bp;
    if (!terrain_base_patch_init(tile, tr, tc, &bp)) {
        return false;
    }

    if ((hdr->ac_bits > 0U) && (mode <= MCU_GEO_MODE_DPCM_SLOPE)) {
        return terrain_decode_dpcm_m(tile, hdr, &bp, mode, tr, tc, NULL, max_hae_m_out);
    }

    unsigned r0 = tr * b;
    unsigned c0 = tc * b;
    bool have_max = false;
    float best_m = 0.0f;

    if ((hdr->ac_bits == 0U) || (mode == MCU_GEO_MODE_SPARSE_FIX)) {
        if (!has_base) {
            return false;
        }
        uint32_t pos = hdr->pos + 2U;
        uint32_t end_pos = hdr->pos + hdr->ac_bits;
        unsigned nz_slot = total + 1U;
        int32_t nz_err = 0;
        if (hdr->ac_bits > 0U) {
            nz_slot = 0U;
            if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &nz_slot, &nz_err)) {
                return false;
            }
        }
        float gstep = 0.5f * tile->q_step_m;
        unsigned idx = 0U;
        for (unsigned y = 0U; y < b; ++y) {
            for (unsigned x = 0U; x < b; ++x) {
                float pred_m;
                if (!terrain_base_patch_pred_m(&bp, r0 + y, c0 + x, &pred_m)) {
                    return false;
                }
                if ((idx + 1U) == nz_slot) {
                    pred_m += (float)nz_err * gstep;
                    if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &nz_slot,
                                                &nz_err)) {
                        return false;
                    }
                }
                if ((!have_max) || (pred_m > best_m)) {
                    best_m = pred_m;
                    have_max = true;
                }
                idx += 1U;
            }
        }
        *max_hae_m_out = best_m;
        return true;
    }

    /* Mode 3: DCT_GUARD row-by-row streaming max (360 B stack, bitmask avoids memset). */
    uint32_t dct_start;
    uint32_t dct_end;
    uint32_t end_pos;
    bool has_out;
    if (!terrain_dct_parse_hdr(tile, hdr, &dct_start, &dct_end, &end_pos, &has_out)) {
        return false;
    }

    float cy[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    float cx[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    float row_u[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    float scale = tile->q_dct_m * (2.0f / (float)b);
    float const_base = (float)hdr->dc * tile->q_step_m;
    float gstep = 0.5f * tile->q_step_m;

    uint32_t out_pos = dct_end;
    unsigned out_slot = total + 1U;
    int32_t out_dq = 0;
    if (has_out) {
        out_slot = 0U;
        if (!terrain_sparse_advance(tile, &out_pos, end_pos, total + 1U, &out_slot, &out_dq)) {
            return false;
        }
    }

    unsigned idx = 0U;
    for (unsigned y = 0U; y < b; ++y) {
        terrain_fill_cos_n(b, y, b, cy);
        uint32_t u_mask = 0U;
        uint32_t pos = dct_start;
        unsigned nz_slot = 0U;
        int32_t nz_val = 0;
        unsigned cur_d = 0U;
        unsigned cur_off = 0U;
        unsigned cur_len = 1U;
        unsigned prev_slot = 1U;
        unsigned max_u_cnt = 0U;
        for (;;) {
            if (!terrain_sparse_advance(tile, &pos, dct_end, total + 1U, &nz_slot, &nz_val)) {
                return false;
            }
            if (nz_slot > total) {
                break;
            }
            unsigned adv = nz_slot - prev_slot;
            prev_slot = nz_slot;
            cur_off += adv;
            while (cur_off >= cur_len) {
                cur_off -= cur_len;
                cur_d++;
                cur_len = (cur_d < b) ? (cur_d + 1U) : (((2U * b) - 1U) - cur_d);
            }
            unsigned v0 = (cur_d < b) ? 0U : (cur_d - (b - 1U));
            unsigned v = v0 + cur_off;
            unsigned u = cur_d - v;
            float term = (float)nz_val * cy[v];
            uint32_t ubit = ((uint32_t)1U) << u;
            if ((u_mask & ubit) == 0U) {
                row_u[u] = term;
                u_mask |= ubit;
            } else {
                row_u[u] += term;
            }
            if ((u + 1U) > max_u_cnt) {
                max_u_cnt = u + 1U;
            }
        }

        for (unsigned x = 0U; x < b; ++x) {
            float add_m = 0.0f;
            if (u_mask != 0U) {
                terrain_fill_cos_n(b, x, max_u_cnt, cx);
                float s = 0.0f;
                for (unsigned u = 0U; u < max_u_cnt; ++u) {
                    if ((u_mask & (((uint32_t)1U) << u)) != 0U) {
                        s += row_u[u] * cx[u];
                    }
                }
                add_m = s * scale;
            }
            float base_m = const_base;
            if (has_base && (!terrain_base_patch_pred_m(&bp, r0 + y, c0 + x, &base_m))) {
                return false;
            }
            float fix_m = 0.0f;
            if ((idx + 1U) == out_slot) {
                fix_m = (float)out_dq * gstep;
                if (!terrain_sparse_advance(tile, &out_pos, end_pos, total + 1U, &out_slot,
                                            &out_dq)) {
                    return false;
                }
            }
            float val_m = base_m + add_m + fix_m;
            if ((!have_max) || (val_m > best_m)) {
                best_m = val_m;
                have_max = true;
            }
            idx += 1U;
        }
    }
    *max_hae_m_out = best_m;
    return true;
}

/* Validate 12-word MGT1 header and populate scalar geometry/metadata fields on `out`. */
/* @implements REQ-TER-LLR-002 */
static bool terrain_parse_header_words(const uint32_t w[MCU_GEO_TERRAIN_HEADER_WORDS],
                                       size_t size_bytes, mcu_geo_terrain_t *out,
                                       size_t *chk_words_out, size_t *tile_bytes_out)
{
    if (w[0] != MCU_GEO_TERRAIN_MAGIC) {
        return false;
    }

    int32_t lat_s = (int32_t)w[1];
    int32_t lon_w = (int32_t)w[2];
    uint32_t span = w[3];
    uint16_t cols = (uint16_t)(w[4] & 0xffffU);
    uint16_t rows = (uint16_t)(w[4] >> 16U);

    uint32_t cfg = w[5];
    uint8_t b = (uint8_t)(cfg & 0xffU);
    uint8_t sub_stride = (uint8_t)((cfg >> 8U) & 0xffU);
    uint8_t k_dc = (uint8_t)((cfg >> 16U) & 0x0fU);
    uint8_t k_ac = (uint8_t)((cfg >> 20U) & 0x0fU);
    uint8_t k_max = (uint8_t)((cfg >> 24U) & 0x0fU);
    uint8_t flags = (uint8_t)((cfg >> 28U) & 0x0fU);

    uint32_t tmin_u = w[6] & 0xffffU;
    uint32_t tmax_u = w[6] >> 16U;
    int16_t tile_min_q = (int16_t)tmin_u;
    int16_t tile_max_q = (int16_t)tmax_u;
    uint32_t q_step_mm = w[7];
    uint32_t bit_words = w[8];
    uint32_t q_dct_mm = w[9];
    uint32_t prov = w[10];
    uint32_t crc32 = w[11];

    if ((b == 0U) || (b > MCU_GEO_TERRAIN_MAX_BLOCK_SIZE) || (sub_stride == 0U)) {
        return false;
    }
    if ((rows == 0U) || (cols == 0U) || ((rows % b) != 0U) || ((cols % b) != 0U)) {
        return false;
    }
    if ((k_dc > MCU_GEO_MAX_K) || (k_ac > MCU_GEO_MAX_K) || (k_max > MCU_GEO_MAX_K)) {
        return false;
    }
    if ((span == 0U) || (span > MCU_GEO_DEG180_E7)) {
        return false;
    }
    if ((lat_s < (-MCU_GEO_DEG90_E7)) || (lat_s >= MCU_GEO_DEG90_E7)) {
        return false;
    }
    int32_t lat_room = MCU_GEO_DEG90_E7 - lat_s;
    if ((uint32_t)lat_room < span) {
        return false;
    }
    if ((lon_w < (-(int32_t)MCU_GEO_DEG180_E7)) || (lon_w >= (int32_t)MCU_GEO_DEG180_E7)) {
        return false;
    }
    if ((tile_min_q > tile_max_q) || (q_step_mm == 0U) || (q_step_mm > 1000000U) ||
        (q_dct_mm > 1000000U)) {
        return false;
    }
    if ((bit_words < 2U) || (bit_words > 0x07ffffffU)) {
        return false;
    }

    uint16_t nt_r = (uint16_t)(rows / b);
    uint16_t nt_c = (uint16_t)(cols / b);
    uint16_t sub_count = (uint16_t)((((uint32_t)nt_c + sub_stride) - 1U) / sub_stride);
    uint32_t max_chk_words = (0x3fffffffU - MCU_GEO_TERRAIN_HEADER_WORDS) - bit_words;
    if ((uint32_t)sub_count > (max_chk_words / (uint32_t)nt_r)) {
        return false;
    }
    uint32_t chk_words = (uint32_t)nt_r * (uint32_t)sub_count;
    uint32_t total_words = MCU_GEO_TERRAIN_HEADER_WORDS + chk_words + bit_words;
    if ((size_bytes / 4U) < (size_t)total_words) {
        return false;
    }

    uint32_t gr = terrain_gcd(rows, span);
    uint32_t gc = terrain_gcd(cols, span);

    out->chk_off = NULL;
    out->bits = NULL;
    out->read_fn = NULL;
    out->read_ctx = NULL;
    out->win_buf = NULL;
    out->base = NULL;
    out->base_cache_q = NULL;
    out->bits_byte_off = (MCU_GEO_TERRAIN_HEADER_WORDS + chk_words) * 4U;
    out->bit_words = bit_words;
    out->max_bits = (bit_words - 1U) * 32U;
    out->crc32 = crc32;
    out->lat_south_e7 = lat_s;
    out->lat_north_e7 = lat_s + (int32_t)span;
    out->lon_west_e7 = lon_w;
    out->lon_west_u = terrain_norm_lon_e7(lon_w);
    out->span_e7 = span;
    out->row_num = (uint32_t)rows / gr;
    out->row_den = span / gr;
    out->col_num = (uint32_t)cols / gc;
    out->col_den = span / gc;
    out->q_step_m = (float)q_step_mm / 1000.0f;
    out->q_dct_m = (float)q_dct_mm / 1000.0f;
    out->base_r_scale = 0.0f;
    out->base_r_off = 0.0f;
    out->base_c_scale = 0.0f;
    out->base_c_off = 0.0f;
    out->rows = rows;
    out->cols = cols;
    out->nt_r = nt_r;
    out->nt_c = nt_c;
    out->tile_min_q = tile_min_q;
    out->tile_max_q = tile_max_q;
    out->sub_count = sub_count;
    out->source_version = (uint16_t)(prov >> 16U);
    out->block_size = b;
    out->sub_stride = sub_stride;
    out->k_dc = k_dc;
    out->k_ac = k_ac;
    out->k_max = k_max;
    out->flags = flags;
    out->source_model = (uint8_t)(prov & 0xffU);
    out->geoid_model = (uint8_t)((prov >> 8U) & 0xffU);

    *chk_words_out = (size_t)chk_words;
    *tile_bytes_out = (size_t)total_words * 4U;
    return true;
}

/* Shared memory-mapped validator for open() and open_with_base(). */
/* @implements REQ-TER-LLR-003 */
static bool terrain_open_common(const void *buf, size_t size_bytes, mcu_geo_terrain_t *out)
{
    if ((buf == NULL) || (out == NULL)) {
        return false;
    }
    if ((((uintptr_t)buf & 3U) != 0U) || (size_bytes < ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U))) {
        return false;
    }

    const uint32_t *w = (const uint32_t *)buf;
    size_t chk_words = 0U;
    size_t tile_bytes = 0U;
    if (!terrain_parse_header_words(w, size_bytes, out, &chk_words, &tile_bytes)) {
        return false;
    }

    const uint32_t *chk_off = &w[MCU_GEO_TERRAIN_HEADER_WORDS];
    const uint32_t *bits = &chk_off[chk_words];
    if ((bits[out->bit_words - 1U] != 0U) || (chk_off[0] != 0U)) {
        return false;
    }

    out->chk_off = chk_off;
    out->bits = bits;
    return true;
}

/* Shared windowed-storage validator for open_reader() and open_with_base_reader(). */
/* @implements REQ-TER-LLR-004 */
static bool terrain_open_reader_common(mcu_geo_terrain_read_fn read_fn, void *read_ctx,
                                       size_t size_bytes, uint32_t *win_buf, size_t win_bytes,
                                       mcu_geo_terrain_t *out)
{
    if ((read_fn == NULL) || (win_buf == NULL) || (out == NULL)) {
        return false;
    }
    if ((((uintptr_t)win_buf & 3U) != 0U) || (win_bytes < MCU_GEO_TERRAIN_MIN_WINDOW_BYTES) ||
        (size_bytes < ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U))) {
        return false;
    }

    uint32_t hdr_words[MCU_GEO_TERRAIN_HEADER_WORDS];
    if (!read_fn(read_ctx, 0U, hdr_words, sizeof(hdr_words))) {
        return false;
    }

    size_t chk_words = 0U;
    size_t tile_bytes = 0U;
    if (!terrain_parse_header_words(hdr_words, size_bytes, out, &chk_words, &tile_bytes)) {
        return false;
    }

    uint32_t chk0 = 1U;
    uint32_t guard = 1U;
    if ((!read_fn(read_ctx, (size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U, &chk0, 4U)) ||
        (chk0 != 0U)) {
        return false;
    }
    if ((!read_fn(read_ctx, tile_bytes - 4U, &guard, 4U)) || (guard != 0U)) {
        return false;
    }

    _Static_assert(((MCU_GEO_TERRAIN_MIN_WINDOW_BYTES / 4U) - MCU_GEO_WIN_META_WORDS) >= 2U,
                   "MCU_GEO_TERRAIN_MIN_WINDOW_BYTES must leave >= 2 window data words");
    size_t cap_words = (win_bytes / 4U) - MCU_GEO_WIN_META_WORDS;
    if (cap_words > 0x07ffffffU) {
        cap_words = 0x07ffffffU;
    }

    win_buf[0] = 0U; /* base_word */
    win_buf[1] = 0U; /* valid_words (empty) */
    win_buf[2] = (uint32_t)cap_words;
    win_buf[3] = 0U; /* cached chk_idx = 0 */
    win_buf[4] = 0U; /* cached chk_val = 0 */
    win_buf[5] = 1U; /* chk_valid */

    out->read_fn = read_fn;
    out->read_ctx = read_ctx;
    out->win_buf = win_buf;
    return true;
}

/* Shared base-tile binding helper for open_with_base() and open_with_base_reader(). */
/* @implements REQ-TER-LLR-005 */
static bool terrain_bind_base(const mcu_geo_terrain_t *base, const int16_t *base_cache_q,
                              mcu_geo_terrain_t *out)
{
    if ((base == NULL) || ((base->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U) ||
        (base->q_dct_m != 0.0f)) {
        return false;
    }
    if ((out->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U) {
        return false;
    }
    if ((out->lat_south_e7 < base->lat_south_e7) || (out->lat_north_e7 > base->lat_north_e7)) {
        return false;
    }
    uint32_t dlon_w = (out->lon_west_u >= base->lon_west_u)
                          ? (out->lon_west_u - base->lon_west_u)
                          : ((MCU_GEO_DEG360_E7 - base->lon_west_u) + out->lon_west_u);
    if ((dlon_w > base->span_e7) || (out->span_e7 > (base->span_e7 - dlon_w))) {
        return false;
    }

    float span_ratio = (float)out->span_e7 / (float)base->span_e7;
    float r_scale = ((float)base->rows * span_ratio) / (float)out->rows;
    float c_scale = ((float)base->cols * span_ratio) / (float)out->cols;
    int32_t dlat_start = base->lat_north_e7 - out->lat_north_e7;
    float r_start = ((float)(uint32_t)dlat_start * (float)base->rows) / (float)base->span_e7;
    float c_start = ((float)dlon_w * (float)base->cols) / (float)base->span_e7;

    out->base = base;
    out->base_cache_q = base_cache_q;
    out->base_r_scale = r_scale;
    out->base_r_off = (r_start + (0.5f * r_scale)) - 0.5f;
    out->base_c_scale = c_scale;
    out->base_c_off = (c_start + (0.5f * c_scale)) - 0.5f;
    return true;
}

/* @implements REQ-TER-LLR-001 */
bool mcu_geo_terrain_verify_crc(const void *buf, size_t size_bytes)
{
    if ((buf == NULL) || (((uintptr_t)buf & 3U) != 0U) ||
        (size_bytes < ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U))) {
        return false;
    }
    const uint32_t *w = (const uint32_t *)buf;
    mcu_geo_terrain_t tmp;
    size_t chk_words = 0U;
    size_t tile_bytes = 0U;
    if (!terrain_parse_header_words(w, size_bytes, &tmp, &chk_words, &tile_bytes)) {
        return false;
    }
    const uint32_t *chk_off = &w[MCU_GEO_TERRAIN_HEADER_WORDS];
    const uint32_t *bits = &chk_off[chk_words];
    if ((chk_off[0] != 0U) || (bits[tmp.bit_words - 1U] != 0U)) {
        return false;
    }
    const uint8_t *bytes = (const uint8_t *)buf;
    size_t hdr_bytes = (size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U;
    uint32_t crc = 0xffffffffU;
    crc = terrain_crc32_update(crc, bytes, ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS - 1U) * 4U);
    crc = terrain_crc32_update(crc, &bytes[hdr_bytes], tile_bytes - hdr_bytes);
    return (crc ^ 0xffffffffU) == tmp.crc32;
}

/* @implements REQ-TER-LLR-001 */
bool mcu_geo_terrain_verify_crc_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx,
                                       size_t size_bytes)
{
    if ((read_fn == NULL) || (size_bytes < ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U))) {
        return false;
    }
    uint32_t hdr_words[MCU_GEO_TERRAIN_HEADER_WORDS];
    if (!read_fn(read_ctx, 0U, hdr_words, sizeof(hdr_words))) {
        return false;
    }
    mcu_geo_terrain_t tmp;
    size_t chk_words = 0U;
    size_t tile_bytes = 0U;
    if (!terrain_parse_header_words(hdr_words, size_bytes, &tmp, &chk_words, &tile_bytes)) {
        return false;
    }

    uint32_t crc = 0xffffffffU;
    crc = terrain_crc32_update(crc, (const uint8_t *)hdr_words,
                               ((size_t)MCU_GEO_TERRAIN_HEADER_WORDS - 1U) * 4U);

    uint32_t chunk[64];
    size_t first_off = (size_t)MCU_GEO_TERRAIN_HEADER_WORDS * 4U;
    size_t off = first_off;
    size_t rem = tile_bytes - first_off;
    while (rem > 0U) {
        size_t n = (rem < sizeof(chunk)) ? rem : sizeof(chunk);
        if (!read_fn(read_ctx, off, chunk, n)) {
            return false;
        }
        if ((off == first_off) && (chunk[0] != 0U)) {
            return false;
        }
        if ((n == rem) && (chunk[(n / 4U) - 1U] != 0U)) {
            return false;
        }
        crc = terrain_crc32_update(crc, (const uint8_t *)chunk, n);
        off += n;
        rem -= n;
    }
    return (crc ^ 0xffffffffU) == tmp.crc32;
}

/* @implements REQ-TER-LLR-003 */
bool mcu_geo_terrain_open(const void *buf, size_t size_bytes, mcu_geo_terrain_t *out)
{
    bool ok = terrain_open_common(buf, size_bytes, out);
    if (ok && ((out->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U)) {
        ok = false;
    }
    return ok;
}

/* @implements REQ-TER-LLR-004 */
bool mcu_geo_terrain_open_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx, size_t size_bytes,
                                 uint32_t *win_buf, size_t win_bytes, mcu_geo_terrain_t *out)
{
    bool ok = terrain_open_reader_common(read_fn, read_ctx, size_bytes, win_buf, win_bytes, out);
    if (ok && ((out->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U)) {
        ok = false;
    }
    return ok;
}

/* @implements REQ-TER-LLR-005 */
bool mcu_geo_terrain_open_with_base(const void *buf, size_t size_bytes,
                                    const mcu_geo_terrain_t *base, const int16_t *base_cache_q,
                                    mcu_geo_terrain_t *out)
{
    bool ok = terrain_open_common(buf, size_bytes, out);
    if (ok) {
        ok = terrain_bind_base(base, base_cache_q, out);
    }
    return ok;
}

/* @implements REQ-TER-LLR-005 */
bool mcu_geo_terrain_open_with_base_reader(mcu_geo_terrain_read_fn read_fn, void *read_ctx,
                                           size_t size_bytes, uint32_t *win_buf, size_t win_bytes,
                                           const mcu_geo_terrain_t *base,
                                           const int16_t *base_cache_q, mcu_geo_terrain_t *out)
{
    bool ok = terrain_open_reader_common(read_fn, read_ctx, size_bytes, win_buf, win_bytes, out);
    if (ok) {
        ok = terrain_bind_base(base, base_cache_q, out);
    }
    return ok;
}

/* @implements REQ-TER-LLR-015 */
bool mcu_geo_terrain_hae_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                              float *hae_m_out)
{
    if ((tile == NULL) || (hae_m_out == NULL)) {
        return false;
    }
    unsigned r;
    unsigned c;
    if (!terrain_locate_cell(tile, lat_e7, lon_e7, &r, &c)) {
        return false;
    }
    unsigned b = tile->block_size;
    unsigned tr = r / b;
    unsigned tc = c / b;

    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }
    return terrain_decode_cell_m(tile, &hdr, tr, tc, r - (tr * b), c - (tc * b), hae_m_out);
}

/* @implements REQ-TER-LLR-015 */
bool mcu_geo_terrain_hae_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                           float *hae_m_out)
{
    int32_t lat_e7;
    int32_t lon_e7;
    bool ok = terrain_float_to_e7(lat_deg, lon_deg, &lat_e7, &lon_e7);
    if (ok) {
        ok = mcu_geo_terrain_hae_e7_m(tile, lat_e7, lon_e7, hae_m_out);
    }
    return ok;
}

/* @implements REQ-TER-LLR-016 */
bool mcu_geo_terrain_block_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                                    float *max_hae_m_out)
{
    if ((tile == NULL) || (max_hae_m_out == NULL)) {
        return false;
    }
    unsigned r;
    unsigned c;
    if (!terrain_locate_cell(tile, lat_e7, lon_e7, &r, &c)) {
        return false;
    }
    unsigned b = tile->block_size;
    unsigned tr = r / b;
    unsigned tc = c / b;
    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
        *max_hae_m_out = (float)hdr.bmax_q * tile->q_step_m;
        return true;
    }
    return terrain_decode_block_max_m(tile, &hdr, tr, tc, max_hae_m_out);
}

/* @implements REQ-TER-LLR-016 */
bool mcu_geo_terrain_block_max_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                                 float *max_hae_m_out)
{
    int32_t lat_e7;
    int32_t lon_e7;
    bool ok = terrain_float_to_e7(lat_deg, lon_deg, &lat_e7, &lon_e7);
    if (ok) {
        ok = mcu_geo_terrain_block_max_e7_m(tile, lat_e7, lon_e7, max_hae_m_out);
    }
    return ok;
}

/* @implements REQ-TER-LLR-017 */
bool mcu_geo_terrain_box_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_s_e7,
                                  int32_t lat_n_e7, int32_t lon_w_e7, int32_t lon_e_e7,
                                  float *max_hae_m_out)
{
    if ((tile == NULL) || (max_hae_m_out == NULL)) {
        return false;
    }
    if ((lat_s_e7 > lat_n_e7) || (lat_n_e7 < tile->lat_south_e7) ||
        (lat_s_e7 > tile->lat_north_e7)) {
        return false;
    }

    uint32_t bw = terrain_norm_lon_e7(lon_w_e7);
    uint32_t be = terrain_norm_lon_e7(lon_e_e7);
    uint32_t box_span = (be >= bw) ? (be - bw) : ((MCU_GEO_DEG360_E7 - bw) + be);
    if (box_span > MCU_GEO_DEG180_E7) {
        return false;
    }

    uint32_t tw = tile->lon_west_u;
    uint32_t rel_w = (bw >= tw) ? (bw - tw) : ((MCU_GEO_DEG360_E7 - tw) + bw);
    uint32_t clip_w;
    uint32_t clip_e;
    if (rel_w <= tile->span_e7) {
        clip_w = rel_w;
        clip_e = (box_span >= (tile->span_e7 - rel_w)) ? tile->span_e7 : (rel_w + box_span);
    } else {
        uint32_t wrap_dist = MCU_GEO_DEG360_E7 - rel_w;
        if (box_span < wrap_dist) {
            return false;
        }
        uint32_t over = box_span - wrap_dist;
        clip_w = 0U;
        clip_e = (over > tile->span_e7) ? tile->span_e7 : over;
    }

    int32_t clip_s = (lat_s_e7 < tile->lat_south_e7) ? tile->lat_south_e7 : lat_s_e7;
    int32_t clip_n = (lat_n_e7 > tile->lat_north_e7) ? tile->lat_north_e7 : lat_n_e7;

    int32_t dlat_i0 = tile->lat_north_e7 - clip_n;
    int32_t dlat_i1 = tile->lat_north_e7 - clip_s;
    uint32_t dlat_n0 = (uint32_t)dlat_i0;
    uint32_t dlat_n1 = (uint32_t)dlat_i1;
    unsigned r0 = (unsigned)((dlat_n0 >= tile->span_e7)
                                 ? ((uint32_t)tile->rows - 1U)
                                 : terrain_scale_index(dlat_n0, tile->row_num, tile->row_den,
                                                       tile->rows));
    unsigned r1 = (unsigned)((dlat_n1 >= tile->span_e7)
                                 ? ((uint32_t)tile->rows - 1U)
                                 : terrain_scale_index(dlat_n1, tile->row_num, tile->row_den,
                                                       tile->rows));
    unsigned c0 = (unsigned)((clip_w >= tile->span_e7)
                                 ? ((uint32_t)tile->cols - 1U)
                                 : terrain_scale_index(clip_w, tile->col_num, tile->col_den,
                                                       tile->cols));
    unsigned c1 = (unsigned)((clip_e >= tile->span_e7)
                                 ? ((uint32_t)tile->cols - 1U)
                                 : terrain_scale_index(clip_e, tile->col_num, tile->col_den,
                                                       tile->cols));

    unsigned b = tile->block_size;
    unsigned tr0 = r0 / b;
    unsigned tr1 = r1 / b;
    unsigned tc0 = c0 / b;
    unsigned tc1 = c1 / b;

    if ((tr0 == 0U) && ((tr1 + 1U) == tile->nt_r) && (tc0 == 0U) && ((tc1 + 1U) == tile->nt_c)) {
        *max_hae_m_out = (float)tile->tile_max_q * tile->q_step_m;
        return true;
    }

    bool has_bmax = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U;
    bool have_best = false;
    float best_m = 0.0f;

    for (unsigned tr = tr0; tr <= tr1; ++tr) {
        unsigned sub = tc0 / tile->sub_stride;
        uint32_t pos;
        if ((!terrain_read_chk(tile, ((size_t)tr * tile->sub_count) + sub, &pos)) ||
            (pos >= tile->max_bits)) {
            return false;
        }
        int32_t run = 0;
        unsigned start_tc = sub * tile->sub_stride;
        terrain_block_hdr_t hdr;
        for (unsigned t = start_tc; t < tc0; ++t) {
            if (!terrain_read_block_hdr(tile, &pos, &run, &hdr)) {
                return false;
            }
            pos += hdr.ac_bits;
        }
        unsigned next_chk_tc = start_tc + tile->sub_stride;
        for (unsigned tc = tc0; tc <= tc1; ++tc) {
            if (tc == next_chk_tc) {
                ++sub;
                if ((!terrain_read_chk(tile, ((size_t)tr * tile->sub_count) + sub, &pos)) ||
                    (pos >= tile->max_bits)) {
                    return false;
                }
                run = 0;
                next_chk_tc += tile->sub_stride;
            }
            if (!terrain_read_block_hdr(tile, &pos, &run, &hdr)) {
                return false;
            }
            float bmax_m;
            if (has_bmax) {
                bmax_m = (float)hdr.bmax_q * tile->q_step_m;
            } else if (!terrain_decode_block_max_m(tile, &hdr, tr, tc, &bmax_m)) {
                return false;
            } else {
                /* bmax_m populated by terrain_decode_block_max_m. */
            }
            if ((!have_best) || (bmax_m > best_m)) {
                best_m = bmax_m;
                have_best = true;
            }
            pos = hdr.pos + hdr.ac_bits;
        }
    }

    *max_hae_m_out = best_m;
    return true;
}

/* @implements REQ-TER-LLR-018 */
bool mcu_geo_terrain_decode_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                  int16_t *out_q)
{
    if ((tile == NULL) || (out_q == NULL) || (tr >= tile->nt_r) || (tc >= tile->nt_c) ||
        ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U)) {
        return false;
    }

    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }
    unsigned mode = MCU_GEO_MODE_DPCM_MED;
    if (hdr.ac_bits != 0U) {
        if (hdr.ac_bits < 2U) {
            return false;
        }
        uint32_t mw;
        if (!terrain_peek25(tile, hdr.pos, &mw)) {
            return false;
        }
        mode = (unsigned)(mw & 3U);
        if (mode > MCU_GEO_MODE_DPCM_SLOPE) {
            return false;
        }
    }
    return terrain_decode_dpcm_q(tile, &hdr, mode, 0U, 0U, 0U, 0U, true, out_q, tile->block_size,
                                 NULL);
}

/* @implements REQ-TER-LLR-018 */
bool mcu_geo_terrain_decode_block_m(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                    float *out_hae_m)
{
    if ((tile == NULL) || (out_hae_m == NULL) || (tr >= tile->nt_r) || (tc >= tile->nt_c)) {
        return false;
    }

    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }

    unsigned b = tile->block_size;
    unsigned total = b * b;
    bool has_base = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U;

    if ((hdr.ac_bits == 0U) && (!has_base)) {
        float cval = (float)hdr.dc * tile->q_step_m;
        for (unsigned i = 0U; i < total; ++i) {
            out_hae_m[i] = cval;
        }
        return true;
    }
    if ((hdr.ac_bits > 0U) && (hdr.ac_bits < 2U)) {
        return false;
    }

    terrain_base_patch_t bp;
    if (!terrain_base_patch_init(tile, tr, tc, &bp)) {
        return false;
    }
    unsigned r0 = tr * b;
    unsigned c0 = tc * b;

    if (hdr.ac_bits == 0U) {
        unsigned idx = 0U;
        for (unsigned y = 0U; y < b; ++y) {
            for (unsigned x = 0U; x < b; ++x) {
                if (!terrain_base_patch_pred_m(&bp, r0 + y, c0 + x, &out_hae_m[idx])) {
                    return false;
                }
                idx += 1U;
            }
        }
        return true;
    }

    uint32_t mw;
    if (!terrain_peek25(tile, hdr.pos, &mw)) {
        return false;
    }
    unsigned mode = (unsigned)(mw & 3U);

    if (mode == MCU_GEO_MODE_DCT_GUARD) {
        return terrain_decode_dct_block_m(tile, &hdr, &bp, tr, tc, out_hae_m);
    }

    if (mode == MCU_GEO_MODE_SPARSE_FIX) {
        if (!has_base) {
            return false;
        }
        uint32_t pos = hdr.pos + 2U;
        uint32_t end_pos = hdr.pos + hdr.ac_bits;
        unsigned nz_slot = 0U;
        int32_t nz_err = 0;
        if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &nz_slot, &nz_err)) {
            return false;
        }
        float gstep = 0.5f * tile->q_step_m;
        unsigned idx = 0U;
        for (unsigned y = 0U; y < b; ++y) {
            for (unsigned x = 0U; x < b; ++x) {
                float pred_m;
                if (!terrain_base_patch_pred_m(&bp, r0 + y, c0 + x, &pred_m)) {
                    return false;
                }
                if ((idx + 1U) == nz_slot) {
                    pred_m += (float)nz_err * gstep;
                    if (!terrain_sparse_advance(tile, &pos, end_pos, total + 1U, &nz_slot,
                                                &nz_err)) {
                        return false;
                    }
                }
                out_hae_m[idx] = pred_m;
                idx += 1U;
            }
        }
        return true;
    }

    return terrain_decode_dpcm_m(tile, &hdr, &bp, mode, tr, tc, out_hae_m, NULL);
}

/* @implements REQ-TER-LLR-018 */
bool mcu_geo_terrain_decode_tile(const mcu_geo_terrain_t *tile, int16_t *out_q)
{
    if ((tile == NULL) || (out_q == NULL) ||
        ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U)) {
        return false;
    }

    unsigned b = tile->block_size;
    size_t stride = tile->cols;
    for (unsigned tr = 0U; tr < tile->nt_r; ++tr) {
        unsigned sub = 0U;
        uint32_t pos;
        if ((!terrain_read_chk(tile, (size_t)tr * tile->sub_count, &pos)) ||
            (pos >= tile->max_bits)) {
            return false;
        }
        int32_t run = 0;
        unsigned next_chk_tc = tile->sub_stride;
        for (unsigned tc = 0U; tc < tile->nt_c; ++tc) {
            if (tc == next_chk_tc) {
                ++sub;
                if ((!terrain_read_chk(tile, ((size_t)tr * tile->sub_count) + sub, &pos)) ||
                    (pos >= tile->max_bits)) {
                    return false;
                }
                run = 0;
                next_chk_tc += tile->sub_stride;
            }
            terrain_block_hdr_t hdr;
            if (!terrain_read_block_hdr(tile, &pos, &run, &hdr)) {
                return false;
            }
            unsigned mode = MCU_GEO_MODE_DPCM_MED;
            if (hdr.ac_bits != 0U) {
                if (hdr.ac_bits < 2U) {
                    return false;
                }
                uint32_t mw;
                if (!terrain_peek25(tile, hdr.pos, &mw)) {
                    return false;
                }
                mode = (unsigned)(mw & 3U);
                if (mode > MCU_GEO_MODE_DPCM_SLOPE) {
                    return false;
                }
            }
            int16_t *dst = &out_q[((size_t)(tr * b) * stride) + (size_t)(tc * b)];
            if (!terrain_decode_dpcm_q(tile, &hdr, mode, 0U, 0U, 0U, 0U, true, dst, stride, NULL)) {
                return false;
            }
            pos = hdr.pos + hdr.ac_bits;
        }
    }
    return true;
}

#ifdef MCU_GEO_ENABLE_TEST_HOOKS
/* Coverage-only hooks to exercise retained defensive guards on private/internal helpers. */
float mcu_geo_test_wrap_lon_360_large(float lon_deg);
uint32_t mcu_geo_test_read_urice(const uint32_t *buf, uint32_t *pos, unsigned k);
unsigned mcu_geo_test_sparse_entry(uint32_t raw, unsigned *step, float *val);
uint32_t mcu_geo_test_terrain_scale_index(uint32_t delta, uint32_t num, uint32_t den,
                                          uint32_t limit);
bool mcu_geo_test_terrain_win_peek25(const mcu_geo_terrain_t *tile, uint32_t bit_pos,
                                     uint32_t *w_out);
bool mcu_geo_test_terrain_decode_dpcm_q(const mcu_geo_terrain_t *tile, uint32_t pos,
                                        uint32_t ac_bits, int32_t dc, unsigned mode, unsigned ly0,
                                        unsigned lx0, unsigned ly1, unsigned lx1, bool full_block,
                                        int16_t *out_q, size_t out_stride, int16_t q_win[4]);

/* @implements REQ-TER-LLR-014 */
float mcu_geo_test_wrap_lon_360_large(float lon_deg)
{
    return mcu_geo_wrap_lon_360_large(lon_deg);
}

/* @implements REQ-TER-LLR-014 */
uint32_t mcu_geo_test_read_urice(const uint32_t *buf, uint32_t *pos, unsigned k)
{
    return mcu_geo_read_urice(buf, pos, k);
}

/* @implements REQ-TER-LLR-014 */
unsigned mcu_geo_test_sparse_entry(uint32_t raw, unsigned *step, float *val)
{
    return mcu_geo_sparse_entry(raw, step, val);
}

/* @implements REQ-TER-LLR-014 */
uint32_t mcu_geo_test_terrain_scale_index(uint32_t delta, uint32_t num, uint32_t den,
                                          uint32_t limit)
{
    return terrain_scale_index(delta, num, den, limit);
}

/* @implements REQ-TER-LLR-014 */
bool mcu_geo_test_terrain_win_peek25(const mcu_geo_terrain_t *tile, uint32_t bit_pos,
                                     uint32_t *w_out)
{
    return terrain_win_peek25(tile, bit_pos, w_out);
}

/* @implements REQ-TER-LLR-014 */
bool mcu_geo_test_terrain_decode_dpcm_q(const mcu_geo_terrain_t *tile, uint32_t pos,
                                        uint32_t ac_bits, int32_t dc, unsigned mode, unsigned ly0,
                                        unsigned lx0, unsigned ly1, unsigned lx1, bool full_block,
                                        int16_t *out_q, size_t out_stride, int16_t q_win[4])
{
    terrain_block_hdr_t hdr;
    hdr.pos = pos;
    hdr.ac_bits = ac_bits;
    hdr.dc = dc;
    hdr.bmax_q = dc;
    return terrain_decode_dpcm_q(tile, &hdr, mode, ly0, lx0, ly1, lx1, full_block, out_q,
                                 out_stride, q_win);
}
#endif
