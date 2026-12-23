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
#define MCU_GEO_MODE_FLAT       4U /* no payload: constant DC, or base surface only */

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
    uint64_t prod = (uint64_t)delta * (uint64_t)num;
    uint32_t q;
    if (prod <= 0xffffffffULL) {
        q = (uint32_t)prod / den;
    } else {
        /* Exact 16-bit restoring division (quotient <= limit <= 65535); avoids __aeabi_uldivmod. */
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
    return (q >= limit) ? (limit - 1U) : q;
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
    /* The far edges (delta == span) land on index rows / cols, which terrain_scale_index clamps. */
    *r_out = (unsigned)terrain_scale_index((uint32_t)dlat_i, tile->row_num, tile->row_den,
                                           tile->rows);
    *c_out = (unsigned)terrain_scale_index(dlon, tile->col_num, tile->col_den, tile->cols);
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

/* Symmetric round-to-nearest division by 4 (matches encoder slope predictor), |num| < 2^20.
 * The bias keeps the shifted operand positive; ties round away from zero. */
/* @implements REQ-TER-LLR-007 */
static inline int32_t terrain_round_div4(int32_t num)
{
    uint32_t u = (uint32_t)num;
    uint32_t biased = ((u + 0x00100002U) - (u >> 31U)) >> 2U;
    return (int32_t)biased - 0x00040000;
}

/* cos(3 deg * p) for a phase p in [0, 120), from an exact quarter-wave table.  The DCT-II basis
 * cos(pi * k * (2 * i + 1) / (2 * B)) has phase k * (2 * i + 1) * (30 / B) modulo 120. */
/* @implements REQ-TER-LLR-007 */
static float terrain_cos_3deg(unsigned p)
{
    static const float terrain_cos_tab[31] = {
        1.0f, 0.99862951f, 0.994521916f, 0.987688363f, 0.978147626f,
        0.965925813f, 0.95105654f, 0.933580399f, 0.91354543f, 0.891006529f,
        0.866025388f, 0.838670552f, 0.809017003f, 0.777145982f, 0.74314481f,
        0.707106769f, 0.669130623f, 0.629320383f, 0.587785244f, 0.544639051f,
        0.5f, 0.453990489f, 0.406736642f, 0.35836795f, 0.309017003f,
        0.258819044f, 0.207911685f, 0.156434461f, 0.104528464f, 0.0523359552f,
        0.0f,
    };
    unsigned q = (p > 60U) ? (120U - p) : p;
    return (q > 30U) ? (-terrain_cos_tab[60U - q]) : terrain_cos_tab[q];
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
    const unsigned avail = MCU_GEO_PEEK_AVAIL;
    const uint32_t valid_mask = MCU_GEO_PEEK_MASK;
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

/* Cursor over a SPARSE (gap, signed value) list occupying bits [pos, end_pos). */
typedef struct {
    uint32_t pos;
    uint32_t end_pos;
    unsigned slot; /* 1-based slot of the current entry; the caller's slot_limit once exhausted */
    int32_t val;
} terrain_sparse_t;

/* Read the next (gap, signed value) entry (slot < slot_limit), or set slot = slot_limit at the
 * end of the list. */
/* @implements REQ-TER-LLR-009 */
static bool terrain_sparse_advance(const mcu_geo_terrain_t *tile, terrain_sparse_t *sp,
                                   unsigned slot_limit)
{
    const unsigned avail = MCU_GEO_PEEK_AVAIL;
    uint32_t p = sp->pos;
    uint32_t end_pos = sp->end_pos;
    if (p >= end_pos) {
        sp->slot = slot_limit;
        return true;
    }

    uint32_t w;
    if ((!terrain_peek25(tile, p, &w)) || ((w & 0x00000fffU) == 0U)) {
        return false;
    }
    unsigned gz = mcu_geo_ctz32(w);
    unsigned gbits = (2U * gz) + 1U;
    uint32_t g_one = ((uint32_t)1U) << gz;
    uint32_t step = g_one | ((w >> (gz + 1U)) & (g_one - 1U));
    if (((gbits + 2U) > (end_pos - p)) || (step >= (slot_limit - sp->slot))) {
        return false;
    }
    p += gbits;

    /* Magnitude prefix capped at 12 zeros (|val| <= 4095); re-peek when the code may be cut off. */
    uint32_t vw = w >> gbits;
    unsigned vz = mcu_geo_ctz32(vw | 0x00001000U);
    if ((gbits + (2U * vz) + 2U) > avail) {
        if (!terrain_peek25(tile, p, &vw)) {
            return false;
        }
        vz = mcu_geo_ctz32(vw | 0x00001000U);
    }
    unsigned vbits = (2U * vz) + 2U;
    if ((vz >= 12U) || (vbits > (end_pos - p))) {
        return false;
    }
    uint32_t v_one = ((uint32_t)1U) << vz;
    uint32_t mag = v_one | ((vw >> (vz + 1U)) & (v_one - 1U));
    bool neg = ((vw >> (vbits - 1U)) & 1U) != 0U;

    sp->pos = p + vbits;
    sp->slot += step;
    sp->val = neg ? (-(int32_t)mag) : (int32_t)mag;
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

/* Sequential block-header cursor along one block row. */
typedef struct {
    uint32_t pos;
    int32_t run;
    unsigned tr;
    unsigned tc; /* next block to read */
} terrain_cursor_t;

/* Read the header of block (tr, tc), resynchronising at checkpoints, and step past its payload. */
/* @implements REQ-TER-LLR-010 */
static bool terrain_next_block(const mcu_geo_terrain_t *tile, terrain_cursor_t *cur,
                               terrain_block_hdr_t *hdr)
{
    unsigned sub = cur->tc / tile->sub_stride;
    if ((sub * tile->sub_stride) == cur->tc) {
        if ((!terrain_read_chk(tile, ((size_t)cur->tr * tile->sub_count) + sub, &cur->pos)) ||
            (cur->pos >= tile->max_bits)) {
            return false;
        }
        cur->run = 0;
    }
    if (!terrain_read_block_hdr(tile, &cur->pos, &cur->run, hdr)) {
        return false;
    }
    cur->pos += hdr->ac_bits;
    cur->tc += 1U;
    return true;
}

/* Seek from the nearest checkpoint in block row tr to block (tr, tc) and parse its header. */
/* @implements REQ-TER-LLR-010 */
static bool terrain_seek_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                               terrain_cursor_t *cur, terrain_block_hdr_t *hdr)
{
    cur->pos = 0U;
    cur->run = 0;
    cur->tr = tr;
    cur->tc = tc - (tc % tile->sub_stride);
    bool ok;
    do {
        ok = terrain_next_block(tile, cur, hdr);
    } while (ok && (cur->tc <= tc));
    return ok;
}

/* DPCM stream state (modes 0=DPCM_MED and 1=DPCM_SLOPE, SPARSE or RICE).  Decoded rows live in
 * buf[(y & row_mask) * stride]: row_mask == 1 keeps two rolling rows (row y overwrites row y - 2
 * in place), row_mask == ~0 writes a whole block. */
typedef struct {
    const mcu_geo_terrain_t *tile;
    terrain_sparse_t sp; /* RICE uses only pos and end_pos */
    int16_t *buf;
    size_t stride;
    unsigned row_mask;
    int32_t dc;
    unsigned first_slot; /* 1 if cell (0, 0) is coded (HAS_BASE), 0 if it is the header DC */
    unsigned slot_limit;
    unsigned k;
    bool is_rice;
    bool is_slope;
} terrain_dpcm_st_t;

/* Parse the mode, coding and Rice(k) fields of a DPCM payload; rejects non-DPCM modes. */
/* @implements REQ-TER-LLR-011 */
static bool terrain_dpcm_init(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                              int16_t *buf, size_t stride, unsigned row_mask,
                              terrain_dpcm_st_t *st)
{
    uint32_t w;
    if ((hdr->ac_bits < 3U) || (!terrain_peek25(tile, hdr->pos, &w)) ||
        ((w & 3U) > MCU_GEO_MODE_DPCM_SLOPE)) {
        return false;
    }
    st->tile = tile;
    st->sp.pos = hdr->pos + 3U;
    st->sp.end_pos = hdr->pos + hdr->ac_bits;
    st->sp.slot = 0U;
    st->sp.val = 0;
    st->buf = buf;
    st->stride = stride;
    st->row_mask = row_mask;
    st->dc = hdr->dc;
    st->k = (unsigned)((w >> 3U) & 0x0fU);
    st->is_rice = (w & 4U) != 0U;
    st->is_slope = (w & 3U) == MCU_GEO_MODE_DPCM_SLOPE;
    st->first_slot = 0U;
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U) {
        st->first_slot = 1U;
    }
    st->slot_limit = ((unsigned)tile->block_size * tile->block_size) + st->first_slot;
    bool ok;
    if (st->is_rice) {
        st->sp.pos += 4U;
        ok = (st->sp.pos <= st->sp.end_pos) && (st->k <= MCU_GEO_MAX_K);
    } else {
        ok = terrain_sparse_advance(tile, &st->sp, st->slot_limit);
    }
    return ok;
}

/* Decode n consecutive Rice(k) residuals into err[]. */
/* @implements REQ-TER-LLR-009 */
static bool terrain_read_rice_row(const mcu_geo_terrain_t *tile, terrain_sparse_t *sp, unsigned k,
                                  unsigned n, int32_t *err)
{
    const unsigned avail = MCU_GEO_PEEK_GUARD;
    const uint32_t *bits = tile->bits;
    uint32_t end_pos = sp->end_pos;
    uint32_t pos = sp->pos;
    uint32_t mapped_end = (tile->read_fn == NULL) ? end_pos : 0U; /* 0 with windowed storage */
    uint32_t rmask = (((uint32_t)1U) << k) - 1U;
    for (unsigned i = 0U; i < n; ++i) {
        uint32_t w;
        if (pos < mapped_end) {
            w = MCU_GEO_PEEK25(bits, pos);
        } else {
            uint32_t win_w;
            if ((pos >= end_pos) || (!terrain_peek25(tile, pos, &win_w))) {
                return false;
            }
            w = win_w;
        }
        /* The guard bit bounds z, so an all-ones window takes the long-code path. */
        unsigned z = mcu_geo_ctz32((~w) | (((uint32_t)1U) << avail)) + 1U;
        uint32_t u;
        if ((z + k) <= avail) {
            u = ((((uint32_t)z) - 1U) << k) | ((w >> z) & rmask);
            pos += z + k;
        } else {
            uint32_t long_pos = pos;
            uint32_t long_u;
            if (!terrain_read_urice(tile, &long_pos, end_pos, k, &long_u)) {
                return false;
            }
            pos = long_pos;
            u = long_u;
        }
        err[i] = mcu_geo_unzigzag(u);
    }
    sp->pos = pos;
    return pos <= end_pos; /* false if the last symbol ran past the block payload */
}

/* Store v as int16 at row[x], fold any truncation into the sticky overflow mask, and return the
 * stored value (bounded, so a corrupt stream cannot overflow the int32 predictors). */
/* @implements REQ-TER-LLR-011 */
static inline int32_t terrain_store_q(int16_t *row, unsigned x, int32_t v, uint32_t ovf_in,
                                      uint32_t *ovf_out)
{
    int16_t q = (int16_t)v;
    row[x] = q;
    *ovf_out = ovf_in | ((uint32_t)v ^ (uint32_t)(int32_t)q);
    return q;
}

/* Decode cells [0, n_x) of row y; rows must be decoded in order from y = 0. */
/* @implements REQ-TER-LLR-011 */
static bool terrain_dpcm_row(terrain_dpcm_st_t *st, unsigned y, unsigned n_x)
{
    const mcu_geo_terrain_t *tile = st->tile;
    unsigned b = tile->block_size;
    unsigned slot = (y * b) + st->first_slot;
    int32_t err[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];

    /* Cell (0, 0) of a standalone block is the header DC and has no residual symbol. */
    unsigned skip = 0U;
    if (slot == 0U) {
        skip = 1U;
        err[0] = 0;
    }
    if (st->is_rice) {
        if (!terrain_read_rice_row(tile, &st->sp, st->k, n_x - skip, &err[skip])) {
            return false;
        }
    } else {
        for (unsigned x = skip; x < n_x; ++x) {
            int32_t e = 0;
            if ((slot + x) == st->sp.slot) {
                e = st->sp.val;
                if (!terrain_sparse_advance(tile, &st->sp, st->slot_limit)) {
                    return false;
                }
            }
            err[x] = e;
        }
    }

    /* up2 aliases cur with two rolling rows, so up2[x] must be read before cur[x] is written. */
    int16_t *cur = &st->buf[(size_t)(y & st->row_mask) * st->stride];
    const int16_t *up = &st->buf[(size_t)(((y != 0U) ? (y - 1U) : 0U) & st->row_mask) * st->stride];
    const int16_t *up2 = &st->buf[(size_t)(((y > 1U) ? (y - 2U) : 0U) & st->row_mask) * st->stride];
    uint32_t ovf; /* non-zero once any cell leaves the int16 range */
    int32_t w;
    if (y == 0U) {
        w = terrain_store_q(cur, 0U, st->dc + err[0], 0U, &ovf);
        int32_t ww = w;
        for (unsigned x = 1U; x < n_x; ++x) {
            int32_t pred = st->is_slope ? ((2 * w) - ww) : w;
            ww = w;
            w = terrain_store_q(cur, x, pred + err[x], ovf, &ovf);
        }
    } else if (!st->is_slope) {
        int32_t nw = up[0];
        w = terrain_store_q(cur, 0U, nw + err[0], 0U, &ovf);
        for (unsigned x = 1U; x < n_x; ++x) {
            int32_t n = up[x];
            w = terrain_store_q(cur, x, terrain_med(w, n, nw) + err[x], ovf, &ovf);
            nw = n;
        }
    } else {
        int32_t nw = up[0];
        int32_t n = up[1]; /* y >= 1 implies B >= 2 */
        int32_t pred0 = (y == 1U) ? nw : ((2 * nw) - (int32_t)up2[0]);
        w = terrain_store_q(cur, 0U, pred0 + err[0], 0U, &ovf);
        int32_t ww = w - ((int32_t)up[(b > 2U) ? 2U : 0U] - n); /* cancels out for B == 2 */
        for (unsigned x = 1U; x < n_x; ++x) {
            int32_t nn = (y == 1U) ? ((n + nw) - w) : (int32_t)up2[x];
            int32_t sum = (((2 * n) - nw) - nn) - ww;
            int32_t ne;
            if ((x + 1U) < b) {
                ne = up[x + 1U];
            } else if (b > 2U) {
                ne = n + (w - ww); /* right edge: extrapolate along the row */
            } else {
                ne = (4 * (n - nw)) - sum; /* B == 2: reduces to W + N - NW */
            }
            int32_t pred = w + terrain_round_div4(sum + ne);
            nw = n;
            n = ne;
            ww = w;
            w = terrain_store_q(cur, x, pred + err[x], ovf, &ovf);
        }
    }
    return ovf == 0U;
}

/* Decode the inclusive window [y0, y1] x [x0, x1] of a CONST or DPCM block into the
 * column-major buffer dst[((x - x0) * MCU_GEO_BASE_PATCH_MAX) + (y - y0)]. */
/* @implements REQ-TER-LLR-011 */
static bool terrain_decode_win_q(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                 unsigned y0, unsigned y1, unsigned x0, unsigned x1, int16_t *dst)
{
    unsigned b = tile->block_size;
    int16_t rows[2U * MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    terrain_dpcm_st_t st;
    bool coded = hdr->ac_bits != 0U;
    if (coded && (!terrain_dpcm_init(tile, hdr, rows, b, 1U, &st))) {
        return false;
    }
    for (unsigned y = coded ? 0U : y0; y <= y1; ++y) {
        if (coded && (!terrain_dpcm_row(&st, y, (y == y1) ? (x1 + 1U) : b))) {
            return false;
        }
        if (y >= y0) {
            for (unsigned x = x0; x <= x1; ++x) {
                dst[((x - x0) * MCU_GEO_BASE_PATCH_MAX) + (y - y0)] =
                    coded ? rows[((y & 1U) * b) + x] : (int16_t)hdr->dc;
            }
        }
    }
    return true;
}

/* Decode a whole standalone CONST or DPCM block into out_q with row stride `stride`. */
/* @implements REQ-TER-LLR-011 */
static bool terrain_decode_full_q(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  int16_t *out_q, size_t stride)
{
    unsigned b = tile->block_size;
    if (hdr->ac_bits == 0U) {
        for (unsigned y = 0U; y < b; ++y) {
            for (unsigned x = 0U; x < b; ++x) {
                out_q[((size_t)y * stride) + x] = (int16_t)hdr->dc;
            }
        }
        return true;
    }
    terrain_dpcm_st_t st;
    if (!terrain_dpcm_init(tile, hdr, out_q, stride, 0xffffffffU, &st)) {
        return false;
    }
    for (unsigned y = 0U; y < b; ++y) {
        if (!terrain_dpcm_row(&st, y, b)) {
            return false;
        }
    }
    return st.sp.pos == st.sp.end_pos;
}

/* Map a residual row/column index onto the base grid: returns the lower base index (clamped to
 * the grid) and the weight of the next one in exact 1/128 steps [0, 128]. */
/* @implements REQ-TER-LLR-012 */
static unsigned terrain_base_axis(unsigned idx, float scale, float off, unsigned limit,
                                  int32_t *wgt_out)
{
    unsigned last = limit - 1U;
    float f = ((float)idx * scale) + off;
    float f_max = (float)last;
    if (f < 0.0f) {
        f = 0.0f;
    } else if (f > f_max) {
        f = f_max;
    } else {
        /* f already within [0, limit - 1]. */
    }
    /* f <= 65534 < 2^24 => i0 is an exact integer, so (f - i0) < 1 and the weight is <= 128. */
    unsigned i0 = (unsigned)f;
    float wgt = ((f - (float)i0) * 128.0f) + 0.5f;
    *wgt_out = (int32_t)wgt;
    return i0;
}

/* Load base cells [r0, r1] x [c0, c1] (at most 8 x 8) into the column-major patch q from the
 * caller's decoded cache or, with zero RAM, from the 1..4 overlapping base blocks. */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_load(const mcu_geo_terrain_t *tile, unsigned r0, unsigned r1, unsigned c0,
                              unsigned c1, int16_t *q)
{
    const mcu_geo_terrain_t *base = tile->base;
    if (tile->base_cache_q != NULL) {
        for (unsigned y = r0; y <= r1; ++y) {
            const int16_t *src = &tile->base_cache_q[(size_t)y * base->cols];
            for (unsigned x = c0; x <= c1; ++x) {
                q[((x - c0) * MCU_GEO_BASE_PATCH_MAX) + (y - r0)] = src[x];
            }
        }
        return true;
    }
    unsigned bb = base->block_size;
    unsigned r = r0;
    while (r <= r1) {
        unsigned btr = r / bb;
        unsigned r_s = btr * bb;
        unsigned r_e = (r1 < (r_s + bb)) ? r1 : ((r_s + bb) - 1U);
        unsigned c = c0;
        while (c <= c1) {
            unsigned btc = c / bb;
            unsigned c_s = btc * bb;
            unsigned c_e = (c1 < (c_s + bb)) ? c1 : ((c_s + bb) - 1U);
            terrain_cursor_t cur;
            terrain_block_hdr_t hdr;
            if ((!terrain_seek_block(base, btr, btc, &cur, &hdr)) ||
                (!terrain_decode_win_q(base, &hdr, r - r_s, r_e - r_s, c - c_s, c_e - c_s,
                                       &q[((c - c0) * MCU_GEO_BASE_PATCH_MAX) + (r - r0)]))) {
                return false;
            }
            c = c_e + 1U;
        }
        r = r_e + 1U;
    }
    return true;
}

/* Compute bilinear base surface prediction (metres HAE) for residual cell (r, c). */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_pred_m(const mcu_geo_terrain_t *tile, unsigned r, unsigned c,
                                float *pred_out)
{
    const mcu_geo_terrain_t *base = tile->base;
    int32_t vi;
    int32_t ui;
    unsigned r0 = terrain_base_axis(r, tile->base_r_scale, tile->base_r_off, base->rows, &vi);
    unsigned c0 = terrain_base_axis(c, tile->base_c_scale, tile->base_c_off, base->cols, &ui);
    unsigned r1 = ((r0 + 1U) < base->rows) ? (r0 + 1U) : r0;
    unsigned c1 = ((c0 + 1U) < base->cols) ? (c0 + 1U) : c0;
    int16_t q[MCU_GEO_BASE_PATCH_MAX + 2U];
    if (!terrain_base_load(tile, r0, r1, c0, c1, q)) {
        return false;
    }
    unsigned dr = r1 - r0;
    unsigned dc = (c1 - c0) * MCU_GEO_BASE_PATCH_MAX;
    int32_t e0 = ((int32_t)q[0] * (128 - vi)) + ((int32_t)q[dr] * vi);
    int32_t e1 = ((int32_t)q[dc] * (128 - vi)) + ((int32_t)q[dc + dr] * vi);
    int32_t e = (e0 * (128 - ui)) + (e1 * ui);
    *pred_out = (float)e * (base->q_step_m * MCU_GEO_INV_16384);
    return true;
}

/*
 * Base cells and per-column weights under one residual block.  For 300 m -> 30 m (B=30) a block
 * spans at most 5x5 base cells, so every row needs only one vertical and B horizontal blends
 * after decoding the 1..4 overlapping base blocks once.
 */
typedef struct {
    unsigned row0; /* residual row / column of the block's cell (0, 0) */
    unsigned col0;
    unsigned r_lo; /* base row of q[0] */
    unsigned n_cols;
    bool use_patch;                              /* false: footprint exceeds 8x8 base cells */
    uint8_t col[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE]; /* left base column (patch-relative) */
    uint8_t wgt[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE]; /* right base column weight in 1/128 */
    int16_t q[MCU_GEO_BASE_PATCH_MAX * MCU_GEO_BASE_PATCH_MAX];
} terrain_base_patch_t;

/* @implements REQ-TER-LLR-012 */
static bool terrain_base_patch_init(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                    terrain_base_patch_t *bp)
{
    const mcu_geo_terrain_t *base = tile->base;
    unsigned b = tile->block_size;
    int32_t wgt;
    bp->row0 = tr * b;
    bp->col0 = tc * b;
    unsigned r_lo =
        terrain_base_axis(bp->row0, tile->base_r_scale, tile->base_r_off, base->rows, &wgt);
    unsigned r_hi = terrain_base_axis((bp->row0 + b) - 1U, tile->base_r_scale, tile->base_r_off,
                                      base->rows, &wgt);
    unsigned c_lo = 0U;
    unsigned c_hi = 0U;
    for (unsigned x = 0U; x < b; ++x) {
        c_hi = terrain_base_axis(bp->col0 + x, tile->base_c_scale, tile->base_c_off, base->cols,
                                 &wgt);
        if (x == 0U) {
            c_lo = c_hi;
        }
        bp->col[x] = (uint8_t)((c_hi - c_lo) & 0xffU);
        bp->wgt[x] = (uint8_t)wgt;
    }
    r_hi = ((r_hi + 1U) < base->rows) ? (r_hi + 1U) : r_hi;
    c_hi = ((c_hi + 1U) < base->cols) ? (c_hi + 1U) : c_hi;
    bp->r_lo = r_lo;
    bp->n_cols = (c_hi - c_lo) + 1U;
    bp->use_patch = ((r_hi - r_lo) < MCU_GEO_BASE_PATCH_MAX) && (bp->n_cols <= MCU_GEO_BASE_PATCH_MAX);
    /* Larger footprints fall back to per-cell base lookups. */
    return (!bp->use_patch) || terrain_base_load(tile, r_lo, r_hi, c_lo, c_hi, bp->q);
}

/* Add the bilinear base surface to residual block row y (metres HAE). */
/* @implements REQ-TER-LLR-012 */
static bool terrain_base_add_row(const mcu_geo_terrain_t *tile, const terrain_base_patch_t *bp,
                                 unsigned y, float *row_m)
{
    const mcu_geo_terrain_t *base = tile->base;
    unsigned b = tile->block_size;
    if (!bp->use_patch) {
        for (unsigned x = 0U; x < b; ++x) {
            float pred_m;
            if (!terrain_base_pred_m(tile, bp->row0 + y, bp->col0 + x, &pred_m)) {
                return false;
            }
            row_m[x] += pred_m;
        }
        return true;
    }
    int32_t vi;
    unsigned r0 = terrain_base_axis(bp->row0 + y, tile->base_r_scale, tile->base_r_off, base->rows,
                                    &vi);
    unsigned i0 = r0 - bp->r_lo;
    unsigned i1 = ((r0 + 1U) < base->rows) ? (i0 + 1U) : i0;
    int32_t e[MCU_GEO_BASE_PATCH_MAX + 1U]; /* vertical blends, last column repeated */
    for (unsigned j = 0U; j < bp->n_cols; ++j) {
        const int16_t *q = &bp->q[j * MCU_GEO_BASE_PATCH_MAX];
        e[j] = ((int32_t)q[i0] * (128 - vi)) + ((int32_t)q[i1] * vi);
        e[j + 1U] = e[j];
    }
    float scale = base->q_step_m * MCU_GEO_INV_16384;
    for (unsigned x = 0U; x < b; ++x) {
        unsigned j = bp->col[x];
        int32_t ui = bp->wgt[x];
        int32_t sum = (e[j] * (128 - ui)) + (e[j + 1U] * ui);
        row_m[x] += (float)sum * scale;
    }
    return true;
}

/* Parsed payload of any mode: DCT_GUARD coefficients and SPARSE_FIX / DCT_GUARD half-step fixes. */
typedef struct {
    unsigned mode;         /* MCU_GEO_MODE_*, or MCU_GEO_MODE_FLAT without payload */
    terrain_sparse_t coef; /* DCT_GUARD: anti-diagonal DCT-II coefficients */
    terrain_sparse_t fix;  /* half-step fixes in slot order (empty in the other modes) */
} terrain_payload_t;

/* Split a block payload into its coefficient and fix lists and load the first fix. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_open_payload(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                 terrain_payload_t *pl)
{
    unsigned b = tile->block_size;
    uint32_t end_pos = hdr->pos + hdr->ac_bits;
    pl->mode = MCU_GEO_MODE_FLAT;
    pl->fix.pos = end_pos;
    pl->fix.end_pos = end_pos;
    pl->fix.slot = 0U;
    pl->fix.val = 0;
    pl->coef = pl->fix;
    if (hdr->ac_bits != 0U) {
        uint32_t w;
        if ((hdr->ac_bits < 2U) || (!terrain_peek25(tile, hdr->pos, &w))) {
            return false;
        }
        pl->mode = (unsigned)(w & 3U);
        if (pl->mode == MCU_GEO_MODE_SPARSE_FIX) {
            if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U) {
                return false;
            }
            pl->fix.pos = hdr->pos + 2U;
        } else if (pl->mode == MCU_GEO_MODE_DCT_GUARD) {
            if ((hdr->ac_bits < 3U) || (tile->q_dct_m <= 0.0f) || ((b != 15U) && (b != 30U))) {
                return false;
            }
            pl->coef.pos = hdr->pos + 3U;
            if ((w & 4U) != 0U) {
                uint32_t dct_bits;
                if ((!terrain_read_urice(tile, &pl->coef.pos, end_pos, 8U, &dct_bits)) ||
                    (dct_bits > (end_pos - pl->coef.pos))) {
                    return false;
                }
                pl->coef.end_pos = pl->coef.pos + dct_bits;
                pl->fix.pos = pl->coef.end_pos;
            }
        } else {
            /* DPCM payloads are parsed by terrain_dpcm_init(). */
        }
    }
    return terrain_sparse_advance(tile, &pl->fix, (b * b) + 1U);
}

/* *cell = t on the first write to a spectrum column, *cell += t afterwards. */
/* @implements REQ-TER-LLR-013 */
static inline void terrain_dct_add(float *cell, float t, bool fresh)
{
    *cell = fresh ? t : (*cell + t);
}

/* Vertical IDCT of the coefficient list: accumulates horizontal row spectra for the columns u set
 * in *mask_out.  y >= B: all B rows into spec[(row * B) + u]; y < B: row y only into spec[u]. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_dct_columns(const mcu_geo_terrain_t *tile, const terrain_payload_t *pl,
                                unsigned y, float *spec, uint32_t *mask_out)
{
    unsigned b = tile->block_size;
    unsigned unit = 30U / b;
    float scale = tile->q_dct_m * (2.0f / (float)b);
    terrain_sparse_t cf = pl->coef;
    uint32_t mask = 0U;
    unsigned d = 0U;      /* anti-diagonal v + u */
    unsigned d_slot = 1U; /* slot of its first entry */
    unsigned d_len = 1U;
    for (;;) {
        if (!terrain_sparse_advance(tile, &cf, (b * b) + 1U)) {
            return false;
        }
        if (cf.slot > (b * b)) {
            break;
        }
        while ((cf.slot - d_slot) >= d_len) {
            d_slot += d_len;
            d += 1U;
            d_len = (d < b) ? (d + 1U) : (((2U * b) - 1U) - d);
        }
        unsigned v = (cf.slot - d_slot) + ((d < b) ? 0U : (d - (b - 1U)));
        unsigned u = d - v;
        float c = (float)cf.val * scale;
        if (v == 0U) {
            c *= MCU_GEO_INV_SQRT2;
        }
        if (u == 0U) {
            c *= MCU_GEO_INV_SQRT2;
        }
        bool fresh = ((mask >> u) & 1U) == 0U;
        mask |= ((uint32_t)1U) << u;
        unsigned phase = v * unit;
        if (y < b) {
            phase = (phase * ((2U * y) + 1U)) % 120U;
            terrain_dct_add(&spec[u], c * terrain_cos_3deg(phase), fresh);
        } else {
            /* Rows mirror about the block centre: T_v(B - 1 - r) = (-1)^v T_v(r). */
            float mirror = ((v & 1U) != 0U) ? -1.0f : 1.0f;
            unsigned step = 2U * phase;
            unsigned r = 0U;
            unsigned r_m = b - 1U;
            while (r <= r_m) {
                float t = c * terrain_cos_3deg(phase);
                terrain_dct_add(&spec[(r * b) + u], t, fresh);
                if (r != r_m) {
                    terrain_dct_add(&spec[(r_m * b) + u], t * mirror, fresh);
                }
                phase += step;
                phase = (phase >= 120U) ? (phase - 120U) : phase;
                r += 1U;
                r_m -= 1U;
            }
        }
    }
    *mask_out = mask;
    return true;
}

/* Horizontal IDCT of one row's spectrum (columns in mask) in place, for the mirrored column
 * pairs (x, B - 1 - x) with x in [x0, x1], adding base_m.  Each pair costs one even/odd-split
 * Clenshaw evaluation, unrolled over four coefficients. */
/* @implements REQ-TER-LLR-013 */
static void terrain_dct_row(unsigned b, uint32_t mask, float base_m, unsigned x0, unsigned x1,
                            float *row_m)
{
    float spec[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE + 2U]; /* zero-padded to a multiple of 4 */
    unsigned n = 0U;
    while ((n < b) && ((mask >> n) != 0U)) {
        for (unsigned i = 0U; i < 4U; ++i) {
            spec[n] = (((mask >> n) & 1U) != 0U) ? row_m[n] : 0.0f;
            n += 1U;
        }
    }
    for (unsigned x = x0; x <= x1; ++x) {
        unsigned phase = ((2U * x) + 1U) * (30U / b);
        float c2 = terrain_cos_3deg(2U * phase);
        float k2 = 2.0f * c2;
        float e1 = 0.0f;
        float e2 = 0.0f;
        float o1 = 0.0f;
        float o2 = 0.0f;
        for (unsigned j = n; j > 0U; j -= 4U) {
            e2 = ((k2 * e1) - e2) + spec[j - 2U];
            o2 = ((k2 * o1) - o2) + spec[j - 1U];
            e1 = ((k2 * e2) - e1) + spec[j - 4U];
            o1 = ((k2 * o2) - o1) + spec[j - 3U];
        }
        float even = base_m + (e1 - (c2 * e2));
        float odd = terrain_cos_3deg(phase) * (o1 - o2);
        row_m[x] = even + odd;
        row_m[(b - 1U) - x] = even - odd;
    }
}

/* Decode a single cell (ly, lx) of block (tr, tc) in metres HAE across all payload modes. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_cell_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  unsigned tr, unsigned tc, unsigned ly, unsigned lx,
                                  float *hae_m_out)
{
    unsigned b = tile->block_size;
    terrain_payload_t pl;
    if (!terrain_open_payload(tile, hdr, &pl)) {
        return false;
    }
    float val_m = (float)hdr->dc * tile->q_step_m;
    if (pl.mode <= MCU_GEO_MODE_DPCM_SLOPE) {
        int16_t q;
        if (!terrain_decode_win_q(tile, hdr, ly, ly, lx, lx, &q)) {
            return false;
        }
        val_m = (float)q * tile->q_step_m;
    } else if (pl.mode == MCU_GEO_MODE_DCT_GUARD) {
        float row_m[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
        uint32_t mask;
        if (!terrain_dct_columns(tile, &pl, ly, row_m, &mask)) {
            return false;
        }
        unsigned x = (lx < (b - lx)) ? lx : ((b - 1U) - lx);
        terrain_dct_row(b, mask, val_m, x, x, row_m);
        val_m = row_m[lx];
    } else {
        /* FLAT and SPARSE_FIX start from the DC (0 with HAS_BASE). */
    }
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) != 0U) {
        float pred_m;
        if (!terrain_base_pred_m(tile, (tr * b) + ly, (tc * b) + lx, &pred_m)) {
            return false;
        }
        val_m += pred_m;
    }
    unsigned slot = (ly * b) + lx + 1U;
    while (pl.fix.slot < slot) {
        if (!terrain_sparse_advance(tile, &pl.fix, (b * b) + 1U)) {
            return false;
        }
    }
    if (pl.fix.slot == slot) {
        val_m += (float)pl.fix.val * (0.5f * tile->q_step_m);
    }
    *hae_m_out = val_m;
    return true;
}

/* Decode a block row by row in metres HAE across all payload modes.  Without max_out, rows go to
 * out_m[y * B]; with max_out, out_m is a one-row scratch buffer and only the maximum is kept. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_rows_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                  const terrain_base_patch_t *bp, float *out_m, float *max_out)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;
    unsigned stride = (max_out != NULL) ? 0U : b;
    terrain_payload_t pl;
    int16_t rows_q[2U * MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    terrain_dpcm_st_t st;
    uint32_t mask = 0U;
    if (!terrain_open_payload(tile, hdr, &pl)) {
        return false;
    }
    bool is_dpcm = pl.mode <= MCU_GEO_MODE_DPCM_SLOPE;
    bool is_dct = pl.mode == MCU_GEO_MODE_DCT_GUARD;
    if ((is_dpcm && (!terrain_dpcm_init(tile, hdr, rows_q, b, 1U, &st))) ||
        (is_dct && (max_out == NULL) && (!terrain_dct_columns(tile, &pl, b, out_m, &mask)))) {
        return false;
    }

    float dc_m = (float)hdr->dc * tile->q_step_m;
    float best_m = 0.0f;
    for (unsigned y = 0U; y < b; ++y) {
        float *row_m = &out_m[y * stride];
        if (is_dpcm) {
            if (!terrain_dpcm_row(&st, y, b)) {
                return false;
            }
            for (unsigned x = 0U; x < b; ++x) {
                row_m[x] = (float)rows_q[((y & 1U) * b) + x] * tile->q_step_m;
            }
        } else if (is_dct) {
            if ((max_out != NULL) && (!terrain_dct_columns(tile, &pl, y, row_m, &mask))) {
                return false;
            }
            terrain_dct_row(b, mask, dc_m, 0U, (b - 1U) >> 1U, row_m);
        } else {
            for (unsigned x = 0U; x < b; ++x) {
                row_m[x] = dc_m;
            }
        }
        if ((bp != NULL) && (!terrain_base_add_row(tile, bp, y, row_m))) {
            return false;
        }
        unsigned slot = (y * b) + 1U;
        while (pl.fix.slot < (slot + b)) {
            row_m[pl.fix.slot - slot] += (float)pl.fix.val * (0.5f * tile->q_step_m);
            if (!terrain_sparse_advance(tile, &pl.fix, total + 1U)) {
                return false;
            }
        }
        if (max_out != NULL) {
            for (unsigned x = 0U; x < b; ++x) {
                best_m = (((x | y) == 0U) || (row_m[x] > best_m)) ? row_m[x] : best_m;
            }
            *max_out = best_m;
        }
    }
    return (!is_dpcm) || (st.sp.pos == st.sp.end_pos);
}

/* Decode block (tr, tc) with its base surface: into out_m[B * B], or (max_out != NULL) only its
 * maximum using out_m[B] as scratch. */
/* @implements REQ-TER-LLR-013 */
static bool terrain_decode_block_any(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                     unsigned tr, unsigned tc, float *out_m, float *max_out)
{
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BASE) == 0U) {
        return terrain_decode_rows_m(tile, hdr, NULL, out_m, max_out);
    }
    terrain_base_patch_t bp;
    return terrain_base_patch_init(tile, tr, tc, &bp) &&
           terrain_decode_rows_m(tile, hdr, &bp, out_m, max_out);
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

/* Block maximum in metres HAE: the inline header value (HAS_BMAX) or an exact full decode. */
/* @implements REQ-TER-LLR-016 */
static bool terrain_block_max_m(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                unsigned tr, unsigned tc, float *max_hae_m_out)
{
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
        *max_hae_m_out = (float)hdr->bmax_q * tile->q_step_m;
        return true;
    }
    float row_m[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    return terrain_decode_block_any(tile, hdr, tr, tc, row_m, max_hae_m_out);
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

    terrain_cursor_t cur;
    terrain_block_hdr_t hdr;
    return terrain_seek_block(tile, tr, tc, &cur, &hdr) &&
           terrain_decode_cell_m(tile, &hdr, tr, tc, r - (tr * b), c - (tc * b), hae_m_out);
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
    terrain_cursor_t cur;
    terrain_block_hdr_t hdr;
    return terrain_seek_block(tile, tr, tc, &cur, &hdr) &&
           terrain_block_max_m(tile, &hdr, tr, tc, max_hae_m_out);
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
    int32_t dlat_n = tile->lat_north_e7 - clip_n;
    int32_t dlat_s = tile->lat_north_e7 - clip_s;

    unsigned b = tile->block_size;
    unsigned tr0 =
        (unsigned)terrain_scale_index((uint32_t)dlat_n, tile->row_num, tile->row_den, tile->rows) / b;
    unsigned tr1 =
        (unsigned)terrain_scale_index((uint32_t)dlat_s, tile->row_num, tile->row_den, tile->rows) / b;
    unsigned tc0 =
        (unsigned)terrain_scale_index(clip_w, tile->col_num, tile->col_den, tile->cols) / b;
    unsigned tc1 =
        (unsigned)terrain_scale_index(clip_e, tile->col_num, tile->col_den, tile->cols) / b;

    if ((tr0 == 0U) && ((tr1 + 1U) == tile->nt_r) && (tc0 == 0U) && ((tc1 + 1U) == tile->nt_c)) {
        *max_hae_m_out = (float)tile->tile_max_q * tile->q_step_m;
        return true;
    }

    bool have_best = false;
    float best_m = 0.0f;
    for (unsigned tr = tr0; tr <= tr1; ++tr) {
        terrain_cursor_t cur;
        terrain_block_hdr_t hdr;
        bool ok = terrain_seek_block(tile, tr, tc0, &cur, &hdr);
        for (unsigned tc = tc0; tc <= tc1; ++tc) {
            if (tc != tc0) {
                ok = terrain_next_block(tile, &cur, &hdr);
            }
            float bmax_m;
            if ((!ok) || (!terrain_block_max_m(tile, &hdr, tr, tc, &bmax_m))) {
                return false;
            }
            if ((!have_best) || (bmax_m > best_m)) {
                best_m = bmax_m;
                have_best = true;
            }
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
    terrain_cursor_t cur;
    terrain_block_hdr_t hdr;
    return terrain_seek_block(tile, tr, tc, &cur, &hdr) &&
           terrain_decode_full_q(tile, &hdr, out_q, tile->block_size);
}

/* @implements REQ-TER-LLR-018 */
bool mcu_geo_terrain_decode_block_m(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                    float *out_hae_m)
{
    if ((tile == NULL) || (out_hae_m == NULL) || (tr >= tile->nt_r) || (tc >= tile->nt_c)) {
        return false;
    }
    terrain_cursor_t cur;
    terrain_block_hdr_t hdr;
    return terrain_seek_block(tile, tr, tc, &cur, &hdr) &&
           terrain_decode_block_any(tile, &hdr, tr, tc, out_hae_m, NULL);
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
        terrain_cursor_t cur = {0U, 0, tr, 0U};
        while (cur.tc < tile->nt_c) {
            int16_t *dst = &out_q[((size_t)(tr * b) * stride) + (size_t)(cur.tc * b)];
            terrain_block_hdr_t hdr;
            if ((!terrain_next_block(tile, &cur, &hdr)) ||
                (!terrain_decode_full_q(tile, &hdr, dst, stride))) {
                return false;
            }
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
#endif

