/*
 * Random-access compressed WGS84 HAE terrain elevation decoder (MGT1 format) for sfwa/mcu-geo.
 * MIT licence.
 *
 * Format overview:
 *   - 9-word (36-byte) little-endian uint32_t header (magic "MGT1", exact degE7 bounds, grid
 *     dimensions, block size B in [1, 16], checkpoint stride, Rice parameters, flags, tile
 *     min/max, quantization step in mm, bitstream word count).
 *   - Checkpoint table: uint32_t chk_off[nt_r * sub_count] giving absolute bit offsets into bits[].
 *   - Bitstream: uint32_t bits[bit_words] ending with a zero guard word.
 *   - Each B x B block stores:
 *       1. dc_diff    : signed Rice(k_dc) delta from previous block DC (reset to 0 at checkpoints).
 *       2. bmax_delta : [if HAS_BMAX] unsigned Rice(k_max) (block_max_q - dc_q) for O(1) TAWS max.
 *       3. ac_bits    : unsigned Rice(k_ac) payload length in bits (0 => constant block == dc).
 *       4. payload    : [if ac_bits > 0] 1-bit mode:
 *                       mode 0 (SPARSE): ueg0(gap) + ueg0(|e|-1) + sign for nonzero MED residuals.
 *                       mode 1 (RICE)  : 4-bit k + signed Rice(k) for all B*B - 1 MED residuals.
 *
 * Zero heap allocation, zero static RAM, zero libm/libc calls, naturally 4-byte-aligned loads
 * (safe under Cortex-M7 CCR.UNALIGN_TRP=1), and rolling 1-row stack decoding (32 B row buffer).
 */
#include "mcu_geo_internal.h"

#define MCU_GEO_DEG360_E7 3600000000U
#define MCU_GEO_DEG180_E7 1800000000U
#define MCU_GEO_DEG90_E7  900000000
#define MCU_GEO_MAX_K     13U
#define MCU_GEO_MAX_URICE 0x001fffffU /* > max valid zigzag int16 delta & max block ac_bits */

static uint32_t terrain_gcd(uint32_t a, uint32_t b)
{
    while (b != 0U) {
        uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* Map any int32_t longitude in 1e-7 deg ([-214.748, +214.748] deg) into [0, 3600000000). */
static inline uint32_t terrain_norm_lon_e7(int32_t lon_e7)
{
    if (lon_e7 >= 0) {
        return (uint32_t)lon_e7;
    }
    return (uint32_t)lon_e7 + MCU_GEO_DEG360_E7;
}

/* Exact floor(delta * num / den) clamped to [0, limit - 1] with zero 64-bit division calls. */
static uint32_t terrain_scale_index(uint32_t delta, uint32_t num, uint32_t den, uint32_t limit)
{
    if (delta == 0U) {
        return 0U;
    }
    uint64_t prod = (uint64_t)delta * (uint64_t)num;
    uint32_t q;
    if (prod <= 0xffffffffULL) {
        q = (uint32_t)prod / den;
    } else {
        /* Exact 16-bit restoring division (quotient < limit <= 65535); avoids __aeabi_uldivmod. */
        q = 0U;
        for (unsigned sh = 16U; sh-- > 0U;) {
            uint64_t sub = (uint64_t)den << sh;
            if (prod >= sub) {
                prod -= sub;
                q |= 1U << sh;
            }
        }
    }
    return (q >= limit) ? (limit - 1U) : q;
}

/* Reject NaN / Inf and convert float32 degrees (with lon wrapped modulo 360) to 1e-7 deg. */
static bool terrain_float_to_e7(float lat_deg, float lon_deg, int32_t *lat_e7, int32_t *lon_e7)
{
    union {
        float f;
        uint32_t u;
    } vl, vo;
    vl.f = lat_deg;
    vo.f = lon_deg;
    if ((vl.u & 0x7f800000U) == 0x7f800000U || (vo.u & 0x7f800000U) == 0x7f800000U) {
        return false;
    }
    if (lat_deg < -90.0f || lat_deg > 90.0f) {
        return false;
    }
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);
    if (lon_deg >= 180.0f) {
        lon_deg -= 360.0f;
    }
    /* Split integer degrees so the fractional part retains full 24-bit float32 precision. */
    int32_t la_w = (int32_t)lat_deg;
    float la_s = (lat_deg - (float)la_w) * 1e7f;
    int32_t la_f = (int32_t)(la_s + (la_s >= 0.0f ? 0.5f : -0.5f));
    *lat_e7 = la_w * 10000000 + la_f;

    int32_t lo_w = (int32_t)lon_deg;
    float lo_s = (lon_deg - (float)lo_w) * 1e7f;
    int32_t lo_f = (int32_t)(lo_s + (lo_s >= 0.0f ? 0.5f : -0.5f));
    *lon_e7 = lo_w * 10000000 + lo_f;
    return true;
}

/* Map (lat_e7, lon_e7) to grid cell (r, c), returning false if outside the tile footprint. */
static bool terrain_locate_cell(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                                unsigned *r_out, unsigned *c_out)
{
    if (lat_e7 < tile->lat_south_e7 || lat_e7 > tile->lat_north_e7) {
        return false;
    }
    uint32_t u_lon = terrain_norm_lon_e7(lon_e7);
    uint32_t dlon = (u_lon >= tile->lon_west_u)
                        ? (u_lon - tile->lon_west_u)
                        : (MCU_GEO_DEG360_E7 - tile->lon_west_u + u_lon);
    if (dlon > tile->span_e7) {
        return false;
    }
    uint32_t dlat_n = (uint32_t)(tile->lat_north_e7 - lat_e7);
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
static inline int32_t terrain_med(int32_t w, int32_t n, int32_t nw)
{
    int32_t mn = (w < n) ? w : n;
    int32_t mx = (w < n) ? n : w;
    if (nw >= mx) {
        return mn;
    }
    if (nw <= mn) {
        return mx;
    }
    return w + n - nw;
}

/* Bounds-checked single-peek unsigned Golomb-Rice reader (0 <= k <= 13). */
static bool terrain_read_urice(const uint32_t *bits, uint32_t *pos, uint32_t limit, unsigned k,
                               uint32_t *val_out)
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
        uint32_t w = mcu_geo_peek25(bits, p);
        uint32_t inv = (~w) & valid_mask;
        if (inv != 0U) {
            unsigned z = mcu_geo_ctz32(inv);
            qv += z;
            uint32_t total = z + 1U + k;
            if (total > limit - p || qv > (MCU_GEO_MAX_URICE >> k)) {
                return false;
            }
            if (k == 0U) {
                *pos = p + z + 1U;
                *val_out = qv;
                return true;
            }
            if (total <= avail) {
                uint32_t rem = (w >> (z + 1U)) & ((1U << k) - 1U);
                *pos = p + total;
                *val_out = (qv << k) | rem;
                return true;
            }
            p += z + 1U;
            uint32_t rem = mcu_geo_peek25(bits, p) & ((1U << k) - 1U);
            *pos = p + k;
            *val_out = (qv << k) | rem;
            return true;
        }
        if (avail >= limit - p || qv > (MCU_GEO_MAX_URICE >> k)) {
            return false;
        }
        qv += avail;
        p += avail;
    }
}

/* Bounds-checked signed zigzag Golomb-Rice reader (0 <= k <= 13). */
static inline bool terrain_read_rice(const uint32_t *bits, uint32_t *pos, uint32_t limit,
                                     unsigned k, int32_t *val_out)
{
    uint32_t u;
    if (!terrain_read_urice(bits, pos, limit, k, &u)) {
        return false;
    }
    *val_out = mcu_geo_unzigzag(u);
    return true;
}

/* Fast inline signed Rice(k) reader for inner pixel loops (single-peek fast path; falls back
 * to terrain_read_urice on rare multi-word unary runs or split remainders). */
static inline bool terrain_read_rice_fast(const uint32_t *bits, uint32_t *pos, uint32_t limit,
                                          unsigned k, uint32_t rmask, int32_t *val_out)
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
    uint32_t w = mcu_geo_peek25(bits, p);
    uint32_t inv = (~w) & valid_mask;
    if (inv != 0U) {
        unsigned z = mcu_geo_ctz32(inv);
        uint32_t total = z + 1U + k;
        if (total <= avail && total <= limit - p) {
            uint32_t rem = (k != 0U) ? ((w >> (z + 1U)) & rmask) : 0U;
            *pos = p + total;
            *val_out = mcu_geo_unzigzag(((uint32_t)z << k) | rem);
            return true;
        }
    }
    return terrain_read_rice(bits, pos, limit, k, val_out);
}

/* Read one (gap, signed residual) entry in SPARSE mode and advance *nz_idx. */
static bool terrain_sparse_advance(const uint32_t *bits, uint32_t *pos, uint32_t end_pos,
                                   unsigned total, unsigned *nz_idx, int32_t *err_out)
{
    uint32_t p = *pos;
    if (p >= end_pos) {
        *nz_idx = total;
        return true;
    }

#if MCU_GEO_USE_UNALIGNED_LE
    const unsigned avail = 25U;
#else
    const unsigned avail = 32U;
#endif
    uint32_t w = mcu_geo_peek25(bits, p);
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
        gbits = 2U * gz + 1U;
        step = (1U << gz) | ((w >> (gz + 1U)) & ((1U << gz) - 1U));
    }
    if (gbits + 2U > end_pos - p || step >= total - *nz_idx) {
        return false;
    }
    p += gbits;

    uint32_t vw = w >> gbits;
    int32_t err;
    if ((vw & 1U) != 0U) {
        /* |err| == 1; gz <= 11 => gbits <= 23 <= avail - 2 so both bits are valid in vw. */
        err = ((vw & 2U) != 0U) ? -1 : 1;
        p += 2U;
    } else {
        unsigned rem_avail = avail - gbits;
        unsigned vz = (vw != 0U) ? mcu_geo_ctz32(vw) : 16U;
        if (vz >= 12U || 2U * vz + 2U > rem_avail) {
            vw = mcu_geo_peek25(bits, p);
            if ((vw & 0x00000fffU) == 0U) {
                return false;
            }
            vz = mcu_geo_ctz32(vw);
        }
        unsigned vbits = 2U * vz + 2U;
        if (vbits > end_pos - p) {
            return false;
        }
        uint32_t mag = (1U << vz) | ((vw >> (vz + 1U)) & ((1U << vz) - 1U));
        uint32_t neg = (vw >> (2U * vz + 1U)) & 1U;
        p += vbits;
        err = neg ? -(int32_t)mag : (int32_t)mag;
    }

    *pos = p;
    *nz_idx += step;
    *err_out = err;
    return true;
}

typedef struct {
    uint32_t pos;
    uint32_t ac_bits;
    int32_t dc;
    int32_t bmax_q;
} terrain_block_hdr_t;

/* Read one block header at *pos, updating running DC and advancing *pos to payload start. */
static bool terrain_read_block_hdr(const mcu_geo_terrain_t *tile, uint32_t *pos, int32_t *dc_io,
                                   terrain_block_hdr_t *hdr)
{
    int32_t d;
    if (!terrain_read_rice(tile->bits, pos, tile->max_bits, tile->k_dc, &d)) {
        return false;
    }
    int32_t dc = *dc_io + d;
    if (dc < -32768 || dc > 32767) {
        return false;
    }
    *dc_io = dc;

    int32_t bmax_q = dc;
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
        uint32_t bmax_d;
        if (!terrain_read_urice(tile->bits, pos, tile->max_bits, tile->k_max, &bmax_d)) {
            return false;
        }
        if (bmax_d > 65535U || dc + (int32_t)bmax_d > 32767) {
            return false;
        }
        bmax_q = dc + (int32_t)bmax_d;
    }

    uint32_t ac_bits;
    if (!terrain_read_urice(tile->bits, pos, tile->max_bits, tile->k_ac, &ac_bits)) {
        return false;
    }
    if (ac_bits > tile->max_bits - *pos) {
        return false;
    }

    hdr->pos = *pos;
    hdr->ac_bits = ac_bits;
    hdr->dc = dc;
    hdr->bmax_q = bmax_q;
    return true;
}

/* Seek from the nearest checkpoint in block row tr to block (tr, tc) and parse its header. */
static bool terrain_seek_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                               terrain_block_hdr_t *hdr)
{
    unsigned sub = tc / tile->sub_stride;
    uint32_t pos = tile->chk_off[(size_t)tr * tile->sub_count + sub];
    if (pos >= tile->max_bits) {
        return false;
    }
    int32_t dc = 0;
    unsigned start_tc = sub * tile->sub_stride;
    for (unsigned t = start_tc; t < tc; ++t) {
        if (!terrain_read_block_hdr(tile, &pos, &dc, hdr)) {
            return false;
        }
        pos += hdr->ac_bits;
    }
    return terrain_read_block_hdr(tile, &pos, &dc, hdr);
}

/*
 * Unified rolling-row MED-DPCM block payload decoder (32 B working row on stack):
 *   - out_q != NULL                : decodes full B x B block into out_q[0..B*B-1].
 *   - out_q == NULL && full_block  : decodes full block and stores block maximum in *val_out.
 *   - out_q == NULL && !full_block : stops at (stop_y, stop_x) and stores that cell in *val_out.
 */
static bool terrain_decode_payload(const mcu_geo_terrain_t *tile, const terrain_block_hdr_t *hdr,
                                   unsigned stop_y, unsigned stop_x, bool full_block,
                                   int16_t *out_q, int16_t *val_out)
{
    unsigned b = tile->block_size;
    unsigned total = b * b;

    if (hdr->ac_bits == 0U) {
        if (out_q != NULL) {
            for (unsigned i = 0U; i < total; ++i) {
                out_q[i] = (int16_t)hdr->dc;
            }
        } else {
            *val_out = (int16_t)hdr->dc;
        }
        return true;
    }
    if (!full_block && stop_y == 0U && stop_x == 0U) {
        *val_out = (int16_t)hdr->dc;
        return true;
    }

    unsigned end_y = full_block ? (b - 1U) : stop_y;
    uint32_t pos = hdr->pos;
    uint32_t end_pos = pos + hdr->ac_bits;
    uint32_t mode_w = mcu_geo_peek25(tile->bits, pos);
    pos += 1U;

    int16_t row[MCU_GEO_TERRAIN_MAX_BLOCK_SIZE];
    row[0] = (int16_t)hdr->dc;
    if (out_q != NULL) {
        out_q[0] = (int16_t)hdr->dc;
    }
    int32_t max_q = hdr->dc;

    if ((mode_w & 1U) == 0U) {
        /* Mode 0: SPARSE MED-DPCM (ueg0(gap) + ueg0(|e|-1) + sign for nonzero residuals). */
        unsigned nz_idx = 0U;
        int32_t nz_err = 0;
        if (!terrain_sparse_advance(tile->bits, &pos, end_pos, total, &nz_idx, &nz_err)) {
            return false;
        }

        unsigned idx = 1U;
        for (unsigned x = 1U; x < b; ++x, ++idx) {
            int32_t err = 0;
            if (idx == nz_idx) {
                err = nz_err;
                if (!terrain_sparse_advance(tile->bits, &pos, end_pos, total, &nz_idx, &nz_err)) {
                    return false;
                }
            }
            int32_t v = (int32_t)row[x - 1U] + err;
            if (v < -32768 || v > 32767) {
                return false;
            }
            row[x] = (int16_t)v;
            if (out_q != NULL) {
                out_q[idx] = (int16_t)v;
            } else if (v > max_q) {
                max_q = v;
            }
            if (!full_block && end_y == 0U && x == stop_x) {
                *val_out = (int16_t)v;
                return true;
            }
        }

        for (unsigned y = 1U; y <= end_y; ++y) {
            unsigned x_lim = (!full_block && y == end_y) ? (stop_x + 1U) : b;
            int32_t nw = row[0];
            int32_t err0 = 0;
            if (idx == nz_idx) {
                err0 = nz_err;
                if (!terrain_sparse_advance(tile->bits, &pos, end_pos, total, &nz_idx, &nz_err)) {
                    return false;
                }
            }
            int32_t v0 = nw + err0;
            if (v0 < -32768 || v0 > 32767) {
                return false;
            }
            row[0] = (int16_t)v0;
            if (out_q != NULL) {
                out_q[idx] = (int16_t)v0;
            } else if (v0 > max_q) {
                max_q = v0;
            }
            ++idx;
            if (!full_block && y == end_y && stop_x == 0U) {
                *val_out = (int16_t)v0;
                return true;
            }

            int32_t w_val = v0;
            for (unsigned x = 1U; x < x_lim; ++x, ++idx) {
                int32_t n_val = row[x];
                int32_t err = 0;
                if (idx == nz_idx) {
                    err = nz_err;
                    if (!terrain_sparse_advance(tile->bits, &pos, end_pos, total, &nz_idx,
                                                &nz_err)) {
                        return false;
                    }
                }
                int32_t v = terrain_med(w_val, n_val, nw) + err;
                if (v < -32768 || v > 32767) {
                    return false;
                }
                nw = n_val;
                w_val = v;
                row[x] = (int16_t)v;
                if (out_q != NULL) {
                    out_q[idx] = (int16_t)v;
                } else if (v > max_q) {
                    max_q = v;
                }
            }
            if (!full_block && y == end_y) {
                *val_out = (int16_t)w_val;
                return true;
            }
        }
    } else {
        /* Mode 1: RICE MED-DPCM (4-bit k + signed Rice(k) for all B*B - 1 residuals). */
        if (end_pos - pos < 4U) {
            return false;
        }
        unsigned k = (unsigned)(mcu_geo_peek25(tile->bits, pos) & 0x0fU);
        pos += 4U;
        if (k > MCU_GEO_MAX_K) {
            return false;
        }
        uint32_t rmask = (1U << k) - 1U;
        const uint32_t *bits = tile->bits;

        unsigned idx = 1U;
        for (unsigned x = 1U; x < b; ++x, ++idx) {
            int32_t err;
            if (!terrain_read_rice_fast(bits, &pos, end_pos, k, rmask, &err)) {
                return false;
            }
            int32_t v = (int32_t)row[x - 1U] + err;
            if ((uint32_t)(v + 32768) > 65535U) {
                return false;
            }
            row[x] = (int16_t)v;
            if (out_q != NULL) {
                out_q[idx] = (int16_t)v;
            } else if (v > max_q) {
                max_q = v;
            }
            if (!full_block && end_y == 0U && x == stop_x) {
                *val_out = (int16_t)v;
                return true;
            }
        }

        for (unsigned y = 1U; y <= end_y; ++y) {
            unsigned x_lim = (!full_block && y == end_y) ? (stop_x + 1U) : b;
            int32_t nw = row[0];
            int32_t err0;
            if (!terrain_read_rice_fast(bits, &pos, end_pos, k, rmask, &err0)) {
                return false;
            }
            int32_t v0 = nw + err0;
            if ((uint32_t)(v0 + 32768) > 65535U) {
                return false;
            }
            row[0] = (int16_t)v0;
            if (out_q != NULL) {
                out_q[idx] = (int16_t)v0;
            } else if (v0 > max_q) {
                max_q = v0;
            }
            ++idx;
            if (!full_block && y == end_y && stop_x == 0U) {
                *val_out = (int16_t)v0;
                return true;
            }

            int32_t w_val = v0;
            for (unsigned x = 1U; x < x_lim; ++x, ++idx) {
                int32_t n_val = row[x];
                int32_t err;
                if (pos >= end_pos) {
                    return false;
                }
                uint32_t rw = mcu_geo_peek25(bits, pos);
#if MCU_GEO_USE_UNALIGNED_LE
                const unsigned ravail = 25U;
                uint32_t rinv = (~rw) & 0x01ffffffU;
#else
                const unsigned ravail = 32U;
                uint32_t rinv = ~rw;
#endif
                unsigned rz = (rinv != 0U) ? mcu_geo_ctz32(rinv) : 32U;
                uint32_t rtot = rz + 1U + k;
                if (rinv != 0U && rtot <= ravail && rtot <= end_pos - pos) {
                    uint32_t rrem = (k != 0U) ? ((rw >> (rz + 1U)) & rmask) : 0U;
                    pos += rtot;
                    err = mcu_geo_unzigzag(((uint32_t)rz << k) | rrem);
                } else {
                    uint32_t ptmp = pos;
                    if (!terrain_read_rice(bits, &ptmp, end_pos, k, &err)) {
                        return false;
                    }
                    pos = ptmp;
                }
                int32_t mn = (w_val < n_val) ? w_val : n_val;
                int32_t mx = (w_val < n_val) ? n_val : w_val;
                int32_t pred = (nw >= mx) ? mn : ((nw <= mn) ? mx : (w_val + n_val - nw));
                int32_t v = pred + err;
                if ((uint32_t)(v + 32768) > 65535U) {
                    return false;
                }
                nw = n_val;
                w_val = v;
                row[x] = (int16_t)v;
                if (out_q != NULL) {
                    out_q[idx] = (int16_t)v;
                } else if (v > max_q) {
                    max_q = v;
                }
            }
            if (!full_block && y == end_y) {
                *val_out = (int16_t)w_val;
                return true;
            }
        }
    }

    if (pos != end_pos) {
        return false;
    }
    if (val_out != NULL) {
        *val_out = (int16_t)max_q;
    }
    return true;
}

bool mcu_geo_terrain_open(const void *buf, size_t size_bytes, mcu_geo_terrain_t *out)
{
    if (buf == NULL || out == NULL) {
        return false;
    }
    if (((uintptr_t)buf & 3U) != 0U || size_bytes < MCU_GEO_TERRAIN_HEADER_WORDS * 4U) {
        return false;
    }

    const uint32_t *w = (const uint32_t *)buf;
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

    int16_t tile_min_q = (int16_t)(w[6] & 0xffffU);
    int16_t tile_max_q = (int16_t)(w[6] >> 16U);
    uint32_t q_step_mm = w[7];
    uint32_t bit_words = w[8];

    if ((flags & 0x08U) != 0U) {
        return false; /* Reserved flag bit must be 0. */
    }
    if (b == 0U || b > MCU_GEO_TERRAIN_MAX_BLOCK_SIZE || sub_stride == 0U) {
        return false;
    }
    if (rows == 0U || cols == 0U || (rows % b) != 0U || (cols % b) != 0U) {
        return false;
    }
    if (k_dc > MCU_GEO_MAX_K || k_ac > MCU_GEO_MAX_K || k_max > MCU_GEO_MAX_K) {
        return false;
    }
    if (span == 0U || span > MCU_GEO_DEG180_E7) {
        return false;
    }
    if (lat_s < -MCU_GEO_DEG90_E7 || lat_s >= MCU_GEO_DEG90_E7 ||
        (uint32_t)(MCU_GEO_DEG90_E7 - lat_s) < span) {
        return false;
    }
    if (lon_w < -(int32_t)MCU_GEO_DEG180_E7 || lon_w >= (int32_t)MCU_GEO_DEG180_E7) {
        return false;
    }
    if (tile_min_q > tile_max_q || q_step_mm == 0U || q_step_mm > 1000000U) {
        return false;
    }
    if (bit_words < 2U || bit_words > 0x07ffffffU) {
        return false;
    }

    uint16_t nt_r = (uint16_t)(rows / b);
    uint16_t nt_c = (uint16_t)(cols / b);
    uint16_t sub_count = (uint16_t)(((uint32_t)nt_c + sub_stride - 1U) / sub_stride);
    size_t chk_words = (size_t)nt_r * (size_t)sub_count;
    size_t avail_words = size_bytes / 4U;
    if (avail_words < MCU_GEO_TERRAIN_HEADER_WORDS + chk_words) {
        return false;
    }
    if (avail_words - (MCU_GEO_TERRAIN_HEADER_WORDS + chk_words) < (size_t)bit_words) {
        return false;
    }

    const uint32_t *chk_off = w + MCU_GEO_TERRAIN_HEADER_WORDS;
    const uint32_t *bits = chk_off + chk_words;
    if (bits[bit_words - 1U] != 0U || chk_off[0] != 0U) {
        return false;
    }

    uint32_t gr = terrain_gcd(rows, span);
    uint32_t gc = terrain_gcd(cols, span);

    out->chk_off = chk_off;
    out->bits = bits;
    out->max_bits = (bit_words - 1U) * 32U;
    out->lat_south_e7 = lat_s;
    out->lat_north_e7 = lat_s + (int32_t)span;
    out->lon_west_e7 = lon_w;
    out->lon_west_u = terrain_norm_lon_e7(lon_w);
    out->span_e7 = span;
    out->row_num = (uint32_t)rows / gr;
    out->row_den = span / gr;
    out->col_num = (uint32_t)cols / gc;
    out->col_den = span / gc;
    out->q_step_m = (float)q_step_mm * 1e-3f;
    out->rows = rows;
    out->cols = cols;
    out->nt_r = nt_r;
    out->nt_c = nt_c;
    out->sub_count = sub_count;
    out->tile_min_q = tile_min_q;
    out->tile_max_q = tile_max_q;
    out->block_size = b;
    out->sub_stride = sub_stride;
    out->k_dc = k_dc;
    out->k_ac = k_ac;
    out->k_max = k_max;
    out->flags = flags;
    return true;
}

bool mcu_geo_terrain_hae_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                              float *hae_m_out)
{
    if (tile == NULL || hae_m_out == NULL) {
        return false;
    }
    unsigned r, c;
    if (!terrain_locate_cell(tile, lat_e7, lon_e7, &r, &c)) {
        return false;
    }
    unsigned b = tile->block_size;
    unsigned tr = r / b;
    unsigned ly = r - tr * b;
    unsigned tc = c / b;
    unsigned lx = c - tc * b;

    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }
    int16_t val_q;
    if (!terrain_decode_payload(tile, &hdr, ly, lx, false, NULL, &val_q)) {
        return false;
    }
    *hae_m_out = (float)val_q * tile->q_step_m;
    return true;
}

bool mcu_geo_terrain_hae_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                           float *hae_m_out)
{
    int32_t lat_e7, lon_e7;
    if (!terrain_float_to_e7(lat_deg, lon_deg, &lat_e7, &lon_e7)) {
        return false;
    }
    return mcu_geo_terrain_hae_e7_m(tile, lat_e7, lon_e7, hae_m_out);
}

bool mcu_geo_terrain_block_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_e7, int32_t lon_e7,
                                    float *max_hae_m_out)
{
    if (tile == NULL || max_hae_m_out == NULL) {
        return false;
    }
    unsigned r, c;
    if (!terrain_locate_cell(tile, lat_e7, lon_e7, &r, &c)) {
        return false;
    }
    unsigned b = tile->block_size;
    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, r / b, c / b, &hdr)) {
        return false;
    }
    if ((tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U) {
        *max_hae_m_out = (float)hdr.bmax_q * tile->q_step_m;
        return true;
    }
    int16_t max_q;
    if (!terrain_decode_payload(tile, &hdr, 0U, 0U, true, NULL, &max_q)) {
        return false;
    }
    *max_hae_m_out = (float)max_q * tile->q_step_m;
    return true;
}

bool mcu_geo_terrain_block_max_m(const mcu_geo_terrain_t *tile, float lat_deg, float lon_deg,
                                 float *max_hae_m_out)
{
    int32_t lat_e7, lon_e7;
    if (!terrain_float_to_e7(lat_deg, lon_deg, &lat_e7, &lon_e7)) {
        return false;
    }
    return mcu_geo_terrain_block_max_e7_m(tile, lat_e7, lon_e7, max_hae_m_out);
}

bool mcu_geo_terrain_box_max_e7_m(const mcu_geo_terrain_t *tile, int32_t lat_s_e7,
                                  int32_t lat_n_e7, int32_t lon_w_e7, int32_t lon_e_e7,
                                  float *max_hae_m_out)
{
    if (tile == NULL || max_hae_m_out == NULL) {
        return false;
    }
    if (lat_s_e7 > lat_n_e7 || lat_n_e7 < tile->lat_south_e7 || lat_s_e7 > tile->lat_north_e7) {
        return false;
    }

    uint32_t bw = terrain_norm_lon_e7(lon_w_e7);
    uint32_t be = terrain_norm_lon_e7(lon_e_e7);
    uint32_t box_span = (be >= bw) ? (be - bw) : (MCU_GEO_DEG360_E7 - bw + be);
    if (box_span > MCU_GEO_DEG180_E7) {
        return false;
    }

    uint32_t tw = tile->lon_west_u;
    uint32_t rel_w = (bw >= tw) ? (bw - tw) : (MCU_GEO_DEG360_E7 - tw + bw);
    uint32_t clip_w, clip_e;
    if (rel_w <= tile->span_e7) {
        clip_w = rel_w;
        clip_e = (box_span >= tile->span_e7 - rel_w) ? tile->span_e7 : (rel_w + box_span);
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

    uint32_t dlat_n0 = (uint32_t)(tile->lat_north_e7 - clip_n);
    uint32_t dlat_n1 = (uint32_t)(tile->lat_north_e7 - clip_s);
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

    if (tr0 == 0U && tr1 + 1U == tile->nt_r && tc0 == 0U && tc1 + 1U == tile->nt_c) {
        *max_hae_m_out = (float)tile->tile_max_q * tile->q_step_m;
        return true;
    }

    bool has_bmax = (tile->flags & MCU_GEO_TERRAIN_FLAG_HAS_BMAX) != 0U;
    int32_t best_q = -32768;

    for (unsigned tr = tr0; tr <= tr1; ++tr) {
        unsigned sub = tc0 / tile->sub_stride;
        uint32_t pos = tile->chk_off[(size_t)tr * tile->sub_count + sub];
        if (pos >= tile->max_bits) {
            return false;
        }
        int32_t dc = 0;
        unsigned start_tc = sub * tile->sub_stride;
        terrain_block_hdr_t hdr;
        for (unsigned t = start_tc; t < tc0; ++t) {
            if (!terrain_read_block_hdr(tile, &pos, &dc, &hdr)) {
                return false;
            }
            pos += hdr.ac_bits;
        }
        unsigned next_chk_tc = start_tc + tile->sub_stride;
        for (unsigned tc = tc0; tc <= tc1; ++tc) {
            if (tc == next_chk_tc) {
                ++sub;
                pos = tile->chk_off[(size_t)tr * tile->sub_count + sub];
                if (pos >= tile->max_bits) {
                    return false;
                }
                dc = 0;
                next_chk_tc += tile->sub_stride;
            }
            if (!terrain_read_block_hdr(tile, &pos, &dc, &hdr)) {
                return false;
            }
            int32_t bmax_q;
            if (has_bmax) {
                bmax_q = hdr.bmax_q;
            } else {
                int16_t decoded_max;
                if (!terrain_decode_payload(tile, &hdr, 0U, 0U, true, NULL, &decoded_max)) {
                    return false;
                }
                bmax_q = decoded_max;
            }
            if (bmax_q > best_q) {
                best_q = bmax_q;
            }
            pos = hdr.pos + hdr.ac_bits;
        }
    }

    *max_hae_m_out = (float)best_q * tile->q_step_m;
    return true;
}

bool mcu_geo_terrain_decode_block(const mcu_geo_terrain_t *tile, unsigned tr, unsigned tc,
                                  int16_t *out_q)
{
    if (tile == NULL || out_q == NULL || tr >= tile->nt_r || tc >= tile->nt_c) {
        return false;
    }

    terrain_block_hdr_t hdr;
    if (!terrain_seek_block(tile, tr, tc, &hdr)) {
        return false;
    }
    return terrain_decode_payload(tile, &hdr, 0U, 0U, true, out_q, NULL);
}
