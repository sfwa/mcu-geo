/*
 * Shared random-access 2D-DCT tile evaluator core (included by egm2008_dct15.c and
 * egm2008_dct32.c so each compiles as an independent translation unit).  MIT licence.
 *
 * Uses:
 *   - Per-row uint32 bit offsets + sub-row uint16 checkpoint offsets (O(1) tile seek,
 *     jumping over each intervening tile's AC payload in one addition via Rice-coded length).
 *   - 1D cosine basis at the fractional query position via one recurrence per axis (zero DCT
 *     matrix LUT, zero 2D tile buffer).
 *   - Linear interpolation only across tile seams and next to the poles, by linearity of the
 *     separable IDCT; exact single-valued north/south pole constants.
 */

/* 1D DCT-II basis at fractional node position `node` (0 <= node <= B - 1), scaled by weight:
 * out[k] = weight * a_k * cos(pi * k * (node + 1/2) / B), a_0 = 1 / sqrt(2), a_k = 1. */
/* @implements REQ-EGM-LLR-003 */
static void DCT_FILL_COS(float out[DCT_N_BASIS], float node, float weight)
{
    float c1 = mcu_geo_cos_deg((node + 0.5f) * (180.0f / (float)DCT_B));
    float two_c1 = 2.0f * c1;
    float prev = weight;
    float cur = weight * c1;
    out[0] = weight * 0.70710678f;
    for (unsigned k = 1U; k < DCT_N_BASIS; ++k) {
        out[k] = cur;
        float next = (two_c1 * cur) - prev;
        prev = cur;
        cur = next;
    }
}

#ifndef DCT_FORMAT
#define DCT_FORMAT 1U
#endif

#ifndef DCT_UPPER_TRI_ONLY
#define DCT_UPPER_TRI_ONLY 0
#endif

/* @implements REQ-EGM-LLR-004 */
static float DCT_EVAL_TILE(unsigned tr, unsigned tc, const float cy[DCT_N_BASIS],
                           const float cx[DCT_N_BASIS])
{
    unsigned blk = tc / DCT_SUB_STRIDE;
    uint32_t pos = DCT_ROW_OFF[tr];
    if (blk != 0U) {
        pos += (uint32_t)DCT_SUB_OFF[(tr * (DCT_SUB_COUNT - 1U)) + (blk - 1U)];
    }

    int32_t dc = 0;
    unsigned start_tc = blk * DCT_SUB_STRIDE;
    for (unsigned t = start_tc; t < tc; ++t) {
        dc += mcu_geo_read_rice(DCT_BITS, &pos, DCT_K_DC);
        pos += mcu_geo_read_urice(DCT_BITS, &pos, DCT_K_AC);
    }

    dc += mcu_geo_read_rice(DCT_BITS, &pos, DCT_K_DC);
    float sum = (float)dc * cy[0] * cx[0];
    uint32_t ac_bits = mcu_geo_read_urice(DCT_BITS, &pos, DCT_K_AC);
    uint32_t end_pos = pos + ac_bits;

#if DCT_FORMAT == 1U
    /* Format 1 (dense EG0): each zero is a 1-bit code; skip runs of up to 25/32 zeros at once. */
    unsigned d = 1U;
    unsigned p1 = 1U;
    unsigned p = 0U;
    while (pos < end_pos) {
        uint32_t w = mcu_geo_peek25(DCT_BITS, pos);
        uint32_t inv = (~w) & MCU_GEO_PEEK_MASK;
        const unsigned max_run = MCU_GEO_PEEK_AVAIL;
        if ((w & 1U) != 0U) {
            unsigned zrun = (inv != 0U) ? mcu_geo_ctz32(inv) : max_run;
            uint32_t rem_bits = end_pos - pos;
            if (zrun > rem_bits) {
                zrun = (unsigned)rem_bits;
            }
            pos += zrun;
            p += zrun;
            while (p > p1) {
                unsigned over = p - p1 - 1U;
                d++;
                if (d >= ((2U * DCT_B) - 1U)) {
                    pos = end_pos;
                    break;
                }
                unsigned p0 = (d < DCT_B) ? 0U : (d - (DCT_B - 1U));
                p1 = (d < DCT_B) ? d : (DCT_B - 1U);
                p = p0 + over;
            }
            continue;
        }
        /* Next bit is 0: guaranteed nonzero EG0 coefficient (1 <= z <= 11). */
        unsigned z = mcu_geo_ctz32(w);
        uint32_t rem = (w >> (z + 1U)) & ((((uint32_t)1U) << z) - 1U);
        pos += (2U * z) + 1U;
        int32_t cv = mcu_geo_unzigzag(((((uint32_t)1U) << z) | rem) - 1U);
        sum += (float)cv * cy[p] * cx[d - p];
        p += 1U;
        if (p > p1) {
            d++;
            if (d >= ((2U * DCT_B) - 1U)) {
                break;
            }
            p = (d < DCT_B) ? 0U : (d - (DCT_B - 1U));
            p1 = (d < DCT_B) ? d : (DCT_B - 1U);
        }
    }
#elif DCT_FORMAT == 2U
    /* Format 2 (sparse): each nonzero AC coeff stores ueg0(gap) + ueg0(|v|-1) + 1 sign bit. */
    unsigned d = 0U;
    unsigned p1 = 0U;
    unsigned p = 0U;
    while (pos < end_pos) {
#if MCU_GEO_USE_UNALIGNED_LE && (DCT_MAX_ENTRY_BITS <= 25U)
        uint32_t raw = mcu_geo_peek25(DCT_BITS, pos);
#else
        /* mcu_geo_peek32_aligned (the generator bounds an entry to 32 bits), written out because
         * GCC -Oz outlines the call. */
        uint32_t wi = pos >> 5U;
        unsigned sh = (unsigned)(pos & 31U);
        uint32_t lo = DCT_BITS[wi];
        uint32_t hi = DCT_BITS[wi + 1U];
        uint32_t raw = (lo >> sh) | ((hi << (31U - sh)) << 1U);
#endif
        unsigned step;
        float cv;
        pos += mcu_geo_sparse_entry(raw, &step, &cv);
        p += step;
        while (p > p1) {
            unsigned over = p - p1 - 1U;
            d++;
            /* Generated ROM tables encode only valid in-bounds indices (d <= 2*B - 2). */
#if DCT_UPPER_TRI_ONLY
            /* Table proof: every nonzero AC coefficient lies in d < DCT_B. */
            p1 = d;
            p = over;
#else
            unsigned p0 = (d < DCT_B) ? 0U : (d - (DCT_B - 1U));
            p1 = (d < DCT_B) ? d : (DCT_B - 1U);
            p = p0 + over;
#endif
        }
        sum += cv * cy[p] * cx[d - p];
    }
#else
#error "Unsupported DCT_FORMAT (expected 1U or 2U)"
#endif
    return sum * DCT_SCALE_FINAL;
}

/* @implements REQ-EGM-LLR-005 */
static float DCT_EVAL_IMPL(float lat_deg, float lon_deg)
{
    float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
    float lon = mcu_geo_wrap_lon_360(lon_deg);
    float down = (90.0f - lat) * ((float)DCT_LAT_STEPS / 180.0f);
    float across = lon * ((float)DCT_GRID_COLS / 360.0f);

    /* Grid rows run from the north pole (0) to the south pole (DCT_LAT_STEPS).  The last cell also
     * takes the south pole and NaN, which v carries into the result. */
    float row = (float)DCT_LAT_STEPS - 1.0f;
    if (down < row) {
        row = down;
    }
    unsigned r = (unsigned)row;
    float v = down - (float)r;
    unsigned c = (unsigned)across;
    float u = across - (float)c;
#if (DCT_GRID_COLS % 360U) != 0U
    if (c >= DCT_GRID_COLS) {
        c = 0U;
        u = 0.0f;
    }
#endif

    /* An axis whose cell lies inside one tile is evaluated at its fractional position in a single
     * pass.  A cell that straddles a tile seam (or touches a pole row) blends its two nodes. */
    bool y_one = (r != 0U) && ((r + 1U) != DCT_LAT_STEPS) && (((r + 1U) % DCT_B) != 0U);
    bool x_one = ((c + 1U) % DCT_B) != 0U;
    unsigned n_y = 2U;
    unsigned n_x = 2U;
    if (y_one) {
        n_y = 1U;
    }
    if (x_one) {
        n_x = 1U;
    }
    float cy[DCT_N_BASIS];
    float cx[DCT_N_BASIS];
    float res = 0.0f;
    for (unsigned i = 0U; i < n_y; ++i) {
        unsigned ri = r + i;
        float wy = y_one ? 1.0f : ((i != 0U) ? v : (1.0f - v));
        if (ri == 0U) {
            res += wy * DCT_NPOLE_M;
        } else if (ri == DCT_LAT_STEPS) {
            res += wy * DCT_SPOLE_M;
        } else {
            unsigned ly = ri % DCT_B;
            DCT_FILL_COS(cy, (float)ly + (y_one ? v : 0.0f), wy);
            for (unsigned j = 0U; j < n_x; ++j) {
                unsigned cj = ((c + j) == DCT_GRID_COLS) ? 0U : (c + j);
                unsigned lx = cj % DCT_B;
                float wx = x_one ? 1.0f : ((j != 0U) ? u : (1.0f - u));
                DCT_FILL_COS(cx, (float)lx + (x_one ? u : 0.0f), wx);
                res += DCT_EVAL_TILE(ri / DCT_B, cj / DCT_B, cy, cx);
            }
        }
    }
    return res;
}
