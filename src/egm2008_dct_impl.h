/*
 * Shared random-access 2D-DCT tile evaluator core (included by egm2008_dct15.c and
 * egm2008_dct32.c so each compiles as an independent translation unit).  MIT licence.
 *
 * Uses:
 *   - Per-row uint32 bit offsets + sub-row uint16 checkpoint offsets (O(1) tile seek,
 *     jumping over each intervening tile's AC payload in one addition via Rice-coded length).
 *   - On-the-fly 1D cosine basis via recurrence (zero DCT matrix LUT, zero 2D tile buffer).
 *   - Single-tile interior bilinear path and 2-tile single-axis seam paths by linearity of
 *     the separable IDCT; exact single-valued north/south pole constants.
 */

static const float DCT_COS1[DCT_B] = DCT_COS1_INIT;

/* @implements REQ-EGM-LLR-003 */
static void DCT_FILL_COS(float out[DCT_B], unsigned idx)
{
    float c1 = DCT_COS1[idx];
    float two_c1 = 2.0f * c1;
    float cm_prev = 1.0f;
    float cm = c1;
    out[0] = 0.70710678f; /* 1 / sqrt(2) */
    out[1] = c1;
    for (unsigned k = 2U; k < DCT_B; ++k) {
        float nc = (two_c1 * cm) - cm_prev;
        cm_prev = cm;
        cm = nc;
        out[k] = cm;
    }
}

/* Blended 1D cosine basis (1 - frac) * C[idx] + frac * C[idx + 1] via Chebyshev recurrence. */
/* @implements REQ-EGM-LLR-003 */
static void DCT_FILL_COS_BLEND(float out[DCT_B], unsigned idx, float frac)
{
    float c0 = DCT_COS1[idx];
    float c1 = DCT_COS1[idx + 1U];
    float two_c0 = 2.0f * c0;
    float two_c1 = 2.0f * c1;
    float p0 = 1.0f;
    float m0 = c0;
    float p1 = 1.0f;
    float m1 = c1;
    float w0 = 1.0f - frac;
    out[0] = 0.70710678f; /* (w0 + frac) / sqrt(2) == 1 / sqrt(2) */
    out[1] = (w0 * c0) + (frac * c1);
    for (unsigned k = 2U; k < DCT_B; ++k) {
        float n0 = (two_c0 * m0) - p0;
        p0 = m0;
        m0 = n0;
        float n1 = (two_c1 * m1) - p1;
        p1 = m1;
        m1 = n1;
        out[k] = (w0 * m0) + (frac * m1);
    }
}

#ifndef DCT_FORMAT
#define DCT_FORMAT 1U
#endif

#ifndef DCT_UPPER_TRI_ONLY
#define DCT_UPPER_TRI_ONLY 0
#endif

/* @implements REQ-EGM-LLR-004 */
static float DCT_EVAL_TILE(unsigned tr, unsigned tc, const float cy[DCT_B], const float cx[DCT_B])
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
#if MCU_GEO_USE_UNALIGNED_LE
        uint32_t inv = ~w & 0x01ffffffU;
        const unsigned max_run = 25U;
#else
        uint32_t inv = ~w;
        const unsigned max_run = 32U;
#endif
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
        uint32_t w = mcu_geo_peek25(DCT_BITS, pos);
        unsigned gbits;
        unsigned step;
        if ((w & 1U) != 0U) {
            gbits = 1U;
            step = 1U;
        } else {
            unsigned gz = mcu_geo_ctz32(w);
            gbits = (2U * gz) + 1U;
            step = (((uint32_t)1U) << gz) | ((w >> (gz + 1U)) & ((((uint32_t)1U) << gz) - 1U));
        }
        pos += gbits;
        p += step;
        while (p > p1) {
            unsigned over = p - p1 - 1U;
            d++;
            /* Generated ROM tables encode only valid in-bounds indices (d <= 2*B - 2). */
#if DCT_UPPER_TRI_ONLY
            /* Table proof (e.g. egm2008_dct32 max_d=24 < 32): all nonzero AC lie in d < DCT_B. */
            p1 = d;
            p = over;
#else
            unsigned p0 = (d < DCT_B) ? 0U : (d - (DCT_B - 1U));
            p1 = (d < DCT_B) ? d : (DCT_B - 1U);
            p = p0 + over;
#endif
        }
        uint32_t vw = w >> gbits;
        int32_t cv;
        if ((vw & 1U) != 0U) {
            /* |cv| == 1 (most common nonzero magnitude); gz <= 11 => gbits <= 23 <= avail - 2. */
            if ((vw & 2U) != 0U) {
                cv = -1;
            } else {
                cv = 1;
            }
            pos += 2U;
        } else {
#if defined(DCT_MAX_ENTRY_BITS) && (DCT_MAX_ENTRY_BITS <= 25U)
            /* Generator proved gbits + vbits <= 25 <= avail: full value is already in vw. */
            unsigned vz = mcu_geo_ctz32(vw);
#else
            const unsigned avail = MCU_GEO_PEEK_AVAIL;
            unsigned vz = (vw != 0U) ? mcu_geo_ctz32(vw) : 16U;
            if (((2U * vz) + 2U) > (avail - gbits)) {
                vw = mcu_geo_peek25(DCT_BITS, pos);
                vz = mcu_geo_ctz32(vw);
            }
#endif
            uint32_t mag =
                (((uint32_t)1U) << vz) | ((vw >> (vz + 1U)) & ((((uint32_t)1U) << vz) - 1U));
            uint32_t neg = (vw >> ((2U * vz) + 1U)) & 1U;
            pos += (2U * vz) + 2U;
            cv = (neg != 0U) ? (-(int32_t)mag) : (int32_t)mag;
        }
        sum += (float)cv * cy[p] * cx[d - p];
    }
#else
#error "Unsupported DCT_FORMAT (expected 1U or 2U)"
#endif
    return sum * DCT_SCALE_FINAL;
}

/* @implements REQ-EGM-LLR-005 */
static float DCT_EVAL_IMPL(float lat_deg, float lon_deg)
{
    float res;
    if (lat_deg >= 90.0f) {
        res = DCT_NPOLE_M;
    } else if (lat_deg <= -90.0f) {
        res = DCT_SPOLE_M;
    } else {
        float lon = mcu_geo_wrap_lon_360(lon_deg);

        float down = (90.0f - lat_deg) * ((float)DCT_LAT_STEPS / 180.0f);
        float across = lon * ((float)DCT_GRID_COLS / 360.0f);

        unsigned r = (unsigned)down;
        float v = down - (float)r;
        if (r >= DCT_LAT_STEPS) {
            r = DCT_LAT_STEPS - 1U;
            v = 1.0f;
        }

        unsigned c = (unsigned)across;
        float u = across - (float)c;
#if (DCT_GRID_COLS % 360U) != 0U
        if (c >= DCT_GRID_COLS) {
            c = 0U;
            u = 0.0f;
        }
#endif

        unsigned tr = r / DCT_B;
        unsigned ly = r - (tr * DCT_B);
        unsigned tc = c / DCT_B;
        unsigned lx = c - (tc * DCT_B);

        float cy[DCT_B];
        float cx[DCT_B];

        bool y_in_tile = (r > 0U) && ((r + 1U) < DCT_LAT_STEPS) && ((ly + 1U) < DCT_B);
        bool x_in_tile = (lx + 1U) < DCT_B;

        /* Fast interior path (1 tile): all 4 bilinear corners belong to tile (tr, tc). */
        if (y_in_tile && x_in_tile) {
            DCT_FILL_COS_BLEND(cy, ly, v);
            DCT_FILL_COS_BLEND(cx, lx, u);
            res = DCT_EVAL_TILE(tr, tc, cy, cx);
        } else if (x_in_tile) {
            /* Horizontal seam or polar band with x inside tile (1 or 2 tiles). */
            DCT_FILL_COS_BLEND(cx, lx, u);
            float north;
            if (r == 0U) {
                north = DCT_NPOLE_M;
            } else {
                DCT_FILL_COS(cy, ly);
                north = DCT_EVAL_TILE(tr, tc, cy, cx);
            }
            float south;
            if ((r + 1U) == DCT_LAT_STEPS) {
                south = DCT_SPOLE_M;
            } else {
                unsigned tr_s = (r == 0U) ? 0U : (tr + 1U);
                unsigned ly_s;
                if (r == 0U) {
                    ly_s = 1U;
                } else {
                    ly_s = 0U;
                }
                DCT_FILL_COS(cy, ly_s);
                south = DCT_EVAL_TILE(tr_s, tc, cy, cx);
            }
            res = ((1.0f - v) * north) + (v * south);
        } else {
            unsigned tc_next = ((tc + 1U) == (DCT_GRID_COLS / DCT_B)) ? 0U : (tc + 1U);

            if (y_in_tile) {
                /* Vertical seam only with y inside tile (2 tiles). */
                DCT_FILL_COS_BLEND(cy, ly, v);
                DCT_FILL_COS(cx, DCT_B - 1U);
                float west = DCT_EVAL_TILE(tr, tc, cy, cx);
                DCT_FILL_COS(cx, 0U);
                float east = DCT_EVAL_TILE(tr, tc_next, cy, cx);
                res = ((1.0f - u) * west) + (u * east);
            } else {
                /* Corner or polar-band vertical seam (2 or 4 tiles), reusing cy/cx in place. */
                float vals[2];
                for (unsigned row = 0U; row < 2U; ++row) {
                    if ((row == 0U) && (r == 0U)) {
                        vals[0] = DCT_NPOLE_M;
                        continue;
                    }
                    if ((row == 1U) && ((r + 1U) == DCT_LAT_STEPS)) {
                        vals[1] = DCT_SPOLE_M;
                        continue;
                    }
                    unsigned tr_i = (row == 0U) ? tr : ((r == 0U) ? 0U : (tr + 1U));
                    unsigned ly_i = (row == 0U) ? ly : ((r == 0U) ? 1U : 0U);
                    DCT_FILL_COS(cy, ly_i);
                    DCT_FILL_COS(cx, DCT_B - 1U);
                    float west = DCT_EVAL_TILE(tr_i, tc, cy, cx);
                    DCT_FILL_COS(cx, 0U);
                    float east = DCT_EVAL_TILE(tr_i, tc_next, cy, cx);
                    vals[row] = ((1.0f - u) * west) + (u * east);
                }
                res = ((1.0f - v) * vals[0]) + (v * vals[1]);
            }
        }
    }
    return res;
}
