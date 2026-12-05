/*
 * Shared random-access 2D-DCT tile evaluator core (included by egm2008_dct15.c and
 * egm2008_dct32.c so each compiles as an independent translation unit).  MIT licence.
 *
 * Uses:
 *   - Per-row uint32 bit offsets + sub-row uint16 checkpoint offsets (O(1) tile seek,
 *     walking at most DCT_SUB_STRIDE-1 tiles with Rice DC deltas and bit-length EG0 skips).
 *   - On-the-fly 1D cosine basis via recurrence (zero DCT matrix LUT, zero 2D tile buffer).
 *   - Single-tile interior bilinear path and 2-tile single-axis seam paths by linearity of
 *     the separable IDCT; exact single-valued north/south pole constants.
 */

static void DCT_FILL_COS(float out[DCT_B], unsigned idx)
{
    float ht = ((float)idx + 0.5f) * (1.0f / (float)DCT_B);
    float c1 = mcu_geo_cos_ht(ht);
    float s1 = mcu_geo_sin_ht(ht);
    float cm = 1.0f;
    float sm = 0.0f;
    out[0] = 0.70710678f; /* 1 / sqrt(2) */
    for (unsigned k = 1U; k < DCT_B; ++k) {
        float nc = c1 * cm - s1 * sm;
        sm = s1 * cm + c1 * sm;
        cm = nc;
        out[k] = cm;
    }
}

/* Blended 1D cosine basis (1 - frac) * C[idx] + frac * C[idx + 1] with zero stack arrays. */
static void DCT_FILL_COS_BLEND(float out[DCT_B], unsigned idx, float frac)
{
    float ht0 = ((float)idx + 0.5f) * (1.0f / (float)DCT_B);
    float ht1 = ((float)idx + 1.5f) * (1.0f / (float)DCT_B);
    float c0 = mcu_geo_cos_ht(ht0);
    float s0 = mcu_geo_sin_ht(ht0);
    float c1 = mcu_geo_cos_ht(ht1);
    float s1 = mcu_geo_sin_ht(ht1);
    float cm0 = 1.0f;
    float sm0 = 0.0f;
    float cm1 = 1.0f;
    float sm1 = 0.0f;
    float w0 = 1.0f - frac;
    out[0] = 0.70710678f; /* (w0 + frac) / sqrt(2) == 1 / sqrt(2) */
    for (unsigned k = 1U; k < DCT_B; ++k) {
        float nc0 = c0 * cm0 - s0 * sm0;
        sm0 = s0 * cm0 + c0 * sm0;
        cm0 = nc0;
        float nc1 = c1 * cm1 - s1 * sm1;
        sm1 = s1 * cm1 + c1 * sm1;
        cm1 = nc1;
        out[k] = w0 * cm0 + frac * cm1;
    }
}

static float DCT_EVAL_TILE(unsigned tr, unsigned tc, const float cy[DCT_B], const float cx[DCT_B])
{
    unsigned blk = tc / DCT_SUB_STRIDE;
    uint32_t pos = DCT_ROW_OFF[tr];
    if (blk != 0U) {
        pos += (uint32_t)DCT_SUB_OFF[tr * (DCT_SUB_COUNT - 1U) + (blk - 1U)];
    }

    int32_t dc = 0;
    unsigned start_tc = blk * DCT_SUB_STRIDE;
    for (unsigned t = start_tc; t < tc; ++t) {
        dc += mcu_geo_read_rice(DCT_BITS, &pos, DCT_K_DC);
        if (mcu_geo_read_ubits(DCT_BITS, &pos, 1U) != 0U) {
            unsigned lnz = (unsigned)mcu_geo_read_ubits(DCT_BITS, &pos, DCT_LNZ_BITS);
            for (unsigned j = 0U; j < lnz; ++j) {
                mcu_geo_skip_eg0(DCT_BITS, &pos);
            }
        }
    }

    dc += mcu_geo_read_rice(DCT_BITS, &pos, DCT_K_DC);
    float sum = (float)dc * cy[0] * cx[0];
    if (mcu_geo_read_ubits(DCT_BITS, &pos, 1U) != 0U) {
        unsigned lnz = (unsigned)mcu_geo_read_ubits(DCT_BITS, &pos, DCT_LNZ_BITS);
        unsigned idx = 0U;
        for (unsigned d = 1U; d < 2U * DCT_B - 1U && idx < lnz; ++d) {
            unsigned p0 = d < DCT_B ? 0U : d - (DCT_B - 1U);
            unsigned p1 = d < DCT_B ? d : (DCT_B - 1U);
            for (unsigned p = p0; p <= p1 && idx < lnz; ++p, ++idx) {
                int32_t cv = mcu_geo_read_eg0(DCT_BITS, &pos);
                if (cv != 0) {
                    sum += (float)cv * cy[p] * cx[d - p];
                }
            }
        }
    }
    return sum * DCT_SCALE_FINAL;
}

float DCT_FUNC_NAME(float lat_deg, float lon_deg)
{
    if (lat_deg >= 90.0f) {
        return DCT_NPOLE_M;
    }
    if (lat_deg <= -90.0f) {
        return DCT_SPOLE_M;
    }
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);

    float down = (90.0f - lat_deg) * ((float)DCT_LAT_STEPS / 180.0f);
    float across = lon_deg * ((float)DCT_GRID_COLS / 360.0f);

    unsigned r = (unsigned)down;
    float v = down - (float)r;
    if (r >= DCT_LAT_STEPS) {
        r = DCT_LAT_STEPS - 1U;
        v = 1.0f;
    }

    unsigned c = (unsigned)across;
    float u = across - (float)c;
    if (c >= DCT_GRID_COLS) {
        c = 0U;
        u = 0.0f;
    }

    unsigned tr = r / DCT_B;
    unsigned ly = r - tr * DCT_B;
    unsigned tc = c / DCT_B;
    unsigned lx = c - tc * DCT_B;

    float cy[DCT_B];
    float cx[DCT_B];

    int y_in_tile = (r > 0U) && (r + 1U < DCT_LAT_STEPS) && (ly + 1U < DCT_B);
    int x_in_tile = (lx + 1U < DCT_B);

    /* Fast interior path (1 tile): all 4 bilinear corners belong to tile (tr, tc). */
    if (y_in_tile && x_in_tile) {
        DCT_FILL_COS_BLEND(cy, ly, v);
        DCT_FILL_COS_BLEND(cx, lx, u);
        return DCT_EVAL_TILE(tr, tc, cy, cx);
    }

    /* Horizontal seam or polar band with x inside tile (1 or 2 tiles). */
    if (x_in_tile) {
        DCT_FILL_COS_BLEND(cx, lx, u);
        float north;
        if (r == 0U) {
            north = DCT_NPOLE_M;
        } else {
            DCT_FILL_COS(cy, ly);
            north = DCT_EVAL_TILE(tr, tc, cy, cx);
        }
        float south;
        if (r + 1U == DCT_LAT_STEPS) {
            south = DCT_SPOLE_M;
        } else {
            unsigned tr_s = (r == 0U) ? 0U : tr + 1U;
            unsigned ly_s = (r == 0U) ? 1U : 0U;
            DCT_FILL_COS(cy, ly_s);
            south = DCT_EVAL_TILE(tr_s, tc, cy, cx);
        }
        return (1.0f - v) * north + v * south;
    }

    unsigned tc_next = (tc + 1U == DCT_GRID_COLS / DCT_B) ? 0U : tc + 1U;

    /* Vertical seam only with y inside tile (2 tiles). */
    if (y_in_tile) {
        DCT_FILL_COS_BLEND(cy, ly, v);
        DCT_FILL_COS(cx, DCT_B - 1U);
        float west = DCT_EVAL_TILE(tr, tc, cy, cx);
        DCT_FILL_COS(cx, 0U);
        float east = DCT_EVAL_TILE(tr, tc_next, cy, cx);
        return (1.0f - u) * west + u * east;
    }

    /* Corner or polar-band vertical seam (2 or 4 tiles), reusing cy/cx in place. */
    float vals[2];
    for (unsigned row = 0U; row < 2U; ++row) {
        if (row == 0U && r == 0U) {
            vals[0] = DCT_NPOLE_M;
            continue;
        }
        if (row == 1U && r + 1U == DCT_LAT_STEPS) {
            vals[1] = DCT_SPOLE_M;
            continue;
        }
        unsigned tr_i = (row == 0U) ? tr : ((r == 0U) ? 0U : tr + 1U);
        unsigned ly_i = (row == 0U) ? ly : ((r == 0U) ? 1U : 0U);
        DCT_FILL_COS(cy, ly_i);
        DCT_FILL_COS(cx, DCT_B - 1U);
        float west = DCT_EVAL_TILE(tr_i, tc, cy, cx);
        DCT_FILL_COS(cx, 0U);
        float east = DCT_EVAL_TILE(tr_i, tc_next, cy, cx);
        vals[row] = (1.0f - u) * west + u * east;
    }
    return (1.0f - v) * vals[0] + v * vals[1];
}
