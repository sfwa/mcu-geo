/*
 * Shared random-access 2D-DCT tile evaluator core (included by egm2008_dct15.c and
 * egm2008_dct32.c so each compiles as an independent translation unit).  MIT licence.
 *
 * Uses:
 *   - Per-row uint32 bit offsets + sub-row uint16 checkpoint offsets (O(1) tile seek,
 *     walking at most DCT_SUB_STRIDE-1 tiles with Rice DC deltas and Exp-Golomb-0 AC).
 *   - On-the-fly 1D cosine basis via recurrence (zero DCT matrix LUT, zero 2D tile buffer).
 *   - Single-pass bilinear fast path inside tiles (blending the 1D cosine basis vectors by
 *     linearity of the separable IDCT; 87% hit rate for 15x15, 93.8% for 32x32).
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

static void DCT_FILL_COS_BLEND(float out[DCT_B], unsigned idx, float frac)
{
    float c0[DCT_B];
    DCT_FILL_COS(c0, idx);
    DCT_FILL_COS(out, idx + 1U);
    float w0 = 1.0f - frac;
    for (unsigned k = 0U; k < DCT_B; ++k) {
        out[k] = w0 * c0[k] + frac * out[k];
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
                (void)mcu_geo_read_eg0(DCT_BITS, &pos);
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

static float DCT_SAMPLE_RC(unsigned r, unsigned c)
{
#if DCT_HAS_SPOLE_CONST
    if (r >= DCT_LAT_STEPS) {
        return DCT_SPOLE_M;
    }
#endif
    unsigned tr = r / DCT_B;
    unsigned ly = r - tr * DCT_B;
    unsigned tc = c / DCT_B;
    unsigned lx = c - tc * DCT_B;
    float cy[DCT_B];
    float cx[DCT_B];
    DCT_FILL_COS(cy, ly);
    DCT_FILL_COS(cx, lx);
    return DCT_EVAL_TILE(tr, tc, cy, cx);
}

float DCT_FUNC_NAME(float lat_deg, float lon_deg)
{
    lat_deg = mcu_geo_clamp_lat(lat_deg, 90.0f);
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);

    float down = (90.0f - lat_deg) * ((float)DCT_LAT_STEPS / 180.0f);
    float across = lon_deg * ((float)DCT_GRID_COLS / 360.0f);

    unsigned r = (unsigned)down;
    if (r >= DCT_LAT_STEPS) {
        r = DCT_LAT_STEPS - 1U;
    }
    unsigned c = (unsigned)across;
    if (c >= DCT_GRID_COLS) {
        c = 0U;
    }

    float v = down - (float)r;
    float u = across - (float)c;

    unsigned tr = r / DCT_B;
    unsigned ly = r - tr * DCT_B;
    unsigned tc = c / DCT_B;
    unsigned lx = c - tc * DCT_B;

    /* Fast interior path: all 4 bilinear corners belong to the same tile (tr, tc). */
    if (ly + 1U < DCT_B && lx + 1U < DCT_B) {
        float cy[DCT_B];
        float cx[DCT_B];
        DCT_FILL_COS_BLEND(cy, ly, v);
        DCT_FILL_COS_BLEND(cx, lx, u);
        return DCT_EVAL_TILE(tr, tc, cy, cx);
    }

    /* Tile-boundary fallback: evaluate the 4 surrounding grid nodes directly. */
    unsigned cn = (c + 1U == DCT_GRID_COLS) ? 0U : c + 1U;
    float north = (1.0f - u) * DCT_SAMPLE_RC(r, c) + u * DCT_SAMPLE_RC(r, cn);
    float south = (1.0f - u) * DCT_SAMPLE_RC(r + 1U, c) + u * DCT_SAMPLE_RC(r + 1U, cn);
    return (1.0f - v) * north + v * south;
}
