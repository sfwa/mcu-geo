/*
 * Shared WGS84 bit-packed WMM2025 evaluator core (included by wmm2025_sweet.c and
 * wmm2025_lossless.c so each compiles as an independent translation unit).  MIT licence.
 */

#ifndef WMM_ALWAYS_HAS_SV
#define WMM_ALWAYS_HAS_SV 0
#endif

/* @implements REQ-WMM-LLR-002 */
static float WMM_READ_COEFF(uint32_t *pos, uint8_t meta, float dts)
{
    unsigned meta_u = (unsigned)meta;
    unsigned wm = (meta_u >> 4U) + WMM_BASE_M;
    unsigned ws = meta_u & 0x0fU;
#if !MCU_GEO_USE_UNALIGNED_LE && defined(WMM_MAX_PAIR_BITS) && (WMM_MAX_PAIR_BITS <= 32U)
    /* Default aligned reader supplies all 32 bits: every (main, SV) pair fits in one peek. */
    uint32_t raw = mcu_geo_peek32_aligned(WMM_DATA_ARR, *pos);
    *pos += wm;
    float v = (float)mcu_geo_sext(raw, wm);
#if WMM_ALWAYS_HAS_SV
    *pos += ws;
    v += dts * (float)mcu_geo_sext(raw >> wm, ws);
#else
    if (ws != 0U) {
        *pos += ws;
        v += dts * (float)mcu_geo_sext(raw >> wm, ws);
    }
#endif
    return v;
#elif !MCU_GEO_USE_UNALIGNED_LE
    /* Wider custom tables: combine when wm + ws <= 32, fall back to second read otherwise. */
    uint32_t raw = mcu_geo_peek32_aligned(WMM_DATA_ARR, *pos);
    *pos += wm;
    float v = (float)mcu_geo_sext(raw, wm);
#if WMM_ALWAYS_HAS_SV
    uint32_t sraw =
        ((wm + ws) <= 32U) ? (raw >> wm) : mcu_geo_peek32_aligned(WMM_DATA_ARR, *pos);
    *pos += ws;
    v += dts * (float)mcu_geo_sext(sraw, ws);
#else
    if (ws != 0U) {
        uint32_t sraw =
            ((wm + ws) <= 32U) ? (raw >> wm) : mcu_geo_peek32_aligned(WMM_DATA_ARR, *pos);
        *pos += ws;
        v += dts * (float)mcu_geo_sext(sraw, ws);
    }
#endif
    return v;
#else
    float v = (float)mcu_geo_read_sbits(WMM_DATA_ARR, pos, wm);
#if WMM_ALWAYS_HAS_SV
    v += dts * (float)mcu_geo_read_sbits(WMM_DATA_ARR, pos, ws);
#else
    if (ws != 0U) {
        v += dts * (float)mcu_geo_read_sbits(WMM_DATA_ARR, pos, ws);
    }
#endif
    return v;
#endif
}

/* @implements REQ-WMM-LLR-003, REQ-WMM-LLR-004 */
static void WMM_EVAL_IMPL(float lat_deg, float lon_deg, float alt_m, float year, mcu_geo_mag_t *out)
{
    /* @implements REQ-WMM-LLR-003 */
    float dts = (year - WMM_REF_YEAR) * WMM_SV_RATIO;
    float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
    float lon = mcu_geo_wrap_lon_360(lon_deg);

    float slat = mcu_geo_sin_deg(lat);
    float clat = mcu_geo_cos_lat_deg(lat);
    float e2 = 0.00669437999f;
    float rn = 6378137.0f / mcu_geo_sqrtf(1.0f - (e2 * slat * slat));
    float pe = (rn + alt_m) * clat;
    float ze = ((rn * (1.0f - e2)) + alt_m) * slat;
    float r = mcu_geo_sqrtf((pe * pe) + (ze * ze));
    float ct = ze / r;
    float st = pe / r;
    float ar = 6371200.0f / r;

    float s1 = mcu_geo_sin_deg(lon);
    float c1 = mcu_geo_cos_deg(lon);
    float cm = 1.0f;
    float sm = 0.0f;
    /* For m >= 1, factor sin(theta) out of P_n^m (q_11 = 1) to eliminate the 1/sin(theta)
     * singularity and evaluate accurately all the way to the exact poles (+/-90 deg). */
    float p_mm = 1.0f;
    float ratio_m = ar * ar * WMM_Q_MAIN;
    float br = 0.0f;
    float br_m1 = 0.0f;
    float bt = 0.0f;
    float bl = 0.0f;
    uint32_t pos = 0U;
#if MCU_GEO_WMM_NORM_LUT && defined(WMM_DIAG_LUT) && defined(WMM_SNM_LUT)
    unsigned snm_idx = 0U;
#endif

    /* @implements REQ-WMM-LLR-004 */
    for (unsigned m = 0U; m <= WMM_NMAX; ++m) {
        if (m != 0U) {
            float nc = (c1 * cm) - (s1 * sm);
            sm = (s1 * cm) + (c1 * sm);
            cm = nc;
            if (m >= 2U) {
#if MCU_GEO_WMM_NORM_LUT && defined(WMM_DIAG_LUT) && defined(WMM_SNM_LUT)
                p_mm *= WMM_DIAG_LUT[m - 2U] * st;
#else
                p_mm *= mcu_geo_sqrtf(1.0f - (0.5f / (float)m)) * st;
#endif
            }
            ratio_m *= ar;
        }
        float p1 = p_mm;
        float p0 = 0.0f;
        float dp1 = 0.0f;
        float dp0 = 0.0f;
        float s_prev = 0.0f;
        float ratio = ratio_m;
        for (unsigned n = m; n <= WMM_NMAX; ++n) {
            float p = p1;
            float dp = 0.0f;
            float s_nm = 0.0f;
            if (n > m) {
#if MCU_GEO_WMM_NORM_LUT && defined(WMM_DIAG_LUT) && defined(WMM_SNM_LUT)
                s_nm = WMM_SNM_LUT[snm_idx];
                snm_idx += 1U;
#else
                unsigned snm_u = (n * n) - (m * m);
                s_nm = mcu_geo_sqrtf((float)snm_u);
#endif
                unsigned two_n_m1 = (2U * n) - 1U;
                float f2n1 = (float)two_n_m1;
                p = ((f2n1 * ct * p1) - (s_prev * p0)) / s_nm;
                /* Order-0 derivative recurrence avoids O(1)-O(1) cancellation near +/-90 deg. */
                if (m == 0U) {
                    dp = ((f2n1 * ((ct * dp1) - (st * p1))) - (s_prev * dp0)) / s_nm;
                    dp0 = dp1;
                    dp1 = dp;
                }
                ratio *= ar;
            }
            if (m != 0U) {
                /* dP_n^m/dtheta = n*ct*(P_n^m/st) - s_nm*(P_{n-1}^m/st), exact at st=0. */
                dp = ((float)n * ct * p) - (s_nm * p1);
            }
            p0 = p1;
            p1 = p;
            s_prev = s_nm;
            if (n != 0U) {
                uint8_t meta = WMM_META_ARR[n - 1U];
                float gv = WMM_READ_COEFF(&pos, meta, dts);
                float hv = (m != 0U) ? WMM_READ_COEFF(&pos, meta, dts) : 0.0f;
                float rgc = ratio * ((gv * cm) + (hv * sm));
                bt -= rgc * dp;
                unsigned n_plus_1 = n + 1U;
                if (m == 0U) {
                    br += (float)n_plus_1 * rgc * p;
                } else {
                    br_m1 += (float)n_plus_1 * rgc * p;
                    bl += ratio * (float)m * ((gv * sm) - (hv * cm)) * p;
                }
            }
        }
    }

    /* @implements REQ-WMM-LLR-003 */
    br += st * br_m1;
    float nc = -bt;
    float cr = (st * clat) + (ct * slat);
    float sr = (ct * clat) - (st * slat);
    out->north_nt = (nc * cr) + (br * sr);
    out->east_nt = bl;
    out->down_nt = (nc * sr) - (br * cr);
}
