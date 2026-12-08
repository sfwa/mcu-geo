/*
 * WMM2025 coarse spherical evaluator (N=5, no secular variation, centred at 2027.5).
 * Single flat int8_t array with per-degree IEEE-754 power-of-2 exponents and axial
 * dipole g_1^0 pre-initialization.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_coarse_data.h"

/* @implements REQ-WMM-LLR-001 */
void mcu_geo_wmm2025_coarse(float lat_deg, float lon_deg, float alt_m, float year,
                            mcu_geo_mag_t *out)
{
    (void)year;
    float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
    float lon = mcu_geo_wrap_lon_360(lon_deg);
    float ct = mcu_geo_sin_deg(lat);
    float st = mcu_geo_cos_lat_deg(lat);
    float s1 = mcu_geo_sin_deg(lon);
    float c1 = mcu_geo_cos_deg(lon);

    float ar = 6371200.0f / (6371200.0f + alt_m);
    float cm = 1.0f;
    float sm = 0.0f;
    float p_mm = 1.0f;
    float ratio_m = ar * ar;

    /* Pre-initialize accumulators with axial dipole (n=1, m=0) so g_1^0 does not
     * blow out the int8_t dynamic range of degree n=1. */
    float g10r = WMM2025_COARSE_G10_OFFSET * ratio_m * ar;
    float br = 2.0f * g10r * ct;
    float br_m1 = 0.0f;
    float bt = g10r * st;
    float bl = 0.0f;
    unsigned idx = 0U;

    for (unsigned m = 0U; m <= WMM2025_COARSE_NMAX; ++m) {
        if (m != 0U) {
            float nc = (c1 * cm) - (s1 * sm);
            sm = (s1 * cm) + (c1 * sm);
            cm = nc;
            if (m >= 2U) {
                p_mm *= mcu_geo_sqrtf(1.0f - (0.5f / (float)m)) * st;
            }
            ratio_m *= ar;
        }
        float p1 = p_mm;
        float p0 = 0.0f;
        float dp1 = 0.0f;
        float dp0 = 0.0f;
        float s_prev = 0.0f;
        float ratio = ratio_m;
        for (unsigned n = m; n <= WMM2025_COARSE_NMAX; ++n) {
            float p = p1;
            float dp = 0.0f;
            float s_nm = 0.0f;
            if (n > m) {
                unsigned snm_u = (n * n) - (m * m);
                unsigned two_n_m1 = (2U * n) - 1U;
                s_nm = mcu_geo_sqrtf((float)snm_u);
                float f2n1 = (float)two_n_m1;
                p = ((f2n1 * ct * p1) - (s_prev * p0)) / s_nm;
                if (m == 0U) {
                    dp = ((f2n1 * ((ct * dp1) - (st * p1))) - (s_prev * dp0)) / s_nm;
                    dp0 = dp1;
                    dp1 = dp;
                }
                ratio *= ar;
            }
            if (m != 0U) {
                dp = ((float)n * ct * p) - (s_nm * p1);
            }
            p0 = p1;
            p1 = p;
            s_prev = s_nm;
            if (n != 0U) {
                float sc = mcu_geo_pow2_bias(wmm2025_coarse_exp[n - 1U]);
                float gv = (float)wmm2025_coarse_m8[idx] * sc;
                idx += 1U;
                float hv = 0.0f;
                if (m != 0U) {
                    hv = (float)wmm2025_coarse_m8[idx] * sc;
                    idx += 1U;
                }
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

    br += st * br_m1;
    out->north_nt = -bt;
    out->east_nt = bl;
    out->down_nt = -br;
}
