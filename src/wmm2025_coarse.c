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
    float ar = 6371200.0f / (6371200.0f + alt_m);

    /* Same factored recurrence as wmm2025_bitpack_impl.h: (cm, sm) carries (a / r)^(m + 2) and
     * P_m^m, and one factor sin(theta) stays out of every order m >= 1. */
    float c1 = ar * mcu_geo_cos_deg(lon);
    float s1 = ar * mcu_geo_sin_deg(lon);
    float cm = ar * ar;
    float sm = 0.0f;
    float br0 = 0.0f;
    float br = 0.0f;
    float bt = 0.0f;
    float bl = 0.0f;
    float dscale = ar * ct;

    /* Start the order-0 sums with the axial dipole (n = 1, m = 0) so g_1^0 does not blow out the
     * int8_t dynamic range of degree n = 1. */
    float a2 = WMM2025_COARSE_G10_OFFSET * ar;
    float a0 = a2 * ct;
    float a1 = a0;
    unsigned idx = 0U;
    unsigned m = 0U;

    for (;;) {
        float fm = (float)m;
        float fn = fm;
        float f2n1 = (2.0f * fm) + 1.0f;
        float nm = f2n1;
        float diag = f2n1;
        float p = 1.0f;
        float w = 0.0f;
        float d = 0.0f;
        float b0 = 0.0f;
        float b1 = 0.0f;
        float b2 = 0.0f;
        unsigned n = m;
        for (;;) {
            float np = fn * p;
            d = w + (dscale * d);
            if (n != 0U) {
                float sc = mcu_geo_pow2_bias(wmm2025_coarse_exp[n - 1U]);
                float g = sc * (float)wmm2025_coarse_m8[idx];
                idx += 1U;
                a0 += g * p;
                a1 += g * np;
                a2 += g * d;
                if (m != 0U) {
                    float h = sc * (float)wmm2025_coarse_m8[idx];
                    idx += 1U;
                    b0 += h * p;
                    b1 += h * np;
                    b2 += h * d;
                }
            }
            if (n == WMM2025_COARSE_NMAX) {
                break;
            }
            float t = ar / mcu_geo_sqrtf_pos(nm);
            float next = t * ((f2n1 * (ct * p)) - w);
            w = t * (nm * p);
            p = next;
            fn += 1.0f;
            f2n1 += 2.0f;
            nm += f2n1;
            n += 1U;
        }

        if (m == 0U) {
            br0 = cm * (a0 + a1);
            bt = -(cm * (st * a2));
            dscale = 0.0f;
        } else {
            br += (cm * (a0 + a1)) + (sm * (b0 + b1));
            bt += (cm * ((ct * a1) - a2)) + (sm * ((ct * b1) - b2));
            bl += fm * ((sm * a0) - (cm * b0));
        }
        if (m == WMM2025_COARSE_NMAX) {
            break;
        }

        a0 = 0.0f;
        a1 = 0.0f;
        a2 = 0.0f;
        float k = (m == 0U) ? 1.0f : (st * mcu_geo_sqrtf_pos(diag / (diag + 1.0f)));
        float next_c = k * ((c1 * cm) - (s1 * sm));
        sm = k * ((s1 * cm) + (c1 * sm));
        cm = next_c;
        m += 1U;
    }

    out->north_nt = bt;
    out->east_nt = bl;
    out->down_nt = -(br0 + (st * br));
}
