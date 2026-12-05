/*
 * EGM2008 bit-packed geodetic spherical harmonic evaluator (L=106, M=83, q=0.0625 m,
 * 4pi-orthonormalized).  Stops each order m at its last nonzero degree (2,377 steps).
 * Zero stack arrays, zero heap allocation.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_sh_data.h"

float mcu_geo_egm2008_sh(float lat_deg, float lon_deg)
{
    lat_deg = mcu_geo_clamp_lat(lat_deg, 90.0f);
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);
    float x = mcu_geo_sin_deg(lat_deg);
    float s = mcu_geo_cos_deg(lat_deg);
    float s1 = mcu_geo_sin_deg(lon_deg);
    float c1 = mcu_geo_cos_deg(lon_deg);

    float cm = 1.0f;
    float sm = 0.0f;
    float p_mm = 1.0f;
    float sum = 0.0f;
    uint32_t pos = 0U;

    for (unsigned m = 0U; m <= EGM2008_SH_MMAX; ++m) {
        if (m == 1U) {
            p_mm = 1.73205081f * s;
        } else if (m >= 2U) {
            p_mm *= mcu_geo_sqrtf((float)(2U * m + 1U) / (float)(2U * m)) * s;
        }
        if (m != 0U) {
            float nc = c1 * cm - s1 * sm;
            sm = s1 * cm + c1 * sm;
            cm = nc;
        }

        unsigned n_end = (unsigned)egm2008_sh_end[m];
        if (n_end < m) {
            continue;
        }

        float p1 = p_mm;
        float p0 = 0.0f;
        for (unsigned n = m; n <= n_end; ++n) {
            float p = p1;
            if (n > m) {
                float d = (float)(n * n - m * m);
                float a = mcu_geo_sqrtf((float)((2U * n + 1U) * (2U * n - 1U)) / d);
                p = a * x * p1;
                if (n > m + 1U) {
                    float b = mcu_geo_sqrtf(
                        (float)((2U * n + 1U) * ((n - 1U) * (n - 1U) - m * m)) /
                        ((float)(2U * n - 3U) * d));
                    p -= b * p0;
                }
                p0 = p1;
                p1 = p;
            }
            unsigned w = (unsigned)((egm2008_sh_widths[n >> 1U] >> ((n & 1U) << 2U)) & 0x0fU);
            if (w != 0U) {
                float cv = (float)mcu_geo_read_sbits(egm2008_sh_data, &pos, w);
                float sv = m != 0U ? (float)mcu_geo_read_sbits(egm2008_sh_data, &pos, w) : 0.0f;
                sum += p * (cv * cm + sv * sm);
            }
        }
    }

    return sum * EGM2008_SH_Q;
}
