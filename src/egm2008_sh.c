/*
 * EGM2008 sparse geodetic spherical harmonic evaluator (4pi-orthonormalized, rate-distortion
 * optimized coefficients).  Walks one order-major list of nonzero coefficients, so every order
 * stops at its last nonzero degree without a per-order index.  Zero stack arrays, zero heap
 * allocation.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_sh_data.h"

_Static_assert(EGM2008_SH_MAX_ENTRY_BITS <= 32U, "each entry must fit one aligned 32-bit peek");

/* @implements REQ-EGM-LLR-002 */
float mcu_geo_egm2008_sh(float lat_deg, float lon_deg)
{
    float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
    float lon = mcu_geo_wrap_lon_360(lon_deg);
    float x = mcu_geo_sin_deg(lat);
    float s = mcu_geo_cos_lat_deg(lat);
    float s1 = s * mcu_geo_sin_deg(lon);
    float c1 = s * mcu_geo_cos_deg(lon);

    float cm = EGM2008_SH_Q; /* q * P_m^m(x) * cos(m * lon) */
    float sm = 0.0f;         /* q * P_m^m(x) * sin(m * lon) */
    float sum = 0.0f;

    /* Slots of order m: (cos, sin) pairs for n = m..NMAX.  The sine slots of m = 0 are unused. */
    unsigned m = 0U;
    uint32_t slot = 0xffffffffU; /* one before the first slot; wraps to >= 0 on the first entry */
    uint32_t n_slots = 2U * (EGM2008_SH_NMAX + 1U);
    uint32_t pos = 0U;

    float ac = 0.0f;       /* sum of C * P / P_m^m over the current order */
    float as = 0.0f;       /* sum of S * P / P_m^m */
    float p = 1.0f;        /* P_n^m / P_m^m */
    float w = 0.0f;        /* P_(n-1)^m / (P_m^m * a_n), a_n = sqrt(f / d) */
    float d = 0.0f;        /* n^2 - m^2 */
    float f_ofs = -1.0f;   /* 4m^2 - 1, so that f = 4n^2 - 1 = 4d + f_ofs */
    float d_step = 1.0f;   /* 2n + 1 */
    uint32_t n_slot = 0U;  /* cosine slot of degree n */

    /* The end marker is an entry in the first slot past order MMAX. */
    while (m <= EGM2008_SH_MMAX) {
        unsigned step;
        float v;
        pos += mcu_geo_sparse_entry(mcu_geo_peek32_aligned(egm2008_sh_data, pos), &step, &v);
        slot += step;

        while (slot >= n_slots) {
            sum += (cm * ac) + (sm * as);
            slot -= n_slots;
            n_slots -= 2U;
            m += 1U;
            float fm = (float)m;
            float k = (m == 1U) ? 1.73205081f : mcu_geo_sqrtf_pos(1.0f + (0.5f / fm));
            float next_c = k * ((c1 * cm) - (s1 * sm));
            sm = k * ((s1 * cm) + (c1 * sm));
            cm = next_c;
            ac = 0.0f;
            as = 0.0f;
            p = 1.0f;
            w = 0.0f;
            d = 0.0f;
            f_ofs = (4.0f * (fm * fm)) - 1.0f;
            d_step = (2.0f * fm) + 1.0f;
            n_slot = 0U;
        }

        while ((n_slot + 1U) < slot) {
            d += d_step;
            d_step += 2.0f;
            float f = (4.0f * d) + f_ofs;
            float t = 1.0f / mcu_geo_sqrtf_pos(f * d);
            float next = (f * t) * ((x * p) - w);
            w = (d * t) * p;
            p = next;
            n_slot += 2U;
        }

        if ((slot & 1U) != 0U) {
            as += v * p;
        } else {
            ac += v * p;
        }
    }
    return sum;
}
