/*
 * Shared WGS84 bit-packed WMM2025 evaluator core (included by wmm2025_sweet.c and
 * wmm2025_lossless.c so each compiles as an independent translation unit).  MIT licence.
 *
 * Schmidt semi-normalized synthesis in which every running quantity already carries its
 * (a / r)^(n + 2) factor, so each (n, m) step costs one square root and one division (none with
 * MCU_GEO_WMM_NORM_LUT=1) and the longitude rotation is applied once per order.
 */

#if MCU_GEO_WMM_NORM_LUT
/* 1 / sqrt(k) for k = 1..24.  Every recurrence normalizer factorizes over it because
 * n^2 - m^2 = (n - m) * (n + m). */
static const float WMM_RSQRT[24] = {
    1.000000000e+00f, 7.071067812e-01f, 5.773502692e-01f, 5.000000000e-01f, 4.472135955e-01f,
    4.082482905e-01f, 3.779644730e-01f, 3.535533906e-01f, 3.333333333e-01f, 3.162277660e-01f,
    3.015113446e-01f, 2.886751346e-01f, 2.773500981e-01f, 2.672612419e-01f, 2.581988897e-01f,
    2.500000000e-01f, 2.425356250e-01f, 2.357022604e-01f, 2.294157339e-01f, 2.236067977e-01f,
    2.182178902e-01f, 2.132007164e-01f, 2.085144141e-01f, 2.041241452e-01f,
};
_Static_assert(WMM_NMAX <= 12U, "WMM_RSQRT covers k <= 2 * WMM_NMAX");
#endif

/* Unpack one (main, secular variation) pair of offset-binary fields and scale the latter by dts.
 * A zero-width field decodes to 0. */
/* @implements REQ-WMM-LLR-002 */
static inline float WMM_READ_COEFF(uint32_t raw, unsigned wm, unsigned ws, float dts)
{
    uint32_t span_m = ((uint32_t)1U) << wm;
    uint32_t span_s = ((uint32_t)1U) << ws;
    uint32_t main_u = (raw & (span_m - 1U)) - (span_m >> 1U);
    uint32_t sv_u = ((raw >> wm) & (span_s - 1U)) - (span_s >> 1U);
    int32_t main_i = (int32_t)main_u;
    int32_t sv_i = (int32_t)sv_u;
    return (float)main_i + (dts * (float)sv_i);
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
    float rn = 6378137.0f / mcu_geo_sqrtf_pos(1.0f - (e2 * slat * slat));
    float pe = (rn + alt_m) * clat;
    float ze = ((rn * (1.0f - e2)) + alt_m) * slat;
    float ir = 1.0f / mcu_geo_sqrtf_pos((pe * pe) + (ze * ze));
    float ct = ze * ir;
    float st = pe * ir;
    float ar = 6371200.0f * ir;

    /* (cm, sm) = q_main * (a / r)^(m + 2) * P_m^m / sin(theta) * (cos, sin)(m * lon).  For m >= 1
     * one factor sin(theta) stays out of P_n^m, which removes the 1 / sin(theta) singularity and
     * keeps full accuracy all the way to the exact poles (+/-90 deg). */
    float c1 = ar * mcu_geo_cos_deg(lon);
    float s1 = ar * mcu_geo_sin_deg(lon);
    float cm = ar * ar * WMM_Q_MAIN;
    float sm = 0.0f;
    float br0 = 0.0f; /* order-0 part of the radial field */
    float br = 0.0f;  /* m >= 1 part, still divided by sin(theta) */
    float bt = 0.0f;
    float bl = 0.0f;
    float dscale = ar * ct; /* order-0 dP/dtheta recurrence gain; 0 for m >= 1 */
    uint32_t pos = 0U;
    unsigned m = 0U;

    /* @implements REQ-WMM-LLR-004 */
    for (;;) {
        float fm = (float)m;
        float fn = fm;                 /* n */
        float f2n1 = (2.0f * fm) + 1.0f; /* 2n + 1 */
        float nm = f2n1;               /* (n + 1)^2 - m^2 */
        float diag = f2n1;             /* 2m + 1 */
        float p = 1.0f;                /* P_n^m relative to (cm, sm) */
        float w = 0.0f;                /* sqrt(n^2 - m^2) * P_(n-1)^m, same scaling */
        float d = 0.0f;                /* order 0: -(dP_n / dtheta) / sin(theta); else w */
        /* Per-order sums over n of coefficient * {P, n * P, d} for cos (a*) and sin (b*). */
        float a0 = 0.0f;
        float a1 = 0.0f;
        float a2 = 0.0f;
        float b0 = 0.0f;
        float b1 = 0.0f;
        float b2 = 0.0f;
        unsigned n = m;
        for (;;) {
            unsigned meta = WMM_META_ARR[n];
            unsigned wm = (meta >> 4U) + WMM_BASE_M;
            unsigned ws = meta & 0x0fU;
            float np = fn * p;
            uint32_t raw = mcu_geo_peek32_aligned(WMM_DATA_ARR, pos);
            float g = WMM_READ_COEFF(raw, wm, ws, dts);
            pos += wm + ws;
            d = w + (dscale * d);
            a0 += g * p;
            a1 += g * np;
            a2 += g * d;
            if (m != 0U) {
#if WMM_SINGLE_PEEK
                /* Generator proof: bits 32 and above of every (g, h) quad are zero. */
                raw >>= wm + ws;
#else
                raw = MCU_GEO_PEEK32_ALIGNED(WMM_DATA_ARR, pos);
#endif
                float h = WMM_READ_COEFF(raw, wm, ws, dts);
                pos += wm + ws;
                b0 += h * p;
                b1 += h * np;
                b2 += h * d;
            }
            if (n == WMM_NMAX) {
                break;
            }
#if MCU_GEO_WMM_NORM_LUT
            float t = ar * (WMM_RSQRT[n - m] * WMM_RSQRT[n + m]);
#else
            float t = ar / mcu_geo_sqrtf_pos(nm);
#endif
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
        if (m == WMM_NMAX) {
            break;
        }

        /* P_(m+1)^(m+1) / P_m^m = sqrt((2m + 1) / (2m + 2)) * sin(theta); 1 for m = 0 because
         * the sin(theta) factor of order 1 stays out. */
#if MCU_GEO_WMM_NORM_LUT
        float norm = diag * (WMM_RSQRT[2U * m] * WMM_RSQRT[(2U * m) + 1U]);
#else
        float norm = mcu_geo_sqrtf_pos(diag / (diag + 1.0f));
#endif
        float k = (m == 0U) ? 1.0f : (st * norm);
        float next_c = k * ((c1 * cm) - (s1 * sm));
        sm = k * ((s1 * cm) + (c1 * sm));
        cm = next_c;
        m += 1U;
    }

    /* @implements REQ-WMM-LLR-003 */
    br = br0 + (st * br);
    float cr = (st * clat) + (ct * slat);
    float sr = (ct * clat) - (st * slat);
    out->north_nt = (bt * cr) + (br * sr);
    out->east_nt = bl;
    out->down_nt = (bt * sr) - (br * cr);
}
