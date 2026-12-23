/*
 * WGS84 ellipsoid, fixed-point e7/e8 coordinates, ECEF <-> LLA <-> local NED transforms,
 * curvature radii, Somigliana normal gravity, great-circle interpolation, and geodesic helpers.
 * Pure C11 int64 fixed-point + float32: zero double promotion, zero 64-bit integer divisions,
 * zero static RAM, zero heap, and zero libm calls when built with MCU_GEO_NO_LIBM=1.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

#define WGS84_Q10_SCALE_M        (1.0f / 1024.0f)
#define WGS84_INV_Q30            (1.0f / 1073741824.0f)
#define WGS84_FLATTENING         (1.0f / MCU_GEO_WGS84_INV_F)
#define WGS84_MIN_ECEF_R2_KM1024 37250000 /* (~6,250 km)^2 in 1,024 m units */
#define WGS84_MAX_ECEF_R2_KM1024 41545000 /* (~6,600 km)^2 in 1,024 m units */
#define WGS84_FULL_TURN_E7       3600000000LL
#define WGS84_HALF_TURN_E7       1800000000LL
#define WGS84_FULL_TURN_E8       36000000000LL
#define WGS84_HALF_TURN_E8       18000000000LL
#define WGS84_A_Q10              6531212288LL          /* a = 6378137 m */
#define WGS84_A_Q40              7012835795048333312LL /* a = 6378137 m */

/* High word of a 32 x 32-bit product: one UMULL, so an expression rather than a call. */
#define WGS84_MULHI(a, b) ((uint32_t)(((uint64_t)(a) * (uint64_t)(b)) >> 32U))

/* floor(v / 2^n): every arithmetic right shift of a signed value in this file. */
/* @implements REQ-WGS-LLR-001 */
static inline int64_t wgs84_asr(int64_t v, uint32_t n)
{
    return v >> n;
}

/* Exact 64-bit divmod by a divisor below 2^16: three 32-bit divisions. */
/* @implements REQ-WGS-LLR-001 */
static uint64_t wgs84_udivmod_u16(uint64_t num, uint32_t den, uint32_t *rem_out)
{
    uint32_t hi = (uint32_t)(num >> 32U);
    uint32_t lo = (uint32_t)num;
    uint32_t q2 = hi / den;
    uint32_t part = ((hi - (q2 * den)) << 16U) | (lo >> 16U);
    uint32_t q1 = part / den;
    part = ((part - (q1 * den)) << 16U) | (lo & 0xffffU);
    uint32_t q0 = part / den;
    *rem_out = part - (q0 * den);
    q0 += q1 << 16U;
    return (((uint64_t)q2) << 32U) | (uint64_t)q0;
}

/* Any angle in 1e-8 degrees reduced exactly into [-360, 360] deg.  360e8 = 17578125 * 2^11, so the
 * rare large input needs four 32-bit remainders (7 new bits after the first). */
/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_mod_turn_e8(int64_t deg_e8)
{
    int64_t res = deg_e8;
    if ((deg_e8 > WGS84_FULL_TURN_E8) || (deg_e8 < (-WGS84_FULL_TURN_E8))) {
        uint64_t mag = (deg_e8 < 0) ? (0ULL - (uint64_t)deg_e8) : (uint64_t)deg_e8;
        uint32_t rem = (uint32_t)(mag >> 32U) % 17578125U;
        uint32_t lo = (uint32_t)mag;
        for (unsigned i = 0U; i < 3U; ++i) {
            rem = ((rem << 7U) | (lo >> 25U)) % 17578125U;
            lo <<= 7U;
        }
        uint64_t rem_e8 = (((uint64_t)rem) << 11U) | (mag & 2047ULL);
        res = (deg_e8 < 0) ? (-(int64_t)rem_e8) : (int64_t)rem_e8;
    }
    return res;
}

/* An angle within a few turns wrapped into (-180, 180] deg, in 1e-8 degrees. */
/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_wrap_half_turn_e8(int64_t deg_e8)
{
    int64_t d = deg_e8;
    while (d > WGS84_HALF_TURN_E8) {
        d -= WGS84_FULL_TURN_E8;
    }
    while (d <= (-WGS84_HALF_TURN_E8)) {
        d += WGS84_FULL_TURN_E8;
    }
    return d;
}

/* @implements REQ-WGS-LLR-001 */
static int32_t wgs84_round_to_i32(float x)
{
    float rnd = x + ((x >= 0.0f) ? 0.5f : -0.5f);
    return (int32_t)rnd;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_div10_round_i64(int64_t v)
{
    bool neg = v < 0;
    uint64_t mag = neg ? (0ULL - (uint64_t)v) : (uint64_t)v;
    uint32_t rem = 0U;
    uint64_t q = wgs84_udivmod_u16(mag, 10U, &rem);
    if (rem >= 5U) {
        q++;
    }
    return neg ? (-(int64_t)q) : (int64_t)q;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_mm_to_q10(int64_t mm)
{
    bool neg = mm < 0;
    uint64_t mag = neg ? (0ULL - (uint64_t)mm) : (uint64_t)mm;
    uint32_t rem = 0U;
    uint64_t q = wgs84_udivmod_u16(mag, 125U, &rem);
    uint32_t rem_q10 = ((rem * 128U) + 62U) / 125U; /* 1024 / 1000 = 128 / 125 */
    uint64_t q10_u = (q << 7U) + (uint64_t)rem_q10;
    int64_t q10 = (int64_t)q10_u;
    return neg ? (-q10) : q10;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_q10_to_mm(int64_t q10)
{
    return wgs84_asr((q10 * 125LL) + 64LL, 7U); /* 1000 / 1024 = 125 / 128 */
}

/* @implements REQ-WGS-LLR-001 */
static float wgs84_q10_to_m(int64_t ticks)
{
    int32_t m_part = (int32_t)wgs84_asr(ticks, 10U);
    int32_t f_part = (int32_t)(ticks & 1023);
    return (float)m_part + ((float)f_part * WGS84_Q10_SCALE_M);
}

/* @implements REQ-WGS-LLR-001 */
static float wgs84_dot3(const float a[3], const float b[3])
{
    return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

/* out = k * (a x b); out may not alias a or b. */
/* @implements REQ-WGS-LLR-001 */
static void wgs84_cross3(const float a[3], const float b[3], float k, float out[3])
{
    out[0] = ((a[1] * b[2]) - (a[2] * b[1])) * k;
    out[1] = ((a[2] * b[0]) - (a[0] * b[2])) * k;
    out[2] = ((a[0] * b[1]) - (a[1] * b[0])) * k;
}

/* p - origin in metres. */
/* @implements REQ-WGS-LLR-001 */
static void wgs84_diff_m(const mcu_geo_ecef_q10_t *origin, const mcu_geo_ecef_q10_t *p, float d[3])
{
    d[0] = wgs84_q10_to_m(p->x_q10 - origin->x_q10);
    d[1] = wgs84_q10_to_m(p->y_q10 - origin->y_q10);
    d[2] = wgs84_q10_to_m(p->z_q10 - origin->z_q10);
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_m_to_q10(float m)
{
    int32_t whole = (int32_t)m;
    int32_t frac = wgs84_round_to_i32((m - (float)whole) * 1024.0f);
    return ((int64_t)whole * 1024LL) + (int64_t)frac;
}

/* out = p + (dx, dy, dz), each below 2^31 m.  out may be p. */
/* @implements REQ-WGS-LLR-001 */
static void wgs84_add_m(const mcu_geo_ecef_q10_t *p, float dx, float dy, float dz,
                        mcu_geo_ecef_q10_t *out)
{
    out->x_q10 = p->x_q10 + wgs84_m_to_q10(dx);
    out->y_q10 = p->y_q10 + wgs84_m_to_q10(dy);
    out->z_q10 = p->z_q10 + wgs84_m_to_q10(dz);
}

/* round(v * c) for |v| < 2^34 and c in Q36 with |c| <= 1: v = 8 vh + vl, c = 64 ch + cl, and the
 * neglected vl * cl is below 1e-8. */
/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_mul_q36(int64_t v, int64_t c_q36)
{
    int32_t vh = (int32_t)wgs84_asr(v, 3U);
    int32_t ch = (int32_t)wgs84_asr(c_q36, 6U);
    int32_t vl8 = ((int32_t)(v & 7)) * 8;
    int32_t cl = (int32_t)(c_q36 & 63);
    int64_t cross = ((int64_t)vl8 * (int64_t)ch) + ((int64_t)vh * (int64_t)cl);
    int64_t p = ((int64_t)vh * (int64_t)ch) + wgs84_asr(cross, 6U);
    return wgs84_asr(p + 67108864LL, 27U);
}

#if MCU_GEO_NO_LIBM
/* ~1 ULP atan2(y, x): reduction to |z| <= tan(pi/8) with a single division, then a degree-9 odd
 * minimax polynomial.  atan2(0, 0) is 0. */
/* @implements REQ-WGS-LLR-004 */
static float wgs84_atan2_rad(float y, float x)
{
    float num = (y < 0.0f) ? (-y) : y;
    float den = (x < 0.0f) ? (-x) : x;
    float base = 0.0f;
    if (num > (2.414213562373095f * den)) {
        float t = den;
        base = 1.5707963267948966f;
        den = num;
        num = -t;
    } else if (num > (0.4142135623730950f * den)) {
        float t = den;
        base = 0.7853981633974483f;
        den = num + t;
        num -= t;
    } else {
        /* |y / x| <= tan(pi/8): base = 0. */
    }
    float res = 0.0f;
    if (den > 0.0f) {
        float z = num / den;
        float z2 = z * z;
        res = base + (z + ((z * z2) *
                           (-3.33329491539e-1f +
                            (z2 * (1.99777106478e-1f +
                                   (z2 * (-1.38776856032e-1f + (z2 * 8.05374449538e-2f))))))));
        if (x < 0.0f) {
            res = MCU_GEO_PI - res;
        }
        if (y < 0.0f) {
            res = -res;
        }
    }
    return res;
}
#else
/* @implements REQ-WGS-LLR-004 */
static float wgs84_atan2_rad(float y, float x)
{
    return atan2f(y, x);
}
#endif

/* @implements REQ-WGS-LLR-004 */
static void wgs84_sincos_rad(float rad, float *s_out, float *c_out)
{
#if MCU_GEO_NO_LIBM
    float ht = rad * (1.0f / MCU_GEO_PI);
    *s_out = mcu_geo_sin_ht(ht);
    *c_out = mcu_geo_sin_ht(ht + 0.5f);
#else
    *s_out = sinf(rad);
    *c_out = cosf(rad);
#endif
}

/* Q36 sin/cos of any angle in 1e-8 degrees, within 8.3e-11 (0.53 mm on the Earth's surface) and
 * exact at multiples of 90 deg once scaled to Q10 metres.  32 x 32-bit multiplies only. */
/* @implements REQ-WGS-LLR-004 */
static void wgs84_sincos_deg_e8(int64_t deg_e8, int64_t *sin_q36, int64_t *cos_q36)
{
    int64_t a = wgs84_mod_turn_e8(deg_e8);
    /* Nearest quarter turn q (1024819115 = 2^63 / 90e8) and |remainder| <= 45 deg. */
    int64_t turn = (int64_t)(int32_t)wgs84_asr(a, 5U) * 1024819115LL;
    int32_t q = (int32_t)wgs84_asr(turn + 144115188075855872LL, 58U);
    int64_t rem = a - ((int64_t)q * 9000000000LL);
    uint64_t mag = (rem < 0) ? (0ULL - (uint64_t)rem) : (uint64_t)rem;

    /* r = |remainder| in Q64 radians, 3219564204 = 2^64 * pi / 180e8. */
    uint64_t r_q64 = mag * 3219564204ULL;
    uint32_t r = (uint32_t)(r_q64 >> 32U);
    uint64_t r2_q64 = ((uint64_t)r * (uint64_t)r) + (((uint64_t)WGS84_MULHI(r, (uint32_t)r_q64)) << 1U);
    uint32_t r2 = (uint32_t)(r2_q64 >> 32U);

    /* cos(r) = 1 - r^2 (1/2 - r^2/24 + r^4/720 - r^6/40320 + r^8/3628800), fitted with truncation.
     * The last product keeps the low word of r^2, worth up to 0.7 mm on the Earth's radius. */
    uint32_t t = 213061U - WGS84_MULHI(r2, 2370U);
    t = 11930469U - WGS84_MULHI(r2, t);
    t = 357913941U - WGS84_MULHI(r2, t);
    t = 4294967295U - WGS84_MULHI(r2, t);
    uint64_t v_q65 = ((uint64_t)r2 * (uint64_t)t) + (uint64_t)WGS84_MULHI((uint32_t)r2_q64, t);
    uint64_t c_u = 68719476736ULL - (v_q65 >> 29U);

    /* sin(r) = r - r^3 (1/6 - r^2/120 + r^4/5040 - r^6/362880), fitted with truncation. */
    t = 3408031U - WGS84_MULHI(r2, 46469U);
    t = 143165339U - WGS84_MULHI(r2, t);
    t = 2863311493U - WGS84_MULHI(r2, t);
    t = WGS84_MULHI(r2, t) + 5U;
    uint64_t s_u = (r_q64 >> 28U) - (((uint64_t)r * (uint64_t)t) >> 30U);

    int64_t c = (int64_t)c_u;
    int64_t s = (int64_t)s_u;
    if (rem < 0) {
        s = -s;
    }
    uint32_t quad = (uint32_t)q;
    if ((quad & 1U) != 0U) {
        int64_t swap = s;
        s = c;
        c = -swap;
    }
    if ((quad & 2U) != 0U) {
        s = -s;
        c = -c;
    }
    *sin_q36 = s;
    *cos_q36 = c;
}

/* wgs84_sincos_deg_e8 rounded to float32. */
/* @implements REQ-WGS-LLR-004 */
static void wgs84_sincos_deg_e8_f32(int64_t deg_e8, float *s_out, float *c_out)
{
    int64_t s = 0;
    int64_t c = 0;
    wgs84_sincos_deg_e8(deg_e8, &s, &c);
    *s_out = (float)(int32_t)wgs84_asr(s, 6U) * WGS84_INV_Q30;
    *c_out = (float)(int32_t)wgs84_asr(c, 6U) * WGS84_INV_Q30;
}

/* e^2 sin^2(lat) in Q38 from sin(lat) in Q30. */
/* @implements REQ-WGS-LLR-006 */
static uint32_t wgs84_e2s2_q38(int32_t s_q30)
{
    int64_t s2_q60 = (int64_t)s_q30 * (int64_t)s_q30;
    uint32_t s2_q31 = (uint32_t)((uint64_t)s2_q60 >> 29U);
    return WGS84_MULHI(s2_q31, 3680274320U); /* e^2 in Q39 */
}

/* 1 / sqrt(1 - x) - 1 in Q38 for x = e^2 sin^2(lat) in Q38 (x^5 term < 4e-12). */
/* @implements REQ-WGS-LLR-006 */
static uint32_t wgs84_inv_w_m1_q38(uint32_t x_q38)
{
    uint32_t t = 1342177280U + (WGS84_MULHI(x_q38, 1174405120U) >> 6U); /* 5/16 + 35/128 x */
    t = 1610612736U + (WGS84_MULHI(x_q38, t) >> 6U);                    /* 3/8 */
    t = 2147483648U + (WGS84_MULHI(x_q38, t) >> 6U);                    /* 1/2 */
    return WGS84_MULHI(x_q38, t);
}

/* Unit geodetic normal at an ECEF point, in float32. */
typedef struct {
    float sin_lat;
    float cos_lat;
    float sin_lon;
    float cos_lon;
    float inv_p; /* 1 / distance from the polar axis (0 on the axis) */
} wgs84_normal_t;

/* Closed-form Bowring geodetic normal (no trigonometric calls). */
/* @implements REQ-WGS-LLR-004 */
static void wgs84_bowring_normal(const mcu_geo_ecef_q10_t *p, wgs84_normal_t *n)
{
    float x = wgs84_q10_to_m(p->x_q10);
    float y = wgs84_q10_to_m(p->y_q10);
    float z = wgs84_q10_to_m(p->z_q10);
    float ph = mcu_geo_sqrtf((x * x) + (y * y));
    n->inv_p = 0.0f;
    n->sin_lon = 0.0f;
    n->cos_lon = 1.0f;
    if (ph > 0.0f) {
        n->inv_p = 1.0f / ph;
        n->sin_lon = y * n->inv_p;
        n->cos_lon = x * n->inv_p;
    }
    /* Parametric latitude, then the direction of the ellipsoid normal. */
    float pb = ph * MCU_GEO_WGS84_B_OVER_A;
    float inv_r = 1.0f / mcu_geo_sqrtf((z * z) + (pb * pb));
    float st = z * inv_r;
    float ct = pb * inv_r;
    float num = z + ((MCU_GEO_WGS84_EP2 * MCU_GEO_WGS84_B_M) * (st * st * st));
    float den = ph - ((MCU_GEO_WGS84_E2 * MCU_GEO_WGS84_A_M) * (ct * ct * ct));
    inv_r = 1.0f / mcu_geo_sqrtf((num * num) + (den * den));
    n->sin_lat = num * inv_r;
    n->cos_lat = den * inv_r;
}

/* @implements REQ-WGS-LLR-001 */
static int32_t wgs84_unit_to_q30(float x)
{
    float q30 = x * 1073741824.0f;
    return (int32_t)q30;
}

/* a * ca + b * cb in Q40 metres for a, b in Q10 and a nearly unit vector (ca, cb) in Q30, divided by
 * the exact length of the vector.  *eps_q52 is 2 * (length - 1). */
/* @implements REQ-WGS-LLR-007 */
static int64_t wgs84_unit_dot_q40(int64_t a, int64_t b, int32_t ca, int32_t cb, int32_t *eps_q52)
{
    int64_t dot = (a * (int64_t)ca) + (b * (int64_t)cb); /* |dot| < 6760 km * 2^40 < 2^63 */
    int64_t len2_m1 = (((int64_t)ca * (int64_t)ca) - 1152921504606846976LL) + ((int64_t)cb * (int64_t)cb);
    int32_t eps = (int32_t)wgs84_asr(len2_m1, 9U);
    int64_t corr = (int64_t)(int32_t)wgs84_asr(dot, 32U) * (int64_t)eps;
    *eps_q52 = eps;
    return dot - wgs84_asr(corr, 20U);
}

/* Geodetic decomposition of an ECEF point: polar-axis distance and height above the ellipsoid. */
typedef struct {
    wgs84_normal_t n;
    int64_t p_q10;
    int64_t hae_q20;
    uint32_t e2s2_q38;
} wgs84_frame_t;

/* h = p cos(lat) + z sin(lat) - a sqrt(1 - e^2 sin^2(lat)) is stationary in lat, so the float32
 * normal (1e-7 rad) gives the height to well under a millimetre. */
/* @implements REQ-WGS-LLR-007 */
static void wgs84_frame(const mcu_geo_ecef_q10_t *p, wgs84_frame_t *f)
{
    int32_t eps = 0;
    wgs84_bowring_normal(p, &f->n);
    int64_t p_q40 = wgs84_unit_dot_q40(p->x_q10, p->y_q10, wgs84_unit_to_q30(f->n.cos_lon),
                                       wgs84_unit_to_q30(f->n.sin_lon), &eps);
    f->p_q10 = wgs84_asr(p_q40 + 536870912LL, 30U);
    int32_t s = wgs84_unit_to_q30(f->n.sin_lat);
    int64_t r_q40 =
        wgs84_unit_dot_q40(f->p_q10, p->z_q10, wgs84_unit_to_q30(f->n.cos_lat), s, &eps);
    s -= (int32_t)wgs84_asr((int64_t)s * (int64_t)eps, 52U);
    uint32_t x = wgs84_e2s2_q38(s);
    uint32_t t = 268435456U + (WGS84_MULHI(x, 167772160U) >> 6U); /* 1/16 + 5/128 x */
    t = 536870912U + (WGS84_MULHI(x, t) >> 6U);                   /* 1/8 */
    t = 2147483648U + (WGS84_MULHI(x, t) >> 6U);                  /* 1/2 */
    /* a (1 - sqrt(1 - x)) in Q40: the series is in Q38 and 25512548 = 4 a */
    uint64_t drop_q40 = (uint64_t)WGS84_MULHI(x, t) * 25512548ULL;
    f->e2s2_q38 = x;
    f->hae_q20 = wgs84_asr((r_q40 - WGS84_A_Q40) + (int64_t)drop_q40, 20U);
}

/* Q20 metres to millimetres for |v| < 2^21 m: v * 1000 / 2^20 = v * 125 / 2^17, rounded. */
/* @implements REQ-WGS-LLR-001 */
static int32_t wgs84_q20_to_mm(int64_t v)
{
    return (int32_t)wgs84_asr((v * 125LL) + 65536LL, 17U);
}

/* atan2(s, c) in 1e-8 degrees to float32 accuracy, as a multiple of 256. */
/* @implements REQ-WGS-LLR-007 */
static int64_t wgs84_angle_e8(float s, float c)
{
    float coarse = wgs84_atan2_rad(s, c) * (MCU_GEO_RAD_TO_DEG * (1.0e8f / 256.0f));
    return (int64_t)(int32_t)coarse * 256LL;
}

/* Angle correction in 1e-8 degrees for a surface displacement in Q46 metres (|d| < 256 m). */
/* @implements REQ-WGS-LLR-007 */
static int64_t wgs84_arc_e8(uint64_t d_q46, float inv_radius_m)
{
    int32_t d_q23 = (int32_t)wgs84_asr((int64_t)d_q46, 23U);
    float arc_e8 = (float)d_q23 * (MCU_GEO_RAD_TO_DEG * (1.0e8f / 8388608.0f)) * inv_radius_m;
    return (int64_t)wgs84_round_to_i32(arc_e8);
}

/* a + round((b - a) * t) for t in Q31, 0 <= t <= 1. */
/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_lerp_q31(int64_t a, int64_t b, uint32_t t_q31)
{
    int64_t d = b - a;
    uint32_t d_lo = (uint32_t)(((uint64_t)d) & 0xffffffffULL);
    uint64_t lo = (((uint64_t)d_lo * (uint64_t)t_q31) + 1073741824ULL) >> 31U;
    return a + (wgs84_asr(d, 32U) * (int64_t)t_q31 * 2LL) + (int64_t)lo;
}

/* ---- Public fixed-point coordinate helpers ----------------------------------------------- */

/* @implements REQ-WGS-LLR-002 */
bool mcu_geo_lla_e7_valid(int32_t lat_e7, int32_t lon_e7)
{
    return (lat_e7 >= (-MCU_GEO_LAT_MAX_E7)) && (lat_e7 <= MCU_GEO_LAT_MAX_E7) &&
           (lon_e7 >= (-MCU_GEO_LON_MAX_E7)) && (lon_e7 <= MCU_GEO_LON_MAX_E7);
}

/* @implements REQ-WGS-LLR-002 */
bool mcu_geo_lla_e8_valid(int64_t lat_e8, int64_t lon_e8)
{
    return (lat_e8 >= (-MCU_GEO_LAT_MAX_E8)) && (lat_e8 <= MCU_GEO_LAT_MAX_E8) &&
           (lon_e8 >= (-MCU_GEO_LON_MAX_E8)) && (lon_e8 <= MCU_GEO_LON_MAX_E8);
}

/* @implements REQ-WGS-LLR-002 */
int32_t mcu_geo_dlon_e7(int32_t lon_e7, int32_t origin_lon_e7)
{
    int64_t d = (int64_t)lon_e7 - (int64_t)origin_lon_e7;
    while (d > WGS84_HALF_TURN_E7) {
        d -= WGS84_FULL_TURN_E7;
    }
    while (d <= (-WGS84_HALF_TURN_E7)) {
        d += WGS84_FULL_TURN_E7;
    }
    return (int32_t)d;
}

/* @implements REQ-WGS-LLR-002 */
int64_t mcu_geo_dlon_e8(int64_t lon_e8, int64_t origin_lon_e8)
{
    return wgs84_wrap_half_turn_e8(wgs84_mod_turn_e8(lon_e8) - wgs84_mod_turn_e8(origin_lon_e8));
}

/* @implements REQ-WGS-LLR-003 */
float mcu_geo_e7_to_deg(int32_t deg_e7)
{
    int32_t whole = deg_e7 / 10000000;
    int32_t frac = deg_e7 - (whole * 10000000);
    return (float)whole + ((float)frac * 1e-7f);
}

/* @implements REQ-WGS-LLR-003 */
float mcu_geo_e8_to_deg(int64_t deg_e8)
{
    bool neg = deg_e8 < 0;
    uint64_t mag = neg ? (0ULL - (uint64_t)deg_e8) : (uint64_t)deg_e8;
    uint32_t rem_lo = 0U;
    uint32_t rem_hi = 0U;
    uint64_t whole = wgs84_udivmod_u16(wgs84_udivmod_u16(mag, 10000U, &rem_lo), 10000U, &rem_hi);
    uint32_t whole_hi = (uint32_t)(whole >> 24U);
    uint32_t whole_lo = (uint32_t)(whole & 0xffffffULL);
    uint32_t frac_e8 = (rem_hi * 10000U) + rem_lo;
    float val = ((float)whole_hi * 16777216.0f) + (float)whole_lo + ((float)frac_e8 * 1e-8f);
    return neg ? (-val) : val;
}

/* @implements REQ-WGS-LLR-003 */
int32_t mcu_geo_deg_to_e7(float deg)
{
    int32_t res;
    if (!mcu_geo_isfinite(deg)) {
        res = 0;
    } else if (deg >= 214.0f) {
        res = 2140000000;
    } else if (deg <= -214.0f) {
        res = -2140000000;
    } else {
        int32_t whole = (int32_t)deg;
        int32_t frac = wgs84_round_to_i32((deg - (float)whole) * 1e7f);
        res = (whole * 10000000) + frac;
    }
    return res;
}

/* @implements REQ-WGS-LLR-003 */
float mcu_geo_wrap_lon_180(float lon_deg)
{
    if (!mcu_geo_isfinite(lon_deg)) {
        return 0.0f;
    }
    float r = mcu_geo_wrap_lon_360(lon_deg);
    return (r >= 180.0f) ? (r - 360.0f) : r;
}

/* @implements REQ-WGS-LLR-003 */
float mcu_geo_wrap_bearing_360(float deg)
{
    float res;
    if (!mcu_geo_isfinite(deg)) {
        res = 0.0f;
    } else {
        res = mcu_geo_wrap_lon_360(deg);
    }
    return res;
}

/* ---- Public WGS84 ECEF / LLA / NED functions --------------------------------------------- */

/* @implements REQ-WGS-LLR-005 */
bool mcu_geo_wgs84_is_ecef_q10(const mcu_geo_ecef_q10_t *p)
{
    /* Offset by 16384 so that one unsigned comparison checks both ends of each range. */
    int64_t kx = wgs84_asr(p->x_q10, 20U) + 16384LL;
    int64_t ky = wgs84_asr(p->y_q10, 20U) + 16384LL;
    int64_t kz = wgs84_asr(p->z_q10, 20U) + 16384LL;
    bool ok = false;
    if (((uint64_t)kx <= 32768ULL) && ((uint64_t)ky <= 32768ULL) && ((uint64_t)kz <= 32768ULL)) {
        int32_t x = (int32_t)kx - 16384;
        int32_t y = (int32_t)ky - 16384;
        int32_t z = (int32_t)kz - 16384;
        int32_t r2 = (x * x) + (y * y) + (z * z);
        ok = (r2 >= WGS84_MIN_ECEF_R2_KM1024) && (r2 <= WGS84_MAX_ECEF_R2_KM1024);
    }
    return ok;
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e8_to_ecef_q10(const mcu_geo_lla_e8_t *lla, mcu_geo_ecef_q10_t *out)
{
    int64_t sl = 0;
    int64_t cl = 0;
    int64_t s_lon = 0;
    int64_t c_lon = 0;
    wgs84_sincos_deg_e8(lla->lat_e8, &sl, &cl);
    wgs84_sincos_deg_e8(lla->lon_e8, &s_lon, &c_lon);

    /* r = N + h with N = a (1 + inv_w) and 1024 / 1000 = 1 + 0.024; both products are in Q36 ticks. */
    uint32_t inv_w = wgs84_inv_w_m1_q38(wgs84_e2s2_q38((int32_t)wgs84_asr(sl, 6U)));
    int64_t frac = ((int64_t)lla->hae_mm * 1649267442LL) +
                   ((int64_t)(int32_t)inv_w * 1632803072LL) + 34359738368LL;
    int64_t r_q10 = WGS84_A_Q10 + (int64_t)lla->hae_mm + wgs84_asr(frac, 36U);
    uint32_t ne2_q10 = 43722417U + WGS84_MULHI(inv_w, 683163U); /* N e^2 */

    int64_t p_q10 = wgs84_mul_q36(r_q10, cl);
    out->x_q10 = wgs84_mul_q36(p_q10, c_lon);
    out->y_q10 = wgs84_mul_q36(p_q10, s_lon);
    out->z_q10 = wgs84_mul_q36(r_q10 - (int64_t)ne2_q10, sl);
}

/* @implements REQ-WGS-LLR-006 */
static void wgs84_e7_to_e8(const mcu_geo_lla_e7_t *in, mcu_geo_lla_e8_t *out)
{
    out->lat_e8 = (int64_t)in->lat_e7 * 10LL;
    out->lon_e8 = (int64_t)in->lon_e7 * 10LL;
    out->hae_mm = in->hae_mm;
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e7_to_ecef_q10(const mcu_geo_lla_e7_t *lla, mcu_geo_ecef_q10_t *out)
{
    mcu_geo_lla_e8_t lla8;
    wgs84_e7_to_e8(lla, &lla8);
    mcu_geo_wgs84_lla_e8_to_ecef_q10(&lla8, out);
}

/* @implements REQ-WGS-LLR-008 */
void mcu_geo_wgs84_rot_ned_from_ecef_q10(const mcu_geo_ecef_q10_t *anchor, mcu_geo_mat3_t *out)
{
    if (!mcu_geo_wgs84_is_ecef_q10(anchor)) {
        out->m[0] = 1.0f;
        out->m[1] = 0.0f;
        out->m[2] = 0.0f;
        out->m[3] = 0.0f;
        out->m[4] = 1.0f;
        out->m[5] = 0.0f;
        out->m[6] = 0.0f;
        out->m[7] = 0.0f;
        out->m[8] = 1.0f;
        return;
    }
    wgs84_normal_t n;
    wgs84_bowring_normal(anchor, &n);
    out->m[0] = (-n.sin_lat) * n.cos_lon;
    out->m[1] = (-n.sin_lat) * n.sin_lon;
    out->m[2] = n.cos_lat;
    out->m[3] = -n.sin_lon;
    out->m[4] = n.cos_lon;
    out->m[5] = 0.0f;
    out->m[6] = (-n.cos_lat) * n.cos_lon;
    out->m[7] = (-n.cos_lat) * n.sin_lon;
    out->m[8] = -n.sin_lat;
}

/* @implements REQ-WGS-LLR-008 */
void mcu_geo_wgs84_down_ecef_q10(const mcu_geo_ecef_q10_t *p, float out_xyz[3])
{
    mcu_geo_mat3_t r;
    mcu_geo_wgs84_rot_ned_from_ecef_q10(p, &r);
    out_xyz[0] = r.m[6];
    out_xyz[1] = r.m[7];
    out_xyz[2] = r.m[8];
}

/* @implements REQ-WGS-LLR-009 */
void mcu_geo_wgs84_ecef_q10_delta_ned_m(const mcu_geo_ecef_q10_t *origin,
                                        const mcu_geo_ecef_q10_t *p, mcu_geo_ned_t *out)
{
    mcu_geo_mat3_t r;
    mcu_geo_wgs84_rot_ned_from_ecef_q10(origin, &r);
    float d[3];
    wgs84_diff_m(origin, p, d);
    out->north_m = wgs84_dot3(&r.m[0], d);
    out->east_m = wgs84_dot3(&r.m[3], d);
    out->down_m = wgs84_dot3(&r.m[6], d);
}

/* @implements REQ-WGS-LLR-009 */
void mcu_geo_wgs84_ecef_q10_offset_ned_m(const mcu_geo_ecef_q10_t *origin,
                                         const mcu_geo_ned_t *ned, mcu_geo_ecef_q10_t *out)
{
    mcu_geo_mat3_t r;
    mcu_geo_wgs84_rot_ned_from_ecef_q10(origin, &r);
    float dx = (r.m[0] * ned->north_m) + (r.m[3] * ned->east_m) + (r.m[6] * ned->down_m);
    float dy = (r.m[1] * ned->north_m) + (r.m[4] * ned->east_m) + (r.m[7] * ned->down_m);
    float dz = (r.m[2] * ned->north_m) + (r.m[5] * ned->east_m) + (r.m[8] * ned->down_m);
    /* From 2e9 m up, end far outside the ECEF shell.  The bits of r2 sort like its value, with
     * infinity and NaN above every limit. */
    float r2 = (dx * dx) + (dy * dy) + (dz * dz);
    if (mcu_geo_f32_to_u32(r2) >= mcu_geo_f32_to_u32(4.0e18f)) {
        dx = 2.0e9f;
        dy = 2.0e9f;
        dz = 2.0e9f;
    }
    wgs84_add_m(origin, dx, dy, dz, out);
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_q10_to_hae_mm(const mcu_geo_ecef_q10_t *p, int32_t *out)
{
    bool ok = mcu_geo_wgs84_is_ecef_q10(p);
    int32_t hae_mm = 0;
    if (ok) {
        wgs84_frame_t f;
        wgs84_frame(p, &f);
        hae_mm = wgs84_q20_to_mm(f.hae_q20);
    }
    *out = hae_mm;
    return ok;
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_q10_to_lla_e8(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e8_t *out)
{
    bool ok = mcu_geo_wgs84_is_ecef_q10(p);
    int64_t lat_e8 = 0;
    int64_t lon_e8 = 0;
    int32_t hae_mm = 0;
    if (ok) {
        wgs84_frame_t f;
        int64_t s = 0;
        int64_t c = 0;
        wgs84_frame(p, &f);
        hae_mm = wgs84_q20_to_mm(f.hae_q20);

        /* One Newton step from the float32 angles: residuals in Q46 metres, modulo 2^64. */
        lat_e8 = wgs84_angle_e8(f.n.sin_lat, f.n.cos_lat);
        wgs84_sincos_deg_e8(lat_e8, &s, &c);
        float x = (float)f.e2s2_q38 * (1.0f / 274877906944.0f);
        uint32_t inv_w = wgs84_inv_w_m1_q38(f.e2s2_q38);
        uint32_t ne2_q15 = (2798234679U + WGS84_MULHI(inv_w, 43722417U)) >> 1U; /* N e^2 */
        int64_t sc_q60 = (int64_t)(int32_t)wgs84_asr(s, 6U) * (int64_t)(int32_t)wgs84_asr(c, 6U);
        int64_t en_q46 = (int64_t)(int32_t)wgs84_asr(sc_q60, 29U) * (int64_t)(int32_t)ne2_q15;
        uint64_t north = (((uint64_t)p->z_q10 * (uint64_t)c) - ((uint64_t)f.p_q10 * (uint64_t)s)) +
                         (uint64_t)en_q46;
        /* 1 / (M + h) with (1 - x)^1.5 ~ 1 - 1.5 x */
        float inv_m = (1.0f - (1.5f * x)) /
                      (MCU_GEO_WGS84_MIN_CURVATURE_RADIUS_M +
                       (float)(int32_t)wgs84_asr(f.hae_q20, 20U));
        /* Off the polar axis p_q10 is at least one tick (0.87e-8 deg), several times the residual
         * error there, and on it cos(lat) is exact: |lat| <= 90 deg needs no clamp. */
        lat_e8 += wgs84_arc_e8(north, inv_m);

        lon_e8 = wgs84_angle_e8(f.n.sin_lon, f.n.cos_lon);
        wgs84_sincos_deg_e8(lon_e8, &s, &c);
        uint64_t east = ((uint64_t)p->y_q10 * (uint64_t)c) - ((uint64_t)p->x_q10 * (uint64_t)s);
        lon_e8 = wgs84_wrap_half_turn_e8(lon_e8 + wgs84_arc_e8(east, f.n.inv_p));
    }
    out->lat_e8 = lat_e8;
    out->lon_e8 = lon_e8;
    out->hae_mm = hae_mm;
    return ok;
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_q10_to_lla_e7(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e7_t *out)
{
    mcu_geo_lla_e8_t lla8;
    bool ok;
    if (!mcu_geo_wgs84_ecef_q10_to_lla_e8(p, &lla8)) {
        out->lat_e7 = 0;
        out->lon_e7 = 0;
        out->hae_mm = 0;
        ok = false;
    } else {
        out->lat_e7 = (int32_t)wgs84_div10_round_i64(lla8.lat_e8);
        out->lon_e7 = (int32_t)wgs84_div10_round_i64(lla8.lon_e8);
        out->hae_mm = lla8.hae_mm;
        ok = true;
    }
    return ok;
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e8_to_ecef_mm(const mcu_geo_lla_e8_t *lla, mcu_geo_ecef_mm_t *out)
{
    mcu_geo_ecef_q10_t q;
    mcu_geo_wgs84_lla_e8_to_ecef_q10(lla, &q);
    out->x_mm = wgs84_q10_to_mm(q.x_q10);
    out->y_mm = wgs84_q10_to_mm(q.y_q10);
    out->z_mm = wgs84_q10_to_mm(q.z_q10);
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e7_to_ecef_mm(const mcu_geo_lla_e7_t *lla, mcu_geo_ecef_mm_t *out)
{
    mcu_geo_lla_e8_t lla8;
    wgs84_e7_to_e8(lla, &lla8);
    mcu_geo_wgs84_lla_e8_to_ecef_mm(&lla8, out);
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_mm_to_lla_e7(const mcu_geo_ecef_mm_t *p, mcu_geo_lla_e7_t *out)
{
    mcu_geo_ecef_q10_t q;
    q.x_q10 = wgs84_mm_to_q10(p->x_mm);
    q.y_q10 = wgs84_mm_to_q10(p->y_mm);
    q.z_q10 = wgs84_mm_to_q10(p->z_mm);
    return mcu_geo_wgs84_ecef_q10_to_lla_e7(&q, out);
}

/* @implements REQ-WGS-LLR-009 */
void mcu_geo_wgs84_lla_e8_delta_ned_m(const mcu_geo_lla_e8_t *origin, const mcu_geo_lla_e8_t *p,
                                      mcu_geo_ned_t *out)
{
    mcu_geo_ecef_q10_t orig_q;
    mcu_geo_ecef_q10_t p_q;
    mcu_geo_wgs84_lla_e8_to_ecef_q10(origin, &orig_q);
    mcu_geo_wgs84_lla_e8_to_ecef_q10(p, &p_q);
    mcu_geo_wgs84_ecef_q10_delta_ned_m(&orig_q, &p_q, out);
}

/* @implements REQ-WGS-LLR-009 */
void mcu_geo_wgs84_lla_e8_offset_ned_m(const mcu_geo_lla_e8_t *origin, const mcu_geo_ned_t *ned,
                                       mcu_geo_lla_e8_t *out)
{
    mcu_geo_ecef_q10_t orig_q;
    mcu_geo_ecef_q10_t dst_q;
    mcu_geo_wgs84_lla_e8_to_ecef_q10(origin, &orig_q);
    mcu_geo_wgs84_ecef_q10_offset_ned_m(&orig_q, ned, &dst_q);
    (void)mcu_geo_wgs84_ecef_q10_to_lla_e8(&dst_q, out);
}

/* @implements REQ-WGS-LLR-009 */
void mcu_geo_wgs84_ned_transform(const mcu_geo_lla_e7_t *from_origin,
                                 const mcu_geo_lla_e7_t *to_origin,
                                 mcu_geo_ned_transform_t *out)
{
    mcu_geo_ecef_q10_t from_q;
    mcu_geo_ecef_q10_t to_q;
    mcu_geo_mat3_t r_from;
    mcu_geo_mat3_t r_to;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(from_origin, &from_q);
    mcu_geo_wgs84_lla_e7_to_ecef_q10(to_origin, &to_q);
    mcu_geo_wgs84_rot_ned_from_ecef_q10(&from_q, &r_from);
    mcu_geo_wgs84_rot_ned_from_ecef_q10(&to_q, &r_to);

    /* rot = r_to * r_from^T */
    for (unsigned row = 0U; row < 3U; ++row) {
        for (unsigned col = 0U; col < 3U; ++col) {
            out->rot.m[(row * 3U) + col] = wgs84_dot3(&r_to.m[row * 3U], &r_from.m[col * 3U]);
        }
    }
    mcu_geo_wgs84_ecef_q10_delta_ned_m(&to_q, &from_q, &out->trans_m);
}

/* ---- Ellipsoid radii & Somigliana normal gravity ----------------------------------------- */

/* @implements REQ-WGS-LLR-010 */
void mcu_geo_wgs84_radii_m(float lat_deg, float *rm_out, float *rn_out)
{
    float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
    float sl = mcu_geo_sin_deg(lat);
    float d2 = 1.0f - (MCU_GEO_WGS84_E2 * sl * sl);
    float d = mcu_geo_sqrtf(d2);
    *rn_out = MCU_GEO_WGS84_A_M / d;
    *rm_out = MCU_GEO_WGS84_MIN_CURVATURE_RADIUS_M / (d2 * d);
}

/* @implements REQ-WGS-LLR-013 */
float mcu_geo_wgs84_tangent_correction_m(float north_m, float east_m)
{
    return ((north_m * north_m) + (east_m * east_m)) * (0.5f / MCU_GEO_EARTH_MEAN_R_M);
}

/* @implements REQ-WGS-LLR-013 */
float mcu_geo_wgs84_tangent_bound_m(float max_abs_north_m, float max_abs_east_m)
{
    /* The principal radii R_M and R_N are both >= a(1-e^2) on the ellipsoid.
     * Pad the coefficient by 1 ppm to cover float32 rounding of the radius,
     * reciprocal, squared range and final product for local metre offsets. */
    const float coeff = 0.5000005f / MCU_GEO_WGS84_MIN_CURVATURE_RADIUS_M;
    float bound = ((max_abs_north_m * max_abs_north_m) + (max_abs_east_m * max_abs_east_m)) * coeff;
    /* Keep a positive upper bound even when a nonzero range would square to zero. */
    if ((bound < 1e-30f) && ((max_abs_north_m > 0.0f) || (max_abs_east_m > 0.0f))) {
        bound = 1e-30f;
    }
    return bound;
}

/* @implements REQ-WGS-LLR-010 */
float mcu_geo_wgs84_gravity_mps2(float lat_deg, float hae_m)
{
    float res;
    if ((!mcu_geo_isfinite(lat_deg)) || (!mcu_geo_isfinite(hae_m))) {
        res = MCU_GEO_STD_GRAVITY_MPS2;
    } else {
        float lat = mcu_geo_clamp_lat(lat_deg, 90.0f);
        float sl = mcu_geo_sin_deg(lat);
        float s2 = sl * sl;
        /* WGS84 Somigliana normal gravity (ge = 9.7803253359, k = 0.00193185265241) + free-air. */
        float g_surf = (9.7803253f * (1.0f + (0.0019318527f * s2))) /
                       mcu_geo_sqrtf(1.0f - (MCU_GEO_WGS84_E2 * s2));
        float g = g_surf - (3.086e-6f * hae_m);
        res = (g > 0.0f) ? g : 0.0f;
    }
    return res;
}

/* ---- Great-circle interpolation & geodesics ---------------------------------------------- */

/* @implements REQ-WGS-LLR-001 */
static void wgs84_copy_q10(mcu_geo_ecef_q10_t *dst, const mcu_geo_ecef_q10_t *src)
{
    dst->x_q10 = src->x_q10;
    dst->y_q10 = src->y_q10;
    dst->z_q10 = src->z_q10;
}

/* @implements REQ-WGS-LLR-001 */
static void wgs84_lerp_ecef(const mcu_geo_ecef_q10_t *a, const mcu_geo_ecef_q10_t *b,
                            uint32_t t_q31, mcu_geo_ecef_q10_t *out)
{
    out->x_q10 = wgs84_lerp_q31(a->x_q10, b->x_q10, t_q31);
    out->y_q10 = wgs84_lerp_q31(a->y_q10, b->y_q10, t_q31);
    out->z_q10 = wgs84_lerp_q31(a->z_q10, b->z_q10, t_q31);
}

/* @implements REQ-WGS-LLR-011 */
void mcu_geo_wgs84_great_circle_interp_q10(const mcu_geo_ecef_q10_t *p0,
                                           const mcu_geo_ecef_q10_t *p1, int32_t hae0_mm,
                                           int32_t hae1_mm, int64_t num, int64_t den,
                                           mcu_geo_ecef_q10_t *out)
{
    static const mcu_geo_ecef_q10_t k_origin = {0, 0, 0};
    if ((den <= 0) || (num <= 0)) {
        wgs84_copy_q10(out, p0);
        return;
    }
    if (num >= den) {
        wgs84_copy_q10(out, p1);
        return;
    }

    /* t = num / den in Q31: the float32 quotient corrected by its exact remainder. */
    uint64_t un = (uint64_t)num;
    uint64_t ud = (uint64_t)den;
    while (ud > 0x7fffffffULL) {
        un >>= 1U;
        ud >>= 1U;
    }
    float inv_den = 1.0f / (float)(uint32_t)ud;
    float t = (float)(uint32_t)un * inv_den;
    float t_q30 = t * 1073741824.0f;
    int64_t t_i64 = (int64_t)(int32_t)t_q30 * 2LL;
    int64_t left = ((int64_t)un * 2147483648LL) - (t_i64 * (int64_t)ud);
    float adj = wgs84_q10_to_m(left) * (inv_den * 1024.0f);
    t_i64 += (int64_t)wgs84_round_to_i32(adj);
    uint32_t t_q31 = (uint32_t)t_i64;

    if ((!mcu_geo_wgs84_is_ecef_q10(p0)) || (!mcu_geo_wgs84_is_ecef_q10(p1))) {
        wgs84_lerp_ecef(p0, p1, t_q31, out);
        return;
    }

    /* Unit ECEF vectors and cancellation-free central angle omega in [0, pi]. */
    float u0[3];
    float x1[3];
    float d[3];
    float c[3];
    wgs84_diff_m(&k_origin, p0, u0);
    wgs84_diff_m(&k_origin, p1, x1);
    wgs84_diff_m(p0, p1, d);
    float r0 = mcu_geo_sqrtf(wgs84_dot3(u0, u0));
    float inv_r = 1.0f / r0;
    u0[0] *= inv_r;
    u0[1] *= inv_r;
    u0[2] *= inv_r;
    inv_r = 1.0f / mcu_geo_sqrtf(wgs84_dot3(x1, x1));
    float dot = wgs84_dot3(u0, x1) * inv_r;
    /* u0 x ((p1 - p0) / |p1|) == u0 x u1 without small-angle cancellation. */
    wgs84_cross3(u0, d, inv_r, c);
    float sin_w = mcu_geo_sqrtf(wgs84_dot3(c, c));

    mcu_geo_ecef_q10_t interp;
    const int64_t hae_mm = wgs84_lerp_q31((int64_t)hae0_mm, (int64_t)hae1_mm, t_q31);
    if (sin_w < 1e-4f) {
        if (dot < 0.0f) {
            /* Antipodal endpoints: great-circle plane is undefined; return p0. */
            wgs84_copy_q10(out, p0);
            return;
        }
        /* Short arc (< ~640 m): exact int64 chord agrees with SLERP to < 0.05 mm. */
        wgs84_lerp_ecef(p0, p1, t_q31, &interp);
    } else {
        float omega = wgs84_atan2_rad(sin_w, dot);
        /* Orthonormal basis (u0, v) in the great-circle plane: v = (c / |c|) x u0. */
        float v[3];
        wgs84_cross3(c, u0, 1.0f / sin_w, v);
        float st = 0.0f;
        float ct = 1.0f;
        wgs84_sincos_rad(t * omega, &st, &ct);
        /* Intersect the interpolated ray with the ellipsoid before the
         * geodetic height refinement. Projecting from the equatorial sphere
         * along the ellipsoid normal shifts mid-latitude points sideways.
         * Add the displacement to the Q10 origin to retain short-leg precision. */
        const float sz = (ct * u0[2]) + (st * v[2]);
        const float surface_r = MCU_GEO_WGS84_A_M /
                                mcu_geo_sqrtf(1.0f + (MCU_GEO_WGS84_EP2 * sz * sz));
        const float radius = surface_r + ((float)(int32_t)hae_mm * 0.001f);
        const float along = (ct * radius) - r0;
        const float across = st * radius;
        wgs84_add_m(p0, (along * u0[0]) + (across * v[0]), (along * u0[1]) + (across * v[1]),
                    (along * u0[2]) + (across * v[2]), &interp);
    }

    /* Move the last metres to the requested height along the ellipsoid normal. */
    if (mcu_geo_wgs84_is_ecef_q10(&interp)) {
        wgs84_frame_t f;
        wgs84_frame(&interp, &f);
        float dh = wgs84_q10_to_m(wgs84_mm_to_q10(hae_mm) - wgs84_asr(f.hae_q20, 10U));
        float dp = dh * f.n.cos_lat;
        wgs84_add_m(&interp, dp * f.n.cos_lon, dp * f.n.sin_lon, dh * f.n.sin_lat, &interp);
    }
    wgs84_copy_q10(out, &interp);
}

/* @implements REQ-WGS-LLR-012 */
float mcu_geo_wgs84_distance_bearing_e7(int32_t lat1_e7, int32_t lon1_e7, int32_t lat2_e7,
                                        int32_t lon2_e7, float *bearing_deg_out)
{
    int32_t dlon_e7 = mcu_geo_dlon_e7(lon2_e7, lon1_e7);
    float dist_m = 0.0f;
    float brg_rad = 0.0f;
    if ((lat1_e7 != lat2_e7) || (dlon_e7 != 0)) {
        /* Exact int64 ECEF chord, so nothing cancels at any range.  With lon1 turned to 0, east is
         * +Y and a bearing at a pole counts from the lon1 meridian. */
        mcu_geo_lla_e7_t a = {lat1_e7, 0, 0};
        mcu_geo_lla_e7_t b = {lat2_e7, dlon_e7, 0};
        mcu_geo_ecef_q10_t ea;
        mcu_geo_ecef_q10_t eb;
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&a, &ea);
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&b, &eb);
        float d[3];
        wgs84_diff_m(&ea, &eb, d);
        float chord_m = mcu_geo_sqrtf(wgs84_dot3(d, d));

        /* (x / a, y / a, z / b) maps the ellipsoid to the unit sphere of reduced latitudes: the
         * first point becomes (cb1, 0, sb1) and d the chord on that sphere. */
        float cb1 = wgs84_q10_to_m(ea.x_q10) * (1.0f / MCU_GEO_WGS84_A_M);
        float sb1 = wgs84_q10_to_m(ea.z_q10) * (1.0f / MCU_GEO_WGS84_B_M);
        d[0] *= 1.0f / MCU_GEO_WGS84_A_M;
        d[1] *= 1.0f / MCU_GEO_WGS84_A_M;
        d[2] *= 1.0f / MCU_GEO_WGS84_B_M;

        float arc_ratio = 1.0f; /* sigma / sin(sigma) for the arc sigma between the points */
        if (chord_m <= 50000.0f) {
            /* Chord plus arc correction: millimetre accuracy. */
            float cr = chord_m * (1.0f / MCU_GEO_EARTH_MEAN_R_M);
            dist_m = chord_m * (1.0f + ((cr * cr) * (1.0f / 24.0f)));
        } else {
            /* Lambert (1942) with |d| = 2 sin(sigma / 2) and |sum of both points| = 2 cos(sigma / 2);
             * their z components are twice cos P sin Q and sin P cos Q of the usual form. */
            float sum[3] = {(2.0f * cb1) + d[0], d[1], (2.0f * sb1) + d[2]};
            float s_term = wgs84_dot3(d, d);
            float c_term = wgs84_dot3(sum, sum);
            float s_half = mcu_geo_sqrtf(s_term);
            float c_half = mcu_geo_sqrtf(c_term);
            float sig = 2.0f * wgs84_atan2_rad(s_half, c_half);
            if (c_term <= 4e-6f) {
                /* Near-antipodal guard: avoids 1 / c_term blow-up. */
                dist_m = sig * MCU_GEO_WGS84_A_M * (1.0f - (0.5f * WGS84_FLATTENING));
                arc_ratio = 0.0f;
            } else {
                float sin_sig = 0.5f * s_half * c_half;
                float x_term = ((sig - sin_sig) * (sum[2] * sum[2])) / c_term;
                float y_term = ((sig + sin_sig) * (d[2] * d[2])) / s_term;
                dist_m = MCU_GEO_WGS84_A_M * (sig - (0.5f * WGS84_FLATTENING * (x_term + y_term)));
                arc_ratio = sig / sin_sig;
            }
        }

        if (bearing_deg_out != NULL) {
            /* The geodesic is a great circle on that sphere once the second point, at (x2, d[1]), is
             * turned east by delta = f sigma sin(alpha0), taken here to order f^2 for short lines. */
            float x2 = cb1 + d[0];
            float delta = arc_ratio * cb1 * d[1] *
                          (MCU_GEO_WGS84_E2 * (0.5f + ((0.375f * MCU_GEO_WGS84_E2) * (cb1 * cb1))));
            float dx = d[0] - (delta * (d[1] + (0.5f * delta * x2)));
            float dy = d[1] + (delta * (x2 - (0.5f * delta * d[1])));
            if ((dy * d[1]) < (0.25f * (d[1] * d[1]))) {
                dy = 0.25f * d[1]; /* near the antipode delta overshoots: cut the turn short */
            }
            brg_rad = wgs84_atan2_rad(dy, (cb1 * d[2]) - (sb1 * dx));
        }
    }
    if (bearing_deg_out != NULL) {
        *bearing_deg_out = mcu_geo_wrap_lon_360(brg_rad * MCU_GEO_RAD_TO_DEG);
    }
    return dist_m;
}

#define WGS84_MAX_DIST_M 1.0e9f /* 25 laps of the Earth */

/* @implements REQ-WGS-LLR-012 */
void mcu_geo_wgs84_destination_e7(int32_t lat1_e7, int32_t lon1_e7, float bearing_deg,
                                  float distance_m, int32_t *lat2_e7_out, int32_t *lon2_e7_out)
{
    /* The bits of |distance_m| sort like its value, with infinity and NaN above every limit. */
    uint32_t dist_bits = mcu_geo_f32_to_u32(distance_m) & 0x7fffffffU;
    if ((!mcu_geo_isfinite(bearing_deg)) || (dist_bits == 0U) ||
        (dist_bits > mcu_geo_f32_to_u32(WGS84_MAX_DIST_M))) {
        *lat2_e7_out = lat1_e7;
        *lon2_e7_out = lon1_e7;
        return;
    }
    float dist_m = distance_m;
    float brg_in = bearing_deg;
    if (dist_m < 0.0f) {
        dist_m = -dist_m;
        brg_in += 180.0f;
    }
    float brg_deg = mcu_geo_wrap_lon_360(brg_in);
    float s_brg = mcu_geo_sin_deg(brg_deg);
    float c_brg = mcu_geo_cos_deg(brg_deg);

    if (dist_m <= 50000.0f) {
        /* Tangent-plane step with exact radial arc-length correction + WGS84 projection. */
        float dr = dist_m * (1.0f / MCU_GEO_EARTH_MEAN_R_M);
        float d_tan = dist_m * (1.0f + ((dr * dr) * (1.0f / 3.0f)));
        mcu_geo_lla_e7_t orig = {lat1_e7, 0, 0}; /* lon1 turned to 0, as in the inverse */
        mcu_geo_ecef_q10_t orig_q;
        mcu_geo_ecef_q10_t dst_q;
        mcu_geo_ned_t step = {d_tan * c_brg, d_tan * s_brg, 0.0f};
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&orig, &orig_q);
        mcu_geo_wgs84_ecef_q10_offset_ned_m(&orig_q, &step, &dst_q);
        mcu_geo_lla_e7_t dst_lla;
        (void)mcu_geo_wgs84_ecef_q10_to_lla_e7(&dst_q, &dst_lla);
        *lat2_e7_out = dst_lla.lat_e7;
        *lon2_e7_out = mcu_geo_dlon_e7(lon1_e7, -dst_lla.lon_e7); /* lon1 + dlon, wrapped */
        return;
    }

    /* Vincenty (1975) direct geodesic on WGS84.  Each iteration contracts the error by B < 0.0017,
     * so two leave less than 5e-9 rad, a fraction of the float32 resolution. */
    float sl1 = 0.0f;
    float cl1 = 1.0f;
    wgs84_sincos_deg_e8_f32((int64_t)lat1_e7 * 10LL, &sl1, &cl1);

    float su1_n = MCU_GEO_WGS84_B_OVER_A * sl1;
    float inv_du = 1.0f / mcu_geo_sqrtf((su1_n * su1_n) + (cl1 * cl1));
    float su1 = su1_n * inv_du;
    float cu1 = cl1 * inv_du;
    float cu1_cb = cu1 * c_brg;
    float sig1 = wgs84_atan2_rad(su1, cu1_cb);
    float s_a = cu1 * s_brg;
    float c_a2 = (su1 * su1) + (cu1_cb * cu1_cb);
    float u2 = c_a2 * MCU_GEO_WGS84_EP2;

    /* u2 < 0.0068: the cubic and quartic terms of A and B are below float32 resolution. */
    float cap_a = 1.0f + (u2 * (0.25f - (0.046875f * u2)));
    float cap_b = u2 * (0.25f - (0.125f * u2));

    float sig0 = dist_m / (MCU_GEO_WGS84_B_M * cap_a);
    float sig = sig0;
    float s_sig = 0.0f;
    float c_sig = 1.0f;
    float s_2s1 = 0.0f;
    float c_2s1 = 1.0f;
    wgs84_sincos_rad(2.0f * sig1, &s_2s1, &c_2s1);
    wgs84_sincos_rad(sig, &s_sig, &c_sig);
    float c_2sm = (c_2s1 * c_sig) - (s_2s1 * s_sig);
    float c_2sm2 = c_2sm * c_2sm;
    for (int it = 0; it < 2; ++it) {
        sig = sig0 + (cap_b * s_sig *
                      (c_2sm + (0.25f * cap_b * c_sig * (-1.0f + (2.0f * c_2sm2)))));
        wgs84_sincos_rad(sig, &s_sig, &c_sig);
        c_2sm = (c_2s1 * c_sig) - (s_2s1 * s_sig);
        c_2sm2 = c_2sm * c_2sm;
    }

    float tx = (su1 * s_sig) - (cu1_cb * c_sig);
    float lat2_rad = wgs84_atan2_rad(
        (su1 * c_sig) + (cu1_cb * s_sig),
        MCU_GEO_WGS84_B_OVER_A * mcu_geo_sqrtf((s_a * s_a) + (tx * tx)));
    float lam = wgs84_atan2_rad(s_sig * s_brg, (cu1 * c_sig) - (su1 * s_sig * c_brg));
    float cap_c = (WGS84_FLATTENING * (1.0f / 16.0f)) * c_a2 *
                  (4.0f + (WGS84_FLATTENING * (4.0f - (3.0f * c_a2))));
    float dlon_rad =
        lam - ((1.0f - cap_c) * WGS84_FLATTENING * s_a *
               (sig + (cap_c * s_sig *
                       (c_2sm + (cap_c * c_sig * (-1.0f + (2.0f * c_2sm2)))))));

    float lat2_deg = mcu_geo_clamp_lat(lat2_rad * MCU_GEO_RAD_TO_DEG, 90.0f);
    *lat2_e7_out = mcu_geo_deg_to_e7(lat2_deg);
    int32_t dlon_e7 = mcu_geo_deg_to_e7(dlon_rad * MCU_GEO_RAD_TO_DEG); /* within 211 deg */
    *lon2_e7_out = mcu_geo_dlon_e7(lon1_e7, -dlon_e7);
}
