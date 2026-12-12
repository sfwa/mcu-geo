/*
 * WGS84 ellipsoid, fixed-point e7/e8 coordinates, ECEF <-> LLA <-> local NED transforms,
 * curvature radii, Somigliana normal gravity, great-circle interpolation, and geodesic helpers.
 * Pure C11 int64 Q30 + float32: zero double promotion, zero 64-bit integer divisions,
 * zero static RAM, zero heap, and zero libm calls when built with MCU_GEO_NO_LIBM=1.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

#define WGS84_Q10_SCALE_M        (1.0f / 1024.0f)
#define WGS84_INV_A_M            (1.0f / MCU_GEO_WGS84_A_M)
#define WGS84_INV_Q30            (1.0f / 1073741824.0f)
#define WGS84_FLATTENING         (1.0f / MCU_GEO_WGS84_INV_F)
#define WGS84_MIN_ECEF_R2_KM1024 37250000LL /* (~6,250 km)^2 in 1,024 m units */
#define WGS84_MAX_ECEF_R2_KM1024 41545000LL /* (~6,600 km)^2 in 1,024 m units */
#define WGS84_FULL_TURN_E7       3600000000LL
#define WGS84_HALF_TURN_E7       1800000000LL
#define WGS84_FULL_TURN_E8       36000000000ULL
#define WGS84_HALF_TURN_E8       18000000000LL

/* Exact unsigned 64-bit divmod without emitting __aeabi_uldivmod on 32-bit ARM. */
/* @implements REQ-WGS-LLR-001 */
static uint64_t wgs84_udivmod64(uint64_t num, uint64_t den, uint64_t *rem_out)
{
    uint64_t q = 0ULL;
    if (num < den) {
        *rem_out = num;
    } else {
        uint64_t rem = num;
        uint64_t bit = 1ULL;
        uint64_t d = den;
        while (d <= (rem >> 1U)) {
            d <<= 1U;
            bit <<= 1U;
        }
        for (;;) {
            if (rem >= d) {
                rem -= d;
                q |= bit;
            }
            if (bit == 1ULL) {
                *rem_out = rem;
                break;
            }
            d >>= 1U;
            bit >>= 1U;
        }
    }
    return q;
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
    uint64_t rem = 0ULL;
    uint64_t q = wgs84_udivmod64(mag, 10ULL, &rem);
    if (rem >= 5ULL) {
        q++;
    }
    return neg ? (-(int64_t)q) : (int64_t)q;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_mm_to_q10(int64_t mm)
{
    bool neg = mm < 0;
    uint64_t mag = neg ? (0ULL - (uint64_t)mm) : (uint64_t)mm;
    uint64_t rem = 0ULL;
    uint64_t m = wgs84_udivmod64(mag, 1000ULL, &rem);
    uint32_t rem_q10 = (((uint32_t)rem * 1024U) + 500U) / 1000U;
    uint64_t q10_u = (m * 1024ULL) + (uint64_t)rem_q10;
    int64_t q10 = (int64_t)q10_u;
    return neg ? (-q10) : q10;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_q10_to_mm(int64_t q10)
{
    bool neg = q10 < 0;
    uint64_t mag = neg ? (0ULL - (uint64_t)q10) : (uint64_t)q10;
    uint64_t mm = ((mag * 1000ULL) + 512ULL) >> 10U;
    return neg ? (-(int64_t)mm) : (int64_t)mm;
}

/* @implements REQ-WGS-LLR-001 */
static float wgs84_q10_to_m(int64_t ticks)
{
    int64_t m_part_i64 = ticks >> 10;
    int32_t m_part = (int32_t)m_part_i64;
    int64_t f_part_i64 = ticks - ((int64_t)m_part * 1024LL);
    int32_t f_part = (int32_t)f_part_i64;
    return (float)m_part + ((float)f_part * WGS84_Q10_SCALE_M);
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_m_to_q10(float m)
{
    int32_t whole = (int32_t)m;
    int32_t frac = wgs84_round_to_i32((m - (float)whole) * 1024.0f);
    return ((int64_t)whole * 1024LL) + (int64_t)frac;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_mul_q10_q30(int64_t v_q10, int64_t c_q30)
{
    int64_t hi = v_q10 >> 10;
    int64_t lo = v_q10 - (hi * 1024LL);
    return ((hi * c_q30) >> 20) + ((lo * c_q30) >> 30);
}

#if MCU_GEO_NO_LIBM
/* ~1 ULP atan(x) via 3-segment reduction to |z| <= tan(pi/8) + degree-9 odd minimax polynomial. */
/* @implements REQ-WGS-LLR-004 */
static float wgs84_atan_rad(float x)
{
    bool neg = x < 0.0f;
    float ax = neg ? (-x) : x;
    float base = 0.0f;
    float z = ax;
    if (ax > 2.414213562373095f) {
        base = 1.5707963267948966f;
        z = -1.0f / ax;
    } else if (ax > 0.4142135623730950f) {
        base = 0.7853981633974483f;
        z = (ax - 1.0f) / (ax + 1.0f);
    } else {
        /* |x| <= tan(pi/8): base=0, z=ax. */
    }
    float z2 = z * z;
    float y = base + z +
              ((z * z2) * (-3.33329491539e-1f +
                           (z2 * (1.99777106478e-1f +
                                  (z2 * (-1.38776856032e-1f + (z2 * 8.05374449538e-2f)))))));
    return neg ? (-y) : y;
}

/* @implements REQ-WGS-LLR-004 */
static float wgs84_atan2_rad(float y, float x)
{
    float ax = (x < 0.0f) ? (-x) : x;
    float ay = (y < 0.0f) ? (-y) : y;
    float res;
    if ((ax == 0.0f) && (ay == 0.0f)) {
        res = 0.0f;
    } else if (ax <= (1e-30f * ay)) {
        res = (y >= 0.0f) ? 1.5707963267948966f : -1.5707963267948966f;
    } else if (x > 0.0f) {
        res = wgs84_atan_rad(y / x);
    } else {
        res = wgs84_atan_rad(y / x) + ((y >= 0.0f) ? MCU_GEO_PI : (-MCU_GEO_PI));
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

/* Pure int64 Q30 sin/cos of any angle in 1e-8 degrees (<= 1.5 LSB = < 1 cm on Earth's radius;
 * zero double arithmetic, 32-bit divisions only). */
/* @implements REQ-WGS-LLR-004 */
static void wgs84_sincos_deg_e8_q30(int64_t deg_e8, int64_t *sin_q30, int64_t *cos_q30)
{
    uint64_t rem360 = 0ULL;
    if (deg_e8 >= 0) {
        (void)wgs84_udivmod64((uint64_t)deg_e8, WGS84_FULL_TURN_E8, &rem360);
    } else {
        uint64_t r = 0ULL;
        (void)wgs84_udivmod64(0ULL - (uint64_t)deg_e8, WGS84_FULL_TURN_E8, &r);
        rem360 = (r == 0ULL) ? 0ULL : (WGS84_FULL_TURN_E8 - r);
    }

    int64_t rem_e8 = (int64_t)rem360;
    unsigned q = 0U;
    while (rem_e8 >= 4500000000LL) {
        rem_e8 -= 9000000000LL;
        q++;
    }

    /* round((pi / 180e8) * 2^62) = 804891051; |rem_e8| <= 4.5e9 -> product <= 3.62e18 < 2^62. */
    const int64_t k_e8_to_rad_q62 = 804891051LL;
    const uint64_t k_one = 1ULL << 30U;
    const uint64_t k_half = 1ULL << 29U;
    const int64_t k_half32 = 2147483648LL;
    int64_t r = ((rem_e8 * k_e8_to_rad_q62) + k_half32) >> 32;
    int64_t r_sq_i = r * r;
    uint64_t r2 = ((uint64_t)r_sq_i + k_half) >> 30U;

    /* 6-term Horner series on [-pi/4, +pi/4]; all numerators < 2^30 (32-bit UDIV). */
    uint32_t q_s = (uint32_t)r2 / 110U;
    uint64_t s_acc = k_one - (uint64_t)q_s;
    uint64_t t_s = ((r2 * s_acc) + k_half) >> 30U;
    q_s = (uint32_t)t_s / 72U;
    s_acc = k_one - (uint64_t)q_s;
    t_s = ((r2 * s_acc) + k_half) >> 30U;
    q_s = (uint32_t)t_s / 42U;
    s_acc = k_one - (uint64_t)q_s;
    t_s = ((r2 * s_acc) + k_half) >> 30U;
    q_s = (uint32_t)t_s / 20U;
    s_acc = k_one - (uint64_t)q_s;
    t_s = ((r2 * s_acc) + k_half) >> 30U;
    q_s = (uint32_t)t_s / 6U;
    s_acc = k_one - (uint64_t)q_s;
    int64_t sr = ((r * (int64_t)s_acc) + (int64_t)k_half) >> 30;

    uint32_t q_c = (uint32_t)r2 / 90U;
    uint64_t c_acc = k_one - (uint64_t)q_c;
    uint64_t t_c = ((r2 * c_acc) + k_half) >> 30U;
    q_c = (uint32_t)t_c / 56U;
    c_acc = k_one - (uint64_t)q_c;
    t_c = ((r2 * c_acc) + k_half) >> 30U;
    q_c = (uint32_t)t_c / 30U;
    c_acc = k_one - (uint64_t)q_c;
    t_c = ((r2 * c_acc) + k_half) >> 30U;
    q_c = (uint32_t)t_c / 12U;
    c_acc = k_one - (uint64_t)q_c;
    t_c = ((r2 * c_acc) + k_half) >> 30U;
    q_c = ((uint32_t)t_c) >> 1U;
    uint64_t cr_u = k_one - (uint64_t)q_c;
    int64_t cr = (int64_t)cr_u;

    switch (q & 3U) {
    case 0U:
        *sin_q30 = sr;
        *cos_q30 = cr;
        break;
    case 1U:
        *sin_q30 = cr;
        *cos_q30 = -sr;
        break;
    case 2U:
        *sin_q30 = -sr;
        *cos_q30 = -cr;
        break;
    default:
        *sin_q30 = -cr;
        *cos_q30 = sr;
        break;
    }
}

/* 2-iteration unit-sphere Bowring geodetic sin/cos(lat, lon) in pure float32 (<= 0.06 arcsec). */
/* @implements REQ-WGS-LLR-004 */
static void wgs84_bowring_sincos(const mcu_geo_ecef_q10_t *p, float *sin_lat, float *cos_lat,
                                 float *sin_lon, float *cos_lon, float *lat_rad, float *lon_rad)
{
    float xu = wgs84_q10_to_m(p->x_q10) * WGS84_INV_A_M;
    float yu = wgs84_q10_to_m(p->y_q10) * WGS84_INV_A_M;
    float zu = wgs84_q10_to_m(p->z_q10) * WGS84_INV_A_M;
    float pu = mcu_geo_sqrtf((xu * xu) + (yu * yu));
    /* Only fall back to exact pole when horizontal radius is sub-tick (< 0.06 mm, i.e. x=y=0). */
    if (pu < 1e-11f) {
        *lat_rad = (zu >= 0.0f) ? 1.5707963267948966f : -1.5707963267948966f;
        *lon_rad = 0.0f;
        *sin_lat = (zu >= 0.0f) ? 1.0f : -1.0f;
        *cos_lat = 0.0f;
        *sin_lon = 0.0f;
        *cos_lon = 1.0f;
    } else {
        float inv_p = 1.0f / pu;
        *cos_lon = xu * inv_p;
        *sin_lon = yu * inv_p;
        *lon_rad = wgs84_atan2_rad(yu, xu);

        float theta = wgs84_atan2_rad(zu, pu * MCU_GEO_WGS84_B_OVER_A);
        float st = 0.0f;
        float ct = 1.0f;
        wgs84_sincos_rad(theta, &st, &ct);
        float lat = wgs84_atan2_rad(
            zu + (MCU_GEO_WGS84_EP2 * MCU_GEO_WGS84_B_OVER_A * st * st * st),
            pu - (MCU_GEO_WGS84_E2 * ct * ct * ct));

        wgs84_sincos_rad(lat, sin_lat, cos_lat);
        float nu = 1.0f / mcu_geo_sqrtf(1.0f - (MCU_GEO_WGS84_E2 * (*sin_lat) * (*sin_lat)));
        float z_adj = zu + (MCU_GEO_WGS84_E2 * nu * (*sin_lat));
        float inv_r = 1.0f / mcu_geo_sqrtf((pu * pu) + (z_adj * z_adj));
        *sin_lat = z_adj * inv_r;
        *cos_lat = pu * inv_r;
        *lat_rad = wgs84_atan2_rad(z_adj, pu);
    }
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_rad_to_e8(float rad)
{
    float deg = rad * MCU_GEO_RAD_TO_DEG;
    int32_t whole = wgs84_round_to_i32(deg);
    int32_t frac = wgs84_round_to_i32((deg - (float)whole) * 1.0e8f);
    return ((int64_t)whole * 100000000LL) + (int64_t)frac;
}

/* @implements REQ-WGS-LLR-001 */
static int64_t wgs84_lerp_i64(int64_t a, int64_t b, int64_t num, int64_t den)
{
    int64_t d = b - a;
    uint64_t half_u = ((uint64_t)den) >> 1U;
    int64_t half = (int64_t)half_u;
    int32_t d32 = (int32_t)d;
    int64_t res;
    if ((den <= 0x7fffffffLL) && ((int64_t)d32 == d)) {
        int32_t den32 = (int32_t)den;
        int32_t q32 = d32 / den32;
        int32_t r32 = d32 - (q32 * den32);
        int64_t rn = (int64_t)r32 * num;
        int64_t adj = (rn >= 0) ? (rn + half) : (rn - half);
        int32_t adj32 = (int32_t)adj;
        if ((int64_t)adj32 == adj) {
            int32_t q_adj = adj32 / den32;
            res = a + ((int64_t)q32 * num) + (int64_t)q_adj;
        } else {
            bool neg_adj = adj < 0;
            uint64_t rem_a = 0ULL;
            uint64_t q_a = wgs84_udivmod64(neg_adj ? (0ULL - (uint64_t)adj) : (uint64_t)adj,
                                           (uint64_t)den, &rem_a);
            res = a + ((int64_t)q32 * num) + (neg_adj ? (-(int64_t)q_a) : (int64_t)q_a);
        }
    } else {
        bool neg_d = d < 0;
        uint64_t rem_u = 0ULL;
        uint64_t q_u =
            wgs84_udivmod64(neg_d ? (0ULL - (uint64_t)d) : (uint64_t)d, (uint64_t)den, &rem_u);
        uint64_t rn_u = (rem_u * (uint64_t)num) + half_u;
        uint64_t rem_r = 0ULL;
        uint64_t rnd_u = wgs84_udivmod64(rn_u, (uint64_t)den, &rem_r);
        uint64_t step_u = (q_u * (uint64_t)num) + rnd_u;
        int64_t step = (int64_t)step_u;
        res = neg_d ? (a - step) : (a + step);
    }
    return res;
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
    uint64_t a = 0ULL;
    uint64_t b = 0ULL;
    if (lon_e8 >= 0) {
        (void)wgs84_udivmod64((uint64_t)lon_e8, WGS84_FULL_TURN_E8, &a);
    } else {
        uint64_t r = 0ULL;
        (void)wgs84_udivmod64(0ULL - (uint64_t)lon_e8, WGS84_FULL_TURN_E8, &r);
        a = (r == 0ULL) ? 0ULL : (WGS84_FULL_TURN_E8 - r);
    }
    if (origin_lon_e8 >= 0) {
        (void)wgs84_udivmod64((uint64_t)origin_lon_e8, WGS84_FULL_TURN_E8, &b);
    } else {
        uint64_t r = 0ULL;
        (void)wgs84_udivmod64(0ULL - (uint64_t)origin_lon_e8, WGS84_FULL_TURN_E8, &r);
        b = (r == 0ULL) ? 0ULL : (WGS84_FULL_TURN_E8 - r);
    }
    int64_t d = (int64_t)a - (int64_t)b;
    if (d > WGS84_HALF_TURN_E8) {
        d -= (int64_t)WGS84_FULL_TURN_E8;
    } else if (d <= (-WGS84_HALF_TURN_E8)) {
        d += (int64_t)WGS84_FULL_TURN_E8;
    } else {
        /* Already within (-180 deg, +180 deg]. */
    }
    return d;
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
    uint64_t rem = 0ULL;
    uint64_t whole = wgs84_udivmod64(mag, 100000000ULL, &rem);
    uint64_t whole_hi_u = whole >> 24U;
    uint64_t whole_lo_u = whole & 0xffffffULL;
    uint32_t whole_hi = (uint32_t)whole_hi_u;
    uint32_t whole_lo = (uint32_t)whole_lo_u;
    float val = ((float)whole_hi * 16777216.0f) + (float)whole_lo + ((float)(uint32_t)rem * 1e-8f);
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
    int64_t kx = p->x_q10 >> 20;
    int64_t ky = p->y_q10 >> 20;
    int64_t kz = p->z_q10 >> 20;
    if ((kx > 16384LL) || (kx < -16384LL) || (ky > 16384LL) || (ky < -16384LL)) {
        return false;
    }
    if ((kz > 16384LL) || (kz < -16384LL)) {
        return false;
    }
    int64_t r2 = (kx * kx) + (ky * ky) + (kz * kz);
    return (r2 >= WGS84_MIN_ECEF_R2_KM1024) && (r2 <= WGS84_MAX_ECEF_R2_KM1024);
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e8_to_ecef_q10(const mcu_geo_lla_e8_t *lla, mcu_geo_ecef_q10_t *out)
{
    int64_t sl_q30 = 0;
    int64_t cl_q30 = 0;
    int64_t s_lon_q30 = 0;
    int64_t c_lon_q30 = 0;
    wgs84_sincos_deg_e8_q30(lla->lat_e8, &sl_q30, &cl_q30);
    wgs84_sincos_deg_e8_q30(lla->lon_e8, &s_lon_q30, &c_lon_q30);

    const uint64_t k_one = 1ULL << 30U;
    const uint64_t k_half = 1ULL << 29U;
    const uint64_t k_e2_q30 = 7188036ULL; /* round(e^2 * 2^30) */
    const int64_t k_a_q10 = 6378137LL * 1024LL;

    int64_t sl_sq_i = sl_q30 * sl_q30;
    uint64_t sl2_q30 = ((uint64_t)sl_sq_i + k_half) >> 30U;
    uint64_t u_q30 = k_one - (((k_e2_q30 * sl2_q30) + k_half) >> 30U);

    uint64_t y_q30 = k_one;
    for (int it = 0; it < 3; ++it) {
        uint64_t y2 = ((y_q30 * y_q30) + k_half) >> 30U;
        uint64_t uy2 = ((u_q30 * y2) + k_half) >> 30U;
        y_q30 = ((y_q30 * ((3ULL * k_one) - uy2)) + k_one) >> 31U;
    }

    int64_t dy_q30 = (int64_t)y_q30 - (int64_t)k_one;
    int64_t n_q10 = k_a_q10 + wgs84_mul_q10_q30(k_a_q10, dy_q30);
    int64_t n_b2_q10 = n_q10 - wgs84_mul_q10_q30(n_q10, (int64_t)k_e2_q30);

    int32_t hae_m = lla->hae_mm / 1000;
    int32_t hae_rem_mm = lla->hae_mm - (hae_m * 1000);
    int32_t rem_q10 = ((hae_rem_mm * 1024) + ((hae_rem_mm >= 0) ? 500 : -500)) / 1000;
    int64_t hae_q10 = ((int64_t)hae_m * 1024LL) + (int64_t)rem_q10;

    int64_t r_xy_q10 = wgs84_mul_q10_q30(n_q10 + hae_q10, cl_q30);
    out->x_q10 = wgs84_mul_q10_q30(r_xy_q10, c_lon_q30);
    out->y_q10 = wgs84_mul_q10_q30(r_xy_q10, s_lon_q30);
    out->z_q10 = wgs84_mul_q10_q30(n_b2_q10 + hae_q10, sl_q30);
}

/* @implements REQ-WGS-LLR-006 */
void mcu_geo_wgs84_lla_e7_to_ecef_q10(const mcu_geo_lla_e7_t *lla, mcu_geo_ecef_q10_t *out)
{
    mcu_geo_lla_e8_t lla8;
    lla8.lat_e8 = (int64_t)lla->lat_e7 * 10LL;
    lla8.lon_e8 = (int64_t)lla->lon_e7 * 10LL;
    lla8.hae_mm = lla->hae_mm;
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
    float sl = 0.0f;
    float cl = 1.0f;
    float s_lon = 0.0f;
    float c_lon = 1.0f;
    float lat_r = 0.0f;
    float lon_r = 0.0f;
    wgs84_bowring_sincos(anchor, &sl, &cl, &s_lon, &c_lon, &lat_r, &lon_r);

    out->m[0] = (-sl) * c_lon;
    out->m[1] = (-sl) * s_lon;
    out->m[2] = cl;
    out->m[3] = -s_lon;
    out->m[4] = c_lon;
    out->m[5] = 0.0f;
    out->m[6] = (-cl) * c_lon;
    out->m[7] = (-cl) * s_lon;
    out->m[8] = -sl;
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
    float dx = wgs84_q10_to_m(p->x_q10 - origin->x_q10);
    float dy = wgs84_q10_to_m(p->y_q10 - origin->y_q10);
    float dz = wgs84_q10_to_m(p->z_q10 - origin->z_q10);
    out->north_m = (r.m[0] * dx) + (r.m[1] * dy) + (r.m[2] * dz);
    out->east_m = (r.m[3] * dx) + (r.m[4] * dy) + (r.m[5] * dz);
    out->down_m = (r.m[6] * dx) + (r.m[7] * dy) + (r.m[8] * dz);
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
    out->x_q10 = origin->x_q10 + wgs84_m_to_q10(dx);
    out->y_q10 = origin->y_q10 + wgs84_m_to_q10(dy);
    out->z_q10 = origin->z_q10 + wgs84_m_to_q10(dz);
}

/* Both inverse paths use the same surface residuals. Height needs the first angular
 * refinement to locate the surface point for the second pass. Only LLA needs the
 * second angular refinement. Rejected points leave the internal result unused. */
/* @implements REQ-WGS-LLR-007 */
static bool wgs84_inverse_q10(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e8_t *out,
                              bool height_only)
{
    bool ok = mcu_geo_wgs84_is_ecef_q10(p);
    if (ok) {
        float sl = 0.0f;
        float cl = 1.0f;
        float s_lon = 0.0f;
        float c_lon = 1.0f;
        float lat_r = 0.0f;
        float lon_r = 0.0f;
        wgs84_bowring_sincos(p, &sl, &cl, &s_lon, &c_lon, &lat_r, &lon_r);

        out->lat_e8 = wgs84_rad_to_e8(lat_r);
        out->lon_e8 = wgs84_rad_to_e8(lon_r);
        out->hae_mm = 0;

        /* Exact WGS84 curvature radii for 2-pass integer residual refinement (<= 3 mm accuracy). */
        float denom2 = 1.0f - (MCU_GEO_WGS84_E2 * sl * sl);
        float denom = mcu_geo_sqrtf(denom2);
        float inv_rn = denom * WGS84_INV_A_M;
        float inv_rm = (denom2 * denom) / MCU_GEO_WGS84_MIN_CURVATURE_RADIUS_M;
        const float rad_to_e8 = MCU_GEO_RAD_TO_DEG * 1.0e8f;

        mcu_geo_mat3_t r;
        r.m[0] = (-sl) * c_lon;
        r.m[1] = (-sl) * s_lon;
        r.m[2] = cl;
        r.m[3] = -s_lon;
        r.m[4] = c_lon;
        r.m[5] = 0.0f;
        r.m[6] = (-cl) * c_lon;
        r.m[7] = (-cl) * s_lon;
        r.m[8] = -sl;

        for (int pass = 0; pass < 2; ++pass) {
            mcu_geo_lla_e8_t surf_lla;
            surf_lla.lat_e8 = out->lat_e8;
            surf_lla.lon_e8 = out->lon_e8;
            surf_lla.hae_mm = 0;
            mcu_geo_ecef_q10_t surf_q;
            mcu_geo_wgs84_lla_e8_to_ecef_q10(&surf_lla, &surf_q);
            float dx = wgs84_q10_to_m(p->x_q10 - surf_q.x_q10);
            float dy = wgs84_q10_to_m(p->y_q10 - surf_q.y_q10);
            float dz = wgs84_q10_to_m(p->z_q10 - surf_q.z_q10);
            if (pass == 1) {
                float dd = (r.m[6] * dx) + (r.m[7] * dy) + (r.m[8] * dz);
                out->hae_mm = wgs84_round_to_i32((-dd) * 1000.0f);
                if (height_only) {
                    break;
                }
            }
            float dn = (r.m[0] * dx) + (r.m[1] * dy) + (r.m[2] * dz);
            float de = (r.m[3] * dx) + (r.m[4] * dy) + (r.m[5] * dz);

            int64_t lat64 = out->lat_e8 + (int64_t)wgs84_round_to_i32((dn * inv_rm) * rad_to_e8);
            if (lat64 > MCU_GEO_LAT_MAX_E8) {
                lat64 = MCU_GEO_LAT_MAX_E8;
            } else if (lat64 < (-MCU_GEO_LAT_MAX_E8)) {
                lat64 = -MCU_GEO_LAT_MAX_E8;
            } else {
                /* Latitude within [-90 deg, +90 deg]. */
            }
            out->lat_e8 = lat64;

            if (cl > 1e-4f) {
                int64_t lon64 =
                    out->lon_e8 + (int64_t)wgs84_round_to_i32((de * (inv_rn / cl)) * rad_to_e8);
                out->lon_e8 = mcu_geo_dlon_e8(lon64, 0);
            }
        }
    }
    return ok;
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_q10_to_hae_mm(const mcu_geo_ecef_q10_t *p, int32_t *out)
{
    mcu_geo_lla_e8_t lla;
    bool ok = wgs84_inverse_q10(p, &lla, true);
    *out = ok ? lla.hae_mm : 0;
    return ok;
}

/* @implements REQ-WGS-LLR-007 */
bool mcu_geo_wgs84_ecef_q10_to_lla_e8(const mcu_geo_ecef_q10_t *p, mcu_geo_lla_e8_t *out)
{
    if (!wgs84_inverse_q10(p, out, false)) {
        volatile int64_t *lat_p = &out->lat_e8;
        volatile int64_t *lon_p = &out->lon_e8;
        volatile int32_t *hae_p = &out->hae_mm;
        *lat_p = 0;
        *lon_p = 0;
        *hae_p = 0;
        return false;
    }
    return true;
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
    mcu_geo_ecef_q10_t q;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(lla, &q);
    out->x_mm = wgs84_q10_to_mm(q.x_q10);
    out->y_mm = wgs84_q10_to_mm(q.y_q10);
    out->z_mm = wgs84_q10_to_mm(q.z_q10);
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
            unsigned row3 = row * 3U;
            unsigned col3 = col * 3U;
            out->rot.m[row3 + col] = (r_to.m[row3 + 0U] * r_from.m[col3 + 0U]) +
                                     (r_to.m[row3 + 1U] * r_from.m[col3 + 1U]) +
                                     (r_to.m[row3 + 2U] * r_from.m[col3 + 2U]);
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

/* @implements REQ-WGS-LLR-011 */
void mcu_geo_wgs84_great_circle_interp_q10(const mcu_geo_ecef_q10_t *p0,
                                           const mcu_geo_ecef_q10_t *p1, int32_t hae0_mm,
                                           int32_t hae1_mm, int64_t num, int64_t den,
                                           mcu_geo_ecef_q10_t *out)
{
    if ((den <= 0) || (num <= 0)) {
        wgs84_copy_q10(out, p0);
        return;
    }
    if (num >= den) {
        wgs84_copy_q10(out, p1);
        return;
    }
    if ((!mcu_geo_wgs84_is_ecef_q10(p0)) || (!mcu_geo_wgs84_is_ecef_q10(p1))) {
        out->x_q10 = wgs84_lerp_i64(p0->x_q10, p1->x_q10, num, den);
        out->y_q10 = wgs84_lerp_i64(p0->y_q10, p1->y_q10, num, den);
        out->z_q10 = wgs84_lerp_i64(p0->z_q10, p1->z_q10, num, den);
        return;
    }

    /* Unit ECEF vectors and cancellation-free central angle omega in [0, pi]. */
    float x0 = wgs84_q10_to_m(p0->x_q10) * WGS84_INV_A_M;
    float y0 = wgs84_q10_to_m(p0->y_q10) * WGS84_INV_A_M;
    float z0 = wgs84_q10_to_m(p0->z_q10) * WGS84_INV_A_M;
    float inv_r0 = 1.0f / mcu_geo_sqrtf((x0 * x0) + (y0 * y0) + (z0 * z0));
    float u0x = x0 * inv_r0;
    float u0y = y0 * inv_r0;
    float u0z = z0 * inv_r0;

    float x1 = wgs84_q10_to_m(p1->x_q10) * WGS84_INV_A_M;
    float y1 = wgs84_q10_to_m(p1->y_q10) * WGS84_INV_A_M;
    float z1 = wgs84_q10_to_m(p1->z_q10) * WGS84_INV_A_M;
    float inv_r1 = 1.0f / mcu_geo_sqrtf((x1 * x1) + (y1 * y1) + (z1 * z1));
    float u1x = x1 * inv_r1;
    float u1y = y1 * inv_r1;
    float u1z = z1 * inv_r1;

    /* u0 x ((p1 - p0) / |p1|) == u0 x u1 without small-angle cancellation. */
    float dpx = wgs84_q10_to_m(p1->x_q10 - p0->x_q10) * WGS84_INV_A_M * inv_r1;
    float dpy = wgs84_q10_to_m(p1->y_q10 - p0->y_q10) * WGS84_INV_A_M * inv_r1;
    float dpz = wgs84_q10_to_m(p1->z_q10 - p0->z_q10) * WGS84_INV_A_M * inv_r1;
    float cx = (u0y * dpz) - (u0z * dpy);
    float cy = (u0z * dpx) - (u0x * dpz);
    float cz = (u0x * dpy) - (u0y * dpx);
    float sin_w = mcu_geo_sqrtf((cx * cx) + (cy * cy) + (cz * cz));
    float dot = (u0x * u1x) + (u0y * u1y) + (u0z * u1z);

    mcu_geo_ecef_q10_t interp;
    const int32_t hae_mm = (int32_t)wgs84_lerp_i64((int64_t)hae0_mm, (int64_t)hae1_mm, num, den);
    if (sin_w < 1e-4f) {
        if (dot < 0.0f) {
            /* Antipodal endpoints: great-circle plane is undefined; return p0. */
            wgs84_copy_q10(out, p0);
            return;
        }
        /* Short arc (< ~640 m): exact int64 chord agrees with SLERP to < 0.05 mm. */
        interp.x_q10 = wgs84_lerp_i64(p0->x_q10, p1->x_q10, num, den);
        interp.y_q10 = wgs84_lerp_i64(p0->y_q10, p1->y_q10, num, den);
        interp.z_q10 = wgs84_lerp_i64(p0->z_q10, p1->z_q10, num, den);
    } else {
        float omega = wgs84_atan2_rad(sin_w, dot);
        uint64_t un = (uint64_t)num;
        uint64_t ud = (uint64_t)den;
        while (ud > 0x7fffffffULL) {
            un >>= 1U;
            ud >>= 1U;
        }
        float t = (float)(uint32_t)un / (float)(uint32_t)ud;
        /* Orthonormal basis (u0, v) in the great-circle plane: v = (c / |c|) x u0. */
        float inv_sw = 1.0f / sin_w;
        float ax = cx * inv_sw;
        float ay = cy * inv_sw;
        float az = cz * inv_sw;
        float vx = (ay * u0z) - (az * u0y);
        float vy = (az * u0x) - (ax * u0z);
        float vz = (ax * u0y) - (ay * u0x);
        float st = 0.0f;
        float ct = 1.0f;
        wgs84_sincos_rad(t * omega, &st, &ct);
        /* Intersect the interpolated ray with the ellipsoid before the
         * geodetic height refinement. Projecting from the equatorial sphere
         * along the ellipsoid normal shifts mid-latitude points sideways.
         * Add the displacement to the Q10 origin to retain short-leg precision. */
        const float sz = (ct * u0z) + (st * vz);
        const float surface_r = MCU_GEO_WGS84_A_M /
                                mcu_geo_sqrtf(1.0f + (MCU_GEO_WGS84_EP2 * sz * sz));
        const float radius = surface_r + ((float)hae_mm * 0.001f);
        const float along = (ct * radius) - (MCU_GEO_WGS84_A_M / inv_r0);
        const float across = st * radius;
        interp.x_q10 = p0->x_q10 + wgs84_m_to_q10((along * u0x) + (across * vx));
        interp.y_q10 = p0->y_q10 + wgs84_m_to_q10((along * u0y) + (across * vy));
        interp.z_q10 = p0->z_q10 + wgs84_m_to_q10((along * u0z) + (across * vz));
    }

    mcu_geo_lla_e8_t g;
    (void)mcu_geo_wgs84_ecef_q10_to_lla_e8(&interp, &g);
    g.hae_mm = hae_mm;
    mcu_geo_wgs84_lla_e8_to_ecef_q10(&g, out);
}

/* @implements REQ-WGS-LLR-012 */
float mcu_geo_wgs84_distance_bearing_e7(int32_t lat1_e7, int32_t lon1_e7, int32_t lat2_e7,
                                        int32_t lon2_e7, float *bearing_deg_out)
{
    int64_t sl1_q = 0;
    int64_t cl1_q = 0;
    int64_t sl2_q = 0;
    int64_t cl2_q = 0;
    int64_t sdlat_q = 0;
    int64_t cdlat_q = 0;
    int64_t sdlon_q = 0;
    int64_t cdlon_q = 0;
    int64_t sdlon_h_q = 0;
    int64_t cdlon_h_q = 0;
    int32_t dlon_e7 = mcu_geo_dlon_e7(lon2_e7, lon1_e7);
    int64_t dlat_e8 = ((int64_t)lat2_e7 - (int64_t)lat1_e7) * 10LL;
    int64_t dlon_e8 = (int64_t)dlon_e7 * 10LL;

    wgs84_sincos_deg_e8_q30((int64_t)lat1_e7 * 10LL, &sl1_q, &cl1_q);
    wgs84_sincos_deg_e8_q30((int64_t)lat2_e7 * 10LL, &sl2_q, &cl2_q);
    wgs84_sincos_deg_e8_q30(dlat_e8, &sdlat_q, &cdlat_q);
    wgs84_sincos_deg_e8_q30(dlon_e8, &sdlon_q, &cdlon_q);
    wgs84_sincos_deg_e8_q30((int64_t)dlon_e7 * 5LL, &sdlon_h_q, &cdlon_h_q);

    float sl1 = (float)(int32_t)sl1_q * WGS84_INV_Q30;
    float cl1 = (float)(int32_t)cl1_q * WGS84_INV_Q30;
    float sl2 = (float)(int32_t)sl2_q * WGS84_INV_Q30;
    float cl2 = (float)(int32_t)cl2_q * WGS84_INV_Q30;
    float sdlat = (float)(int32_t)sdlat_q * WGS84_INV_Q30;
    float sdlon = (float)(int32_t)sdlon_q * WGS84_INV_Q30;
    float sdlon_h = (float)(int32_t)sdlon_h_q * WGS84_INV_Q30;

    float dist_m;
    if ((dlat_e8 == 0) && (dlon_e8 == 0)) {
        if (bearing_deg_out != NULL) {
            *bearing_deg_out = 0.0f;
        }
        dist_m = 0.0f;
    } else {
        /* Exact int64 WGS84 ECEF chord -> millimetre accuracy up to 50 km with zero cancellation. */
        mcu_geo_lla_e7_t a = {lat1_e7, lon1_e7, 0};
        mcu_geo_lla_e7_t b = {lat2_e7, lon2_e7, 0};
        mcu_geo_ecef_q10_t ea;
        mcu_geo_ecef_q10_t eb;
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&a, &ea);
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&b, &eb);
        float dx = wgs84_q10_to_m(eb.x_q10 - ea.x_q10);
        float dy = wgs84_q10_to_m(eb.y_q10 - ea.y_q10);
        float dz = wgs84_q10_to_m(eb.z_q10 - ea.z_q10);
        float chord_m = mcu_geo_sqrtf((dx * dx) + (dy * dy) + (dz * dz));
        if (chord_m <= 50000.0f) {
            if (bearing_deg_out != NULL) {
                mcu_geo_ned_t ned;
                mcu_geo_wgs84_ecef_q10_delta_ned_m(&ea, &eb, &ned);
                float brg = wgs84_atan2_rad(ned.east_m, ned.north_m) * MCU_GEO_RAD_TO_DEG;
                *bearing_deg_out = mcu_geo_wrap_lon_360(brg);
            }
            float inv_r = 1.0f / MCU_GEO_EARTH_MEAN_R_M;
            float cr = chord_m * inv_r;
            dist_m = chord_m * (1.0f + ((cr * cr) * (1.0f / 24.0f)));
        } else {
            if (bearing_deg_out != NULL) {
                float y = sdlon * cl2;
                float x = sdlat + (2.0f * sl1 * cl2 * (sdlon_h * sdlon_h));
                float brg = wgs84_atan2_rad(y, x) * MCU_GEO_RAD_TO_DEG;
                *bearing_deg_out = mcu_geo_wrap_lon_360(brg);
            }

            /* Lambert (1942) WGS84 ellipsoidal formula for global distances > 50 km. */
            float b1 = wgs84_atan2_rad(MCU_GEO_WGS84_B_OVER_A * sl1, cl1);
            float b2 = wgs84_atan2_rad(MCU_GEO_WGS84_B_OVER_A * sl2, cl2);
            float f_ang = 0.5f * (b1 + b2);
            float g_ang = 0.5f * (b1 - b2);
            float sf = 0.0f;
            float cf = 1.0f;
            float sg = 0.0f;
            float cg = 1.0f;
            wgs84_sincos_rad(f_ang, &sf, &cf);
            wgs84_sincos_rad(g_ang, &sg, &cg);
            float cl_h = (float)(int32_t)cdlon_h_q * WGS84_INV_Q30;

            float sf2 = sf * sf;
            float cf2 = cf * cf;
            float sg2 = sg * sg;
            float cg2 = cg * cg;
            float slh2 = sdlon_h * sdlon_h;
            float clh2 = cl_h * cl_h;

            float s_term = (sg2 * clh2) + (cf2 * slh2);
            float c_term = (cg2 * clh2) + (sf2 * slh2);
            float omega = wgs84_atan2_rad(mcu_geo_sqrtf(s_term), mcu_geo_sqrtf(c_term));
            float sig = 2.0f * omega;
            if (c_term <= 1e-6f) {
                /* Near-antipodal guard: avoids 1 / c_term blow-up. */
                dist_m = sig * MCU_GEO_WGS84_A_M * (1.0f - (0.5f * WGS84_FLATTENING));
            } else {
                float sin_sig = 2.0f * mcu_geo_sqrtf(s_term * c_term);
                float x_term = ((sig - sin_sig) * (sf2 * cg2)) / c_term;
                float y_term = ((sig + sin_sig) * (cf2 * sg2)) / s_term;
                dist_m = MCU_GEO_WGS84_A_M * (sig - (0.5f * WGS84_FLATTENING * (x_term + y_term)));
            }
        }
    }
    return dist_m;
}

/* @implements REQ-WGS-LLR-012 */
void mcu_geo_wgs84_destination_e7(int32_t lat1_e7, int32_t lon1_e7, float bearing_deg,
                                  float distance_m, int32_t *lat2_e7_out, int32_t *lon2_e7_out)
{
    if ((!mcu_geo_isfinite(bearing_deg)) || (!mcu_geo_isfinite(distance_m)) ||
        (distance_m == 0.0f)) {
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
        mcu_geo_lla_e7_t orig = {lat1_e7, lon1_e7, 0};
        mcu_geo_ecef_q10_t orig_q;
        mcu_geo_ecef_q10_t dst_q;
        mcu_geo_ned_t step = {d_tan * c_brg, d_tan * s_brg, 0.0f};
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&orig, &orig_q);
        mcu_geo_wgs84_ecef_q10_offset_ned_m(&orig_q, &step, &dst_q);
        mcu_geo_lla_e7_t dst_lla;
        (void)mcu_geo_wgs84_ecef_q10_to_lla_e7(&dst_q, &dst_lla);
        *lat2_e7_out = dst_lla.lat_e7;
        *lon2_e7_out = dst_lla.lon_e7;
        return;
    }

    /* Vincenty (1975) direct geodesic on WGS84: unconditionally convergent in 4 iterations. */
    int64_t sl1_q = 0;
    int64_t cl1_q = 0;
    wgs84_sincos_deg_e8_q30((int64_t)lat1_e7 * 10LL, &sl1_q, &cl1_q);
    float sl1 = (float)(int32_t)sl1_q * WGS84_INV_Q30;
    float cl1 = (float)(int32_t)cl1_q * WGS84_INV_Q30;

    float su1_n = MCU_GEO_WGS84_B_OVER_A * sl1;
    float inv_du = 1.0f / mcu_geo_sqrtf((su1_n * su1_n) + (cl1 * cl1));
    float su1 = su1_n * inv_du;
    float cu1 = cl1 * inv_du;
    float cu1_cb = cu1 * c_brg;
    float sig1 = wgs84_atan2_rad(su1, cu1_cb);
    float s_a = cu1 * s_brg;
    float c_a2 = (su1 * su1) + (cu1_cb * cu1_cb);
    float u2 = c_a2 * MCU_GEO_WGS84_EP2;

    float cap_a = 1.0f + ((u2 * (1.0f / 16384.0f)) *
                          (4096.0f + (u2 * (-768.0f + (u2 * (320.0f - (175.0f * u2)))))));
    float cap_b = (u2 * (1.0f / 1024.0f)) *
                  (256.0f + (u2 * (-128.0f + (u2 * (74.0f - (47.0f * u2))))));

    float sig0 = dist_m / (MCU_GEO_WGS84_B_M * cap_a);
    float sig = sig0;
    float s_sig = 0.0f;
    float c_sig = 1.0f;
    float s_2sm = 0.0f;
    float c_2sm = 1.0f;
    for (int it = 0; it < 4; ++it) {
        wgs84_sincos_rad(sig, &s_sig, &c_sig);
        wgs84_sincos_rad((2.0f * sig1) + sig, &s_2sm, &c_2sm);
        float c_2sm2 = c_2sm * c_2sm;
        float t1 = c_sig * (-1.0f + (2.0f * c_2sm2));
        float t2 = (cap_b * (1.0f / 6.0f)) * c_2sm *
                   ((-3.0f + (4.0f * s_sig * s_sig)) * (-3.0f + (4.0f * c_2sm2)));
        float dsig = cap_b * s_sig * (c_2sm + (0.25f * cap_b * (t1 - t2)));
        sig = sig0 + dsig;
    }
    wgs84_sincos_rad(sig, &s_sig, &c_sig);
    wgs84_sincos_rad((2.0f * sig1) + sig, &s_2sm, &c_2sm);
    float c_2sm2 = c_2sm * c_2sm;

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
    int32_t dlon_e7 = mcu_geo_deg_to_e7(mcu_geo_wrap_lon_180(dlon_rad * MCU_GEO_RAD_TO_DEG));
    *lon2_e7_out = (int32_t)wgs84_div10_round_i64(
        mcu_geo_dlon_e8(((int64_t)lon1_e7 + (int64_t)dlon_e7) * 10LL, 0));
}
