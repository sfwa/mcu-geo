/*
 * Internal math and bitstream primitives for sfwa/mcu-geo.  MIT licence.
 */
#ifndef MCU_GEO_INTERNAL_H
#define MCU_GEO_INTERNAL_H

#include "mcu_geo.h"

#if !MCU_GEO_NO_LIBM
#include <math.h>
#endif

#define MCU_GEO_DEG_TO_RAD 0.017453292519943295f
#define MCU_GEO_RAD_TO_DEG 57.29577951308232f
#define MCU_GEO_PI         3.1415926535897932f
#define MCU_GEO_DEG_TO_HT  5.5555555555555556e-3f /* 1 / 180 */

/* ---- Trigonometry and square root -------------------------------------------------------- */

#if MCU_GEO_NO_LIBM

/* sin(pi * x) with x in half-turns (deg / 180).  Degree-9 odd minimax polynomial on [-0.5, 0.5],
 * peak float32 absolute error <= 1.9e-7 on reduced inputs (1.87e-7 exhaustive non-FMA). */
/* @implements REQ-CORE-LLR-001 */
static float mcu_geo_sin_ht(float x)
{
    int32_t k = (int32_t)(x + (x >= 0.0f ? 0.5f : -0.5f));
    float u = x - (float)k;
    float u2 = u * u;
    float s = u * (3.14159260f +
                   u2 * (-5.16770808f +
                         u2 * (2.55005096f + u2 * (-0.59816125f + u2 * 0.07744642f))));
    return (k & 1) ? -s : s;
}

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_sin_deg(float deg)
{
    return mcu_geo_sin_ht(deg * MCU_GEO_DEG_TO_HT);
}

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_cos_deg(float deg)
{
    return mcu_geo_sin_ht(deg * MCU_GEO_DEG_TO_HT + 0.5f);
}

#if !MCU_GEO_NO_HW_SQRT && defined(__aarch64__)
/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf_pos(float x)
{
    float r;
    __asm__("fsqrt %s0, %s1" : "=w"(r) : "w"(x));
    return r;
}
#elif !MCU_GEO_NO_HW_SQRT && defined(__arm__) && defined(__ARM_FP) && ((__ARM_FP & 4) != 0)
/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf_pos(float x)
{
    float r;
    __asm__("vsqrt.f32 %0, %1" : "=t"(r) : "t"(x));
    return r;
}
#elif !MCU_GEO_NO_HW_SQRT && defined(__SSE__)
/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf_pos(float x)
{
    float r;
    __asm__("sqrtss %1, %0" : "=x"(r) : "x"(x));
    return r;
}
#elif !MCU_GEO_NO_HW_SQRT && defined(__wasm__)
/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf_pos(float x)
{
    return __builtin_sqrtf(x);
}
#else
/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf_pos(float x)
{
    union {
        float f;
        uint32_t u;
    } v;
    v.f = x;
    v.u = (v.u >> 1U) + 0x1fc00000U;
    float g = v.f;
    g = 0.5f * (g + x / g);
    g = 0.5f * (g + x / g);
    g = 0.5f * (g + x / g);
    g = 0.5f * (g + x / g);
    return g;
}
#endif

/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf(float x)
{
    if (x <= 0.0f) {
        return 0.0f;
    }
    return mcu_geo_sqrtf_pos(x);
}

/* Minimax odd degree-7 atan2 in degrees on [0, 1]; peak error 0.0047 deg, zero libm. */
/* @implements REQ-CORE-LLR-003 */
static inline float mcu_geo_atan2_deg(float y, float x)
{
    float ax = x < 0.0f ? -x : x;
    float ay = y < 0.0f ? -y : y;
    float mx = ax < ay ? ay : ax;
    if (mx == 0.0f) {
        return 0.0f;
    }
    float mn = ax < ay ? ax : ay;
    float a = mn / mx;
    float a2 = a * a;
    float r = a * (5.72507553e+01f +
                   a2 * (-1.84021778e+01f + a2 * (8.38084412e+00f + a2 * -2.23410344e+00f)));
    if (ay > ax) {
        r = 90.0f - r;
    }
    if (x < 0.0f) {
        r = 180.0f - r;
    }
    return y < 0.0f ? -r : r;
}

#else /* !MCU_GEO_NO_LIBM */

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_sin_deg(float deg)
{
    return sinf(deg * MCU_GEO_DEG_TO_RAD);
}

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_cos_deg(float deg)
{
    return cosf(deg * MCU_GEO_DEG_TO_RAD);
}

/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf(float x)
{
    return sqrtf(x);
}

/* @implements REQ-CORE-LLR-003 */
static inline float mcu_geo_atan2_deg(float y, float x)
{
    return atan2f(y, x) * MCU_GEO_RAD_TO_DEG;
}

#endif /* MCU_GEO_NO_LIBM */

/* Non-negative cos(lat_deg) for lat_deg in [-90, 90]; exact +0.0f at both poles
 * regardless of libm rounding or FMA contraction. */
/* @implements REQ-CORE-LLR-004 */
static inline float mcu_geo_cos_lat_deg(float lat_deg)
{
    float alat = lat_deg < 0.0f ? -lat_deg : lat_deg;
    return mcu_geo_sin_deg(90.0f - alat);
}

/* ---- Angle clamping and exact longitude reduction ---------------------------------------- */

/* @implements REQ-CORE-LLR-005 */
static inline float mcu_geo_clamp_lat(float lat_deg, float lim)
{
    if (lat_deg > lim) {
        return lim;
    }
    if (lat_deg < -lim) {
        return -lim;
    }
    return lat_deg;
}

/* Cold path for exact float32 reduction modulo 360 for any finite |lon_deg| >= 720
 * (all the way up to +/-FLT_MAX, without out-of-range float-to-int UB).
 * For exp < 150 (|lon_deg| < 2^23), uint32 integer part and fractional remainder are exact;
 * for exp >= 150 (|lon_deg| >= 2^23), every IEEE-754 float32 is an exact integer +/- mant * 2^e. */
/* @implements REQ-CORE-LLR-006 */
static float mcu_geo_wrap_lon_360_large(float lon_deg)
{
    union {
        float f;
        uint32_t u;
    } v;
    v.f = lon_deg;
    uint32_t sign = v.u >> 31U;
    v.u &= 0x7fffffffU;
    uint32_t exp = v.u >> 23U;
    if (exp == 0xffU) {
        return 0.0f; /* NaN / Inf guard */
    }
    uint32_t iv;
    uint32_t e = 0U;
    float frac = 0.0f;
    if (exp < 150U) {
        iv = (uint32_t)v.f;
        frac = v.f - (float)iv;
    } else {
        iv = (v.u & 0x7fffffU) | 0x800000U;
        e = exp - 150U;
    }
    uint32_t rem = iv % 360U;
    while (e != 0U) {
        rem <<= 1U;
        if (rem >= 360U) {
            rem -= 360U;
        }
        e--;
    }
    float r = (float)rem + frac;
    if (sign != 0U && r > 0.0f) {
        r = 360.0f - r;
        if (r >= 360.0f) {
            r = 0.0f;
        }
    }
    return r;
}

/* Exact reduction into [0, 360) for any finite float32 longitude. */
/* @implements REQ-CORE-LLR-006 */
static inline float mcu_geo_wrap_lon_360(float lon_deg)
{
    if (lon_deg >= 0.0f && lon_deg < 360.0f) {
        return lon_deg;
    }
    if (lon_deg >= -360.0f && lon_deg < 720.0f) {
        if (lon_deg < 0.0f) {
            lon_deg += 360.0f;
        } else {
            lon_deg -= 360.0f;
        }
        if (lon_deg >= 360.0f) {
            lon_deg -= 360.0f;
        }
        return lon_deg;
    }
    return mcu_geo_wrap_lon_360_large(lon_deg);
}

/* ---- Bitstream helpers (all packed uint32_t arrays include 1 trailing zero guard word) --- */

#if MCU_GEO_FAST_UNALIGNED_LE && (defined(__GNUC__) || defined(__clang__)) &&                     \
    defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) &&                     \
    (defined(__ARM_FEATURE_UNALIGNED) || defined(__x86_64__) || defined(__i386__) ||              \
     defined(__aarch64__) || defined(__wasm__))
#define MCU_GEO_USE_UNALIGNED_LE 1
#else
#define MCU_GEO_USE_UNALIGNED_LE 0
#endif

/* Sign-extend the low w bits of u (1 <= w <= 24) to int32_t, UB-free. */
/* @implements REQ-CORE-LLR-007 */
static inline int32_t mcu_geo_sext(uint32_t u, unsigned w)
{
    uint32_t mask = (1U << w) - 1U;
    uint32_t sign = 1U << (w - 1U);
    return (int32_t)(((u & mask) ^ sign) - sign);
}

#if MCU_GEO_USE_UNALIGNED_LE
#define MCU_GEO_PEEK_AVAIL 25U
#define MCU_GEO_PEEK_MASK  0x01ffffffU

/* Peek at least 25 valid LSB-first bits starting at bit offset `pos` via a 4-byte unaligned copy. */
/* @implements REQ-CORE-LLR-008 */
static inline uint32_t mcu_geo_peek25(const uint32_t *buf, uint32_t pos)
{
    const uint8_t *bytes = (const uint8_t *)buf;
    uint32_t v;
    __builtin_memcpy(&v, bytes + (pos >> 3U), sizeof(v));
    return v >> (unsigned)(pos & 7U);
}

/* Read a signed two's-complement w-bit integer (1 <= w <= 24) in O(1), UB-free. */
/* @implements REQ-CORE-LLR-008 */
static inline int32_t mcu_geo_read_sbits(const uint32_t *buf, uint32_t *pos, unsigned w)
{
    uint32_t v = mcu_geo_peek25(buf, *pos);
    *pos += w;
    return mcu_geo_sext(v, w);
}
#else
#define MCU_GEO_PEEK_AVAIL 32U
#define MCU_GEO_PEEK_MASK  0xffffffffU

/* Peek 32 valid LSB-first bits from two naturally aligned uint32_t words (safe under
 * CCR.UNALIGN_TRP=1 and big-endian targets).  Requires 1 trailing zero guard word. */
/* @implements REQ-CORE-LLR-008 */
static inline uint32_t mcu_geo_peek32_aligned(const uint32_t *buf, uint32_t pos)
{
    uint32_t wi = pos >> 5U;
    unsigned sh = (unsigned)(pos & 31U);
    uint32_t lo = buf[wi];
    uint32_t hi = buf[wi + 1U];
    return (lo >> sh) | ((hi << (31U - sh)) << 1U);
}

/* Peek at least 25 (32) valid LSB-first bits starting at bit offset `pos`. */
/* @implements REQ-CORE-LLR-008 */
static inline uint32_t mcu_geo_peek25(const uint32_t *buf, uint32_t pos)
{
    return mcu_geo_peek32_aligned(buf, pos);
}
#endif

#if !MCU_GEO_NO_BUILTIN_CTZ && (defined(__GNUC__) || defined(__clang__)) &&                        \
    !defined(__ARM_ARCH_6M__)
/* @implements REQ-CORE-LLR-009 */
static inline unsigned mcu_geo_ctz32(uint32_t v)
{
    return (unsigned)__builtin_ctz(v);
}
#else
/* @implements REQ-CORE-LLR-009 */
static inline unsigned mcu_geo_ctz32(uint32_t v)
{
    unsigned n = 0U;
    while ((v & 1U) == 0U) {
        v >>= 1U;
        n++;
    }
    return n;
}
#endif

/* Read an unsigned w-bit integer (1 <= w <= 24). */
/* @implements REQ-CORE-LLR-008 */
static inline uint32_t mcu_geo_read_ubits(const uint32_t *buf, uint32_t *pos, unsigned w)
{
    uint32_t v = mcu_geo_peek25(buf, *pos);
    *pos += w;
    return v & ((1U << w) - 1U);
}

/* Zigzag decode: 0->0, 1->-1, 2->+1, 3->-2, ... */
/* @implements REQ-CORE-LLR-007 */
static inline int32_t mcu_geo_unzigzag(uint32_t u)
{
    return (int32_t)((u >> 1U) ^ (0U - (u & 1U)));
}

/* Read unsigned Golomb-Rice value (unary 1s terminated by 0, followed by k LSB-first bits,
 * 0 <= k <= 24).  Decodes unary and remainder from a single peek whenever both fit
 * (k >= 1 and z + 1 + k <= avail guarantees z + 1 <= 31, well-defined shift). */
/* @implements REQ-CORE-LLR-010 */
static inline uint32_t mcu_geo_read_urice(const uint32_t *buf, uint32_t *pos, unsigned k)
{
    const unsigned avail = MCU_GEO_PEEK_AVAIL;
    const uint32_t valid_mask = MCU_GEO_PEEK_MASK;
    uint32_t qv = 0U;
    for (;;) {
        uint32_t w = mcu_geo_peek25(buf, *pos);
        uint32_t inv = (~w) & valid_mask;
        if (inv != 0U) {
            unsigned z = mcu_geo_ctz32(inv);
            qv += z;
            if (k == 0U) {
                *pos += z + 1U;
                return qv;
            }
            if (z + 1U + k <= avail) {
                uint32_t rem = (w >> (z + 1U)) & ((1U << k) - 1U);
                *pos += z + 1U + k;
                return (qv << k) | rem;
            }
            *pos += z + 1U;
            return (qv << k) | mcu_geo_read_ubits(buf, pos, k);
        }
        qv += avail;
        *pos += avail;
    }
}

/* Read signed Golomb-Rice value (zigzag-encoded). */
/* @implements REQ-CORE-LLR-010 */
static inline int32_t mcu_geo_read_rice(const uint32_t *buf, uint32_t *pos, unsigned k)
{
    return mcu_geo_unzigzag(mcu_geo_read_urice(buf, pos, k));
}

/* Reconstruct float 2^(exp_bias - 127) via IEEE-754 bit pattern. */
/* @implements REQ-CORE-LLR-011 */
static inline float mcu_geo_pow2_bias(uint8_t exp_bias)
{
    union {
        uint32_t u;
        float f;
    } sc;
    sc.u = (uint32_t)exp_bias << 23U;
    return sc.f;
}

/* Bit-level IEEE-754 float32 finiteness test (zero libm). */
/* @implements REQ-CORE-LLR-011 */
static inline bool mcu_geo_isfinite(float x)
{
    union {
        float f;
        uint32_t u;
    } v;
    v.f = x;
    return (v.u & 0x7f800000U) != 0x7f800000U;
}

#endif /* MCU_GEO_INTERNAL_H */
