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

/* Centralized IEEE-754 float32 <-> uint32_t bit-reinterpretation helpers (0 external symbols
 * under -ffreestanding). */
typedef union {
    float f;
    uint32_t u;
} mcu_geo_f32_bits_t;

/* @implements REQ-CORE-LLR-011 */
static inline uint32_t mcu_geo_f32_to_u32(float x)
{
    mcu_geo_f32_bits_t v;
    v.f = x;
    return v.u;
}

/* @implements REQ-CORE-LLR-011 */
static inline float mcu_geo_u32_to_f32(uint32_t u)
{
    mcu_geo_f32_bits_t v;
    v.u = u;
    return v.f;
}

/* ---- Trigonometry and square root -------------------------------------------------------- */

#if MCU_GEO_NO_LIBM

/* sin(pi * x) with x in half-turns (deg / 180); NaN gives NaN.  Degree-9 odd minimax polynomial on
 * [-0.5, 0.5], peak float32 error <= 1.9e-7 on reduced inputs (1.87e-7 exhaustive non-FMA). */
/* @implements REQ-CORE-LLR-001 */
static float mcu_geo_sin_ht(float x)
{
    float half = (x > 0.5f) ? 0.5f : ((x < -0.5f) ? -0.5f : 0.0f);
    float u = x;
    if (half != 0.0f) { /* false for latitudes and for NaN, which has no integer value */
        float x_rnd = x + half;
        int32_t k = (int32_t)x_rnd;
        u = ((((uint32_t)k) & 1U) != 0U) ? (-(x - (float)k)) : (x - (float)k);
    }
    float u2 = u * u;
    return u * (3.14159260f +
                (u2 * (-5.16770808f +
                       (u2 * (2.55005096f +
                              (u2 * (-0.59816125f + (u2 * 0.07744642f))))))));
}

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_sin_deg(float deg)
{
    return mcu_geo_sin_ht(deg * MCU_GEO_DEG_TO_HT);
}

/* @implements REQ-CORE-LLR-001 */
static inline float mcu_geo_cos_deg(float deg)
{
    return mcu_geo_sin_ht((deg * MCU_GEO_DEG_TO_HT) + 0.5f);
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
    float g = mcu_geo_u32_to_f32((mcu_geo_f32_to_u32(x) >> 1U) + 0x1fc00000U);
    g = 0.5f * (g + (x / g));
    g = 0.5f * (g + (x / g));
    g = 0.5f * (g + (x / g));
    g = 0.5f * (g + (x / g));
    return g;
}
#endif

/* @implements REQ-CORE-LLR-002 */
static inline float mcu_geo_sqrtf(float x)
{
    return (x <= 0.0f) ? 0.0f : mcu_geo_sqrtf_pos(x);
}

/* Minimax odd degree-7 atan2 in degrees on [0, 1]; peak error 0.0047 deg, zero libm. */
/* @implements REQ-CORE-LLR-003 */
static inline float mcu_geo_atan2_deg(float y, float x)
{
    float ax = (x < 0.0f) ? (-x) : x;
    float ay = (y < 0.0f) ? (-y) : y;
    float mx = (ax < ay) ? ay : ax;
    float res;
    if (mx == 0.0f) {
        res = 0.0f;
    } else {
        float mn = (ax < ay) ? ax : ay;
        float a = mn / mx;
        float a2 = a * a;
        float r = a * (5.72507553e+01f +
                       (a2 * (-1.84021778e+01f +
                              (a2 * (8.38084412e+00f + (a2 * (-2.23410344e+00f)))))));
        if (ay > ax) {
            r = 90.0f - r;
        }
        if (x < 0.0f) {
            r = 180.0f - r;
        }
        res = (y < 0.0f) ? (-r) : r;
    }
    return res;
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
static inline float mcu_geo_sqrtf_pos(float x)
{
    return sqrtf(x);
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

/* Non-negative cos(lat_deg) on [-90, 90]; exact +0.0f at both poles whatever libm or FMA rounds. */
/* @implements REQ-CORE-LLR-004 */
static inline float mcu_geo_cos_lat_deg(float lat_deg)
{
    float alat = (lat_deg < 0.0f) ? (-lat_deg) : lat_deg;
    return mcu_geo_sin_deg(90.0f - alat);
}

/* ---- Angle clamping and exact longitude reduction ---------------------------------------- */

/* @implements REQ-CORE-LLR-005 */
static inline float mcu_geo_clamp_lat(float lat_deg, float lim)
{
    return (lat_deg > lim) ? lim : ((lat_deg < (-lim)) ? (-lim) : lat_deg); /* NaN stays NaN */
}

/* Cold path of mcu_geo_wrap_lon_360, exact up to +/-FLT_MAX.  |lon_deg| < 256 is already reduced;
 * a larger float32 is a multiple of 2^-15 deg, so its mantissa is reduced modulo 360 * 2^15. */
/* @implements REQ-CORE-LLR-006 */
static float mcu_geo_wrap_lon_360_large(float lon_deg)
{
    uint32_t bits = mcu_geo_f32_to_u32(lon_deg);
    uint32_t abs_bits = bits & 0x7fffffffU;
    uint32_t exp = abs_bits >> 23U;
    float r;
    if (exp == 0xffU) {
        r = 0.0f; /* NaN / Inf guard */
    } else {
        if (exp < 135U) {
            r = mcu_geo_u32_to_f32(abs_bits);
        } else {
            uint32_t rem = (abs_bits & 0x7fffffU) | 0x800000U;
            for (;;) {
                if (rem >= 11796480U) {
                    rem -= 11796480U;
                }
                if (exp == 135U) {
                    break;
                }
                rem <<= 1U;
                exp--;
            }
            r = (float)rem * 3.0517578125e-05f; /* 2^-15, exact: rem < 2^24 */
        }
        if ((bits != abs_bits) && (r > 0.0f)) {
            r = 360.0f - r;
            if (r >= 360.0f) {
                r = 0.0f;
            }
        }
    }
    return r;
}

/* Exact reduction into [0, 360) for any finite float32 longitude; NaN / Inf give 0. */
/* @implements REQ-CORE-LLR-006 */
static inline float mcu_geo_wrap_lon_360(float lon_deg)
{
    float lon = (lon_deg < 0.0f) ? (lon_deg + 360.0f) : lon_deg;
    return ((lon >= 0.0f) && (lon < 360.0f)) ? lon : mcu_geo_wrap_lon_360_large(lon_deg);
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

/* mcu_geo_peek32_aligned as an expression, for hot loops in which GCC -Oz outlines the call. */
#define MCU_GEO_PEEK32_ALIGNED(buf, pos)                                                           \
    (((buf)[(pos) >> 5U] >> ((pos) & 31U)) |                                                       \
     (((buf)[((pos) >> 5U) + 1U] << (31U - ((pos) & 31U))) << 1U))

#if MCU_GEO_USE_UNALIGNED_LE
#define MCU_GEO_PEEK_AVAIL 25U
#define MCU_GEO_PEEK_MASK  0x01ffffffU
#define MCU_GEO_PEEK_GUARD 25U /* a set guard bit here bounds ctz without shortening the peek */
#define MCU_GEO_PEEK25(buf, pos) mcu_geo_peek25((buf), (pos))

/* Peek at least 25 valid LSB-first bits starting at bit offset `pos` via a 4-byte unaligned copy. */
/* @implements REQ-CORE-LLR-008 */
static inline uint32_t mcu_geo_peek25(const uint32_t *buf, uint32_t pos)
{
    const uint8_t *bytes = (const uint8_t *)buf;
    uint32_t v;
    __builtin_memcpy(&v, bytes + (pos >> 3U), sizeof(v));
    return v >> (unsigned)(pos & 7U);
}
#else
#define MCU_GEO_PEEK_AVAIL 32U
#define MCU_GEO_PEEK_MASK  0xffffffffU
#define MCU_GEO_PEEK_GUARD 31U /* the top bit doubles as the guard, leaving 31 usable bits */
#define MCU_GEO_PEEK25(buf, pos) MCU_GEO_PEEK32_ALIGNED((buf), (pos))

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
    uint32_t cur = v;
    unsigned n = 0U;
    while ((cur & 1U) == 0U) {
        cur >>= 1U;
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
    return v & ((((uint32_t)1U) << w) - 1U);
}

/* Zigzag decode: 0->0, 1->-1, 2->+1, 3->-2, ... */
/* @implements REQ-CORE-LLR-007 */
static inline int32_t mcu_geo_unzigzag(uint32_t u)
{
    uint32_t val = (u >> 1U) ^ (0U - (u & 1U));
    return (int32_t)val;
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
    uint32_t res = 0U;
    for (;;) {
        uint32_t w = mcu_geo_peek25(buf, *pos);
        uint32_t inv = (~w) & valid_mask;
        if (inv != 0U) {
            unsigned z = mcu_geo_ctz32(inv);
            qv += z;
            if (k == 0U) {
                *pos += z + 1U;
                res = qv;
            } else if ((z + 1U + k) <= avail) {
                uint32_t rem = (w >> (z + 1U)) & ((((uint32_t)1U) << k) - 1U);
                *pos += z + 1U + k;
                res = (qv << k) | rem;
            } else {
                *pos += z + 1U;
                res = (qv << k) | mcu_geo_read_ubits(buf, pos, k);
            }
            break;
        }
        qv += avail;
        *pos += avail;
    }
    return res;
}

/* Read signed Golomb-Rice value (zigzag-encoded). */
/* @implements REQ-CORE-LLR-010 */
static inline int32_t mcu_geo_read_rice(const uint32_t *buf, uint32_t *pos, unsigned k)
{
    return mcu_geo_unzigzag(mcu_geo_read_urice(buf, pos, k));
}

/* Decode one sparse coefficient entry from peeked bits: Exp-Golomb-0 run of skipped zeros,
 * Exp-Golomb-0 (|v| - 1) and a sign bit.  *step is the run plus one; returns the entry length.
 * The peek must cover the whole entry (the table generator proves the maximum entry length). */
/* @implements REQ-CORE-LLR-012 */
static inline unsigned mcu_geo_sparse_entry(uint32_t raw, unsigned *step, float *val)
{
    unsigned gz = mcu_geo_ctz32(raw);
    uint32_t w = raw >> (gz + 1U);
    *step = (((uint32_t)1U) << gz) + (w & ((((uint32_t)1U) << gz) - 1U));
    w >>= gz;
    unsigned vz = mcu_geo_ctz32(w);
    w >>= vz + 1U;
    uint32_t mag = (((uint32_t)1U) << vz) + (w & ((((uint32_t)1U) << vz) - 1U));
    float v = (float)mag;
    *val = (((w >> vz) & 1U) != 0U) ? (-v) : v;
    return (2U * (gz + vz)) + 3U;
}

/* Reconstruct float 2^(exp_bias - 127) via IEEE-754 bit pattern. */
/* @implements REQ-CORE-LLR-011 */
static inline float mcu_geo_pow2_bias(uint8_t exp_bias)
{
    return mcu_geo_u32_to_f32(((uint32_t)exp_bias) << 23U);
}

/* Bit-level IEEE-754 float32 finiteness test (zero libm). */
/* @implements REQ-CORE-LLR-011 */
static inline bool mcu_geo_isfinite(float x)
{
    return (mcu_geo_f32_to_u32(x) & 0x7f800000U) != 0x7f800000U;
}

#endif /* MCU_GEO_INTERNAL_H */
