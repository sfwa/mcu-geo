/*
 * ISA standard atmosphere, barometric altitude / QNH, dry-air density, and compressible
 * subsonic Saint-Venant airspeed evaluators.
 * Pure IEEE-754 float32, zero powf/logf/expf libm calls, zero double promotion, zero heap.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

#define ISA_ALT_SCALE_M      44330.77f
#define ISA_PRESS_EXP        0.1902632f /* R * L / g0 */
#define ISA_INV_PRESS_EXP    5.2558761f /* g0 / (R * L) */
#define ISA_DENS_EXP         4.2558761f /* g0 / (R * L) - 1 */
#define ISA_TEMP_LAPSE_RATIO 2.2557696e-5f /* L / T0 = 0.0065 / 288.15 */
#define ISA_STRAT_SCALE_H_M  6341.6202f /* R * T_trop / g0 */
#define ISA_TROP_SIGMA       0.2970756f /* rho(11 km) / rho0 */
#define ISA_SAINT_VENANT_K   2009.3701f /* 2 * gamma / (gamma - 1) * R */

/* @implements REQ-ISA-LLR-001 */
static float isa_pow2_i32(int32_t e)
{
    union {
        uint32_t u;
        float f;
    } v;
    v.u = (uint32_t)(e + 127) << 23U;
    return v.f;
}

/* Single-precision exp(x) to ~1 ULP without libm or double promotion. */
/* @implements REQ-ISA-LLR-001 */
static float isa_expf(float x)
{
    if (x < -87.3f) {
        return 0.0f;
    }
    if (x > 88.7f) {
        return 3.40282347e+38f;
    }
    const float t = x * 1.44269504f; /* log2(e) */
    const int32_t n = (int32_t)(t + (t >= 0.0f ? 0.5f : -0.5f));
    const float fn = (float)n;
    const float r = (x - fn * 0.693145752f) - fn * 1.42860677e-6f;
    const float q = 0.5f +
                    r * ((1.0f / 6.0f) +
                         r * ((1.0f / 24.0f) +
                              r * ((1.0f / 120.0f) +
                                   r * ((1.0f / 720.0f) + r * (1.0f / 5040.0f)))));
    const float p = 1.0f + (r + r * r * q);
    const int32_t half = n / 2;
    return (p * isa_pow2_i32(half)) * isa_pow2_i32(n - half);
}

/* Single-precision ln(x) for positive normal float32 x via IEEE-754 split + degree-9 atanh. */
/* @implements REQ-ISA-LLR-001 */
static float isa_logf_pos(float x)
{
    union {
        float f;
        uint32_t u;
    } v;
    v.f = x;
    int32_t exp2 = (int32_t)((v.u >> 23U) & 0xffU) - 127;
    v.u = (v.u & 0x007fffffU) | 0x3f800000U;
    float mant = v.f;
    if (mant >= 1.41421356f) {
        mant *= 0.5f;
        exp2++;
    }
    const float u = (mant - 1.0f) / (mant + 1.0f);
    const float u2 = u * u;
    const float ln_mant =
        (2.0f * u) *
        (1.0f +
         u2 * ((1.0f / 3.0f) +
               u2 * ((1.0f / 5.0f) + u2 * ((1.0f / 7.0f) + u2 * (1.0f / 9.0f)))));
    const float fexp = (float)exp2;
    return (fexp * 0.693145752f + ln_mant) + fexp * 1.42860677e-6f;
}

/* Cancellation-free 1 - exp(-x) for x >= 0. */
/* @implements REQ-ISA-LLR-001 */
static float isa_one_minus_exp_neg(float x)
{
    if (x < 0.35f) {
        return x *
               (1.0f -
                x * (0.5f -
                     x * ((1.0f / 6.0f) -
                          x * ((1.0f / 24.0f) -
                               x * ((1.0f / 120.0f) -
                                    x * ((1.0f / 720.0f) - x * (1.0f / 5040.0f)))))));
    }
    return 1.0f - isa_expf(-x);
}

/* @implements REQ-ISA-LLR-001 */
static float isa_clamp_variance(float v)
{
    if (!mcu_geo_isfinite(v) || v < 1e-4f) {
        return 1e-4f;
    }
    if (v > 1000.0f) {
        return 1000.0f;
    }
    return v;
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_temperature_k(float alt_m)
{
    if (!mcu_geo_isfinite(alt_m)) {
        return MCU_GEO_ISA_TEMP_K;
    }
    if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        return MCU_GEO_ISA_TEMP_K - MCU_GEO_ISA_LAPSE_K_PER_M * alt_m;
    }
    return MCU_GEO_ISA_TROPOPAUSE_K;
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_pressure_pa(float alt_m)
{
    if (!mcu_geo_isfinite(alt_m)) {
        return MCU_GEO_ISA_PRESSURE_PA;
    }
    if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        float theta = 1.0f - ISA_TEMP_LAPSE_RATIO * alt_m;
        return MCU_GEO_ISA_PRESSURE_PA * isa_expf(ISA_INV_PRESS_EXP * isa_logf_pos(theta));
    }
    return MCU_GEO_ISA_TROPOPAUSE_PA *
           isa_expf(-(alt_m - MCU_GEO_ISA_TROPOPAUSE_M) / ISA_STRAT_SCALE_H_M);
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_density_ratio(float alt_m)
{
    if (!mcu_geo_isfinite(alt_m)) {
        return 1.0f;
    }
    if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        float theta = 1.0f - ISA_TEMP_LAPSE_RATIO * alt_m;
        return isa_expf(ISA_DENS_EXP * isa_logf_pos(theta));
    }
    return ISA_TROP_SIGMA * isa_expf(-(alt_m - MCU_GEO_ISA_TROPOPAUSE_M) / ISA_STRAT_SCALE_H_M);
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_isa_pressure_to_alt_m(float static_pa, float ref_pa)
{
    if (!mcu_geo_isfinite(static_pa) || static_pa <= 5000.0f || static_pa >= 150000.0f) {
        return 0.0f;
    }
    if (!mcu_geo_isfinite(ref_pa) || ref_pa <= 50000.0f || ref_pa >= 120000.0f) {
        return 0.0f;
    }
    const float ln_ratio = isa_logf_pos(static_pa / ref_pa);
    const float x = -ISA_PRESS_EXP * ln_ratio;
    if (x >= 0.0f) {
        return ISA_ALT_SCALE_M * isa_one_minus_exp_neg(x);
    }
    const float y = -x;
    return -ISA_ALT_SCALE_M * isa_expf(y) * isa_one_minus_exp_neg(y);
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_isa_qnh_offset_m(float qnh_pa)
{
    return mcu_geo_isa_pressure_to_alt_m(MCU_GEO_ISA_PRESSURE_PA, qnh_pa);
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_air_density_kg_m3(float static_pressure_pa, float static_temp_k)
{
    if (!mcu_geo_isfinite(static_pressure_pa) || !mcu_geo_isfinite(static_temp_k) ||
        static_pressure_pa <= 0.0f || static_temp_k <= 0.0f) {
        return MCU_GEO_ISA_DENSITY_KG_M3;
    }
    return static_pressure_pa / (MCU_GEO_ISA_R_AIR * static_temp_k);
}

/* @implements REQ-ISA-LLR-004 */
float mcu_geo_pow_two_sevenths_m1(float u)
{
    if (!mcu_geo_isfinite(u) || u <= 0.0f) {
        return 0.0f;
    }
    uint32_t doublings = 0U;
    while (u > 0.25f && doublings < 8U) {
        u = u / (mcu_geo_sqrtf(1.0f + u) + 1.0f);
        doublings++;
    }
    const float alpha = 2.0f / 7.0f;
    const float c1 = -5.0f / 14.0f;
    const float c2 = 20.0f / 98.0f;
    const float c3 = -190.0f / 1372.0f;
    const float c4 = 988.0f / 9604.0f;
    const float c5 = -5434.0f / 67228.0f;
    const float c6 = 54340.0f / 823543.0f;
    const float c7 = -638495.0f / 11529602.0f;

    float poly = c7;
    poly = poly * u + c6;
    poly = poly * u + c5;
    poly = poly * u + c4;
    poly = poly * u + c3;
    poly = poly * u + c2;
    poly = poly * u + c1;
    poly = poly * u + 1.0f;

    float y = (alpha * u) * poly;
    while (doublings > 0U) {
        y = y * (2.0f + y);
        doublings--;
    }
    return y;
}

/* @implements REQ-ISA-LLR-005 */
float mcu_geo_airspeed_tas_mps(float diff_pressure_pa, float static_pressure_pa,
                               float static_temp_k)
{
    if (!mcu_geo_isfinite(diff_pressure_pa) || diff_pressure_pa <= 0.0f) {
        return 0.0f;
    }
    if (!mcu_geo_isfinite(static_pressure_pa) || static_pressure_pa < MCU_GEO_ISA_MIN_STATIC_PA ||
        static_pressure_pa > MCU_GEO_ISA_MAX_STATIC_PA) {
        static_pressure_pa = MCU_GEO_ISA_PRESSURE_PA;
    }
    if (!mcu_geo_isfinite(static_temp_k) || static_temp_k < MCU_GEO_ISA_MIN_STATIC_TEMP_K ||
        static_temp_k > MCU_GEO_ISA_MAX_STATIC_TEMP_K) {
        static_temp_k = MCU_GEO_ISA_TEMP_K;
    }
    const float u = diff_pressure_pa / static_pressure_pa;
    const float term = ISA_SAINT_VENANT_K * static_temp_k * mcu_geo_pow_two_sevenths_m1(u);
    return mcu_geo_sqrtf(term);
}

/* @implements REQ-ISA-LLR-005 */
float mcu_geo_airspeed_ias_mps(float diff_pressure_pa)
{
    return mcu_geo_airspeed_tas_mps(diff_pressure_pa, MCU_GEO_ISA_PRESSURE_PA, MCU_GEO_ISA_TEMP_K);
}

/* @implements REQ-ISA-LLR-006 */
float mcu_geo_airspeed_variance_mps2(float airspeed_mps, float diff_pressure_var_pa2,
                                     float static_pressure_pa, float static_pressure_var_pa2,
                                     float static_temp_k, float static_temp_var_k2)
{
    if (!mcu_geo_isfinite(airspeed_mps) || airspeed_mps < 0.0f) {
        airspeed_mps = 0.0f;
    }
    if (!mcu_geo_isfinite(diff_pressure_var_pa2) || diff_pressure_var_pa2 < 0.25f) {
        diff_pressure_var_pa2 = 0.25f;
    }
    if (!mcu_geo_isfinite(static_pressure_pa) || static_pressure_pa < MCU_GEO_ISA_MIN_STATIC_PA) {
        static_pressure_pa = MCU_GEO_ISA_PRESSURE_PA;
    }
    if (!mcu_geo_isfinite(static_temp_k) || static_temp_k < MCU_GEO_ISA_MIN_STATIC_TEMP_K) {
        static_temp_k = MCU_GEO_ISA_TEMP_K;
    }

    const float rho = mcu_geo_air_density_kg_m3(static_pressure_pa, static_temp_k);
    const float sigma_q = mcu_geo_sqrtf(diff_pressure_var_pa2);
    const float denom =
        (rho * airspeed_mps) * (rho * airspeed_mps) + 0.5f * rho * sigma_q;
    float var = diff_pressure_var_pa2 / denom;

    if (mcu_geo_isfinite(static_pressure_var_pa2) && static_pressure_var_pa2 > 0.0f) {
        const float dv_dp = airspeed_mps / (2.0f * static_pressure_pa);
        var += (dv_dp * dv_dp) * static_pressure_var_pa2;
    }
    if (mcu_geo_isfinite(static_temp_var_k2) && static_temp_var_k2 > 0.0f) {
        const float dv_dt = airspeed_mps / (2.0f * static_temp_k);
        var += (dv_dt * dv_dt) * static_temp_var_k2;
    }
    return isa_clamp_variance(var);
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_eas_to_tas_mps(float eas_mps, float air_density_kg_m3)
{
    if (!mcu_geo_isfinite(eas_mps)) {
        return 0.0f;
    }
    if (!mcu_geo_isfinite(air_density_kg_m3) || air_density_kg_m3 <= 0.0f) {
        air_density_kg_m3 = MCU_GEO_ISA_DENSITY_KG_M3;
    }
    return eas_mps * mcu_geo_sqrtf(MCU_GEO_ISA_DENSITY_KG_M3 / air_density_kg_m3);
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_tas_to_eas_mps(float tas_mps, float air_density_kg_m3)
{
    if (!mcu_geo_isfinite(tas_mps)) {
        return 0.0f;
    }
    if (!mcu_geo_isfinite(air_density_kg_m3) || air_density_kg_m3 <= 0.0f) {
        air_density_kg_m3 = MCU_GEO_ISA_DENSITY_KG_M3;
    }
    return tas_mps * mcu_geo_sqrtf(air_density_kg_m3 / MCU_GEO_ISA_DENSITY_KG_M3);
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_speed_of_sound_mps(float static_temp_k)
{
    if (!mcu_geo_isfinite(static_temp_k) || static_temp_k <= 0.0f) {
        static_temp_k = MCU_GEO_ISA_TEMP_K;
    }
    return mcu_geo_sqrtf((MCU_GEO_ISA_GAMMA_AIR * MCU_GEO_ISA_R_AIR) * static_temp_k);
}
