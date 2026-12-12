/*
 * ISA standard atmosphere, barometric altitude / QNH, dry-air density, and compressible
 * subsonic Saint-Venant airspeed evaluators.
 * Pure IEEE-754 float32, zero powf/logf/expf libm calls, zero double promotion, zero heap.
 * ISA-76 model adapted from work copyright (C) 2026 Thiemar Pty Ltd.
 * MIT licence. See LICENSE for permission and warranty terms.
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
    int32_t biased = e + 127;
    return mcu_geo_u32_to_f32(((uint32_t)biased) << 23U);
}

/* Single-precision exp(x) to ~1 ULP without libm or double promotion. */
/* @implements REQ-ISA-LLR-001 */
static float isa_expf(float x)
{
    float res;
    if (x < -87.3f) {
        res = 0.0f;
    } else if (x > 88.7f) {
        res = 3.40282347e+38f;
    } else {
        const float t = x * 1.44269504f; /* log2(e) */
        const float t_rnd = t + ((t >= 0.0f) ? 0.5f : -0.5f);
        const int32_t n = (int32_t)t_rnd;
        const float fn = (float)n;
        const float r = (x - (fn * 0.693145752f)) - (fn * 1.42860677e-6f);
        const float q = 0.5f +
                        (r * ((1.0f / 6.0f) +
                              (r * ((1.0f / 24.0f) +
                                    (r * ((1.0f / 120.0f) +
                                          (r * ((1.0f / 720.0f) + (r * (1.0f / 5040.0f))))))))));
        const float p = 1.0f + (r + ((r * r) * q));
        const int32_t half = n / 2;
        res = (p * isa_pow2_i32(half)) * isa_pow2_i32(n - half);
    }
    return res;
}

/* Single-precision ln(x) for positive normal float32 x via IEEE-754 split + degree-9 atanh. */
/* @implements REQ-ISA-LLR-001 */
static float isa_logf_pos(float x)
{
    uint32_t bits = mcu_geo_f32_to_u32(x);
    uint32_t exp_u = (bits >> 23U) & 0xffU;
    int32_t exp2 = (int32_t)exp_u - 127;
    float mant = mcu_geo_u32_to_f32((bits & 0x007fffffU) | 0x3f800000U);
    if (mant >= 1.41421356f) {
        mant *= 0.5f;
        exp2++;
    }
    const float u = (mant - 1.0f) / (mant + 1.0f);
    const float u2 = u * u;
    const float ln_mant =
        (2.0f * u) *
        (1.0f +
         (u2 * ((1.0f / 3.0f) +
                (u2 * ((1.0f / 5.0f) + (u2 * ((1.0f / 7.0f) + (u2 * (1.0f / 9.0f)))))))));
    const float fexp = (float)exp2;
    return ((fexp * 0.693145752f) + ln_mant) + (fexp * 1.42860677e-6f);
}

/* Cancellation-free 1 - exp(-x) for x >= 0. */
/* @implements REQ-ISA-LLR-001 */
static float isa_one_minus_exp_neg(float x)
{
    float res;
    if (x < 0.35f) {
        res = x *
              (1.0f -
               (x * (0.5f -
                     (x * ((1.0f / 6.0f) -
                           (x * ((1.0f / 24.0f) -
                                 (x * ((1.0f / 120.0f) -
                                       (x * ((1.0f / 720.0f) - (x * (1.0f / 5040.0f)))))))))))));
    } else {
        res = 1.0f - isa_expf(-x);
    }
    return res;
}

/* @implements REQ-ISA-LLR-001 */
static float isa_clamp_variance(float v)
{
    float res;
    if ((!mcu_geo_isfinite(v)) || (v < 1e-4f)) {
        res = 1e-4f;
    } else if (v > 1000.0f) {
        res = 1000.0f;
    } else {
        res = v;
    }
    return res;
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_temperature_k(float alt_m)
{
    float res;
    if (!mcu_geo_isfinite(alt_m)) {
        res = MCU_GEO_ISA_TEMP_K;
    } else if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        res = MCU_GEO_ISA_TEMP_K - (MCU_GEO_ISA_LAPSE_K_PER_M * alt_m);
    } else {
        res = MCU_GEO_ISA_TROPOPAUSE_K;
    }
    return res;
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_pressure_pa(float alt_m)
{
    float res;
    if (!mcu_geo_isfinite(alt_m)) {
        res = MCU_GEO_ISA_PRESSURE_PA;
    } else if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        float theta = 1.0f - (ISA_TEMP_LAPSE_RATIO * alt_m);
        res = MCU_GEO_ISA_PRESSURE_PA * isa_expf(ISA_INV_PRESS_EXP * isa_logf_pos(theta));
    } else {
        res = MCU_GEO_ISA_TROPOPAUSE_PA *
              isa_expf((-(alt_m - MCU_GEO_ISA_TROPOPAUSE_M)) / ISA_STRAT_SCALE_H_M);
    }
    return res;
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_density_ratio(float alt_m)
{
    float res;
    if (!mcu_geo_isfinite(alt_m)) {
        res = 1.0f;
    } else if (alt_m <= MCU_GEO_ISA_TROPOPAUSE_M) {
        float theta = 1.0f - (ISA_TEMP_LAPSE_RATIO * alt_m);
        res = isa_expf(ISA_DENS_EXP * isa_logf_pos(theta));
    } else {
        res = ISA_TROP_SIGMA *
              isa_expf((-(alt_m - MCU_GEO_ISA_TROPOPAUSE_M)) / ISA_STRAT_SCALE_H_M);
    }
    return res;
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_isa_pressure_to_alt_m(float static_pa, float ref_pa)
{
    float res;
    if ((!mcu_geo_isfinite(static_pa)) || (static_pa <= 5000.0f) || (static_pa >= 150000.0f)) {
        res = 0.0f;
    } else if ((!mcu_geo_isfinite(ref_pa)) || (ref_pa <= 50000.0f) || (ref_pa >= 120000.0f)) {
        res = 0.0f;
    } else {
        const float ln_ratio = isa_logf_pos(static_pa / ref_pa);
        const float x = (-ISA_PRESS_EXP) * ln_ratio;
        if (x >= 0.0f) {
            res = ISA_ALT_SCALE_M * isa_one_minus_exp_neg(x);
        } else {
            const float y = -x;
            res = (-ISA_ALT_SCALE_M) * isa_expf(y) * isa_one_minus_exp_neg(y);
        }
    }
    return res;
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_isa_qnh_offset_m(float qnh_pa)
{
    return mcu_geo_isa_pressure_to_alt_m(MCU_GEO_ISA_PRESSURE_PA, qnh_pa);
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_air_density_kg_m3(float static_pressure_pa, float static_temp_k)
{
    float res;
    if ((!mcu_geo_isfinite(static_pressure_pa)) || (!mcu_geo_isfinite(static_temp_k)) ||
        (static_pressure_pa <= 0.0f) || (static_temp_k <= 0.0f)) {
        res = MCU_GEO_ISA_DENSITY_KG_M3;
    } else {
        res = static_pressure_pa / (MCU_GEO_ISA_R_AIR * static_temp_k);
    }
    return res;
}

/* @implements REQ-ISA-LLR-004 */
float mcu_geo_pow_two_sevenths_m1(float u)
{
    float res;
    if ((!mcu_geo_isfinite(u)) || (u <= 0.0f)) {
        res = 0.0f;
    } else {
        float cur = u;
        uint32_t doublings = 0U;
        for (uint32_t step = 0U; step < 8U; ++step) {
            if (cur <= 0.25f) {
                break;
            }
            cur = cur / (mcu_geo_sqrtf(1.0f + cur) + 1.0f);
            doublings += 1U;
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
        poly = (poly * cur) + c6;
        poly = (poly * cur) + c5;
        poly = (poly * cur) + c4;
        poly = (poly * cur) + c3;
        poly = (poly * cur) + c2;
        poly = (poly * cur) + c1;
        poly = (poly * cur) + 1.0f;

        float y = (alpha * cur) * poly;
        while (doublings > 0U) {
            y = y * (2.0f + y);
            doublings--;
        }
        res = y;
    }
    return res;
}

/* @implements REQ-ISA-LLR-005 */
float mcu_geo_airspeed_tas_mps(float diff_pressure_pa, float static_pressure_pa,
                               float static_temp_k)
{
    float res;
    if ((!mcu_geo_isfinite(diff_pressure_pa)) || (diff_pressure_pa <= 0.0f)) {
        res = 0.0f;
    } else {
        float ps = static_pressure_pa;
        if ((!mcu_geo_isfinite(ps)) || (ps < MCU_GEO_ISA_MIN_STATIC_PA) ||
            (ps > MCU_GEO_ISA_MAX_STATIC_PA)) {
            ps = MCU_GEO_ISA_PRESSURE_PA;
        }
        float tk = static_temp_k;
        if ((!mcu_geo_isfinite(tk)) || (tk < MCU_GEO_ISA_MIN_STATIC_TEMP_K) ||
            (tk > MCU_GEO_ISA_MAX_STATIC_TEMP_K)) {
            tk = MCU_GEO_ISA_TEMP_K;
        }
        const float u = diff_pressure_pa / ps;
        const float term = ISA_SAINT_VENANT_K * tk * mcu_geo_pow_two_sevenths_m1(u);
        res = mcu_geo_sqrtf(term);
    }
    return res;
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
    float v_mps = airspeed_mps;
    if ((!mcu_geo_isfinite(v_mps)) || (v_mps < 0.0f)) {
        v_mps = 0.0f;
    }
    float dq_var = diff_pressure_var_pa2;
    if ((!mcu_geo_isfinite(dq_var)) || (dq_var < 0.25f)) {
        dq_var = 0.25f;
    }
    float ps = static_pressure_pa;
    if ((!mcu_geo_isfinite(ps)) || (ps < MCU_GEO_ISA_MIN_STATIC_PA)) {
        ps = MCU_GEO_ISA_PRESSURE_PA;
    }
    float tk = static_temp_k;
    if ((!mcu_geo_isfinite(tk)) || (tk < MCU_GEO_ISA_MIN_STATIC_TEMP_K)) {
        tk = MCU_GEO_ISA_TEMP_K;
    }

    const float rho = mcu_geo_air_density_kg_m3(ps, tk);
    const float sigma_q = mcu_geo_sqrtf(dq_var);
    const float denom = ((rho * v_mps) * (rho * v_mps)) + (0.5f * rho * sigma_q);
    float var = dq_var / denom;

    if (mcu_geo_isfinite(static_pressure_var_pa2) && (static_pressure_var_pa2 > 0.0f)) {
        const float dv_dp = v_mps / (2.0f * ps);
        var += (dv_dp * dv_dp) * static_pressure_var_pa2;
    }
    if (mcu_geo_isfinite(static_temp_var_k2) && (static_temp_var_k2 > 0.0f)) {
        const float dv_dt = v_mps / (2.0f * tk);
        var += (dv_dt * dv_dt) * static_temp_var_k2;
    }
    return isa_clamp_variance(var);
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_eas_to_tas_mps(float eas_mps, float air_density_kg_m3)
{
    float res;
    if (!mcu_geo_isfinite(eas_mps)) {
        res = 0.0f;
    } else {
        float rho = air_density_kg_m3;
        if ((!mcu_geo_isfinite(rho)) || (rho <= 0.0f)) {
            rho = MCU_GEO_ISA_DENSITY_KG_M3;
        }
        res = eas_mps * mcu_geo_sqrtf(MCU_GEO_ISA_DENSITY_KG_M3 / rho);
    }
    return res;
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_tas_to_eas_mps(float tas_mps, float air_density_kg_m3)
{
    float res;
    if (!mcu_geo_isfinite(tas_mps)) {
        res = 0.0f;
    } else {
        float rho = air_density_kg_m3;
        if ((!mcu_geo_isfinite(rho)) || (rho <= 0.0f)) {
            rho = MCU_GEO_ISA_DENSITY_KG_M3;
        }
        res = tas_mps * mcu_geo_sqrtf(rho / MCU_GEO_ISA_DENSITY_KG_M3);
    }
    return res;
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_speed_of_sound_mps(float static_temp_k)
{
    float tk = static_temp_k;
    if ((!mcu_geo_isfinite(tk)) || (tk <= 0.0f)) {
        tk = MCU_GEO_ISA_TEMP_K;
    }
    return mcu_geo_sqrtf((MCU_GEO_ISA_GAMMA_AIR * MCU_GEO_ISA_R_AIR) * tk);
}

/* Three-layer profile in geopotential metres. These constants retain the
 * rounded standard-day base pressures and exponents of the 1976 model. */
#define ISA76_L0    (-MCU_GEO_ISA_LAPSE_K_PER_M)
#define ISA76_L2    0.001f
#define ISA76_EXP0  5.2558797f    /* -g0/(R L0) */
#define ISA76_EXP2  (-34.163219f) /* -g0/(R L2) */
#define ISA76_K1    (-1.5768852e-4f)
#define ISA76_H11   MCU_GEO_ISA_TROPOPAUSE_M
#define ISA76_H20   MCU_GEO_ISA76_STRAT_M
#define ISA76_R     MCU_GEO_ISA76_EARTH_R_M

/* @implements REQ-ISA-LLR-008 */
static float isa76_min(float a, float b)
{
    return (a < b) ? a : b;
}

/* @implements REQ-ISA-LLR-008 */
static float isa76_max(float a, float b)
{
    return (a > b) ? a : b;
}

/* @implements REQ-ISA-LLR-008 */
static float isa76_sanitise(float x, float lo, float hi)
{
    const float v = mcu_geo_isfinite(x) ? x : 0.0f;
    return isa76_min(hi, isa76_max(lo, v));
}

/* @implements REQ-ISA-LLR-008 */
static float isa76_geopotential(float h)
{
    return (h * ISA76_R) / (ISA76_R + h);
}

/* @implements REQ-ISA-LLR-008 */
static float isa76_isothermal_k(float dt)
{
    return (dt == 0.0f) ? ISA76_K1 :
           ((-MCU_GEO_STD_GRAVITY_MPS2) / (MCU_GEO_ISA_R_AIR * (MCU_GEO_ISA_TROPOPAUSE_K + dt)));
}

/* @implements REQ-ISA-LLR-008 */
void mcu_geo_isa76_at(float geometric_alt_m, const mcu_geo_isa_offsets_t *offsets,
                      mcu_geo_isa_state_t *out)
{
    const float h = isa76_sanitise(geometric_alt_m, MCU_GEO_ISA76_MIN_ALT_M, MCU_GEO_ISA76_MAX_ALT_M);
    const float gp = isa76_geopotential(h);
    float dt = 0.0f;
    float p0 = MCU_GEO_ISA_PRESSURE_PA;
    if (offsets != NULL) {
        dt = isa76_sanitise(offsets->temperature_offset_k, -50.0f, 50.0f);
        p0 += isa76_sanitise(offsets->pressure_offset_pa, 50000.0f - MCU_GEO_ISA_PRESSURE_PA,
                             120000.0f - MCU_GEO_ISA_PRESSURE_PA);
    }
    const float t0 = MCU_GEO_ISA_TEMP_K + dt;
    const float t11 = MCU_GEO_ISA_TROPOPAUSE_K + dt;
    const float scale = p0 * (1.0f / MCU_GEO_ISA_PRESSURE_PA);
    float t;
    float p;
    if (gp <= ISA76_H11) {
        t = t0 + (ISA76_L0 * gp);
        const float theta = (dt == 0.0f) ? (t * (1.0f / MCU_GEO_ISA_TEMP_K)) : (t / t0);
        p = p0 * isa_expf(ISA76_EXP0 * isa_logf_pos(theta));
    } else {
        const float k1 = isa76_isothermal_k(dt);
        const float p11 = (dt == 0.0f) ? (MCU_GEO_ISA76_TROP_PA * scale) :
                          (p0 * isa_expf(ISA76_EXP0 * isa_logf_pos(t11 / t0)));
        if (gp <= ISA76_H20) {
            t = t11;
            p = p11 * isa_expf(k1 * (gp - ISA76_H11));
        } else {
            const float p20 = (dt == 0.0f) ? (MCU_GEO_ISA76_STRAT_PA * scale) :
                              (p11 * isa_expf(k1 * (ISA76_H20 - ISA76_H11)));
            t = t11 + (ISA76_L2 * (gp - ISA76_H20));
            const float theta = (dt == 0.0f) ? (t * (1.0f / MCU_GEO_ISA_TROPOPAUSE_K)) : (t / t11);
            p = p20 * isa_expf(ISA76_EXP2 * isa_logf_pos(theta));
        }
    }
    out->temperature_k = t;
    out->pressure_pa = p;
    out->density_kg_m3 = p / (MCU_GEO_ISA_R_AIR * t);
    out->speed_of_sound_mps = mcu_geo_sqrtf(MCU_GEO_ISA76_GAMMA_R * t);
}

/* @implements REQ-ISA-LLR-009 */
void mcu_geo_isa76_bounds(float alt_lo_m, float alt_hi_m, const mcu_geo_isa_offsets_t *offsets,
                          mcu_geo_isa_state_t *minimum, mcu_geo_isa_state_t *maximum)
{
    const float a = isa76_sanitise(alt_lo_m, MCU_GEO_ISA76_MIN_ALT_M, MCU_GEO_ISA76_MAX_ALT_M);
    const float b = isa76_sanitise(alt_hi_m, MCU_GEO_ISA76_MIN_ALT_M, MCU_GEO_ISA76_MAX_ALT_M);
    mcu_geo_isa_state_t low;
    mcu_geo_isa_state_t high;
    mcu_geo_isa76_at(isa76_min(a, b), offsets, &low);
    mcu_geo_isa76_at(isa76_max(a, b), offsets, &high);

    /* T and sound speed reach an interior minimum only when both transitions
     * are crossed. Pressure and density decrease throughout all three layers.
     * Widen for float32 geopotential rounding, log/exp and rounded layer bases,
     * including very short intervals where adjacent samples can reverse. */
    float t = isa76_min(low.temperature_k, high.temperature_k);
    float sound = isa76_min(low.speed_of_sound_mps, high.speed_of_sound_mps);
    if ((isa76_geopotential(isa76_min(a, b)) < ISA76_H11) &&
        (isa76_geopotential(isa76_max(a, b)) > ISA76_H20)) {
        const float dt = (offsets == NULL) ? 0.0f :
                         isa76_sanitise(offsets->temperature_offset_k, -50.0f, 50.0f);
        t = MCU_GEO_ISA_TROPOPAUSE_K + dt;
        sound = mcu_geo_sqrtf(MCU_GEO_ISA76_GAMMA_R * t);
    }
    minimum->temperature_k = t * (1.0f - 2e-6f);
    maximum->temperature_k = isa76_max(low.temperature_k, high.temperature_k) * (1.0f + 2e-6f);
    minimum->speed_of_sound_mps = sound * (1.0f - 2e-6f);
    maximum->speed_of_sound_mps = isa76_max(low.speed_of_sound_mps, high.speed_of_sound_mps) *
                                  (1.0f + 2e-6f);
    minimum->pressure_pa = high.pressure_pa * (1.0f - 2e-5f);
    maximum->pressure_pa = low.pressure_pa * (1.0f + 2e-5f);
    minimum->density_kg_m3 = high.density_kg_m3 * (1.0f - 2e-5f);
    maximum->density_kg_m3 = low.density_kg_m3 * (1.0f + 2e-5f);
}

/* @implements REQ-ISA-LLR-010 */
void mcu_geo_isa76_density_gradient(float geometric_alt_m, float temperature_offset_k,
                                    float *dln_rho_dh, float *d2ln_rho_dh2)
{
    float k = 0.0f;
    float kh = 0.0f;
    if (mcu_geo_isfinite(geometric_alt_m) && (geometric_alt_m >= MCU_GEO_ISA76_MIN_ALT_M) &&
        (geometric_alt_m <= MCU_GEO_ISA76_MAX_ALT_M)) {
        const float dt = isa76_sanitise(temperature_offset_k, -50.0f, 50.0f);
        const float gp = isa76_geopotential(geometric_alt_m);
        const float denom = ISA76_R + geometric_alt_m;
        const float ratio = ISA76_R / denom;
        const float scale = ratio * ratio;
        float g;
        float dg;
        if (gp <= ISA76_H11) {
            const float t = (MCU_GEO_ISA_TEMP_K + dt) + (ISA76_L0 * gp);
            g = ((ISA76_EXP0 - 1.0f) * ISA76_L0) / t;
            dg = (-(g * g)) / (ISA76_EXP0 - 1.0f);
        } else if (gp <= ISA76_H20) {
            g = isa76_isothermal_k(dt);
            dg = 0.0f;
        } else {
            const float t = (MCU_GEO_ISA_TROPOPAUSE_K + dt) + (ISA76_L2 * (gp - ISA76_H20));
            g = ((ISA76_EXP2 - 1.0f) * ISA76_L2) / t;
            dg = (-(g * g)) / (ISA76_EXP2 - 1.0f);
        }
        /* dH/dh = scale, d²H/dh² = -2 scale / (R + h). */
        k = g * scale;
        kh = (dg * (scale * scale)) - ((2.0f * k) / denom);
    }
    *dln_rho_dh = k;
    *d2ln_rho_dh2 = kh;
}

/* @implements REQ-ISA-LLR-011 */
void mcu_geo_isa76_gradient_bounds(float alt_lo_m, float alt_hi_m, float temperature_offset_k,
                                   float *minimum, float *maximum)
{
    float a = MCU_GEO_ISA76_MIN_ALT_M - 1.0f;
    float b = MCU_GEO_ISA76_MAX_ALT_M + 1.0f;
    if (mcu_geo_isfinite(alt_lo_m) && mcu_geo_isfinite(alt_hi_m)) {
        a = isa76_min(alt_lo_m, alt_hi_m);
        b = isa76_max(alt_lo_m, alt_hi_m);
    }

    float lo = 0.0f;
    float hi = 0.0f;
    if ((b >= MCU_GEO_ISA76_MIN_ALT_M) && (a <= MCU_GEO_ISA76_MAX_ALT_M)) {
        const float h0 = isa76_max(a, MCU_GEO_ISA76_MIN_ALT_M);
        const float h1 = isa76_min(b, MCU_GEO_ISA76_MAX_ALT_M);
        const float dt = isa76_sanitise(temperature_offset_k, -50.0f, 50.0f);
        float first;
        float last;
        float unused;
        mcu_geo_isa76_density_gradient(h0, dt, &first, &unused);
        mcu_geo_isa76_density_gradient(h1, dt, &last, &unused);
        lo = isa76_min(first, last);
        hi = isa76_max(first, last);

        /* Within a layer the gradient decreases below 11 km and increases
         * above it. Include both one-sided limits at each jump. The 1 cm
         * guard covers float32 height conversion near the transitions. */
        const float gp0 = isa76_geopotential(h0);
        const float gp1 = isa76_geopotential(h1);
        const float t11 = MCU_GEO_ISA_TROPOPAUSE_K + dt;
        if ((gp0 <= (ISA76_H11 + 0.01f)) && (gp1 >= (ISA76_H11 - 0.01f))) {
            const float r = 1.0f - (ISA76_H11 / ISA76_R);
            const float g = ((ISA76_EXP0 - 1.0f) * ISA76_L0) / t11;
            lo = isa76_min(lo, isa76_isothermal_k(dt) * (r * r));
            hi = isa76_max(hi, g * (r * r));
        }
        if ((gp0 <= (ISA76_H20 + 0.01f)) && (gp1 >= (ISA76_H20 - 0.01f))) {
            const float r = 1.0f - (ISA76_H20 / ISA76_R);
            const float g = ((ISA76_EXP2 - 1.0f) * ISA76_L2) / t11;
            lo = isa76_min(lo, g * (r * r));
            hi = isa76_max(hi, isa76_isothermal_k(dt) * (r * r));
        }
        lo *= 1.0f + 1e-5f;
        hi *= 1.0f - 1e-5f;
        if ((a < MCU_GEO_ISA76_MIN_ALT_M) || (b > MCU_GEO_ISA76_MAX_ALT_M)) {
            hi = 0.0f;
        }
    }
    *minimum = lo;
    *maximum = hi;
}
