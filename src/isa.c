/*
 * ISA standard atmosphere, barometric altitude / QNH, dry-air density, and compressible
 * subsonic Saint-Venant airspeed evaluators.
 * Pure IEEE-754 float32, zero powf/logf/expf libm calls, zero double promotion, zero heap.
 * ISA-76 model adapted from work copyright (C) 2026 Thiemar Pty Ltd.
 * MIT licence. See LICENSE for permission and warranty terms.
 */
#include "mcu_geo_internal.h"

/* Both profiles use g0 = 9.80665 m/s^2 and R = MCU_GEO_ISA_R_AIR throughout and join the layers in
 * ln(p), so pressure has no steps and agrees with the density and the density gradient. */
#define ISA_HYDRO_K_PER_M     0.0341632188f  /* g0 / R */
#define ISA_TROPO_EXP         5.25587981f    /* g0 / (R * 0.0065) */
#define ISA_UPPER_EXP         34.1632188f    /* g0 / (R * 0.001) */
#define ISA_UPPER_K_PER_M     0.001f         /* lapse rate above 20 km, three-layer model only */
#define ISA_STD_LN_TROPOPAUSE (-1.49896657f) /* ln(p / p0) at 11 km on the standard day */
#define ISA_ALT_EXP           0.190263103f   /* R * 0.0065 / g0 */
#define ISA_ALT_SCALE_M       44330.7692f    /* 288.15 / 0.0065 */
#define ISA_SAINT_VENANT_K    2009.3701f     /* 2 * gamma / (gamma - 1) * R */

/* The two-layer model limits altitude so that every result is finite and above zero. */
#define ISA_MIN_ALT_M (-1.0e10f)
#define ISA_MAX_ALT_M 5.0e5f

/* @implements REQ-ISA-LLR-001 */
static float isa_min(float a, float b)
{
    return (a < b) ? a : b;
}

/* @implements REQ-ISA-LLR-001 */
static float isa_max(float a, float b)
{
    return (a > b) ? a : b;
}

/* Clamp x to [lo, hi]; NaN and infinities count as 0. */
/* @implements REQ-ISA-LLR-001 */
static float isa_sanitise(float x, float lo, float hi)
{
    const float v = mcu_geo_isfinite(x) ? x : 0.0f;
    return isa_min(hi, isa_max(lo, v));
}

/* The bits of a positive float sort like its value, and those of zero, subnormal, negative,
 * infinite and NaN inputs fall outside the ranges below, so one comparison checks everything. */
/* @implements REQ-ISA-LLR-001 */
static inline bool isa_is_positive(float x)
{
    return (mcu_geo_f32_to_u32(x) - 0x00800000U) < 0x7f000000U;
}

/* lo <= x <= hi, for positive lo */
/* @implements REQ-ISA-LLR-001 */
static inline bool isa_within(float x, float lo, float hi)
{
    const uint32_t base = mcu_geo_f32_to_u32(lo);
    return (mcu_geo_f32_to_u32(x) - base) <= (mcu_geo_f32_to_u32(hi) - base);
}

/* lo < x < hi, for positive lo */
/* @implements REQ-ISA-LLR-001 */
static inline bool isa_between(float x, float lo, float hi)
{
    const uint32_t base = mcu_geo_f32_to_u32(lo) + 1U;
    return (mcu_geo_f32_to_u32(x) - base) < (mcu_geo_f32_to_u32(hi) - base);
}

/* ln(a / b) for positive normal a and b.  The caller passes diff = a - b, which it knows more
 * precisely than the rounded a and b show.  Takes a power of two out of a so that m / b lies in
 * [2/3, 3/2], then evaluates 2 * atanh((m - b) / (m + b)) with a minimax polynomial (truncation
 * error 2e-9). */
/* @implements REQ-ISA-LLR-001 */
static float isa_ln_ratio(float diff, float a, float b)
{
    const uint32_t ua = mcu_geo_f32_to_u32(a);
    const uint32_t gap = (ua - mcu_geo_f32_to_u32(b)) + 0x00400000U;
    const uint32_t k = gap & 0xff800000U; /* power of two, in units of 2^-23 */
    const float m = mcu_geo_u32_to_f32(ua - k);
    const float s = ((k == 0U) ? diff : (m - b)) / (m + b);
    const float z = s * s;
    const float tail = z * (0.666669488f + (z * (0.399573892f + (z * 0.303699493f))));
    return ((float)(int32_t)k * 8.26295829e-8f) + ((s + s) + (s * tail)); /* ln(2) / 2^23 */
}

/* e^w - c for |w| < 87 and c = 0 or 1; c = 1 keeps full relative precision near w = 0.  Splits w
 * into n * ln(2) + r and evaluates e^r - 1 with a minimax polynomial (truncation error 1.1e-8). */
/* @implements REQ-ISA-LLR-001 */
static float isa_exp_minus(float w, float c)
{
    const float biased = (w * 1.44269504f) + 128.5f; /* > 0, so truncation rounds to nearest */
    const int32_t i = (int32_t)biased;
    const int32_t n = i - 128;
    const float r = w - ((float)n * 0.693147182f);
    const float p = r + ((r * r) *
                         (0.5f + (r * (0.166665211f +
                                       (r * (0.041668389f +
                                             (r * (0.00836871564f + (r * 0.00138146023f)))))))));
    const float scale = mcu_geo_u32_to_f32(((uint32_t)i - 1U) << 23U); /* 2^n */
    return (scale * p) + (scale - c);
}

/* Pressure relative to sea level, and temperature, at geopotential height gp for a temperature
 * offset dt.  The layer that warms by 0.001 K/m starts at upper_m. */
/* @implements REQ-ISA-LLR-002, REQ-ISA-LLR-008 */
static float isa_column(float gp, float dt, float upper_m, float *temperature_k)
{
    const float t0 = MCU_GEO_ISA_TEMP_K + dt;
    const float drop = (-MCU_GEO_ISA_LAPSE_K_PER_M) * isa_min(gp, MCU_GEO_ISA_TROPOPAUSE_M);
    float t = t0 + drop;
    float w;
    if ((gp > MCU_GEO_ISA_TROPOPAUSE_M) && (dt == 0.0f)) {
        w = ISA_STD_LN_TROPOPAUSE;
    } else {
        w = ISA_TROPO_EXP * isa_ln_ratio(drop, t, t0);
    }
    if (gp > MCU_GEO_ISA_TROPOPAUSE_M) {
        w -= (ISA_HYDRO_K_PER_M * (isa_min(gp, upper_m) - MCU_GEO_ISA_TROPOPAUSE_M)) / t;
        if (gp > upper_m) {
            const float t11 = t;
            const float rise = ISA_UPPER_K_PER_M * (gp - upper_m);
            t = t11 + rise;
            w -= ISA_UPPER_EXP * isa_ln_ratio(rise, t, t11);
        }
    }
    *temperature_k = t;
    return isa_exp_minus(w, 0.0f);
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_temperature_k(float alt_m)
{
    const float gp = isa_sanitise(alt_m, ISA_MIN_ALT_M, MCU_GEO_ISA_TROPOPAUSE_M);
    return MCU_GEO_ISA_TEMP_K - (MCU_GEO_ISA_LAPSE_K_PER_M * gp);
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_pressure_pa(float alt_m)
{
    float t;
    const float gp = isa_sanitise(alt_m, ISA_MIN_ALT_M, ISA_MAX_ALT_M);
    return MCU_GEO_ISA_PRESSURE_PA * isa_column(gp, 0.0f, ISA_MAX_ALT_M, &t);
}

/* @implements REQ-ISA-LLR-002 */
float mcu_geo_isa_density_ratio(float alt_m)
{
    float t;
    const float gp = isa_sanitise(alt_m, ISA_MIN_ALT_M, ISA_MAX_ALT_M);
    const float delta = isa_column(gp, 0.0f, ISA_MAX_ALT_M, &t);
    return (delta * MCU_GEO_ISA_TEMP_K) / t;
}

/* @implements REQ-ISA-LLR-003 */
float mcu_geo_isa_pressure_to_alt_m(float static_pa, float ref_pa)
{
    float res = 0.0f;
    if (isa_between(static_pa, 5000.0f, 150000.0f) && isa_between(ref_pa, 50000.0f, 120000.0f)) {
        const float w = ISA_ALT_EXP * isa_ln_ratio(static_pa - ref_pa, static_pa, ref_pa);
        res = 0.0f - (ISA_ALT_SCALE_M * isa_exp_minus(w, 1.0f));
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
    float res = MCU_GEO_ISA_DENSITY_KG_M3;
    if (isa_is_positive(static_pressure_pa) && isa_is_positive(static_temp_k)) {
        res = static_pressure_pa / (MCU_GEO_ISA_R_AIR * static_temp_k);
    }
    return res;
}

/* (1 + num / den)^(2/7) - 1 for positive normal num and den, with a single division */
/* @implements REQ-ISA-LLR-004 */
static float isa_pow_two_sevenths_m1(float num, float den)
{
    return isa_exp_minus((2.0f / 7.0f) * isa_ln_ratio(num, den + num, den), 1.0f);
}

/* @implements REQ-ISA-LLR-004 */
float mcu_geo_pow_two_sevenths_m1(float u)
{
    return isa_is_positive(u) ? isa_pow_two_sevenths_m1(u, 1.0f) : 0.0f;
}

/* @implements REQ-ISA-LLR-005 */
static float isa_static_pa(float pa)
{
    return isa_within(pa, MCU_GEO_ISA_MIN_STATIC_PA, MCU_GEO_ISA_MAX_STATIC_PA) ?
               pa : MCU_GEO_ISA_PRESSURE_PA;
}

/* @implements REQ-ISA-LLR-005 */
static float isa_static_temp_k(float temp_k)
{
    return isa_within(temp_k, MCU_GEO_ISA_MIN_STATIC_TEMP_K, MCU_GEO_ISA_MAX_STATIC_TEMP_K) ?
               temp_k : MCU_GEO_ISA_TEMP_K;
}

/* @implements REQ-ISA-LLR-005 */
float mcu_geo_airspeed_tas_mps(float diff_pressure_pa, float static_pressure_pa,
                               float static_temp_k)
{
    float res = 0.0f;
    if (isa_is_positive(diff_pressure_pa)) {
        const float kt = ISA_SAINT_VENANT_K * isa_static_temp_k(static_temp_k);
        const float ps = isa_static_pa(static_pressure_pa);
        res = mcu_geo_sqrtf_pos(kt * isa_pow_two_sevenths_m1(diff_pressure_pa, ps));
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
    const float v_mps = isa_is_positive(airspeed_mps) ? airspeed_mps : 0.0f;
    const float dq_var = isa_max(0.25f, diff_pressure_var_pa2);
    const float ps = isa_static_pa(static_pressure_pa);
    const float tk = isa_static_temp_k(static_temp_k);
    const float rho = mcu_geo_air_density_kg_m3(ps, tk);
    const float rho_v = rho * v_mps;
    const float half_v = 0.5f * v_mps;

    /* The second term keeps the denominator away from zero at zero airspeed. */
    float var = dq_var / ((rho_v * rho_v) + ((0.5f * rho) * mcu_geo_sqrtf_pos(dq_var)));
    if (isa_is_positive(static_pressure_var_pa2)) {
        const float dv_dp = half_v / ps;
        var += (dv_dp * dv_dp) * static_pressure_var_pa2;
    }
    if (isa_is_positive(static_temp_var_k2)) {
        const float dv_dt = half_v / tk;
        var += (dv_dt * dv_dt) * static_temp_var_k2;
    }
    /* An invalid pressure variance must not look like a precise measurement. */
    const float limited = isa_min(1000.0f, isa_max(1e-4f, var));
    return mcu_geo_isfinite(diff_pressure_var_pa2) ? limited : 1000.0f;
}

/* speed * sqrt(num / den) for positive num and den, or 0 for a non-finite speed */
/* @implements REQ-ISA-LLR-007 */
static float isa_scale_speed(float speed_mps, float num, float den)
{
    return mcu_geo_isfinite(speed_mps) ? (speed_mps * mcu_geo_sqrtf_pos(num / den)) : 0.0f;
}

/* @implements REQ-ISA-LLR-007 */
static float isa_density_or_sea_level(float rho)
{
    return isa_is_positive(rho) ? rho : MCU_GEO_ISA_DENSITY_KG_M3;
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_eas_to_tas_mps(float eas_mps, float air_density_kg_m3)
{
    return isa_scale_speed(eas_mps, MCU_GEO_ISA_DENSITY_KG_M3,
                           isa_density_or_sea_level(air_density_kg_m3));
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_tas_to_eas_mps(float tas_mps, float air_density_kg_m3)
{
    return isa_scale_speed(tas_mps, isa_density_or_sea_level(air_density_kg_m3),
                           MCU_GEO_ISA_DENSITY_KG_M3);
}

/* @implements REQ-ISA-LLR-007 */
float mcu_geo_speed_of_sound_mps(float static_temp_k)
{
    const float tk = isa_is_positive(static_temp_k) ? static_temp_k : MCU_GEO_ISA_TEMP_K;
    return mcu_geo_sqrtf_pos(MCU_GEO_ISA76_GAMMA_R * tk);
}

/* ---- Three-layer profile at geometric altitude ------------------------------------------- */

/* Interval margins: more than twice the largest float32 error of each component. */
#define ISA76_T_MARGIN 2e-6f /* temperature and sound speed */
#define ISA76_P_MARGIN 5e-6f /* pressure and density */
#define ISA76_K_MARGIN 1e-5f

/* Geometric altitudes about 2 cm below and above the 11 km and 20 km layer changes, which float32
 * rounding of the geopotential height can move by a few millimetres. */
#define ISA76_H11_LO_M 11019.05f
#define ISA76_H11_HI_M 11019.09f
#define ISA76_H20_LO_M 20063.10f
#define ISA76_H20_HI_M 20063.15f

/* -(g0 / R + L) * dH/dh just below and above each layer change, for geopotential height H and
 * lapse rate L.  Over the temperature there, they are the one-sided limits of the gradient. */
#define ISA76_K11_BELOW (-0.0275675626f)
#define ISA76_K11_ABOVE (-0.0340450863f)
#define ISA76_K20_BELOW (-0.0339485846f)
#define ISA76_K20_ABOVE (-0.0349423020f)

/* @implements REQ-ISA-LLR-008 */
static float isa76_clamp_alt(float alt_m)
{
    return isa_sanitise(alt_m, MCU_GEO_ISA76_MIN_ALT_M, MCU_GEO_ISA76_MAX_ALT_M);
}

/* @implements REQ-ISA-LLR-008, REQ-ISA-LLR-010 */
static float isa76_clamp_dt(float temperature_offset_k)
{
    return isa_sanitise(temperature_offset_k, -50.0f, 50.0f);
}

/* Temperature offset and sea-level pressure of the day; NULL is the standard day. */
/* @implements REQ-ISA-LLR-008 */
static float isa76_day(const mcu_geo_isa_offsets_t *offsets, float *p0)
{
    float dt = 0.0f;
    float dp = 0.0f;
    if (offsets != NULL) {
        dt = isa_sanitise(offsets->temperature_offset_k, -50.0f, 50.0f);
        dp = isa_sanitise(offsets->pressure_offset_pa, 50000.0f - MCU_GEO_ISA_PRESSURE_PA,
                          120000.0f - MCU_GEO_ISA_PRESSURE_PA);
    }
    *p0 = MCU_GEO_ISA_PRESSURE_PA + dp;
    return dt;
}

/* @implements REQ-ISA-LLR-008 */
static void isa76_state(float h, float dt, float p0, mcu_geo_isa_state_t *out)
{
    const float gp = h * (MCU_GEO_ISA76_EARTH_R_M / (MCU_GEO_ISA76_EARTH_R_M + h));
    float t;
    const float p = p0 * isa_column(gp, dt, MCU_GEO_ISA76_STRAT_M, &t);
    out->temperature_k = t;
    out->pressure_pa = p;
    out->density_kg_m3 = p / (MCU_GEO_ISA_R_AIR * t);
    out->speed_of_sound_mps = mcu_geo_sqrtf_pos(MCU_GEO_ISA76_GAMMA_R * t);
}

/* @implements REQ-ISA-LLR-008 */
void mcu_geo_isa76_at(float geometric_alt_m, const mcu_geo_isa_offsets_t *offsets,
                      mcu_geo_isa_state_t *out)
{
    float p0;
    const float dt = isa76_day(offsets, &p0);
    isa76_state(isa76_clamp_alt(geometric_alt_m), dt, p0, out);
}

/* Scale one end of the state interval by its margins, with t the extreme temperature. */
/* @implements REQ-ISA-LLR-009 */
static void isa76_widen(mcu_geo_isa_state_t *s, float t, float t_factor, float p_factor)
{
    s->temperature_k = t * t_factor;
    s->pressure_pa *= p_factor;
    s->density_kg_m3 *= p_factor;
    s->speed_of_sound_mps = mcu_geo_sqrtf_pos(MCU_GEO_ISA76_GAMMA_R * t) * t_factor;
}

/* @implements REQ-ISA-LLR-009 */
void mcu_geo_isa76_bounds(float alt_lo_m, float alt_hi_m, const mcu_geo_isa_offsets_t *offsets,
                          mcu_geo_isa_state_t *minimum, mcu_geo_isa_state_t *maximum)
{
    const float a = isa76_clamp_alt(alt_lo_m);
    const float b = isa76_clamp_alt(alt_hi_m);
    const float h0 = isa_min(a, b);
    const float h1 = isa_max(a, b);
    float p0;
    const float dt = isa76_day(offsets, &p0);

    /* Pressure and density fall with altitude throughout.  Temperature falls to the isothermal
     * layer and rises above it, so an interval on both sides of 15 km has its minimum there. */
    isa76_state(h0, dt, p0, maximum);
    isa76_state(h1, dt, p0, minimum);
    const float t0 = maximum->temperature_k;
    const float t1 = minimum->temperature_k;
    const float coldest = ((h0 < 15000.0f) && (h1 > 15000.0f)) ?
                              (MCU_GEO_ISA_TROPOPAUSE_K + dt) : isa_min(t0, t1);
    isa76_widen(minimum, coldest, 1.0f - ISA76_T_MARGIN, 1.0f - ISA76_P_MARGIN);
    isa76_widen(maximum, isa_max(t0, t1), 1.0f + ISA76_T_MARGIN, 1.0f + ISA76_P_MARGIN);
}

/* First and second derivative of ln(density) at an altitude inside the domain, for the
 * temperature t11 of the isothermal layer.  With lapse rate L, d(ln rho)/dH = -(g0/R + L) / T. */
/* @implements REQ-ISA-LLR-010 */
static float isa76_slope(float h, float t11, float *second)
{
    const float ratio = MCU_GEO_ISA76_EARTH_R_M / (MCU_GEO_ISA76_EARTH_R_M + h);
    const float gp = h * ratio;
    float t = t11;
    float lapse = 0.0f;
    if (gp <= MCU_GEO_ISA_TROPOPAUSE_M) {
        lapse = -MCU_GEO_ISA_LAPSE_K_PER_M;
        t += lapse * (gp - MCU_GEO_ISA_TROPOPAUSE_M);
    } else if (gp > MCU_GEO_ISA76_STRAT_M) {
        lapse = ISA_UPPER_K_PER_M;
        t += lapse * (gp - MCU_GEO_ISA76_STRAT_M);
    } else {
        /* Isothermal layer: t11 and no lapse. */
    }
    /* dH/dh = ratio^2 and d2H/dh2 = -2 ratio^3 / R_earth */
    const float q = (ratio * ratio) / t;
    const float k = -((ISA_HYDRO_K_PER_M + lapse) * q);
    *second = -(k * ((lapse * q) + (ratio * (2.0f / MCU_GEO_ISA76_EARTH_R_M))));
    return k;
}

/* @implements REQ-ISA-LLR-010 */
void mcu_geo_isa76_density_gradient(float geometric_alt_m, float temperature_offset_k,
                                    float *dln_rho_dh, float *d2ln_rho_dh2)
{
    float k = 0.0f;
    float kh = 0.0f;
    if ((geometric_alt_m >= MCU_GEO_ISA76_MIN_ALT_M) &&
        (geometric_alt_m <= MCU_GEO_ISA76_MAX_ALT_M)) { /* false for NaN */
        const float t11 = MCU_GEO_ISA_TROPOPAUSE_K + isa76_clamp_dt(temperature_offset_k);
        k = isa76_slope(geometric_alt_m, t11, &kh);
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
    if (mcu_geo_isfinite(alt_hi_m - alt_lo_m)) { /* false if either endpoint is non-finite */
        a = isa_min(alt_lo_m, alt_hi_m);
        b = isa_max(alt_lo_m, alt_hi_m);
    }
    const float h0 = isa_max(a, MCU_GEO_ISA76_MIN_ALT_M);
    const float h1 = isa_min(b, MCU_GEO_ISA76_MAX_ALT_M);
    float lo = 0.0f;
    float hi = 0.0f;
    if (h0 <= h1) {
        /* The gradient is monotonic within each layer, so its extremes are at the ends of the
         * interval or next to a layer change inside it. */
        const float t11 = MCU_GEO_ISA_TROPOPAUSE_K + isa76_clamp_dt(temperature_offset_k);
        float edge_lo = 0.0f;
        float edge_hi = -1.0f;
        if ((h0 < ISA76_H11_HI_M) && (h1 > ISA76_H11_LO_M)) {
            edge_lo = ISA76_K11_ABOVE;
            edge_hi = ISA76_K11_BELOW;
        }
        if ((h0 < ISA76_H20_HI_M) && (h1 > ISA76_H20_LO_M)) {
            edge_lo = ISA76_K20_ABOVE;
            edge_hi = isa_max(edge_hi, ISA76_K20_BELOW);
        }
        float unused;
        const float first = isa76_slope(h0, t11, &unused);
        const float last = isa76_slope(h1, t11, &unused);
        lo = isa_min(isa_min(first, last), edge_lo / t11) * (1.0f + ISA76_K_MARGIN);
        hi = isa_max(isa_max(first, last), edge_hi / t11) * (1.0f - ISA76_K_MARGIN);
        if ((a < h0) || (b > h1)) {
            hi = 0.0f; /* the gradient is zero outside the domain */
        }
    }
    *minimum = lo;
    *maximum = hi;
}
