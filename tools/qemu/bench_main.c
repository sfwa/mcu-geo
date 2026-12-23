/*
 * Bare-metal Cortex-M7 instruction count & stack benchmark for the sfwa/mcu-geo models, WGS84,
 * ISA and time functions, and uncompressed reference baselines, under QEMU mps2-an500
 * (-icount shift=0).
 * MIT licence.
 */
#include "mcu_geo.h"

#include <stdint.h>

void qemu_print(const char *s);
void qemu_print_u64(uint64_t v);
void qemu_timer_start(void);
uint64_t qemu_instructions(void);
void qemu_stack_paint(void);
uint32_t qemu_stack_used(void);

/* Uncompressed baseline entry points (compiled in bench_baselines.c). */
void ref_wmm2025_f64(double lat_deg, double lon_deg, double alt_m, double year, double out[3]);
void ref_wmm2025_f32(float lat_deg, float lon_deg, float alt_m, float year, mcu_geo_mag_t *out);
float ref_egm2008_grid15_bilin(float lat_deg, float lon_deg);

/* 64 globally distributed coordinates (Fibonacci sphere: oceans, trenches, mountains, poles). */
static const float kPts[64][2] = {
    { 81.25f,   0.00f}, { 72.39f, 137.51f}, { 66.25f, 275.02f}, { 61.18f,  52.52f},
    { 56.71f, 190.03f}, { 52.66f, 327.54f}, { 48.90f, 105.05f}, { 45.38f, 242.55f},
    { 42.04f,  20.06f}, { 38.86f, 157.57f}, { 35.80f, 295.08f}, { 32.85f,  72.58f},
    { 29.99f, 210.09f}, { 27.20f, 347.60f}, { 24.48f, 125.11f}, { 21.81f, 262.61f},
    { 19.19f,  40.12f}, { 16.61f, 177.63f}, { 14.07f, 315.14f}, { 11.55f,  92.64f},
    {  9.06f, 230.15f}, {  6.58f,   7.66f}, {  4.12f, 145.17f}, {  1.67f, 282.67f},
    { -0.78f,  60.18f}, { -3.23f, 197.69f}, { -5.69f, 335.20f}, { -8.16f, 112.70f},
    {-10.65f, 250.21f}, {-13.16f,  27.72f}, {-15.70f, 165.23f}, {-18.27f, 302.73f},
    {-20.88f,  80.24f}, {-23.54f, 217.75f}, {-26.25f, 355.26f}, {-29.02f, 132.76f},
    {-31.86f, 270.27f}, {-34.80f,  47.78f}, {-37.84f, 185.29f}, {-40.99f, 322.79f},
    {-44.30f, 100.30f}, {-47.79f, 237.81f}, {-51.50f,  15.32f}, {-55.50f, 152.82f},
    {-59.88f, 290.33f}, {-64.81f,  67.84f}, {-70.64f, 205.35f}, {-78.34f, 342.85f},
    /* Key rugged/high-detail & boundary points (Himalayas, Mariana Trench, Alps, Andes, poles) */
    { 27.99f,  86.93f}, { 11.35f, 142.20f}, { 46.55f,   7.98f}, {-32.65f, 289.99f},
    { 19.72f, 293.05f}, {  4.70f,  78.80f}, { 64.50f, 342.00f}, {-37.81f, 144.96f},
    { 82.50f,   7.50f}, { 10.10f,   7.50f}, { 87.33f,  10.10f}, { 10.10f,   2.67f},
    { 38.63f, 269.78f}, {-14.62f, 305.02f}, { 46.87f, 102.45f}, {-23.62f, 133.87f},
};

static volatile float g_sink_f;
static volatile double g_sink_d;

static void report(const char *name, uint64_t avg_inst, uint64_t max_inst, uint32_t stack_b)
{
    qemu_print("BENCH ");
    qemu_print(name);
    qemu_print(" avg_inst=");
    qemu_print_u64(avg_inst);
    qemu_print(" max_inst=");
    qemu_print_u64(max_inst);
    qemu_print(" stack_b=");
    qemu_print_u64(stack_b);
    qemu_print("\n");
}

#define RUN_WMM(NAME, FN)                                                      \
    do {                                                                       \
        mcu_geo_mag_t out;                                                     \
        FN(kPts[0][0], kPts[0][1], 1000.0f, 2027.3f, &out);                    \
        qemu_timer_start();                                                    \
        qemu_stack_paint();                                                    \
        uint64_t total = 0U, mx = 0U;                                          \
        for (unsigned i = 0U; i < 64U; ++i) {                                  \
            uint64_t t0 = qemu_instructions();                                 \
            FN(kPts[i][0], kPts[i][1], 1000.0f, 2027.3f, &out);                \
            uint64_t dt = qemu_instructions() - t0;                            \
            g_sink_f = out.north_nt + out.east_nt + out.down_nt;               \
            total += dt;                                                       \
            if (dt > mx) mx = dt;                                              \
        }                                                                      \
        report(NAME, total / 64U, mx, qemu_stack_used());                      \
    } while (0)

#define RUN_EGM(NAME, FN)                                                      \
    do {                                                                       \
        g_sink_f = FN(kPts[0][0], kPts[0][1]);                                 \
        qemu_timer_start();                                                    \
        qemu_stack_paint();                                                    \
        uint64_t total = 0U, mx = 0U;                                          \
        for (unsigned i = 0U; i < 64U; ++i) {                                  \
            uint64_t t0 = qemu_instructions();                                 \
            float v = FN(kPts[i][0], kPts[i][1]);                              \
            uint64_t dt = qemu_instructions() - t0;                            \
            g_sink_f = v;                                                      \
            total += dt;                                                       \
            if (dt > mx) mx = dt;                                              \
        }                                                                      \
        report(NAME, total / 64U, mx, qemu_stack_used());                      \
    } while (0)

#ifndef BENCH_WMM_ONLY
static void bench_dct15_seams(void)
{
    /* Sweep all 23 * 48 = 1,104 H-seams, all 24 * 48 = 1,152 V-seams (including final tile row),
     * and all 23 * 48 = 1,104 4-tile corners across the entire globe. */
    qemu_stack_paint();
    uint64_t seam_mx = 0U, corner_mx = 0U;
    uint64_t seam_tot = 0U, corner_tot = 0U;
    uint64_t seam_cnt = 0U, corner_cnt = 0U;

    for (unsigned tr = 0U; tr < 24U; ++tr) {
        qemu_timer_start();
        float lat_seam = 90.0f - ((float)(tr * 15U + 14U) + 0.5f) * 0.5f;
        float lat_mid = 90.0f - ((float)(tr * 15U + 7U) + 0.5f) * 0.5f;
        for (unsigned tc = 0U; tc < 48U; ++tc) {
            float lon_seam = ((float)(tc * 15U + 14U) + 0.5f) * 0.5f;
            float lon_mid = ((float)(tc * 15U + 7U) + 0.5f) * 0.5f;

            /* Vertical 2-tile seam across every row (including final tile row tr=23) and column */
            uint64_t t0 = qemu_instructions();
            float v = mcu_geo_egm2008_dct15(lat_mid, lon_seam);
            uint64_t dt = qemu_instructions() - t0;
            g_sink_f = v;
            seam_tot += dt;
            seam_cnt++;
            if (dt > seam_mx) seam_mx = dt;

            if (tr < 23U) {
                /* Horizontal 2-tile seam */
                t0 = qemu_instructions();
                v = mcu_geo_egm2008_dct15(lat_seam, lon_mid);
                dt = qemu_instructions() - t0;
                g_sink_f = v;
                seam_tot += dt;
                seam_cnt++;
                if (dt > seam_mx) seam_mx = dt;

                /* 4-tile corner */
                t0 = qemu_instructions();
                v = mcu_geo_egm2008_dct15(lat_seam, lon_seam);
                dt = qemu_instructions() - t0;
                g_sink_f = v;
                corner_tot += dt;
                corner_cnt++;
                if (dt > corner_mx) corner_mx = dt;
            }
        }
    }
    uint32_t stk = qemu_stack_used();
    report("egm2008_dct15_seam2", seam_tot / seam_cnt, seam_mx, stk);
    report("egm2008_dct15_corner4", corner_tot / corner_cnt, corner_mx, stk);
}

static void bench_dct32_seams(void)
{
    /* Sweep all 67 * 135 = 9,045 H-seams, all 68 * 135 = 9,180 V-seams (including final tile row),
     * and all 67 * 135 = 9,045 4-tile corners across the entire globe. */
    qemu_stack_paint();
    uint64_t seam_mx = 0U, corner_mx = 0U;
    uint64_t seam_tot = 0U, corner_tot = 0U;
    uint64_t seam_cnt = 0U, corner_cnt = 0U;

    for (unsigned tr = 0U; tr < 68U; ++tr) {
        qemu_timer_start();
        float lat_seam = 90.0f - ((float)(tr * 32U + 31U) + 0.5f) * (1.0f / 12.0f);
        unsigned ly_mid = (tr == 67U) ? 7U : 16U;
        float lat_mid = 90.0f - ((float)(tr * 32U + ly_mid) + 0.5f) * (1.0f / 12.0f);
        for (unsigned tc = 0U; tc < 135U; ++tc) {
            float lon_seam = ((float)(tc * 32U + 31U) + 0.5f) * (1.0f / 12.0f);
            float lon_mid = ((float)(tc * 32U + 16U) + 0.5f) * (1.0f / 12.0f);

            /* Vertical 2-tile seam across every row (including final tile row tr=67) and column */
            uint64_t t0 = qemu_instructions();
            float v = mcu_geo_egm2008_dct32(lat_mid, lon_seam);
            uint64_t dt = qemu_instructions() - t0;
            g_sink_f = v;
            seam_tot += dt;
            seam_cnt++;
            if (dt > seam_mx) seam_mx = dt;

            if (tr < 67U) {
                /* Horizontal 2-tile seam */
                t0 = qemu_instructions();
                v = mcu_geo_egm2008_dct32(lat_seam, lon_mid);
                dt = qemu_instructions() - t0;
                g_sink_f = v;
                seam_tot += dt;
                seam_cnt++;
                if (dt > seam_mx) seam_mx = dt;

                /* 4-tile corner */
                t0 = qemu_instructions();
                v = mcu_geo_egm2008_dct32(lat_seam, lon_seam);
                dt = qemu_instructions() - t0;
                g_sink_f = v;
                corner_tot += dt;
                corner_cnt++;
                if (dt > corner_mx) corner_mx = dt;
            }
        }
    }
    uint32_t stk = qemu_stack_used();
    report("egm2008_dct32_seam2", seam_tot / seam_cnt, seam_mx, stk);
    report("egm2008_dct32_corner4", corner_tot / corner_cnt, corner_mx, stk);
}

/* Time CALL, an expression using sample index i, once per sample point. */
#define RUN_CALL(NAME, CALL)                                                   \
    do {                                                                       \
        unsigned i = 0U;                                                       \
        CALL;                                                                  \
        qemu_timer_start();                                                    \
        qemu_stack_paint();                                                    \
        uint64_t total = 0U, mx = 0U;                                          \
        for (i = 0U; i < 64U; ++i) {                                           \
            uint64_t t0 = qemu_instructions();                                 \
            CALL;                                                              \
            uint64_t dt = qemu_instructions() - t0;                            \
            total += dt;                                                       \
            if (dt > mx) mx = dt;                                              \
        }                                                                      \
        report(NAME, total / 64U, mx, qemu_stack_used());                      \
    } while (0)

static void bench_wgs84(void)
{
    static mcu_geo_lla_e8_t lla[64];     /* sample points, 0 to 6.3 km up */
    static mcu_geo_lla_e7_t near_e7[64]; /* 0.06 deg away in latitude and longitude */
    static mcu_geo_ecef_q10_t p0[64];
    static mcu_geo_ecef_q10_t p1[64]; /* 0.2 deg away in latitude */
    static mcu_geo_lla_e7_t lla7[64];
    static mcu_geo_lla_e8_t lla8;
    static mcu_geo_ecef_q10_t p;
    static mcu_geo_mat3_t rot;
    static int32_t hae_mm, lat2, lon2;
    static float bearing;

    for (unsigned i = 0U; i < 64U; ++i) {
        float lat = kPts[i][0];
        float lon = (kPts[i][1] >= 180.0f) ? (kPts[i][1] - 360.0f) : kPts[i][1];
        float toward = (lat > 0.0f) ? -1.0f : 1.0f;
        lla7[i] = (mcu_geo_lla_e7_t){(int32_t)(lat * 1e7f), (int32_t)(lon * 1e7f), (int32_t)i * 100000};
        near_e7[i] = lla7[i];
        near_e7[i].lat_e7 += (int32_t)(toward * 600000.0f);
        near_e7[i].lon_e7 += (lon > 0.0f) ? -600000 : 600000;
        lla[i] = (mcu_geo_lla_e8_t){(int64_t)lla7[i].lat_e7 * 10 + 3, (int64_t)lla7[i].lon_e7 * 10 + 7,
                                    lla7[i].hae_mm};
        mcu_geo_lla_e8_t leg = lla[i];
        leg.lat_e8 += (int64_t)(toward * 20000000.0f);
        mcu_geo_wgs84_lla_e8_to_ecef_q10(&lla[i], &p0[i]);
        mcu_geo_wgs84_lla_e8_to_ecef_q10(&leg, &p1[i]);
    }
    RUN_CALL("wgs84_lla_e8_to_ecef_q10", mcu_geo_wgs84_lla_e8_to_ecef_q10(&lla[i], &p));
    RUN_CALL("wgs84_ecef_q10_to_lla_e8", (void)mcu_geo_wgs84_ecef_q10_to_lla_e8(&p0[i], &lla8));
    RUN_CALL("wgs84_ecef_q10_to_hae_mm", (void)mcu_geo_wgs84_ecef_q10_to_hae_mm(&p0[i], &hae_mm));
    RUN_CALL("wgs84_rot_ned_from_ecef_q10", mcu_geo_wgs84_rot_ned_from_ecef_q10(&p0[i], &rot));
    RUN_CALL("wgs84_great_circle_interp_q10", mcu_geo_wgs84_great_circle_interp_q10(
                                                 &p0[i], &p1[i], 1000, 2000, 3, 7, &p));
    RUN_CALL("wgs84_distance_bearing_10km",
            g_sink_f = mcu_geo_wgs84_distance_bearing_e7(lla7[i].lat_e7, lla7[i].lon_e7, near_e7[i].lat_e7,
                                                         near_e7[i].lon_e7, &bearing));
    RUN_CALL("wgs84_distance_bearing_global",
            g_sink_f = mcu_geo_wgs84_distance_bearing_e7(lla7[i].lat_e7, lla7[i].lon_e7,
                                                         lla7[(i + 21U) & 63U].lat_e7,
                                                         lla7[(i + 21U) & 63U].lon_e7, &bearing));
    RUN_CALL("wgs84_destination_10km",
            mcu_geo_wgs84_destination_e7(lla7[i].lat_e7, lla7[i].lon_e7, 5.6f * (float)i, 10000.0f, &lat2, &lon2));
    RUN_CALL("wgs84_destination_714km",
            mcu_geo_wgs84_destination_e7(lla7[i].lat_e7, lla7[i].lon_e7, 5.6f * (float)i, 714000.0f, &lat2, &lon2));
}

static void bench_isa_and_time(void)
{
    /* The sample points spread altitudes over -2 to 32 km, pressures and temperatures over the
     * airspeed limits and times over 2025 to 2030. */
    static float alt_m[64], static_pa[64], temp_k[64], dq_pa[64];
    static uint64_t utc_us[64];
    static const mcu_geo_isa_offsets_t day = {5.0f, -400.0f};
    static const uint8_t standards[4] = {MCU_GEO_GNSS_TIME_UTC, MCU_GEO_GNSS_TIME_TAI, MCU_GEO_GNSS_TIME_GPS,
                                         MCU_GEO_GNSS_TIME_GPS};
    static mcu_geo_isa_state_t state, lo, hi;
    static float k, kh;
    static uint64_t utc;

    for (unsigned i = 0U; i < 64U; ++i) {
        float x = (float)((i * 29U) & 63U) / 63.0f;
        float y = (float)((i * 37U) & 63U) / 63.0f;
        alt_m[i] = (34000.0f * x) - 2000.0f;
        static_pa[i] = 15000.0f + (90000.0f * x);
        temp_k[i] = 215.0f + (95.0f * y);
        dq_pa[i] = 50.0f + (24950.0f * y * y);
        utc_us[i] = 1735689600000000ULL + ((uint64_t)i * 2464000000000ULL);
    }
    RUN_CALL("isa76_at_std", mcu_geo_isa76_at(alt_m[i], NULL, &state));
    RUN_CALL("isa76_at_offset", mcu_geo_isa76_at(alt_m[i], &day, &state));
    RUN_CALL("isa76_bounds", mcu_geo_isa76_bounds(alt_m[i], alt_m[(i + 21U) & 63U], &day, &lo, &hi));
    RUN_CALL("isa76_density_gradient", mcu_geo_isa76_density_gradient(alt_m[i], 5.0f, &k, &kh));
    RUN_CALL("isa76_gradient_bounds",
             mcu_geo_isa76_gradient_bounds(alt_m[i], alt_m[(i + 21U) & 63U], 5.0f, &k, &kh));
    RUN_CALL("isa_pressure_to_alt_m", g_sink_f = mcu_geo_isa_pressure_to_alt_m(static_pa[i], 101800.0f));
    RUN_CALL("airspeed_tas_mps", g_sink_f = mcu_geo_airspeed_tas_mps(dq_pa[i], static_pa[i], temp_k[i]));
    RUN_CALL("gnss_to_utc_us", (void)mcu_geo_gnss_to_utc_us(utc_us[i], standards[i & 3U], 27U, &utc));
    RUN_CALL("wmm2025_utc_us_to_decimal_year", g_sink_f = mcu_geo_wmm2025_utc_us_to_decimal_year(utc_us[i]));
}
#endif /* BENCH_WMM_ONLY */

int main(void)
{
    /* WMM2025 uncompressed baselines */
    {
        double out[3];
        ref_wmm2025_f64((double)kPts[0][0], (double)kPts[0][1], 1000.0, 2027.3, out);
        qemu_timer_start();
        qemu_stack_paint();
        uint64_t total = 0U, mx = 0U;
        for (unsigned i = 0U; i < 64U; ++i) {
            uint64_t t0 = qemu_instructions();
            ref_wmm2025_f64((double)kPts[i][0], (double)kPts[i][1], 1000.0, 2027.3, out);
            uint64_t dt = qemu_instructions() - t0;
            g_sink_d = out[0] + out[1] + out[2];
            total += dt;
            if (dt > mx) mx = dt;
        }
        report("wmm2025_ref_f64", total / 64U, mx, qemu_stack_used());
    }
    RUN_WMM("wmm2025_ref_f32", ref_wmm2025_f32);

    /* WMM2025 mcu-geo implementations */
    RUN_WMM("wmm2025_coarse", mcu_geo_wmm2025_coarse);
    RUN_WMM("wmm2025_sweet", mcu_geo_wmm2025_sweet);
    RUN_WMM("wmm2025_lossless", mcu_geo_wmm2025_lossless);

    /* Derived magnetic elements helper */
    {
        mcu_geo_mag_t vecs[64];
        for (unsigned i = 0U; i < 64U; ++i) {
            mcu_geo_wmm2025_lossless(kPts[i][0], kPts[i][1], 1000.0f, 2027.3f, &vecs[i]);
        }
        mcu_geo_mag_elements_t el;
        mcu_geo_mag_elements(&vecs[0], &el);
        qemu_timer_start();
        qemu_stack_paint();
        uint64_t total = 0U, mx = 0U;
        for (unsigned i = 0U; i < 64U; ++i) {
            uint64_t t0 = qemu_instructions();
            mcu_geo_mag_elements(&vecs[i], &el);
            uint64_t dt = qemu_instructions() - t0;
            g_sink_f = el.horizontal_nt + el.total_nt + el.declination_deg + el.inclination_deg;
            total += dt;
            if (dt > mx) mx = dt;
        }
        report("mcu_geo_mag_elements", total / 64U, mx, qemu_stack_used());
    }

#ifndef BENCH_WMM_ONLY
    /* EGM2008 uncompressed 15' baseline (same O(1) bilinear code as 5' / 2.5' / 1') */
    RUN_EGM("egm2008_grid15_u16", ref_egm2008_grid15_bilin);

    /* EGM2008 mcu-geo implementations (64-pt sample + tile-seam/corner sweeps) */
    RUN_EGM("egm2008_tiny", mcu_geo_egm2008_tiny);
    RUN_EGM("egm2008_sh", mcu_geo_egm2008_sh);
    RUN_EGM("egm2008_dct15", mcu_geo_egm2008_dct15);
    RUN_EGM("egm2008_dct32", mcu_geo_egm2008_dct32);
    bench_dct15_seams();
    bench_dct32_seams();
    bench_wgs84();
    bench_isa_and_time();
#endif

    qemu_print("BENCH_DONE\n");
    return 0;
}
