/*
 * Unit and edge-case tests for sfwa/mcu-geo.  MIT licence.
 *
 * Builds both on host (zero libm required when MCU_GEO_NO_LIBM=1) and bare-metal
 * Cortex-M under QEMU (-DMCU_GEO_QEMU_TEST, linked with tools/qemu/startup.c).
 */
#include "mcu_geo.h"

#ifdef MCU_GEO_ENABLE_TEST_HOOKS
extern float mcu_geo_test_wrap_lon_360_large(float lon_deg);
extern uint32_t mcu_geo_test_read_urice(const uint32_t *buf, uint32_t *pos, unsigned k);
extern unsigned mcu_geo_test_sparse_entry(uint32_t raw, unsigned *step, float *val);
extern uint32_t mcu_geo_test_terrain_scale_index(uint32_t delta, uint32_t num, uint32_t den,
                                                 uint32_t limit);
extern bool mcu_geo_test_terrain_win_peek25(const mcu_geo_terrain_t *tile, uint32_t bit_pos,
                                            uint32_t *w_out);
#endif

#ifdef MCU_GEO_QEMU_TEST
void qemu_print(const char *s);
void qemu_print_u64(uint64_t v);
#else
#include <stdio.h>
#endif

static int test_isfinite(float x)
{
    union {
        float f;
        uint32_t u;
    } v;
    v.f = x;
    return ((v.u >> 23U) & 0xffU) != 0xffU;
}

static float test_fabsf(float x)
{
    return x < 0.0f ? -x : x;
}

static float test_u32_to_f32(uint32_t u)
{
    union {
        uint32_t u;
        float f;
    } v;
    v.u = u;
    return v.f;
}

static int failures = 0;

static void check_near(const char *label, float actual, float expected, float tol)
{
    float err = test_fabsf(actual - expected);
    if (!test_isfinite(actual) || err > tol) {
#ifdef MCU_GEO_QEMU_TEST
        qemu_print("FAIL ");
        qemu_print(label);
        qemu_print("\n");
#else
        fprintf(stderr, "FAIL %s: actual=%.6f expected=%.6f err=%.6f tol=%.6f\n",
                label, (double)actual, (double)expected, (double)err, (double)tol);
#endif
        failures++;
    }
}

static void check_finite(const char *label, float v)
{
    if (!test_isfinite(v)) {
#ifdef MCU_GEO_QEMU_TEST
        qemu_print("FAIL ");
        qemu_print(label);
        qemu_print(" (non-finite)\n");
#else
        fprintf(stderr, "FAIL %s: non-finite value\n", label);
#endif
        failures++;
    }
}

static void check_nan(const char *label, float v)
{
    if (v == v) {
#ifdef MCU_GEO_QEMU_TEST
        qemu_print("FAIL ");
        qemu_print(label);
        qemu_print(" (not NaN)\n");
#else
        fprintf(stderr, "FAIL %s: actual=%.6f expected=NaN\n", label, (double)v);
#endif
        failures++;
    }
}

/* @verifies REQ-CORE-HLR-001, REQ-CORE-LLR-002, REQ-CORE-LLR-003 [normal, robustness] (test_mag_elements_octants) */
/* @verifies REQ-WMM-HLR-002, REQ-WMM-LLR-007 [normal, robustness] (test_mag_elements_octants) */
static void test_mag_elements_octants(void)
{
    /* Verify mcu_geo_mag_elements across all 8 sign octants and axis edges (peak error <= 0.0047 deg). */
    static const struct {
        float n, e, d;
        float h, f, dec, inc;
    } cases[] = {
        { 10000.0f,  10000.0f,  10000.0f, 14142.1356f, 17320.5081f,   45.0000f,  35.2644f},
        { 10000.0f, -10000.0f,  10000.0f, 14142.1356f, 17320.5081f,  -45.0000f,  35.2644f},
        {-10000.0f,  10000.0f, -10000.0f, 14142.1356f, 17320.5081f,  135.0000f, -35.2644f},
        {-10000.0f, -10000.0f, -10000.0f, 14142.1356f, 17320.5081f, -135.0000f, -35.2644f},
        { 25000.0f,  10000.0f,  40000.0f, 26925.8240f, 48218.2538f,   21.8014f,  56.0537f},
        { 10000.0f,  25000.0f, -40000.0f, 26925.8240f, 48218.2538f,   68.1986f, -56.0537f},
        {-25000.0f,  10000.0f,  10000.0f, 26925.8240f, 28722.8132f,  158.1986f,  20.3752f},
        {-10000.0f, -25000.0f, -10000.0f, 26925.8240f, 28722.8132f, -111.8014f, -20.3752f},
        {     0.0f,      0.0f,  50000.0f,     0.0000f, 50000.0000f,    0.0000f,  90.0000f},
        {     0.0f,      0.0f, -50000.0f,     0.0000f, 50000.0000f,    0.0000f, -90.0000f},
        {     0.0f,      0.0f,      0.0f,     0.0000f,     0.0000f,    0.0000f,   0.0000f},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        mcu_geo_mag_t m = {cases[i].n, cases[i].e, cases[i].d};
        mcu_geo_mag_elements_t el;
        mcu_geo_mag_elements(&m, &el);
        check_near("octant H", el.horizontal_nt, cases[i].h, 0.05f);
        check_near("octant F", el.total_nt, cases[i].f, 0.05f);
        check_near("octant D", el.declination_deg, cases[i].dec, 0.006f);
        check_near("octant I", el.inclination_deg, cases[i].inc, 0.006f);
    }
}

/* @verifies REQ-CORE-LLR-001, REQ-CORE-LLR-004, REQ-CORE-LLR-005, REQ-CORE-LLR-007, REQ-CORE-LLR-008, REQ-CORE-LLR-011 [normal, robustness] (test_wmm2025_vectors) */
/* @verifies REQ-WMM-HLR-001, REQ-WMM-LLR-001, REQ-WMM-LLR-002, REQ-WMM-LLR-003, REQ-WMM-LLR-004, REQ-WMM-LLR-005, REQ-WMM-LLR-006 [normal, robustness] (test_wmm2025_vectors) */
static void test_wmm2025_vectors(void)
{
    /* Official NOAA WMM2025 test vector: 2025.0, 0 km, 80.0 N, 0.0 E */
    mcu_geo_mag_t m;
    mcu_geo_mag_elements_t el;
    mcu_geo_wmm2025_lossless(80.0f, 0.0f, 0.0f, 2025.0f, &m);
    mcu_geo_mag_elements(&m, &el);
    check_near("NOAA lossless X", m.north_nt, 6521.6f, 0.2f);
    check_near("NOAA lossless Y", m.east_nt, 145.9f, 0.2f);
    check_near("NOAA lossless Z", m.down_nt, 54791.5f, 0.2f);
    check_near("NOAA lossless H", el.horizontal_nt, 6523.2f, 0.2f);
    check_near("NOAA lossless F", el.total_nt, 55178.5f, 0.2f);
    check_near("NOAA lossless D", el.declination_deg, 1.28f, 0.015f);
    check_near("NOAA lossless I", el.inclination_deg, 83.21f, 0.015f);

    /* Melbourne (-37.8, 144.9, 50 m, 2026.5) reference from pygeomag 1.1.0 */
    mcu_geo_wmm2025_lossless(-37.8f, 144.9f, 50.0f, 2026.5f, &m);
    mcu_geo_mag_elements(&m, &el);
    check_near("Melb lossless X", m.north_nt, 21256.86f, 0.2f);
    check_near("Melb lossless Y", m.east_nt, 4483.41f, 0.2f);
    check_near("Melb lossless Z", m.down_nt, -55868.61f, 0.2f);
    check_near("Melb lossless I", el.inclination_deg, -68.7514f, 0.008f);

    /* High altitude (500 km): (80.0, -72.5, 500000 m, 2027-07-04) */
    mcu_geo_wmm2025_lossless(80.0f, -72.5f, 500000.0f, 2027.50411f, &m);
    mcu_geo_mag_elements(&m, &el);
    check_near("500km lossless D", el.declination_deg, -31.7721f, 0.008f);

    /* Numerical near-pole AND exact geographic pole (+/-90 deg) accuracy:
     * Double-precision WMM2025 references. */
    mcu_geo_wmm2025_lossless(-89.98f, 0.0f, 0.0f, 2025.0f, &m);
    check_near("S pole 89.98S lossless X", m.north_nt, 14344.0368f, 0.2f);
    check_near("S pole 89.98S lossless Y", m.east_nt, -8791.1325f, 0.2f);
    check_near("S pole 89.98S lossless Z", m.down_nt, -51697.7686f, 0.2f);

    mcu_geo_wmm2025_lossless(89.98f, 123.0f, 0.0f, 2025.0f, &m);
    check_near("N pole 89.98N lossless X", m.north_nt, -1302.8767f, 0.2f);
    check_near("N pole 89.98N lossless Y", m.east_nt, 1215.9933f, 0.2f);
    check_near("N pole 89.98N lossless Z", m.down_nt, 56864.0348f, 0.2f);

    mcu_geo_wmm2025_lossless(90.0f, 0.0f, 0.0f, 2025.0f, &m);
    check_near("Exact N pole (90,0) X", m.north_nt, 1734.7993f, 0.2f);
    check_near("Exact N pole (90,0) Y", m.east_nt, 432.7390f, 0.2f);
    check_near("Exact N pole (90,0) Z", m.down_nt, 56860.3794f, 0.2f);

    mcu_geo_wmm2025_lossless(-90.0f, 0.0f, 0.0f, 2025.0f, &m);
    check_near("Exact S pole (-90,0) X", m.north_nt, 14334.0304f, 0.2f);
    check_near("Exact S pole (-90,0) Y", m.east_nt, -8793.1853f, 0.2f);
    check_near("Exact S pole (-90,0) Z", m.down_nt, -51715.8368f, 0.2f);

    mcu_geo_wmm2025_lossless(90.0f, 123.0f, 0.0f, 2025.0f, &m);
    check_near("Exact N pole (90,123) X", m.north_nt, -1307.7648f, 0.2f);
    check_near("Exact N pole (90,123) Y", m.east_nt, 1219.2385f, 0.2f);
    check_near("Exact N pole (90,123) Z", m.down_nt, 56860.3794f, 0.2f);

    mcu_geo_wmm2025_lossless(-90.0f, -45.0f, 100000.0f, 2027.5f, &m);
    check_near("Exact S pole 100km X", m.north_nt, 15395.1674f, 0.2f);
    check_near("Exact S pole 100km Y", m.east_nt, 3410.0702f, 0.2f);
    check_near("Exact S pole 100km Z", m.down_nt, -49205.8276f, 0.2f);

    /* Sweet spot and coarse agree within their documented error bounds */
    mcu_geo_mag_t ms, mc;
    mcu_geo_wmm2025_sweet(-37.8f, 144.9f, 50.0f, 2026.5f, &ms);
    check_near("Melb sweet X", ms.north_nt, 21256.86f, 150.0f);
    check_near("Melb sweet Y", ms.east_nt, 4483.41f, 150.0f);
    check_near("Melb sweet Z", ms.down_nt, -55868.61f, 150.0f);

    mcu_geo_wmm2025_coarse(-37.8f, 144.9f, 50.0f, 2026.5f, &mc);
    check_near("Melb coarse X", mc.north_nt, 21256.86f, 2500.0f);
    check_near("Melb coarse Y", mc.east_nt, 4483.41f, 2500.0f);
    check_near("Melb coarse Z", mc.down_nt, -55868.61f, 2500.0f);

    /* Near-pole bounds for sweet and coarse */
    mcu_geo_wmm2025_sweet(-89.98f, 0.0f, 0.0f, 2025.0f, &ms);
    check_near("S pole 89.98S sweet X", ms.north_nt, 14344.0368f, 150.0f);
    check_near("S pole 89.98S sweet Z", ms.down_nt, -51697.7686f, 150.0f);
    mcu_geo_wmm2025_coarse(-89.98f, 0.0f, 0.0f, 2025.0f, &mc);
    check_near("S pole 89.98S coarse X", mc.north_nt, 14344.0368f, 2500.0f);
    check_near("S pole 89.98S coarse Z", mc.down_nt, -51697.7686f, 2500.0f);

    /* Longitude wrap invariance (ordinary and large finite float32 longitudes) */
    mcu_geo_mag_t m_pos, m_neg, m_wrap;
    mcu_geo_wmm2025_lossless(35.68f, 139.69f, 40.0f, 2028.0f, &m_pos);
    mcu_geo_wmm2025_lossless(35.68f, 139.69f - 360.0f, 40.0f, 2028.0f, &m_neg);
    mcu_geo_wmm2025_lossless(35.68f, 139.69f + 720.0f, 40.0f, 2028.0f, &m_wrap);
    check_near("WMM wrap -360 X", m_neg.north_nt, m_pos.north_nt, 0.05f);
    check_near("WMM wrap +720 Y", m_wrap.east_nt, m_pos.east_nt, 0.05f);

    /* 1e9f == 280.0f (mod 360) and -1e9f == 80.0f (mod 360) exactly in IEEE-754 float32 */
    mcu_geo_mag_t m_ref280, m_1e9, m_ref80, m_neg1e9;
    mcu_geo_wmm2025_lossless(40.0f, 280.0f, 0.0f, 2025.0f, &m_ref280);
    mcu_geo_wmm2025_lossless(40.0f, 1e9f, 0.0f, 2025.0f, &m_1e9);
    check_near("WMM lossless 1e9 vs 280 X", m_1e9.north_nt, m_ref280.north_nt, 0.01f);
    check_near("WMM lossless 1e9 vs 280 Y", m_1e9.east_nt, m_ref280.east_nt, 0.01f);
    check_near("WMM lossless 1e9 vs 280 Z", m_1e9.down_nt, m_ref280.down_nt, 0.01f);

    mcu_geo_wmm2025_sweet(40.0f, 80.0f, 0.0f, 2027.5f, &m_ref80);
    mcu_geo_wmm2025_sweet(40.0f, -1e9f, 0.0f, 2027.5f, &m_neg1e9);
    check_near("WMM sweet -1e9 vs 80 X", m_neg1e9.north_nt, m_ref80.north_nt, 0.01f);
    check_near("WMM sweet -1e9 vs 80 Y", m_neg1e9.east_nt, m_ref80.east_nt, 0.01f);

    mcu_geo_wmm2025_coarse(40.0f, 280.0f, 0.0f, 2027.5f, &m_ref280);
    mcu_geo_wmm2025_coarse(40.0f, 1e9f, 0.0f, 2027.5f, &m_1e9);
    check_near("WMM coarse 1e9 vs 280 X", m_1e9.north_nt, m_ref280.north_nt, 0.01f);
    check_near("WMM coarse 1e9 vs 280 Y", m_1e9.east_nt, m_ref280.east_nt, 0.01f);

    /* Huge finite longitudes never overflow or trigger UB */
    const float huge_lons[] = {8388607.5f, -8388000.5f, 8388608.0f, 1e20f, -1e20f, 3.4e38f, -3.4e38f};
    for (size_t i = 0; i < sizeof(huge_lons) / sizeof(huge_lons[0]); ++i) {
        mcu_geo_wmm2025_coarse(40.0f, huge_lons[i], 0.0f, 2027.5f, &mc);
        mcu_geo_wmm2025_sweet(40.0f, huge_lons[i], 0.0f, 2027.5f, &ms);
        mcu_geo_wmm2025_lossless(40.0f, huge_lons[i], 0.0f, 2025.0f, &m);
        check_finite("coarse huge lon", mc.north_nt);
        check_finite("sweet huge lon", ms.north_nt);
        check_finite("lossless huge lon", m.north_nt);
    }

    /* Poles and out-of-range latitudes never produce NaN/Inf */
    const float pole_lats[] = {90.0f, -90.0f, 95.0f, -95.0f};
    for (size_t i = 0; i < sizeof(pole_lats) / sizeof(pole_lats[0]); ++i) {
        mcu_geo_wmm2025_coarse(pole_lats[i], 37.0f, 0.0f, 2027.5f, &mc);
        mcu_geo_wmm2025_sweet(pole_lats[i], 37.0f, 0.0f, 2027.5f, &ms);
        mcu_geo_wmm2025_lossless(pole_lats[i], 37.0f, 0.0f, 2027.5f, &m);
        check_finite("coarse pole Z", mc.down_nt);
        check_finite("sweet pole Z", ms.down_nt);
        check_finite("lossless pole Z", m.down_nt);
        check_finite("lossless pole X", m.north_nt);
        check_finite("lossless pole Y", m.east_nt);
    }

    /* A NaN latitude gives a NaN field */
    const float nan_lats[] = {test_u32_to_f32(0x7fc00000U), test_u32_to_f32(0xffc00000U)};
    for (size_t i = 0; i < sizeof(nan_lats) / sizeof(nan_lats[0]); ++i) {
        mcu_geo_wmm2025_coarse(nan_lats[i], 37.0f, 0.0f, 2027.5f, &mc);
        mcu_geo_wmm2025_sweet(nan_lats[i], 37.0f, 0.0f, 2027.5f, &ms);
        mcu_geo_wmm2025_lossless(nan_lats[i], 37.0f, 0.0f, 2027.5f, &m);
        const mcu_geo_mag_t *const fields[] = {&mc, &ms, &m};
        for (size_t k = 0; k < sizeof(fields) / sizeof(fields[0]); ++k) {
            check_nan("WMM NaN lat X", fields[k]->north_nt);
            check_nan("WMM NaN lat Y", fields[k]->east_nt);
            check_nan("WMM NaN lat Z", fields[k]->down_nt);
        }
    }
}

/* @verifies REQ-WMM-HLR-001, REQ-WMM-LLR-005 [normal] (test_wmm2025_sweet_accuracy) */
static void test_wmm2025_sweet_accuracy(void)
{
    /* 16 equal-area latitude bands (asin(odd / 16)) x 25 meridians; Simpson weights over the epochs
     * average the squared error, which is quadratic in time, exactly over 2025.0 to 2030.0. */
    static const float lats[] = {3.5833f,  10.8069f, 18.2100f, 25.9445f,
                                 34.2289f, 43.4325f, 54.3409f, 69.6359f};
    static const float years[] = {2025.0f, 2027.5f, 2030.0f};
    static const float weights[] = {1.0f, 4.0f, 1.0f};
    float sum = 0.0f;
    float worst = 0.0f;
    for (unsigned t = 0; t < 3U; ++t) {
        for (unsigned i = 0; i < 16U; ++i) {
            const float lat = (i < 8U) ? lats[i] : -lats[i - 8U];
            for (unsigned j = 0; j < 25U; ++j) {
                const float lon = 14.4f * (float)j - 180.0f;
                mcu_geo_mag_t ms, ml;
                mcu_geo_wmm2025_sweet(lat, lon, 0.0f, years[t], &ms);
                mcu_geo_wmm2025_lossless(lat, lon, 0.0f, years[t], &ml);
                const float dn = ms.north_nt - ml.north_nt;
                const float de = ms.east_nt - ml.east_nt;
                const float dd = ms.down_nt - ml.down_nt;
                const float d2 = dn * dn + de * de + dd * dd;
                sum += weights[t] * d2;
                worst = (d2 > worst) ? d2 : worst;
            }
        }
    }
    check_near("WMM sweet mean square error", sum / (6.0f * 16.0f * 25.0f), 0.0f, 53.0f * 53.0f);
    check_near("WMM sweet worst square error", worst, 0.0f, 150.0f * 150.0f);
}

/* @verifies REQ-CORE-HLR-001, REQ-CORE-HLR-002, REQ-CORE-LLR-006, REQ-CORE-LLR-007, REQ-CORE-LLR-008, REQ-CORE-LLR-009, REQ-CORE-LLR-010 [normal, robustness] (test_egm2008_edge_cases) */
/* @verifies REQ-EGM-HLR-001, REQ-EGM-LLR-001, REQ-EGM-LLR-002, REQ-EGM-LLR-003, REQ-EGM-LLR-004, REQ-EGM-LLR-005, REQ-EGM-LLR-006, REQ-EGM-LLR-007 [normal, robustness] (test_egm2008_edge_cases) */
static void test_egm2008_edge_cases(void)
{
    /* Known EGM2008 pole values from egm2008-1.pgm: N pole +14.8980 m, S pole -30.1500 m.
     * Both DCT evaluators store exact single-valued pole constants independent of longitude. */
    const float lons[] = {0.0f, 77.7f, 180.0f, -123.0f, 359.99f, -1e-6f, 720.0f, 1e9f};
    for (size_t i = 0; i < sizeof(lons) / sizeof(lons[0]); ++i) {
        check_near("dct32 N pole exact", mcu_geo_egm2008_dct32(90.0f, lons[i]), 14.8980f, 1e-5f);
        check_near("dct32 S pole exact", mcu_geo_egm2008_dct32(-90.0f, lons[i]), -30.1500f, 1e-5f);
        check_near("dct15 N pole exact", mcu_geo_egm2008_dct15(90.0f, lons[i]), 14.8980f, 1e-5f);
        check_near("dct15 S pole exact", mcu_geo_egm2008_dct15(-90.0f, lons[i]), -30.1500f, 1e-5f);
        check_near("sh N pole", mcu_geo_egm2008_sh(90.0f, lons[i]), 14.8980f, 3.0f);
        check_near("sh S pole", mcu_geo_egm2008_sh(-90.0f, lons[i]), -30.1500f, 3.0f);
        check_near("tiny N pole", mcu_geo_egm2008_tiny(90.0f, lons[i]), 14.8980f, 1.0f);
        check_near("tiny S pole", mcu_geo_egm2008_tiny(-90.0f, lons[i]), -30.1500f, 1.0f);
        check_near("tiny N pole single-valued", mcu_geo_egm2008_tiny(90.0f, lons[i]),
                   mcu_geo_egm2008_tiny(90.0f, 0.0f), 0.0f);
        check_near("tiny S pole single-valued", mcu_geo_egm2008_tiny(-90.0f, lons[i]),
                   mcu_geo_egm2008_tiny(-90.0f, 0.0f), 0.0f);
    }

    /* Near-pole continuity across both interior and longitude-seam columns */
    const float polar_seam_lons[] = {0.0f, 7.499f, 7.5f, 7.501f, 359.999f};
    for (size_t i = 0; i < sizeof(polar_seam_lons) / sizeof(polar_seam_lons[0]); ++i) {
        check_near("dct15 near N pole", mcu_geo_egm2008_dct15(89.99f, polar_seam_lons[i]), 14.8980f, 0.1f);
        check_near("dct15 near S pole", mcu_geo_egm2008_dct15(-89.99f, polar_seam_lons[i]), -30.1500f, 0.1f);
        check_near("dct32 near N pole", mcu_geo_egm2008_dct32(89.99f, polar_seam_lons[i]), 14.8980f, 0.1f);
        check_near("dct32 near S pole", mcu_geo_egm2008_dct32(-89.99f, polar_seam_lons[i]), -30.1500f, 0.1f);
    }

    /* Greenwich meridian wrap regression (immediately west of 0 deg and immediately below 360 deg).
     * GeographicLib reference at (0, 0) is +17.226 m. */
    const float greenwich_lons[] = {-0.00002f, -1e-6f, -1e-20f, 359.99997f, 359.99999f, 360.0f};
    float ref_tiny = mcu_geo_egm2008_tiny(0.0f, 0.0f);
    float ref_sh = mcu_geo_egm2008_sh(0.0f, 0.0f);
    float ref_d15 = mcu_geo_egm2008_dct15(0.0f, 0.0f);
    float ref_d32 = mcu_geo_egm2008_dct32(0.0f, 0.0f);
    check_near("Greenwich (0,0) tiny ref", ref_tiny, 17.226f, 2.0f);
    check_near("Greenwich (0,0) sh ref", ref_sh, 17.226f, 2.0f);
    check_near("Greenwich (0,0) dct15 ref", ref_d15, 17.226f, 1.0f);
    check_near("Greenwich (0,0) dct32 ref", ref_d32, 17.226f, 0.5f);
    for (size_t i = 0; i < sizeof(greenwich_lons) / sizeof(greenwich_lons[0]); ++i) {
        check_near("Greenwich wrap tiny", mcu_geo_egm2008_tiny(0.0f, greenwich_lons[i]), ref_tiny, 0.01f);
        check_near("Greenwich wrap sh", mcu_geo_egm2008_sh(0.0f, greenwich_lons[i]), ref_sh, 0.01f);
        check_near("Greenwich wrap dct15", mcu_geo_egm2008_dct15(0.0f, greenwich_lons[i]), ref_d15, 0.01f);
        check_near("Greenwich wrap dct32", mcu_geo_egm2008_dct32(0.0f, greenwich_lons[i]), ref_d32, 0.01f);
    }

    /* Large-longitude exact reduction across all EGM2008 models (1e9f == 280, -1e9f == 80) */
    check_near("tiny 1e9 vs 280", mcu_geo_egm2008_tiny(40.0f, 1e9f), mcu_geo_egm2008_tiny(40.0f, 280.0f), 1e-5f);
    check_near("sh -1e9 vs 80", mcu_geo_egm2008_sh(40.0f, -1e9f), mcu_geo_egm2008_sh(40.0f, 80.0f), 1e-5f);
    check_near("dct15 1e9 vs 280", mcu_geo_egm2008_dct15(40.0f, 1e9f), mcu_geo_egm2008_dct15(40.0f, 280.0f), 1e-5f);
    check_near("dct32 -1e9 vs 80", mcu_geo_egm2008_dct32(40.0f, -1e9f), mcu_geo_egm2008_dct32(40.0f, 80.0f), 1e-5f);
    check_near("dct32 8388607.5 vs 247.5",
               mcu_geo_egm2008_dct32(12.3f, 8388607.5f), mcu_geo_egm2008_dct32(12.3f, 247.5f), 1e-5f);
    check_near("dct32 -8388000.5 vs 359.5",
               mcu_geo_egm2008_dct32(12.3f, -8388000.5f), mcu_geo_egm2008_dct32(12.3f, 359.5f), 1e-5f);

    const float huge_lons[] = {1e20f, -1e20f, 3.4e38f, -3.4e38f};
    for (size_t i = 0; i < sizeof(huge_lons) / sizeof(huge_lons[0]); ++i) {
        check_finite("tiny huge lon", mcu_geo_egm2008_tiny(10.0f, huge_lons[i]));
        check_finite("sh huge lon", mcu_geo_egm2008_sh(10.0f, huge_lons[i]));
        check_finite("dct15 huge lon", mcu_geo_egm2008_dct15(10.0f, huge_lons[i]));
        check_finite("dct32 huge lon", mcu_geo_egm2008_dct32(10.0f, huge_lons[i]));
    }

    /* Prime meridian and antimeridian continuity */
    check_near("dct32 lon wrap -0.001/+0.001",
               mcu_geo_egm2008_dct32(51.5f, -0.001f),
               mcu_geo_egm2008_dct32(51.5f, 0.001f), 0.02f);
    check_near("dct15 lon wrap -0.001/+0.001",
               mcu_geo_egm2008_dct15(51.5f, -0.001f),
               mcu_geo_egm2008_dct15(51.5f, 0.001f), 0.02f);
    check_near("dct32 lon +/-360",
               mcu_geo_egm2008_dct32(-37.8136f, 144.9631f),
               mcu_geo_egm2008_dct32(-37.8136f, 144.9631f - 360.0f), 1e-4f);

    /* DCT interior vs. horizontal seam, vertical seam, and 4-tile corner continuity */
    check_near("dct15 tile seam lat",
               mcu_geo_egm2008_dct15(90.0f - 7.499f, 15.1f),
               mcu_geo_egm2008_dct15(90.0f - 7.501f, 15.1f), 0.05f);
    check_near("dct15 tile seam lon",
               mcu_geo_egm2008_dct15(10.1f, 7.499f),
               mcu_geo_egm2008_dct15(10.1f, 7.501f), 0.05f);
    check_near("dct15 tile corner",
               mcu_geo_egm2008_dct15(90.0f - 7.25f, 7.25f),
               mcu_geo_egm2008_dct15(90.0f - 7.251f, 7.251f), 0.05f);

    float b32 = 32.0f / 12.0f;
    check_near("dct32 tile seam lat",
               mcu_geo_egm2008_dct32(90.0f - b32 + 0.001f, 10.1f),
               mcu_geo_egm2008_dct32(90.0f - b32 - 0.001f, 10.1f), 0.05f);
    check_near("dct32 tile seam lon",
               mcu_geo_egm2008_dct32(10.1f, b32 - 0.001f),
               mcu_geo_egm2008_dct32(10.1f, b32 + 0.001f), 0.05f);
    check_near("dct32 tile corner",
               mcu_geo_egm2008_dct32(90.0f - 31.5f / 12.0f, 31.5f / 12.0f),
               mcu_geo_egm2008_dct32(90.0f - 31.51f / 12.0f, 31.51f / 12.0f), 0.05f);

    /* Indian Ocean low (~-106 m) and Iceland high (~+68 m) sanity checks */
    check_near("India low dct32", mcu_geo_egm2008_dct32(4.7f, 78.8f), -106.5f, 2.0f);
    check_near("Iceland high dct32", mcu_geo_egm2008_dct32(64.5f, -18.0f), 68.5f, 3.0f);
    check_near("India low dct15", mcu_geo_egm2008_dct15(4.7f, 78.8f), -106.5f, 3.0f);
    check_near("India low sh", mcu_geo_egm2008_sh(4.7f, 78.8f), -106.5f, 5.0f);
    check_near("India low tiny", mcu_geo_egm2008_tiny(4.7f, 78.8f), -106.5f, 25.0f);

    /* Non-finite & exact negative-multiple longitude wrap + DCT boundary/slow-path coverage */
    float nan_f = test_u32_to_f32(0x7fc00000U);
    float inf_f = test_u32_to_f32(0x7f800000U);
    check_near("tiny NaN lon -> 0", mcu_geo_egm2008_tiny(0.0f, nan_f), ref_tiny, 1e-5f);
    check_near("tiny Inf lon -> 0", mcu_geo_egm2008_tiny(0.0f, inf_f), ref_tiny, 1e-5f);
    check_near("tiny -720 lon -> 0", mcu_geo_egm2008_tiny(0.0f, -720.0f), ref_tiny, 1e-5f);
    /* Latitude: NaN shows in the result, and everything past a pole, infinity included, is the pole */
    float (*const geoid[])(float, float) = {mcu_geo_egm2008_tiny, mcu_geo_egm2008_sh,
                                            mcu_geo_egm2008_dct15, mcu_geo_egm2008_dct32};
    for (size_t i = 0; i < sizeof(geoid) / sizeof(geoid[0]); ++i) {
        check_nan("geoid NaN lat", geoid[i](nan_f, 77.7f));
        check_nan("geoid -NaN lat", geoid[i](test_u32_to_f32(0xffc00000U), 77.7f));
        check_near("geoid lat 95", geoid[i](95.0f, 77.7f), geoid[i](90.0f, 77.7f), 0.0f);
        check_near("geoid lat -95", geoid[i](-95.0f, 77.7f), geoid[i](-90.0f, 77.7f), 0.0f);
        check_near("geoid lat +Inf", geoid[i](inf_f, 77.7f), geoid[i](90.0f, 77.7f), 0.0f);
        check_near("geoid lat -Inf", geoid[i](-inf_f, 77.7f), geoid[i](-90.0f, 77.7f), 0.0f);
    }
    /* nextafterf(-90.0f, 0.0f) == -89.99999237f: 90.0f - lat rounds to 180.0f (r == LAT_STEPS) */
    float lat_near_spole = test_u32_to_f32(0xc2b3ffffU);
    check_near("dct15 near-S-pole clamp", mcu_geo_egm2008_dct15(lat_near_spole, 0.0f), -30.1500f, 0.1f);
    check_near("dct32 near-S-pole clamp", mcu_geo_egm2008_dct32(lat_near_spole, 0.0f), -30.1500f, 0.1f);
    /* dct15 tile (9, 38) has nonzero AC on lower-triangle anti-diagonals d >= 15 */
    check_near("dct15 d>=B tile (9,38)", mcu_geo_egm2008_dct15(18.75f, 288.75f), -28.194f, 2.0f);
    /* dct32 tile (11, 126) starts a sub-row with a DC code longer than 32 bits */
    check_near("dct32 urice slow ubits tile (11,126)",
               mcu_geo_egm2008_dct32(59.3333f, 337.3333f), 61.146f, 0.5f);

#ifdef MCU_GEO_ENABLE_TEST_HOOKS
    /* @verifies REQ-TER-LLR-014, REQ-CORE-LLR-006, REQ-CORE-LLR-010 [normal, robustness] (test_egm2008_edge_cases) */
    /* Exercise retained guards & all paths on private internal helpers in mcu_geo_internal.h */
    check_near("internal wrap_lon_360_large NaN", mcu_geo_test_wrap_lon_360_large(nan_f), 0.0f, 0.0f);
    check_near("internal wrap_lon_360_large +725.5",
               mcu_geo_test_wrap_lon_360_large(725.5f), 5.5f, 1e-4f);
    check_near("internal wrap_lon_360_large -720.0",
               mcu_geo_test_wrap_lon_360_large(-720.0f), 0.0f, 1e-4f);
    check_near("internal wrap_lon_360_large -725.5",
               mcu_geo_test_wrap_lon_360_large(-725.5f), 354.5f, 1e-4f);
    check_near("internal wrap_lon_360_large 1e9",
               mcu_geo_test_wrap_lon_360_large(1e9f), 280.0f, 1e-3f);
    check_near("internal wrap_lon_360_large sub-ulp -1e-10",
               mcu_geo_test_wrap_lon_360_large(-1e-10f), 0.0f, 1e-6f);
    /* Exercise all mcu_geo_read_urice paths (k==0, fast k>0, slow ubits k>0, multi-word inv==0) */
    const uint32_t urice_k0_buf[2] = {0x00000007U, 0x00000000U}; /* three 1s + 0 -> 3 */
    uint32_t urice_pos = 0U;
    check_near("internal read_urice k==0",
               (float)mcu_geo_test_read_urice(urice_k0_buf, &urice_pos, 0U), 3.0f, 0.0f);
    check_near("internal read_urice k==0 pos", (float)urice_pos, 4.0f, 0.0f);
    const uint32_t urice_fast_buf[2] = {0x00000015U, 0x00000000U}; /* 1,0,101b (k=3) -> (1<<3)|5=13 */
    urice_pos = 0U;
    check_near("internal read_urice fast",
               (float)mcu_geo_test_read_urice(urice_fast_buf, &urice_pos, 3U), 13.0f, 0.0f);
    /* Slow ubits: 24 ones + 0 + 10-bit rem=0 => z=24, total=35 > 32 >= 25 (slow path in both avail=32 & avail=25) */
    const uint32_t urice_slow_buf[3] = {0x00ffffffU, 0x00000000U, 0x00000000U};
    urice_pos = 0U;
    check_near("internal read_urice slow ubits",
               (float)mcu_geo_test_read_urice(urice_slow_buf, &urice_pos, 10U), (float)(24U << 10U),
               0.0f);
    /* Multi-word inv==0: 33 ones + 0 + 2-bit rem=0 -> 33<<2 */
    const uint32_t urice_long_buf[3] = {0xffffffffU, 0x00000001U, 0x00000000U};
    urice_pos = 0U;
    check_near("internal read_urice inv==0",
               (float)mcu_geo_test_read_urice(urice_long_buf, &urice_pos, 2U), (float)(33U << 2U),
               0.0f);
#endif
}

static void check_true(const char *label, bool cond)
{
    if (!cond) {
#ifdef MCU_GEO_QEMU_TEST
        qemu_print("FAIL ");
        qemu_print(label);
        qemu_print("\n");
#else
        fprintf(stderr, "FAIL %s: expected true\n", label);
#endif
        failures++;
    }
}

typedef struct {
    const uint8_t *data;
    size_t len;
    uint32_t reads;
    int fail_after; /* < 0: never fail; >= 0: fail when reads == (uint32_t)fail_after */
} test_mem_reader_t;

static bool test_mem_read_cb(void *ctx, size_t offset_bytes, void *dst, size_t len_bytes)
{
    test_mem_reader_t *r = (test_mem_reader_t *)ctx;
    if (r->fail_after >= 0 && r->reads >= (uint32_t)r->fail_after) {
        return false;
    }
    if (offset_bytes > r->len || len_bytes > r->len - offset_bytes) {
        return false;
    }
    volatile uint8_t *d = (volatile uint8_t *)dst;
    const uint8_t *s = r->data + offset_bytes;
    for (size_t i = 0U; i < len_bytes; ++i) {
        d[i] = s[i];
    }
    r->reads++;
    return true;
}

/* ---- Compact synthetic MGT1 builder & reader fault injector (zero heap, zero libm) ------- */

typedef struct {
    uint32_t *words;
    size_t cap_words;
    uint32_t bit_pos;
} test_bw_t;

static void test_copy_u32(uint32_t *dst, const uint32_t *src, size_t n)
{
    volatile uint32_t *vd = dst;
    for (size_t i = 0U; i < n; ++i) {
        vd[i] = src[i];
    }
}

static void bw_init(test_bw_t *bw, uint32_t *words, size_t cap_words)
{
    bw->words = words;
    bw->cap_words = cap_words;
    bw->bit_pos = 0U;
    volatile uint32_t *vw = words;
    for (size_t i = 0U; i < cap_words; ++i) {
        vw[i] = 0U;
    }
}

static void bw_put_bits(test_bw_t *bw, uint32_t val, unsigned nbits)
{
    for (unsigned i = 0U; i < nbits; ++i) {
        uint32_t wi = bw->bit_pos >> 5U;
        if (wi < bw->cap_words) {
            if (((val >> i) & 1U) != 0U) {
                bw->words[wi] |= 1U << (bw->bit_pos & 31U);
            }
        }
        bw->bit_pos++;
    }
}

static void bw_put_ones(test_bw_t *bw, unsigned count)
{
    for (unsigned i = 0U; i < count; ++i) {
        bw_put_bits(bw, 1U, 1U);
    }
}

static void bw_put_zeros(test_bw_t *bw, unsigned count)
{
    bw->bit_pos += count;
}

static void bw_put_urice(test_bw_t *bw, uint32_t u, unsigned k)
{
    uint32_t q = u >> k;
    bw_put_ones(bw, (unsigned)q);
    bw_put_bits(bw, 0U, 1U);
    if (k != 0U) {
        bw_put_bits(bw, u & ((1U << k) - 1U), k);
    }
}

static void bw_put_rice(test_bw_t *bw, int32_t v, unsigned k)
{
    uint32_t u = (v >= 0) ? ((uint32_t)v << 1U) : (((uint32_t)(-(v + 1)) << 1U) | 1U);
    bw_put_urice(bw, u, k);
}

static void bw_put_ueg0(test_bw_t *bw, uint32_t step)
{
    /* step >= 1: z leading 0s, a 1, then z LSB-first bits of (step - 2^z). */
    unsigned z = 0U;
    uint32_t t = step;
    while (t > 1U) {
        t >>= 1U;
        z++;
    }
    bw_put_zeros(bw, z);
    bw_put_bits(bw, 1U, 1U);
    if (z != 0U) {
        bw_put_bits(bw, step & ((1U << z) - 1U), z);
    }
}

static void bw_put_sparse_entry(test_bw_t *bw, uint32_t step, int32_t val)
{
    bw_put_ueg0(bw, step);
    uint32_t mag = (val < 0) ? (uint32_t)(-val) : (uint32_t)val;
    uint32_t neg = (val < 0) ? 1U : 0U;
    bw_put_ueg0(bw, mag);
    bw_put_bits(bw, neg, 1U);
}

/* @verifies REQ-CORE-HLR-002, REQ-CORE-LLR-012, REQ-TER-LLR-014 [normal, robustness] (test_sparse_entry) */
static void test_sparse_entry(void)
{
#ifdef MCU_GEO_ENABLE_TEST_HOOKS
    /* Shortest entries: run 0, |v| = 1, sign. */
    unsigned step = 0U;
    float val = 0.0f;
    check_near("sparse +1 bits", (float)mcu_geo_test_sparse_entry(0x3U, &step, &val), 3.0f, 0.0f);
    check_near("sparse +1 step", (float)step, 1.0f, 0.0f);
    check_near("sparse +1 val", val, 1.0f, 0.0f);
    check_near("sparse -1 bits", (float)mcu_geo_test_sparse_entry(0x7U, &step, &val), 3.0f, 0.0f);
    check_near("sparse -1 val", val, -1.0f, 0.0f);

    /* Round trip against the bit writer up to the longest entry that fits a 32-bit peek
     * (z_run + z_mag = 14 gives 31 bits), with set bits after the entry that must not leak in. */
    static const uint32_t mags[] = {1U, 2U, 3U, 4U, 7U, 8U, 21U, 64U, 127U, 128U, 200U, 1000U, 4095U,
                                    8191U, 16383U};
    const size_t n_mags = sizeof(mags) / sizeof(mags[0]);
    for (size_t i = 0U; i < n_mags; ++i) {
        for (size_t j = 0U; j < (2U * n_mags); ++j) {
            uint32_t words[2];
            test_bw_t bw;
            int32_t v = ((j & 1U) != 0U) ? -(int32_t)mags[j / 2U] : (int32_t)mags[j / 2U];
            bw_init(&bw, words, 2U);
            bw_put_sparse_entry(&bw, mags[i], v);
            uint32_t len = bw.bit_pos;
            if (len <= 32U) {
                bw_put_ones(&bw, 32U - (unsigned)len);
                check_near("sparse bits", (float)mcu_geo_test_sparse_entry(words[0], &step, &val),
                           (float)len, 0.0f);
                check_near("sparse step", (float)step, (float)mags[i], 0.0f);
                check_near("sparse val", val, (float)v, 0.0f);
            }
        }
    }
#endif
}

static uint32_t bw_words_with_guard(const test_bw_t *bw)
{
    uint32_t payload_w = (bw->bit_pos + 31U) >> 5U;
    if (payload_w == 0U) {
        payload_w = 1U;
    }
    /* Ensure trailing zero guard word is clear. */
    if ((size_t)payload_w < bw->cap_words) {
        bw->words[payload_w] = 0U;
    }
    return payload_w + 1U;
}

typedef struct {
    int32_t lat_s_e7;
    int32_t lon_w_e7;
    uint32_t span_e7;
    uint32_t rows;
    uint32_t cols;
    uint32_t block_size;
    uint32_t sub_stride;
    uint32_t k_dc;
    uint32_t k_ac;
    uint32_t k_max;
    uint32_t flags;
    int32_t tile_min_q;
    int32_t tile_max_q;
    uint32_t q_step_mm;
    uint32_t q_dct_mm;
} test_mgt1_cfg_t;

/* Assemble MGT1 tile in `out_words`, returning total size in bytes. */
static size_t test_mgt1_pack(uint32_t *out_words, const test_mgt1_cfg_t *cfg,
                             const uint32_t *chk_off, size_t chk_count, const uint32_t *bit_words,
                             uint32_t n_bit_words)
{
    out_words[0] = MCU_GEO_TERRAIN_MAGIC;
    out_words[1] = (uint32_t)cfg->lat_s_e7;
    out_words[2] = (uint32_t)cfg->lon_w_e7;
    out_words[3] = cfg->span_e7;
    out_words[4] = ((uint32_t)cfg->rows << 16U) | (uint32_t)cfg->cols;
    out_words[5] = (uint32_t)cfg->block_size | ((uint32_t)cfg->sub_stride << 8U) |
                   ((uint32_t)(cfg->k_dc & 0x0fU) << 16U) |
                   ((uint32_t)(cfg->k_ac & 0x0fU) << 20U) |
                   ((uint32_t)(cfg->k_max & 0x0fU) << 24U) |
                   ((uint32_t)(cfg->flags & 0x0fU) << 28U);
    out_words[6] = ((uint32_t)(uint16_t)cfg->tile_max_q << 16U) | (uint32_t)(uint16_t)cfg->tile_min_q;
    out_words[7] = cfg->q_step_mm;
    out_words[8] = n_bit_words;
    out_words[9] = cfg->q_dct_mm;
    out_words[10] = 0U;
    out_words[11] = 0U;
    test_copy_u32(out_words + MCU_GEO_TERRAIN_HEADER_WORDS, chk_off, chk_count);
    test_copy_u32(out_words + MCU_GEO_TERRAIN_HEADER_WORDS + chk_count, bit_words, n_bit_words);
    size_t total_words = (size_t)MCU_GEO_TERRAIN_HEADER_WORDS + chk_count + (size_t)n_bit_words;
    size_t total_bytes = total_words * 4U;
    const uint8_t *bytes = (const uint8_t *)out_words;
    uint32_t crc = 0xffffffffU;
    /* Match MGT1 CRC-32: header words 0..10 + chk_off[] + bits[] */
    for (size_t i = 0U; i < (MCU_GEO_TERRAIN_HEADER_WORDS - 1U) * 4U; ++i) {
        crc ^= (uint32_t)bytes[i];
        for (unsigned b = 0U; b < 8U; ++b) {
            crc = (crc & 1U) ? ((crc >> 1U) ^ 0xedb88320U) : (crc >> 1U);
        }
    }
    for (size_t i = MCU_GEO_TERRAIN_HEADER_WORDS * 4U; i < total_bytes; ++i) {
        crc ^= (uint32_t)bytes[i];
        for (unsigned b = 0U; b < 8U; ++b) {
            crc = (crc & 1U) ? ((crc >> 1U) ^ 0xedb88320U) : (crc >> 1U);
        }
    }
    out_words[11] = crc ^ 0xffffffffU;
    return total_bytes;
}

typedef struct {
    const uint8_t *data;
    size_t len;
    uint32_t reads;
    int fail_on_read;    /* < 0: disabled; >= 0: fail when reads == fail_on_read */
    size_t fail_off_lo;  /* [fail_off_lo, fail_off_hi): fail any read overlapping range */
    size_t fail_off_hi;
} test_fault_reader_t;

static bool test_fault_read_cb(void *ctx, size_t offset_bytes, void *dst, size_t len_bytes)
{
    test_fault_reader_t *r = (test_fault_reader_t *)ctx;
    if (r->fail_on_read >= 0 && r->reads == (uint32_t)r->fail_on_read) {
        r->reads++;
        return false;
    }
    if (r->fail_off_hi > r->fail_off_lo && offset_bytes < r->fail_off_hi &&
        offset_bytes + len_bytes > r->fail_off_lo) {
        r->reads++;
        return false;
    }
    if (offset_bytes > r->len || len_bytes > r->len - offset_bytes) {
        return false;
    }
    volatile uint8_t *d = (volatile uint8_t *)dst;
    const uint8_t *s = r->data + offset_bytes;
    for (size_t i = 0U; i < len_bytes; ++i) {
        d[i] = s[i];
    }
    r->reads++;
    return true;
}

/* @verifies REQ-TER-HLR-001, REQ-TER-HLR-002, REQ-TER-HLR-003 [normal, robustness] (test_terrain) */
/* @verifies REQ-TER-LLR-001, REQ-TER-LLR-002, REQ-TER-LLR-003, REQ-TER-LLR-004, REQ-TER-LLR-005, REQ-TER-LLR-015, REQ-TER-LLR-016, REQ-TER-LLR-017, REQ-TER-LLR-018 [normal, robustness] (test_terrain) */
static void test_terrain(void)
{
    /* Tile 1: 24x24, B=8, s=2, [34..35N, -120..-119E], q=2 m ceil, HAS_BMAX=1 (3 const, 2 med, 4 slope). */
    static const uint32_t tile1_words[58] = {
        0x3154474dU, 0x1443fd00U, 0xb8797400U, 0x00989680U, 0x00180018U, 0x36670208U, 0x02c6ffefU, 0x000007d0U,
        0x00000028U, 0x00000000U, 0x07ea0202U, 0xe234cba4U, 0x00000000U, 0x00000064U, 0x00000096U, 0x00000289U,
        0x000002f7U, 0x00000459U, 0x29000042U, 0x80900e12U, 0x20e49044U, 0x2cb67219U, 0x1fde3871U, 0xdd1fe4eaU,
        0x15ac78a2U, 0xef3eaab3U, 0x89cd8105U, 0x0fb65cc0U, 0x48d00ea2U, 0x14ab2615U, 0x910b7145U, 0xbf83fa1eU,
        0x62c1a708U, 0x2f0b72f4U, 0xa40f80b8U, 0x103c72d2U, 0x80af1080U, 0x03371ad7U, 0x5d796800U, 0xe85d0280U,
        0xf150f439U, 0x643c71e3U, 0xf5112000U, 0x09fb9dc5U, 0x03de5ba6U, 0x00c912f1U, 0x64258274U, 0xd20fba88U,
        0x1a22144cU, 0x8dc2ed45U, 0x154e65d5U, 0x0260ea39U, 0xc6dd2541U, 0xf0a517f2U, 0x84108210U, 0x08210420U,
        0x00000001U, 0x00000000U,
    };
    /* Tile 2: 16x16, B=8, s=1, [-10..-9S, +179.5..-179.5W] (antimeridian), q=2 m, HAS_BMAX=0. */
    static const uint32_t tile2_words[23] = {
        0x3154474dU, 0xfa0a1f00U, 0x6afd86c0U, 0x00989680U, 0x00100010U, 0x20460108U, 0x00c8fff6U, 0x000007d0U,
        0x00000007U, 0x00000000U, 0x00030301U, 0xcbca9d52U, 0x00000000U, 0x0000000cU, 0x00000071U, 0x0000007eU,
        0x93e63026U, 0x19053824U, 0x92674a35U, 0xc003dce9U, 0x9c290763U, 0x00006f01U, 0x00000000U,
    };
    /* Tile 3 base: 15x15, B=15, s=1, [34..35N, -120..-119E], q=8 m ceil, HAS_BMAX=1. */
    static const uint32_t base3_words[16] = {
        0x3154474dU, 0x1443fd00U, 0xb8797400U, 0x00989680U, 0x000f000fU, 0x7534010fU, 0x0053000dU, 0x00001f40U,
        0x00000003U, 0x00000000U, 0x00010404U, 0xd275dd78U, 0x00000000U, 0x8296cce9U, 0x00000036U, 0x00000000U,
    };
    /* Tile 3 residual: 60x60, B=30, s=2, HAS_BASE=1, q=8 m, q_dct=12 m (SKIP, SPARSE_FIX, DCT_GUARD, DPCM_MED). */
    static const uint32_t res3_words[158] = {
        0x3154474dU, 0x1443fd00U, 0xb8797400U, 0x00989680U, 0x003c003cU, 0xa090021eU, 0x005a000dU, 0x00001f40U,
        0x00000090U, 0x00002ee0U, 0x00010404U, 0x7b8950b8U, 0x00000000U, 0x00000059U, 0x20222800U, 0x48f80287U,
        0x2021d402U, 0x0a81263aU, 0xe2471687U, 0x06f0ce15U, 0x30008378U, 0x8da7fd9aU, 0x29a62643U, 0xd58069afU,
        0xdc702de7U, 0x94336b07U, 0xb735025cU, 0xb96e33e8U, 0x19531e37U, 0x2ba9cba0U, 0x691476daU, 0x5a6c5801U,
        0x7d872c6dU, 0x0fb0c3dcU, 0x66225f93U, 0x23c1b74dU, 0x19805479U, 0xb169eaa9U, 0x996923a0U, 0x1cb0945bU,
        0x9f610914U, 0x5c8d8baaU, 0xe6cf271aU, 0xa7ec5651U, 0x8d876e35U, 0x81201c02U, 0x3a41d081U, 0x19455925U,
        0x27d0c302U, 0xfb8b601bU, 0x8902a810U, 0x3c6c5076U, 0x4a9d400aU, 0x531925c0U, 0xa24da483U, 0x1e868586U,
        0x0a60b2a4U, 0x91110cb4U, 0xaa599430U, 0x030b8f63U, 0x56e7e870U, 0xf685870aU, 0x21e8d169U, 0xa5b94943U,
        0xb0c13536U, 0x2cc932d8U, 0x73686452U, 0xc7591175U, 0xc50189aaU, 0x2db73910U, 0xb11c0d36U, 0x9053aa69U,
        0x347a4089U, 0xae2771a6U, 0x8c134339U, 0x54edd049U, 0x6d92db83U, 0x4482495cU, 0x30e28493U, 0x5281f154U,
        0x5925516dU, 0x9ee23693U, 0x3d0cbcfaU, 0x4c943532U, 0xf80b5985U, 0xb7d9442cU, 0x99736d38U, 0xda495621U,
        0x84da6b02U, 0xc1d30746U, 0xc65b4397U, 0x40f82d64U, 0x3635e749U, 0x91815cb5U, 0x2b4b60a0U, 0xa125a163U,
        0x13532ab5U, 0x636cf560U, 0x1a79b887U, 0x1c4c3169U, 0x02a7b92bU, 0xd9002cb1U, 0x41183ee7U, 0x59665b44U,
        0x88dd043aU, 0xc3901d85U, 0x6d36c136U, 0x08b353a3U, 0xeb9f25a5U, 0xa4a590b8U, 0xda3eef3aU, 0x06586502U,
        0xd643c51aU, 0x13b9f781U, 0xe19cf599U, 0xdb34d6b0U, 0x2591b812U, 0xe12c8358U, 0x9632cb70U, 0x3400f698U,
        0x8c9b792bU, 0xdc036a93U, 0x24f45846U, 0x17148a40U, 0x5070a2c4U, 0x4e6178b7U, 0xbcf1a22dU, 0xbccbe516U,
        0x01640464U, 0x675ee475U, 0xaa0a7de1U, 0x4e499aa6U, 0xa04e5f3aU, 0x9cb24ed2U, 0x00eb4c2aU, 0x31c5cd80U,
        0x1c7617b0U, 0x52885b05U, 0x4407b0a3U, 0x16680a9bU, 0x605a8852U, 0x2d45419fU, 0x9365ad4cU, 0xcbc4a3a9U,
        0xaa280658U, 0x2590741cU, 0x2585d205U, 0xb8322c75U, 0x525d6479U, 0x571065e6U, 0xe0f0d4a1U, 0x0dd4d88bU,
        0x5f43a36bU, 0x0e1b0f06U, 0x285b9426U, 0x40634c50U, 0x0006d509U, 0x00000000U,
    };
    /* Tile 3b residual: 15x15, B=15, s=1, HAS_BASE=1, HAS_BMAX=1, DCT_GUARD (odd-B cosine path). */
    static const uint32_t res15_words[19] = {
        0x3154474dU, 0x1443fd00U, 0xb8797400U, 0x00989680U, 0x000f000fU, 0xb066010fU, 0x0054000dU, 0x00001f40U,
        0x00000006U, 0x00002ee0U, 0x00010404U, 0xb76bef55U, 0x00000000U, 0x2b4fcb43U, 0xc8851196U, 0x4af9a116U,
        0x60245c69U, 0x0000004cU, 0x00000000U,
    };
    /* Float longitude regression tile: 0.1 deg [34.3..34.4N, -118.6..-118.5E], 360x360, B=30,
     * col 0..155 = 650 m, col 156..359 = 852 m.  Tests (34.3409729f, -118.5566635f) => col 156. */
    static const uint32_t lonreg_words[135] = {
        0x3154474dU, 0x1471c3c0U, 0xb94f1380U, 0x000f4240U, 0x01680168U, 0x3307041eU, 0x01aa0145U, 0x000007d0U,
        0x00000057U, 0x00000000U, 0x00010202U, 0xcc4515c0U, 0x00000000U, 0x00000039U, 0x000000abU, 0x000000e5U,
        0x0000011eU, 0x00000190U, 0x000001caU, 0x00000203U, 0x00000275U, 0x000002afU, 0x000002e8U, 0x0000035aU,
        0x00000394U, 0x000003cdU, 0x0000043fU, 0x00000479U, 0x000004b2U, 0x00000524U, 0x0000055eU, 0x00000597U,
        0x00000609U, 0x00000643U, 0x0000067cU, 0x000006eeU, 0x00000728U, 0x00000761U, 0x000007d3U, 0x0000080dU,
        0x00000846U, 0x000008b8U, 0x000008f2U, 0x0000092bU, 0x0000099dU, 0x000009d7U, 0x00000a10U, 0x00000a82U,
        0x0000029fU, 0x3e000000U, 0x7ff80005U, 0x81fffffdU, 0x01294b02U, 0x0151f800U, 0x00000000U, 0x000053e0U,
        0xc0000000U, 0xff0000a7U, 0x3fffffafU, 0x25296050U, 0x2a3f0000U, 0x00000000U, 0x000a7c00U, 0x00000000U,
        0xe00014f8U, 0xfffff5ffU, 0xa52c0a07U, 0x47e00004U, 0x00000005U, 0x014f8000U, 0x00000000U, 0x00029f00U,
        0xfffebffcU, 0xa58140ffU, 0xfc000094U, 0x000000a8U, 0x29f00000U, 0x00000000U, 0x0053e000U, 0xffd7ff80U,
        0xb0281fffU, 0x80001294U, 0x0000151fU, 0x3e000000U, 0x00000005U, 0x0a7c0000U, 0xfafff000U, 0x0503ffffU,
        0x00025296U, 0x0002a3f0U, 0xc0000000U, 0x000000a7U, 0x4f800000U, 0x5ffe0001U, 0xa07fffffU, 0x004a52c0U,
        0x00547e00U, 0x00000000U, 0x000014f8U, 0xf0000000U, 0xffc00029U, 0x0fffffebU, 0x094a5814U, 0x0a8fc000U,
        0x00000000U, 0x00029f00U, 0x00000000U, 0xf800053eU, 0xfffffd7fU, 0x294b0281U, 0x51f80001U, 0x00000001U,
        0x0053e000U, 0x00000000U, 0x0000a7c0U, 0xffffafffU, 0x2960503fU, 0x3f000025U, 0x0000002aU, 0x0a7c0000U,
        0x00000000U, 0x0014f800U, 0xfff5ffe0U, 0x2c0a07ffU, 0xe00004a5U, 0x00000547U, 0x4f800000U, 0x00000001U,
        0x029f0000U, 0xfebffc00U, 0x8140ffffU, 0x000094a5U, 0x0000a8fcU, 0x00000000U, 0x00000000U,
    };

    mcu_geo_terrain_t t1;
    check_true("terrain verify_crc tile1", mcu_geo_terrain_verify_crc(tile1_words, sizeof(tile1_words)));
    check_true("terrain open tile1", mcu_geo_terrain_open(tile1_words, sizeof(tile1_words), &t1));
    check_true("terrain tile1 dims", t1.rows == 24U && t1.cols == 24U && t1.block_size == 8U);
    check_true("terrain tile1 q_step exact", t1.q_step_m == 2.0f);
    check_true("terrain tile1 minmax", t1.tile_min_q == -17 && t1.tile_max_q == 710);
    check_true("terrain tile1 provenance",
               t1.source_model == MCU_GEO_TERRAIN_SRC_MAPZEN_SKADI &&
                   t1.geoid_model == MCU_GEO_TERRAIN_GEOID_EGM96_5 && t1.source_version == 2026U &&
                   t1.crc32 == 0xe234cba4U);

    /* Exact cell center queries covering CONST, MED, SLOPE, skipped and checkpoint blocks */
    static const struct {
        unsigned r, c;
        float exp_m;
    } pts1[] = {
        { 0U,  0U,  -34.0f},
        { 4U, 12U,  120.0f},
        { 6U, 14U,   48.0f},
        { 0U, 23U,  354.0f},
        { 7U, 23U,  564.0f},
        {12U,  4U, 1420.0f},
        {10U, 10U,  500.0f},
        {14U, 22U,   90.0f},
        {23U, 23U,  426.0f},
    };
    for (size_t i = 0; i < sizeof(pts1) / sizeof(pts1[0]); ++i) {
        int32_t lat_e7 = 350000000 - (int32_t)((pts1[i].r * 2U + 1U) * 10000000U / 48U);
        int32_t lon_e7 = -1200000000 + (int32_t)((pts1[i].c * 2U + 1U) * 10000000U / 48U);
        float h = 0.0f;
        check_true("terrain tile1 hae_e7", mcu_geo_terrain_hae_e7_m(&t1, lat_e7, lon_e7, &h));
        check_near("terrain tile1 hae_e7 val", h, pts1[i].exp_m, 1e-4f);
    }

    /* Exact closed-boundary corners + float wrapper + +360 lon wrap */
    float h = 0.0f;
    check_true("terrain north-west edge", mcu_geo_terrain_hae_e7_m(&t1, 350000000, -1200000000, &h));
    check_near("terrain north-west val", h, -34.0f, 1e-4f);
    check_true("terrain south-east edge", mcu_geo_terrain_hae_e7_m(&t1, 340000000, -1190000000, &h));
    check_near("terrain south-east val", h, 426.0f, 1e-4f);
    check_true("terrain float wrapper +360",
               mcu_geo_terrain_hae_m(&t1, 34.4791667f, 240.1875f, &h)); /* cell (12, 4) */
    check_near("terrain float wrapper val", h, 1420.0f, 1e-4f);

    /* Float longitude precision regression: (34.3409729f, -118.5566635f) must not drift across col 156/155 */
    mcu_geo_terrain_t tlon;
    check_true("terrain open lonreg", mcu_geo_terrain_open(lonreg_words, sizeof(lonreg_words), &tlon));
    float h_flt = 0.0f;
    float h_e7 = 0.0f;
    check_true("terrain lonreg hae_m", mcu_geo_terrain_hae_m(&tlon, 34.3409729f, -118.5566635f, &h_flt));
    check_true("terrain lonreg hae_e7_m", mcu_geo_terrain_hae_e7_m(&tlon, 343409729, -1185566635, &h_e7));
    check_near("terrain lonreg exact 852m", h_flt, 852.0f, 1e-4f);
    check_near("terrain lonreg flt == e7", h_flt, h_e7, 1e-6f);

    /* Out-of-bounds and non-finite rejection */
    union {
        uint32_t u;
        float f;
    } nan_u, inf_u;
    nan_u.u = 0x7fc00000U;
    inf_u.u = 0x7f800000U;
    check_true("terrain oob south", !mcu_geo_terrain_hae_e7_m(&t1, 339999999, -1195000000, &h));
    check_true("terrain oob north", !mcu_geo_terrain_hae_e7_m(&t1, 350000001, -1195000000, &h));
    check_true("terrain oob west", !mcu_geo_terrain_hae_e7_m(&t1, 345000000, -1200000001, &h));
    check_true("terrain oob east", !mcu_geo_terrain_hae_e7_m(&t1, 345000000, -1189999999, &h));
    check_true("terrain NaN lat", !mcu_geo_terrain_hae_m(&t1, nan_u.f, -119.5f, &h));
    check_true("terrain Inf lon", !mcu_geo_terrain_hae_m(&t1, 34.5f, inf_u.f, &h));

    /* O(1) inline block max and TAWS box max (including clipping & full-tile fast path) */
    float bm = 0.0f;
    check_true("terrain bmax(0,0)", mcu_geo_terrain_block_max_e7_m(&t1, 349000000, -1199000000, &bm));
    check_near("terrain bmax(0,0) val", bm, -34.0f, 1e-4f);
    check_true("terrain bmax(0,1)", mcu_geo_terrain_block_max_e7_m(&t1, 349000000, -1195000000, &bm));
    check_near("terrain bmax(0,1) val", bm, 120.0f, 1e-4f);
    check_true("terrain bmax(0,2)", mcu_geo_terrain_block_max_m(&t1, 34.9f, -119.1f, &bm));
    check_near("terrain bmax(0,2) val", bm, 564.0f, 1e-4f);
    check_true("terrain bmax(1,0)", mcu_geo_terrain_block_max_e7_m(&t1, 345000000, -1199000000, &bm));
    check_near("terrain bmax(1,0) val", bm, 1420.0f, 1e-4f);
    check_true("terrain box top-left 2 blks",
               mcu_geo_terrain_box_max_e7_m(&t1, 348000000, 349500000, -1199500000, -1195000000, &bm));
    check_near("terrain box top-left val", bm, 120.0f, 1e-4f);
    check_true("terrain box clipped west",
               mcu_geo_terrain_box_max_e7_m(&t1, 344000000, 346000000, -1205000000, -1198000000, &bm));
    check_near("terrain box clipped val", bm, 1420.0f, 1e-4f);
    check_true("terrain box full-tile fast path",
               mcu_geo_terrain_box_max_e7_m(&t1, 330000000, 360000000, -1210000000, -1180000000, &bm));
    check_near("terrain box full-tile val", bm, 1420.0f, 1e-4f);
    check_true("terrain box disjoint",
               !mcu_geo_terrain_box_max_e7_m(&t1, 340000000, 350000000, -1220000000, -1210000000, &bm));
    check_true("terrain box swapped lat",
               !mcu_geo_terrain_box_max_e7_m(&t1, 348000000, 342000000, -1198000000, -1192000000, &bm));
    check_true("terrain box swapped lon",
               !mcu_geo_terrain_box_max_e7_m(&t1, 342000000, 348000000, -1192000000, -1198000000, &bm));

    /* Full decode_block and decode_tile consistency against point queries */
    int16_t blk[64];
    static int16_t t1_full[24 * 24];
    check_true("terrain decode_tile t1", mcu_geo_terrain_decode_tile(&t1, t1_full));
    for (unsigned tr = 0U; tr < 3U; ++tr) {
        for (unsigned tc = 0U; tc < 3U; ++tc) {
            check_true("terrain decode_block", mcu_geo_terrain_decode_block(&t1, tr, tc, blk));
            unsigned r = tr * 8U + 5U;
            unsigned c = tc * 8U + 3U;
            check_true("terrain tile vs blk", t1_full[r * 24U + c] == blk[5U * 8U + 3U]);
            int32_t lat_e7 = 350000000 - (int32_t)((r * 2U + 1U) * 10000000U / 48U);
            int32_t lon_e7 = -1200000000 + (int32_t)((c * 2U + 1U) * 10000000U / 48U);
            check_true("terrain blk vs pt", mcu_geo_terrain_hae_e7_m(&t1, lat_e7, lon_e7, &h));
            check_near("terrain blk vs pt val", h, (float)blk[5U * 8U + 3U] * t1.q_step_m, 1e-4f);
        }
    }
    check_true("terrain decode_block oob", !mcu_geo_terrain_decode_block(&t1, 3U, 0U, blk));

    /* Tile 2: antimeridian crossing (+179.5 E .. -179.5 W) and HAS_BMAX=0 fallback */
    mcu_geo_terrain_t t2;
    check_true("terrain open tile2", mcu_geo_terrain_open(tile2_words, sizeof(tile2_words), &t2));
    check_true("terrain antimeridian east side",
               mcu_geo_terrain_hae_e7_m(&t2, -96562500, 1797187500, &h)); /* cell (10, 3) */
    check_near("terrain antimeridian east val", h, 64.0f, 1e-4f);
    check_true("terrain antimeridian west side",
               mcu_geo_terrain_hae_e7_m(&t2, -92812500, -1797187500, &h)); /* cell (4, 12) */
    check_near("terrain antimeridian west val", h, 200.0f, 1e-4f);
    check_true("terrain nobmax block_max(0,1)",
               mcu_geo_terrain_block_max_e7_m(&t2, -92812500, -1797187500, &bm));
    check_near("terrain nobmax block_max(0,1) val", bm, 280.0f, 1e-4f);
    check_true("terrain antimeridian box_max",
               mcu_geo_terrain_box_max_e7_m(&t2, -99000000, -91000000, 1796000000, -1799000000, &bm));
    check_near("terrain antimeridian box_max val", bm, 400.0f, 1e-4f);

    /* Pyramid base + residual pair (B=30 SKIP/SPARSE_FIX/DCT_GUARD/DPCM_MED & B=15 DCT+HAS_BMAX) */
    mcu_geo_terrain_t b3, r3_c, r3_u, r15_c, r15_u;
    static int16_t b3_cache[15 * 15];
    static float blk_m[30 * 30];
    static float blk_m_u[30 * 30];
    check_true("terrain open base3", mcu_geo_terrain_open(base3_words, sizeof(base3_words), &b3));
    check_true("terrain decode_tile base3", mcu_geo_terrain_decode_tile(&b3, b3_cache));
    /* Standalone open() MUST reject HAS_BASE, and open_with_base() MUST reject standalone or OOB base */
    check_true("terrain open rejects HAS_BASE", !mcu_geo_terrain_open(res3_words, sizeof(res3_words), &r3_c));
    check_true("terrain open_with_base rejects standalone",
               !mcu_geo_terrain_open_with_base(tile1_words, sizeof(tile1_words), &b3, b3_cache, &r3_c));
    check_true("terrain open_with_base rejects mismatched base",
               !mcu_geo_terrain_open_with_base(res3_words, sizeof(res3_words), &t2, NULL, &r3_c));
    check_true("terrain open_with_base r3 cached",
               mcu_geo_terrain_open_with_base(res3_words, sizeof(res3_words), &b3, b3_cache, &r3_c));
    check_true("terrain open_with_base r3 uncached",
               mcu_geo_terrain_open_with_base(res3_words, sizeof(res3_words), &b3, NULL, &r3_u));
    check_true("terrain open_with_base r15 cached",
               mcu_geo_terrain_open_with_base(res15_words, sizeof(res15_words), &b3, b3_cache, &r15_c));
    check_true("terrain open_with_base r15 uncached",
               mcu_geo_terrain_open_with_base(res15_words, sizeof(res15_words), &b3, NULL, &r15_u));
    check_true("terrain decode_block rejects HAS_BASE", !mcu_geo_terrain_decode_block(&r3_c, 0U, 0U, blk));

    static const struct {
        unsigned r, c;
        float exp_m;
    } pts3[] = {
        { 4U,  4U, 129.0f},
        { 5U, 35U, 283.0f},
        {10U, 40U, 309.0f},
        {40U, 10U, 416.5347f},
        {45U, 15U, 416.9267f},
        {55U, 25U, 484.2346f},
        {35U, 35U, 447.0f},
        {58U, 58U, 672.0f},
    };
    for (size_t i = 0; i < sizeof(pts3) / sizeof(pts3[0]); ++i) {
        int32_t lat_e7 = 350000000 - (int32_t)((pts3[i].r * 2U + 1U) * 10000000U / 120U);
        int32_t lon_e7 = -1200000000 + (int32_t)((pts3[i].c * 2U + 1U) * 10000000U / 120U);
        float hc = 0.0f, hu = 0.0f;
        check_true("terrain r3 cached hae", mcu_geo_terrain_hae_e7_m(&r3_c, lat_e7, lon_e7, &hc));
        check_true("terrain r3 uncached hae", mcu_geo_terrain_hae_e7_m(&r3_u, lat_e7, lon_e7, &hu));
        check_near("terrain r3 cached val", hc, pts3[i].exp_m, 0.01f);
        check_near("terrain r3 cached == uncached", hc, hu, 1e-5f);
    }

    /* Full decode_block_m across all 4 residual modes + cached vs uncached parity + block_max fallback */
    static const float r3_exp_bmax[4] = {379.0f, 503.0f, 549.8204f, 717.0f};
    for (unsigned tr = 0U; tr < 2U; ++tr) {
        for (unsigned tc = 0U; tc < 2U; ++tc) {
            check_true("terrain r3 decode_block_m c", mcu_geo_terrain_decode_block_m(&r3_c, tr, tc, blk_m));
            check_true("terrain r3 decode_block_m u", mcu_geo_terrain_decode_block_m(&r3_u, tr, tc, blk_m_u));
            for (unsigned i = 0U; i < 900U; ++i) {
                check_near("terrain r3 blk_m c == u", blk_m[i], blk_m_u[i], 1e-5f);
            }
            int32_t lat_e7 = 350000000 - (int32_t)((tr * 30U + 15U) * 10000000U / 60U);
            int32_t lon_e7 = -1200000000 + (int32_t)((tc * 30U + 15U) * 10000000U / 60U);
            check_true("terrain r3 block_max", mcu_geo_terrain_block_max_e7_m(&r3_c, lat_e7, lon_e7, &bm));
            check_near("terrain r3 block_max val", bm, r3_exp_bmax[tr * 2U + tc], 0.02f);
        }
    }

    /* B=15 DCT_GUARD odd-size middle symmetry (7, 7) + HAS_BASE + HAS_BMAX O(1) max */
    float h15c = 0.0f, h15u = 0.0f;
    check_true("terrain r15 center c", mcu_geo_terrain_hae_e7_m(&r15_c, 345000000, -1195000000, &h15c));
    check_true("terrain r15 center u", mcu_geo_terrain_hae_e7_m(&r15_u, 345000000, -1195000000, &h15u));
    check_near("terrain r15 center val", h15c, 434.9019f, 0.01f);
    check_near("terrain r15 c == u", h15c, h15u, 1e-5f);
    check_true("terrain r15 decode_block_m", mcu_geo_terrain_decode_block_m(&r15_c, 0U, 0U, blk_m));
    check_near("terrain r15 blk_m[7,7]", blk_m[7U * 15U + 7U], h15c, 0.01f);
    check_true("terrain r15 bmax", mcu_geo_terrain_block_max_e7_m(&r15_c, 345000000, -1195000000, &bm));
    check_near("terrain r15 bmax val", bm, 672.0f, 1e-4f);

    /* Exact q_step_m and q_dct_m float32 rounding (regression for * 1e-3f 1-ULP error) */
    check_true("terrain r3 q_dct exact 12.0f", r3_c.q_dct_m == 12.0f);
    static const struct {
        uint32_t mm;
        float exp_m;
    } q_exact[] = {
        {  750U,  0.75f},
        { 1500U,  1.5f},
        { 2000U,  2.0f},
        { 3000U,  3.0f},
        { 6000U,  6.0f},
        { 7000U,  7.0f},
        { 8000U,  8.0f},
        {12000U, 12.0f},
    };
    uint32_t qmut[23];
    volatile uint32_t *vqmut = qmut;
    for (size_t i = 0U; i < 23U; ++i) {
        vqmut[i] = tile2_words[i];
    }
    for (size_t i = 0U; i < sizeof(q_exact) / sizeof(q_exact[0]); ++i) {
        qmut[7] = q_exact[i].mm;
        qmut[9] = q_exact[i].mm;
        mcu_geo_terrain_t qt;
        check_true("terrain q_exact open", mcu_geo_terrain_open(qmut, sizeof(qmut), &qt));
        check_true("terrain q_step_m exact bit", qt.q_step_m == q_exact[i].exp_m);
        check_true("terrain q_dct_m exact bit", qt.q_dct_m == q_exact[i].exp_m);
    }

    /* CRC32 verification (buffer + streaming reader) + exhaustive single-byte corruption test */
    test_mem_reader_t t2_rdr = {(const uint8_t *)tile2_words, sizeof(tile2_words), 0U, -1};
    test_mem_reader_t r3_rdr = {(const uint8_t *)res3_words, sizeof(res3_words), 0U, -1};
    check_true("terrain verify_crc tile2", mcu_geo_terrain_verify_crc(tile2_words, sizeof(tile2_words)));
    check_true("terrain verify_crc base3", mcu_geo_terrain_verify_crc(base3_words, sizeof(base3_words)));
    check_true("terrain verify_crc res3", mcu_geo_terrain_verify_crc(res3_words, sizeof(res3_words)));
    check_true("terrain verify_crc res15", mcu_geo_terrain_verify_crc(res15_words, sizeof(res15_words)));
    check_true("terrain verify_crc lonreg", mcu_geo_terrain_verify_crc(lonreg_words, sizeof(lonreg_words)));
    check_true("terrain verify_crc_reader tile2",
               mcu_geo_terrain_verify_crc_reader(test_mem_read_cb, &t2_rdr, sizeof(tile2_words)));
    check_true("terrain verify_crc_reader res3",
               mcu_geo_terrain_verify_crc_reader(test_mem_read_cb, &r3_rdr, sizeof(res3_words)));

    /* Trailing flash padding past exact tile length must still pass CRC32 */
    uint32_t pad_t2[25];
    volatile uint32_t *vpad = pad_t2;
    for (size_t i = 0U; i < 23U; ++i) {
        vpad[i] = tile2_words[i];
    }
    vpad[23] = 0xffffffffU;
    vpad[24] = 0xdeadbeefU;
    check_true("terrain verify_crc ignores trailing pad",
               mcu_geo_terrain_verify_crc(pad_t2, sizeof(pad_t2)));

    /* Every single byte corruption across header, CRC, checkpoints, and bitstream MUST fail CRC32 */
    uint32_t mut[23];
    volatile uint32_t *vmut = mut;
    for (size_t i = 0U; i < 23U; ++i) {
        vmut[i] = tile2_words[i];
    }
    for (size_t bi = 0U; bi < sizeof(mut); ++bi) {
        uint8_t *mb = (uint8_t *)mut;
        mb[bi] ^= 0x04U;
        test_mem_reader_t bad_r = {mb, sizeof(mut), 0U, -1};
        check_true("terrain verify_crc catches byte flip", !mcu_geo_terrain_verify_crc(mut, sizeof(mut)));
        check_true("terrain verify_crc_reader catches byte flip",
                   !mcu_geo_terrain_verify_crc_reader(test_mem_read_cb, &bad_r, sizeof(mut)));
        mb[bi] ^= 0x04U;
    }

    /* Windowed storage reader tests (minimal 64 B window forcing refills + 256 B cached window) */
    uint32_t win_min_base[16]; /* exact MCU_GEO_TERRAIN_MIN_WINDOW_BYTES = 64 B */
    uint32_t win_min_res[16];  /* exact 64 B window forces frequent sliding refills on res3 */
    uint32_t win_t1[64];       /* 256 B window for tile1 */
    test_mem_reader_t rdr_t1 = {(const uint8_t *)tile1_words, sizeof(tile1_words), 0U, -1};
    test_mem_reader_t rdr_b3 = {(const uint8_t *)base3_words, sizeof(base3_words), 0U, -1};
    test_mem_reader_t rdr_r3 = {(const uint8_t *)res3_words, sizeof(res3_words), 0U, -1};
    mcu_geo_terrain_t t1_r, b3_r, r3_r;
    check_true("terrain open_reader tile1",
               mcu_geo_terrain_open_reader(test_mem_read_cb, &rdr_t1, sizeof(tile1_words), win_t1,
                                           sizeof(win_t1), &t1_r));
    check_true("terrain open_reader base3",
               mcu_geo_terrain_open_reader(test_mem_read_cb, &rdr_b3, sizeof(base3_words),
                                           win_min_base, sizeof(win_min_base), &b3_r));
    check_true("terrain open_with_base_reader res3",
               mcu_geo_terrain_open_with_base_reader(test_mem_read_cb, &rdr_r3, sizeof(res3_words),
                                                     win_min_res, sizeof(win_min_res), &b3_r, NULL,
                                                     &r3_r));

    /* Windowed standalone decode_tile + box_max + consecutive cached point queries */
    static int16_t t1_r_full[24 * 24];
    check_true("terrain reader decode_tile t1", mcu_geo_terrain_decode_tile(&t1_r, t1_r_full));
    for (unsigned i = 0U; i < 24U * 24U; ++i) {
        check_true("terrain reader t1 == mmap", t1_r_full[i] == t1_full[i]);
    }
    check_true("terrain reader box_max t1",
               mcu_geo_terrain_box_max_e7_m(&t1_r, 344000000, 346000000, -1205000000, -1198000000,
                                            &bm));
    check_near("terrain reader box_max t1 val", bm, 1420.0f, 1e-4f);
    /* Consecutive queries in same checkpoint run should reuse window cache with 0 extra reads */
    float hr0 = 0.0f, hr1 = 0.0f;
    check_true("terrain reader t1 pt0", mcu_geo_terrain_hae_e7_m(&t1_r, 349000000, -1199000000, &hr0));
    uint32_t reads_before = rdr_t1.reads;
    check_true("terrain reader t1 pt1 cached",
               mcu_geo_terrain_hae_e7_m(&t1_r, 349000000, -1198500000, &hr1));
    check_true("terrain reader cache hit 0 reads", rdr_t1.reads == reads_before);

    /* Windowed pyramid residual (64 B min window) across all 4 modes + DCT streaming block_max */
    for (size_t i = 0U; i < sizeof(pts3) / sizeof(pts3[0]); ++i) {
        int32_t lat_e7 = 350000000 - (int32_t)((pts3[i].r * 2U + 1U) * 10000000U / 120U);
        int32_t lon_e7 = -1200000000 + (int32_t)((pts3[i].c * 2U + 1U) * 10000000U / 120U);
        float hc = 0.0f, hr = 0.0f;
        check_true("terrain r3 mmap pt", mcu_geo_terrain_hae_e7_m(&r3_c, lat_e7, lon_e7, &hc));
        check_true("terrain r3 reader pt", mcu_geo_terrain_hae_e7_m(&r3_r, lat_e7, lon_e7, &hr));
        check_near("terrain r3 reader == mmap", hr, hc, 1e-5f);
    }
    for (unsigned tr = 0U; tr < 2U; ++tr) {
        for (unsigned tc = 0U; tc < 2U; ++tc) {
            check_true("terrain r3 mmap blk", mcu_geo_terrain_decode_block_m(&r3_c, tr, tc, blk_m));
            check_true("terrain r3 reader blk",
                       mcu_geo_terrain_decode_block_m(&r3_r, tr, tc, blk_m_u));
            for (unsigned i = 0U; i < 900U; ++i) {
                check_near("terrain r3 reader blk == mmap", blk_m_u[i], blk_m[i], 1e-5f);
            }
            int32_t lat_e7 = 350000000 - (int32_t)((tr * 30U + 15U) * 10000000U / 60U);
            int32_t lon_e7 = -1200000000 + (int32_t)((tc * 30U + 15U) * 10000000U / 60U);
            float bm_r = 0.0f;
            check_true("terrain r3 reader bmax",
                       mcu_geo_terrain_block_max_e7_m(&r3_r, lat_e7, lon_e7, &bm_r));
            check_near("terrain r3 reader bmax val", bm_r, r3_exp_bmax[tr * 2U + tc], 0.02f);
        }
    }

    /* Windowed reader error/guard checks */
    mcu_geo_terrain_t bad_t;
    test_mem_reader_t fail_rdr = {(const uint8_t *)tile1_words, sizeof(tile1_words), 0U, 0};
    check_true("terrain open_reader NULL fn",
               !mcu_geo_terrain_open_reader(NULL, &rdr_t1, sizeof(tile1_words), win_t1, sizeof(win_t1),
                                            &bad_t));
    check_true("terrain open_reader NULL win",
               !mcu_geo_terrain_open_reader(test_mem_read_cb, &rdr_t1, sizeof(tile1_words), NULL,
                                            sizeof(win_t1), &bad_t));
    check_true("terrain open_reader small win",
               !mcu_geo_terrain_open_reader(test_mem_read_cb, &rdr_t1, sizeof(tile1_words), win_t1,
                                            60U, &bad_t));
    check_true("terrain open_reader io fail",
               !mcu_geo_terrain_open_reader(test_mem_read_cb, &fail_rdr, sizeof(tile1_words), win_t1,
                                            sizeof(win_t1), &bad_t));
    check_true("terrain verify_crc_reader io fail",
               !mcu_geo_terrain_verify_crc_reader(test_mem_read_cb, &fail_rdr, sizeof(tile1_words)));

    /* Malformed / unaligned / truncated / corrupted buffer guards */
    check_true("terrain open NULL", !mcu_geo_terrain_open(NULL, sizeof(tile1_words), &bad_t));
    check_true("terrain open unaligned",
               !mcu_geo_terrain_open((const uint8_t *)tile1_words + 1, sizeof(tile1_words) - 1U, &bad_t));
    check_true("terrain open truncated",
               !mcu_geo_terrain_open(tile1_words, sizeof(tile1_words) - 4U, &bad_t));

    mut[0] ^= 1U; /* bad magic */
    check_true("terrain bad magic", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[0] = tile2_words[0];
    mut[5] |= 0x80000000U; /* HAS_BASE flag bit rejected by standalone open() */
    check_true("terrain standalone rejects HAS_BASE bit", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[5] = tile2_words[5];
    mut[9] = 1000001U; /* q_dct_mm > 1000000 */
    check_true("terrain bad q_dct_mm", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[9] = 0U;
    mut[22] = 1U; /* missing trailing zero guard word */
    check_true("terrain missing guard word", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[22] = 0U;

    /* Corrupt bitstream payload with all-1s (except guard word) -> fails CRC32 & fails query safely */
    for (size_t i = 16U; i < 22U; ++i) {
        vmut[i] = 0xffffffffU;
    }
    check_true("terrain corrupt payload rejected by CRC32", !mcu_geo_terrain_verify_crc(mut, sizeof(mut)));
    check_true("terrain open corrupt payload", mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    check_true("terrain corrupt hae fails cleanly",
               !mcu_geo_terrain_hae_e7_m(&bad_t, -95000000, 1798000000, &h));
    check_true("terrain corrupt decode_block fails cleanly",
               !mcu_geo_terrain_decode_block(&bad_t, 0U, 0U, blk));
}

/* ---- Exhaustive terrain.c coverage tests (headers, MC/DC, modes, seams, fault injection) - */

static test_mgt1_cfg_t make_base_cfg(uint16_t rows, uint16_t cols, uint8_t b, uint8_t sub_stride,
                                     uint8_t flags)
{
    test_mgt1_cfg_t c;
    c.lat_s_e7 = 0;
    c.lon_w_e7 = 0;
    c.span_e7 = 10000000U;
    c.rows = rows;
    c.cols = cols;
    c.block_size = b;
    c.sub_stride = sub_stride;
    c.k_dc = 2U;
    c.k_ac = 2U;
    c.k_max = 2U;
    c.flags = flags;
    c.tile_min_q = -100;
    c.tile_max_q = 200;
    c.q_step_mm = 1000U;
    c.q_dct_mm = 0U;
    return c;
}

/* @verifies REQ-TER-HLR-001, REQ-TER-LLR-001, REQ-TER-LLR-002, REQ-TER-LLR-003, REQ-TER-LLR-004, REQ-TER-LLR-005 [normal, robustness] (test_terrain_validation_mcdc) */
static void test_terrain_validation_mcdc(void)
{
    static uint32_t bbuf[64];
    static uint32_t tbuf[128];
    static uint32_t rbuf[128];
    static uint32_t win[24];
    test_bw_t bw;
    bw_init(&bw, bbuf, 64U);
    uint32_t chk[4];
    /* 2x2 blocks (B=2, rows=4, cols=4, sub_stride=1), CONST dc=10 each */
    for (unsigned i = 0U; i < 4U; ++i) {
        chk[i] = bw.bit_pos;
        bw_put_rice(&bw, 10, 2U);
        bw_put_urice(&bw, 0U, 2U);
    }
    uint32_t nw = bw_words_with_guard(&bw);
    test_mgt1_cfg_t cfg = make_base_cfg(4U, 4U, 2U, 1U, 0U);
    size_t tbytes = test_mgt1_pack(tbuf, &cfg, chk, 4U, bbuf, nw);

    mcu_geo_terrain_t t, bad;
    check_true("val valid open", mcu_geo_terrain_open(tbuf, tbytes, &t));
    check_true("val valid crc", mcu_geo_terrain_verify_crc(tbuf, tbytes));

    /* Header field MC/DC mutations (terrain_parse_header_words L1767-1798) */
    uint32_t mut[128];
    test_copy_u32(mut, tbuf, tbytes / 4U);
    /* L1767: b==0, b>30, sub_stride==0 */
    mut[5] = (tbuf[5] & ~0xffU) | 0U;
    check_true("hdr b==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = (tbuf[5] & ~0xffU) | 31U;
    check_true("hdr b==31", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = (tbuf[5] & ~0xff00U);
    check_true("hdr sub_stride==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = tbuf[5];
    /* L1770: rows==0, cols==0 */
    mut[4] = tbuf[4] & 0x0000ffffU;
    check_true("hdr rows==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[4] = tbuf[4] & 0xffff0000U;
    check_true("hdr cols==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[4] = tbuf[4];
    /* L1773: k_dc>13, k_ac>13, k_max>13 */
    mut[5] = (tbuf[5] & ~(0x0fU << 16U)) | (14U << 16U);
    check_true("hdr k_dc>13", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = (tbuf[5] & ~(0x0fU << 20U)) | (14U << 20U);
    check_true("hdr k_ac>13", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = (tbuf[5] & ~(0x0fU << 24U)) | (14U << 24U);
    check_true("hdr k_max>13", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[5] = tbuf[5];
    /* L1776: span==0, span>180e7 */
    mut[3] = 0U;
    check_true("hdr span==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[3] = 1800000001U;
    check_true("hdr span>180e7", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[3] = tbuf[3];
    /* L1779-1780: lat_s<-90e7, lat_s>=90e7, 90e7-lat_s<span */
    mut[1] = (uint32_t)(-900000001);
    check_true("hdr lat_s<-90e7", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[1] = (uint32_t)(900000000);
    check_true("hdr lat_s>=90e7", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[1] = (uint32_t)(895000000);
    check_true("hdr lat_s+span>90e7", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[1] = tbuf[1];
    /* L1783: lon_w<-180e7 */
    mut[2] = (uint32_t)(-1800000001);
    check_true("hdr lon_w<-180e7", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[2] = tbuf[2];
    /* L1786: tile_min_q>tile_max_q, q_step_mm==0 */
    mut[6] = ((uint32_t)(uint16_t)4 << 16U) | (uint32_t)(uint16_t)5;
    check_true("hdr min>max", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[6] = tbuf[6];
    mut[7] = 0U;
    check_true("hdr q_step_mm==0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[7] = tbuf[7];
    /* L1790: bit_words<2, bit_words>0x07ffffff */
    mut[8] = 1U;
    check_true("hdr bit_words<2", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[8] = 0x08000000U;
    check_true("hdr bit_words>max", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[8] = tbuf[8];
    /* L1798: checkpoint table overflow (nt_r * sub_count > max_chk_words) */
    mut[4] = (40000U << 16U) | 40000U;
    mut[5] = (tbuf[5] & ~0xffffU) | 1U | (1U << 8U); /* b=1, sub_stride=1 */
    mut[8] = 2U;
    check_true("hdr chk overflow", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[4] = tbuf[4];
    mut[5] = tbuf[5];
    mut[8] = tbuf[8];

    /* terrain_open_common remaining MC/DC (L1861, L1864, L1877) */
    check_true("open out==NULL", !mcu_geo_terrain_open(tbuf, tbytes, NULL));
    check_true("open size<48", !mcu_geo_terrain_open(tbuf, 44U, &bad));
    mut[12] = 1U; /* chk_off[0] != 0 with guard == 0 */
    check_true("open chk_off[0]!=0", !mcu_geo_terrain_open(mut, tbytes, &bad));
    mut[12] = 0U;

    /* terrain_open_reader_common remaining MC/DC (L1891, L1894-1895, L1906, L1912, L1915, L1923) */
    test_fault_reader_t fr = {(const uint8_t *)tbuf, tbytes, 0U, -1, 0U, 0U};
    check_true("open_reader out==NULL",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), NULL));
    check_true("open_reader win unaligned",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes,
                                            (uint32_t *)(void *)((uint8_t *)win + 1), sizeof(win),
                                            &bad));
    check_true("open_reader size<48",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, 44U, win, sizeof(win), &bad));
    mut[0] ^= 1U;
    fr.data = (const uint8_t *)mut;
    fr.reads = 0U;
    check_true("open_reader bad hdr",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), &bad));
    mut[0] = tbuf[0];
    /* Fail on chk0 read (read #1) vs non-zero chk0 */
    fr.data = (const uint8_t *)tbuf;
    fr.reads = 0U;
    fr.fail_on_read = 1;
    check_true("open_reader chk0 io fail",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), &bad));
    fr.fail_on_read = -1;
    mut[12] = 1U;
    fr.data = (const uint8_t *)mut;
    fr.reads = 0U;
    check_true("open_reader chk0!=0",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), &bad));
    mut[12] = 0U;
    /* Fail on guard read (read #2) vs non-zero guard */
    fr.data = (const uint8_t *)tbuf;
    fr.reads = 0U;
    fr.fail_on_read = 2;
    check_true("open_reader guard io fail",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), &bad));
    fr.fail_on_read = -1;
    mut[(tbytes / 4U) - 1U] = 1U;
    fr.data = (const uint8_t *)mut;
    fr.reads = 0U;
    check_true("open_reader guard!=0",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win, sizeof(win), &bad));
    mut[(tbytes / 4U) - 1U] = 0U;
    /* L1923: cap_words > 0x07ffffffU clamp (safe: never decodes beyond tile's small bit_words) */
    fr.data = (const uint8_t *)tbuf;
    fr.reads = 0U;
    check_true("open_reader cap clamp",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tbytes, win,
                                           (size_t)0x20000020U, &bad));
    check_true("open_reader cap clamped val", win[2] == 0x07ffffffU);

    /* verify_crc & verify_crc_reader remaining MC/DC (L1979-1980, L2006, L2030) */
    check_true("crc NULL", !mcu_geo_terrain_verify_crc(NULL, tbytes));
    check_true("crc unaligned", !mcu_geo_terrain_verify_crc((const uint8_t *)tbuf + 1, tbytes - 1U));
    check_true("crc size<48", !mcu_geo_terrain_verify_crc(tbuf, 44U));
    check_true("crc_reader NULL", !mcu_geo_terrain_verify_crc_reader(NULL, &fr, tbytes));
    check_true("crc_reader size<48", !mcu_geo_terrain_verify_crc_reader(test_fault_read_cb, &fr, 44U));
    fr.data = (const uint8_t *)tbuf;
    fr.reads = 0U;
    fr.fail_on_read = 1; /* header succeeds, payload chunk read fails */
    check_true("crc_reader chunk io fail",
               !mcu_geo_terrain_verify_crc_reader(test_fault_read_cb, &fr, tbytes));
    fr.fail_on_read = -1;

    /* terrain_bind_base & open_* wrappers (L1944-1958, L2063, L2073, L2084) */
    test_bw_t rbw;
    bw_init(&rbw, bbuf, 64U);
    uint32_t rchk[4];
    for (unsigned i = 0U; i < 4U; ++i) {
        rchk[i] = rbw.bit_pos;
        bw_put_urice(&rbw, 0U, 2U); /* HAS_BASE SKIP */
    }
    uint32_t rnw = bw_words_with_guard(&rbw);
    test_mgt1_cfg_t rcfg = make_base_cfg(4U, 4U, 2U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
    size_t rbytes = test_mgt1_pack(rbuf, &rcfg, rchk, 4U, bbuf, rnw);

    /* open_reader rejects HAS_BASE (L2063), open_with_base* reject bad open (L2073, L2084) */
    fr.data = (const uint8_t *)rbuf;
    fr.len = rbytes;
    fr.reads = 0U;
    check_true("open_reader rejects HAS_BASE",
               !mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, rbytes, win, sizeof(win), &bad));
    check_true("open_with_base NULL buf",
               !mcu_geo_terrain_open_with_base(NULL, rbytes, &t, NULL, &bad));
    check_true("open_with_base_reader NULL fn",
               !mcu_geo_terrain_open_with_base_reader(NULL, &fr, rbytes, win, sizeof(win), &t, NULL,
                                                      &bad));
    /* terrain_bind_base: base==NULL, base HAS_BASE, base q_dct_m!=0 */
    check_true("bind_base NULL", !mcu_geo_terrain_open_with_base(rbuf, rbytes, NULL, NULL, &bad));
    mcu_geo_terrain_t r_valid;
    check_true("bind_base valid", mcu_geo_terrain_open_with_base(rbuf, rbytes, &t, NULL, &r_valid));
    check_true("bind_base base HAS_BASE",
               !mcu_geo_terrain_open_with_base(rbuf, rbytes, &r_valid, NULL, &bad));
    mcu_geo_terrain_t t_dct;
    check_true("bind_base base dct open", mcu_geo_terrain_open(tbuf, tbytes, &t_dct));
    t_dct.q_dct_m = 1.0f;
    check_true("bind_base base q_dct!=0",
               !mcu_geo_terrain_open_with_base(rbuf, rbytes, &t_dct, NULL, &bad));
    /* lat_s < base.lat_s (L1951 C1) */
    rcfg.lat_s_e7 = -1000000;
    size_t r2b = test_mgt1_pack(rbuf, &rcfg, rchk, 4U, bbuf, rnw);
    check_true("bind_base lat_s<base", !mcu_geo_terrain_open_with_base(rbuf, r2b, &t, NULL, &bad));
    /* Prime-meridian-straddling base: lon_w=-5 deg (355 deg), span=10 deg; child at +1 deg (dlon_w wrap L1954 F) */
    test_mgt1_cfg_t bpm_cfg = make_base_cfg(4U, 4U, 2U, 1U, 0U);
    bpm_cfg.lon_w_e7 = -50000000;
    bpm_cfg.span_e7 = 100000000U;
    static uint32_t bpm_buf[128];
    bw_init(&bw, bbuf, 64U);
    for (unsigned i = 0U; i < 4U; ++i) {
        chk[i] = bw.bit_pos;
        bw_put_rice(&bw, 5, 2U);
        bw_put_urice(&bw, 0U, 2U);
    }
    size_t bpm_bytes = test_mgt1_pack(bpm_buf, &bpm_cfg, chk, 4U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t bpm_t;
    check_true("bind_base pm base open", mcu_geo_terrain_open(bpm_buf, bpm_bytes, &bpm_t));
    rcfg.lat_s_e7 = 0;
    rcfg.lon_w_e7 = 10000000; /* +1 deg -> lon_west_u < base.lon_west_u, dlon_w = 6 deg */
    rcfg.span_e7 = 20000000U;
    r2b = test_mgt1_pack(rbuf, &rcfg, rchk, 4U, bbuf, rnw);
    check_true("bind_base pm wrap ok", mcu_geo_terrain_open_with_base(rbuf, r2b, &bpm_t, NULL, &bad));
    /* L1957 C1: dlon_w > base.span */
    rcfg.lon_w_e7 = 80000000; /* +8 deg -> dlon_w = 13 deg > 10 deg */
    r2b = test_mgt1_pack(rbuf, &rcfg, rchk, 4U, bbuf, rnw);
    check_true("bind_base dlon_w>span", !mcu_geo_terrain_open_with_base(rbuf, r2b, &bpm_t, NULL, &bad));
    /* L1957 C2: dlon_w <= base.span && out.span > base.span - dlon_w */
    rcfg.lon_w_e7 = 10000000; /* dlon_w = 6 deg, rem = 4 deg < out.span = 5 deg */
    rcfg.span_e7 = 50000000U;
    r2b = test_mgt1_pack(rbuf, &rcfg, rchk, 4U, bbuf, rnw);
    check_true("bind_base east overflow",
               !mcu_geo_terrain_open_with_base(rbuf, r2b, &bpm_t, NULL, &bad));
}

/* @verifies REQ-TER-HLR-002, REQ-TER-LLR-006, REQ-TER-LLR-007, REQ-TER-LLR-014 [normal, robustness] (test_terrain_coords_and_predictors) */
static void test_terrain_coords_and_predictors(void)
{
    static uint32_t bbuf[256];
    static uint32_t tbuf[512];
    static uint32_t chk[128];

    /* 1. terrain_scale_index 64-bit restoring division (L104-116):
     *    rows=3000, cols=30, B=30, sub_stride=1 => nt_r=100, nt_c=1; prime span=10000007U. */
    test_bw_t bw;
    bw_init(&bw, bbuf, 256U);
    for (unsigned tr = 0U; tr < 100U; ++tr) {
        chk[tr] = bw.bit_pos;
        bw_put_rice(&bw, (int32_t)tr, 2U);
        bw_put_urice(&bw, 0U, 2U);
    }
    test_mgt1_cfg_t scfg = make_base_cfg(3000U, 30U, 30U, 1U, 0U);
    scfg.lat_s_e7 = -10000007; /* lat in [-1.0000007, 0] */
    scfg.lon_w_e7 = 0;
    scfg.span_e7 = 10000007U; /* coprime to 3000 => row_num=3000, prod up to 3e10 > 2^32-1 */
    size_t sbytes = test_mgt1_pack(tbuf, &scfg, chk, 100U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t st;
    check_true("scale64 open", mcu_geo_terrain_open(tbuf, sbytes, &st));
    float h = 0.0f;
    /* dlat_n = 9000000 => prod = 27000000000ULL > 0xffffffffULL => q = 2699 -> tr = 89 -> h = 89 m */
    check_true("scale64 query", mcu_geo_terrain_hae_e7_m(&st, -9000000, 5000000, &h));
    check_near("scale64 val", h, 89.0f, 1e-4f);

    /* 2. terrain_float_to_e7 (L133-150) & mcu_geo_terrain_block_max_m (L2149) */
    check_true("f2e7 lat<-90", !mcu_geo_terrain_hae_m(&st, -91.0f, 0.5f, &h));
    check_true("f2e7 lat>90", !mcu_geo_terrain_hae_m(&st, 91.0f, 0.5f, &h));
    check_true("f2e7 lon<-180 wrap<180", !mcu_geo_terrain_hae_m(&st, -0.5f, -190.0f, &h));
    check_true("f2e7 lon>=180 wrap>=180", !mcu_geo_terrain_hae_m(&st, -0.5f, 190.0f, &h));
    check_true("f2e7 neg lat pos lon valid", mcu_geo_terrain_hae_m(&st, -0.5f, 0.5f, &h));
    check_true("bmax_m bad float", !mcu_geo_terrain_block_max_m(&st, 91.0f, 0.5f, &h));

    /* 3. terrain_slope_pred with B=2 (L220-227: x==1 && !(x+1<b), !(x>=2) -> w+n-nw) */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 10, 2U); /* dc = 10 */
    /* Payload: mode=1 (SLOPE), enc=0 (SPARSE), 1 entry: slot=3 (y=1,x=1), step=3, err=+2 */
    test_bw_t pbw;
    static uint32_t ptmp[16];
    bw_init(&pbw, ptmp, 16U);
    bw_put_bits(&pbw, 1U, 2U); /* DPCM_SLOPE */
    bw_put_bits(&pbw, 0U, 1U); /* SPARSE */
    bw_put_sparse_entry(&pbw, 3U, 2);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t b2cfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    size_t b2bytes = test_mgt1_pack(tbuf, &b2cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t b2t;
    check_true("slope b=2 open", mcu_geo_terrain_open(tbuf, b2bytes, &b2t));
    int16_t b2q[4];
    check_true("slope b=2 decode", mcu_geo_terrain_decode_block(&b2t, 0U, 0U, b2q));
    check_true("slope b=2 corner val", b2q[0] == 10 && b2q[1] == 10 && b2q[2] == 10 && b2q[3] == 12);

    /* 4. terrain_fill_cos_n: B=15 idx>7 (L261 F) & n<=1 (L268 T) via DC-only standalone DCT_GUARD */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 16U);
    bw_put_bits(&pbw, 3U, 2U);       /* mode=3 DCT_GUARD */
    bw_put_bits(&pbw, 0U, 1U);       /* has_out=0 */
    bw_put_sparse_entry(&pbw, 1U, 3); /* slot 1 => (v=0,u=0) only -> mv=1, max_u_cnt=1 */
    chk[0] = 0U;
    bw_put_rice(&bw, 5, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t d15cfg = make_base_cfg(15U, 15U, 15U, 1U, 0U);
    d15cfg.q_dct_mm = 1000U;
    size_t d15bytes = test_mgt1_pack(tbuf, &d15cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t d15t;
    check_true("cos_n dct15 open", mcu_geo_terrain_open(tbuf, d15bytes, &d15t));
    static float d15blk[225];
    check_true("cos_n n<=1 decode_block_m", mcu_geo_terrain_decode_block_m(&d15t, 0U, 0U, d15blk));
    /* Query cell (ly=10, lx=10) -> idx=10 > 7 */
    check_true("cos_n idx>7 hae", mcu_geo_terrain_hae_e7_m(&d15t, 3000000, 7000000, &h));
    check_near("cos_n cell == blk", h, d15blk[10 * 15 + 10], 1e-4f);

#ifdef MCU_GEO_ENABLE_TEST_HOOKS
    /* Exercise retained clamp guard on private terrain_scale_index (L117) */
    check_true("internal scale_index clamp", mcu_geo_test_terrain_scale_index(10U, 10U, 1U, 5U) == 4U);
#endif
}

/* @verifies REQ-TER-HLR-002, REQ-TER-LLR-008, REQ-TER-LLR-009, REQ-TER-LLR-010, REQ-TER-LLR-014 [normal, robustness] (test_terrain_bitstream_and_hdrs) */
static void test_terrain_bitstream_and_hdrs(void)
{
    static uint32_t bbuf[256];
    static uint32_t tbuf[320];
    static uint32_t ptmp[64];
    static uint32_t win[16]; /* exact 64 B min window: 6 meta + 10 data words */
    uint32_t chk[4];
    test_bw_t bw, pbw;
    mcu_geo_terrain_t t;
    float h = 0.0f;
    int16_t bq[16];

    /* 1. terrain_read_urice: L371 C2 (qv > MAX_URICE>>k), L395 C1 (avail>=limit-p for both 25 & 32),
     *    L395 C2 (qv > MAX_URICE>>k while avail<limit-p), L379 F (total>avail) & L387 (w2 peek fail). */
    /* 1a. L371 C2: k_ac=13, dc=0, then 256 ones + 0 + 13 zeros inside max_bits=544 */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_ones(&bw, 256U);
    bw_put_bits(&bw, 0U, 1U);
    bw_put_zeros(&bw, 13U);
    test_mgt1_cfg_t ucfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    ucfg.k_ac = 13U;
    size_t ubytes = test_mgt1_pack(tbuf, &ucfg, chk, 1U, bbuf, 18U); /* max_bits = 544 */
    check_true("urice qv_ovf open", mcu_geo_terrain_open(tbuf, ubytes, &t));
    check_true("urice L371 C2", !mcu_geo_terrain_hae_e7_m(&t, 5000000, 5000000, &h));

    /* 1b. L395 C2: k_dc=13, 320 consecutive ones inside max_bits=544 */
    bw_init(&bw, bbuf, 256U);
    bw_put_ones(&bw, 320U);
    ucfg.k_dc = 13U;
    ucfg.k_ac = 2U;
    ubytes = test_mgt1_pack(tbuf, &ucfg, chk, 1U, bbuf, 18U);
    check_true("urice loop_qv open", mcu_geo_terrain_open(tbuf, ubytes, &t));
    check_true("urice L395 C2", !mcu_geo_terrain_hae_e7_m(&t, 5000000, 5000000, &h));

    /* 1c. L395 C1 (both avail=32 and avail=25): max_bits=32, chk[1]=7 => limit-p=25, 25 ones -> avail==25>=25 */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    chk[1] = 7U;
    bw_put_rice(&bw, 0, 0U);
    bw_put_urice(&bw, 0U, 0U);
    bw.bit_pos = 7U;
    bw_put_ones(&bw, 25U);
    test_mgt1_cfg_t u2cfg = make_base_cfg(2U, 4U, 2U, 1U, 0U);
    u2cfg.k_dc = 0U;
    u2cfg.k_ac = 0U;
    ubytes = test_mgt1_pack(tbuf, &u2cfg, chk, 2U, bbuf, 2U); /* max_bits=32 */
    check_true("urice L395 C1 open", mcu_geo_terrain_open(tbuf, ubytes, &t));
    check_true("urice L395 C1 fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));

    /* 1d. L379 F (total > 32 >= 25) & L387 (!terrain_peek25 on w2):
     *     Block 0 at bit 0 (loads win words 0..9); block 1 at bit 8*32+20=276 (in word 8, cached!),
     *     k_dc=13, z=20 ones + 0 + 13 bits -> w2 peek at bit 297 (word 9) triggers reload! */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 13U);
    bw_put_urice(&bw, 0U, 2U);
    bw.bit_pos = 276U; /* word 8, bit 20 */
    chk[1] = 276U;
    bw_put_ones(&bw, 20U);
    bw_put_bits(&bw, 0U, 1U);
    bw_put_bits(&bw, 5U, 13U); /* decoded u = (20<<13)|5 -> fails dc range AFTER urice returns true */
    test_mgt1_cfg_t u3cfg = make_base_cfg(2U, 4U, 2U, 1U, 0U);
    u3cfg.k_dc = 13U;
    u3cfg.k_ac = 2U;
    ubytes = test_mgt1_pack(tbuf, &u3cfg, chk, 2U, bbuf, 14U);
    check_true("urice L379 F mmap open", mcu_geo_terrain_open(tbuf, ubytes, &t));
    check_true("urice L379 F second peek", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    /* Same tile via 64B reader: read 0..2=open, read 3=win(0..9) for blk 0, read 4=chk[1], read 5=reload w2 -> FAIL! */
    test_fault_reader_t fr = {(const uint8_t *)tbuf, ubytes, 0U, -1, 0U, 0U};
    check_true("urice L387 open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, ubytes, win, sizeof(win), &t));
    check_true("urice L387 prime win", mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    fr.fail_on_read = (int)(fr.reads + 1U); /* allow chk[1] read, fail reload at word 9 */
    check_true("urice L387 w2 peek fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    /* Also L363 (initial peek fail in terrain_read_urice) & L297 (chk read fail) & L291 (meta[5]==0) */
    fr.fail_on_read = -1;
    fr.reads = 0U;
    check_true("read_chk reopen",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, ubytes, win, sizeof(win), &t));
    win[5] = 0U; /* L291 C1 FALSE with meta[3]==0 */
    check_true("read_chk meta5==0 hit", mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    fr.fail_on_read = (int)fr.reads; /* fail chk[1] read -> L297 & L587 C1 */
    check_true("read_chk io fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    win[1] = 0U; /* invalidate window */
    fr.fail_on_read = (int)fr.reads; /* blk 0 chk[0] is cached? set win[3]=99? no, blk 0 chk0 cached, so window load fails at L363! */
    win[3] = 0U;
    win[4] = 0U;
    win[5] = 1U;
    check_true("urice L363 peek fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
#ifdef MCU_GEO_ENABLE_TEST_HOOKS
    uint32_t dummy_w = 0U;
    check_true("internal win_peek25 bit_pos>=max_bits",
               !mcu_geo_test_terrain_win_peek25(&t, t.max_bits, &dummy_w));
    win[1] = 0U;
    win[2] = 1U; /* cap_w < 2 => load_w < 2U (L323 C1) */
    fr.fail_on_read = -1;
    check_true("internal win_peek25 load_w<2", !mcu_geo_test_terrain_win_peek25(&t, 0U, &dummy_w));
#endif

    /* 2. terrain_read_rice_fast (L428, L432, L436, L439 C1 & C2, L440 k==0) */
    /* 2a. Valid RICE k=0 block (L440 F) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U); /* DPCM_MED */
    bw_put_bits(&pbw, 1U, 1U); /* RICE */
    bw_put_bits(&pbw, 0U, 4U); /* k=0 */
    bw_put_rice(&pbw, 1, 0U);
    bw_put_rice(&pbw, -1, 0U);
    bw_put_rice(&pbw, 0, 0U);
    chk[0] = 0U;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t rcfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    size_t rbytes = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("rice_fast k=0 open", mcu_geo_terrain_open(tbuf, rbytes, &t));
    check_true("rice_fast k=0 decode", mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 2b. Truncated RICE (p >= limit at L428) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 1U, 1U);
    bw_put_bits(&pbw, 0U, 4U); /* 0 pixel bits -> first pixel hits p >= limit */
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    rbytes = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("rice_fast trunc open", mcu_geo_terrain_open(tbuf, rbytes, &t));
    check_true("rice_fast L428 p>=limit", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 2c. inv==0 (32 ones -> L436 F) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 1U, 1U);
    bw_put_bits(&pbw, 0U, 4U);
    bw_put_ones(&pbw, 33U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_rice(&pbw, 0, 0U);
    bw_put_rice(&pbw, 0, 0U);
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    rbytes = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("rice_fast inv==0 open", mcu_geo_terrain_open(tbuf, rbytes, &t));
    check_true("rice_fast L436 inv==0", mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 2d. L439 C1 F (total > avail: k=13, z=20 => total=34 > 32 >= 25, limit-p >= 40) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 1U, 1U);
    bw_put_bits(&pbw, 13U, 4U);
    bw_put_ones(&pbw, 20U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_zeros(&pbw, 20U);
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    rbytes = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("rice_fast L439 C1 open", mcu_geo_terrain_open(tbuf, rbytes, &t));
    check_true("rice_fast L439 C1 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 2e. L439 C2 F (total <= avail && total > limit-p: k=4, z=2 => total=7, limit-p=5) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 1U, 1U);
    bw_put_bits(&pbw, 4U, 4U);
    bw_put_ones(&pbw, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_zeros(&pbw, 2U); /* limit-p = 5 < total=7 */
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    rbytes = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("rice_fast L439 C2 open", mcu_geo_terrain_open(tbuf, rbytes, &t));
    check_true("rice_fast L439 C2 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 2f. L432 (!terrain_peek25 in rice_fast) via 64B reader crossing word 9 */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    /* Place blk 1 header so dpcm_init (pos+3..+6) stays in word 8, first pixel lands in word 9 (bit 288)! */
    bw.bit_pos = 277U; /* hdr: dc=0 (3b)->280, ac_bits=20 (7b)->287? Let's measure exact offset! */
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 1U, 1U);
    bw_put_bits(&pbw, 0U, 4U);
    bw_put_rice(&pbw, 0, 0U);
    bw_put_rice(&pbw, 0, 0U);
    bw_put_rice(&pbw, 0, 0U);
    /* dc=0 with k_dc=2 is 3 bits; ac_bits=10 with k_ac=2 is 2+1+2=5 bits; hdr=8 bits; +2+1+4=7 bits = 15 bits before pixel 1.
     * Put chk[1] = 288 - 15 = 273: hdr.pos = 281 (word 8), dpcm_init reads 283 & 284 (word 8), pixel 1 at 288 (word 9 -> reload)! */
    bw.bit_pos = 273U;
    chk[1] = 273U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t r2cfg = make_base_cfg(2U, 4U, 2U, 1U, 0U);
    rbytes = test_mgt1_pack(tbuf, &r2cfg, chk, 2U, bbuf, 12U);
    fr.data = (const uint8_t *)tbuf;
    fr.len = rbytes;
    fr.reads = 0U;
    fr.fail_on_read = -1;
    check_true("rice_fast L432 open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, rbytes, win, sizeof(win), &t));
    check_true("rice_fast L432 prime", mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    fr.fail_on_read = (int)(fr.reads + 1U); /* allow chk[1], fail word 9 reload in rice_fast */
    check_true("rice_fast L432 peek fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    fr.fail_on_read = -1;

    /* 3. terrain_sparse_advance (L465, L474, L481 C1/C2, L493 F, L494 C1/C2, L495, L498 T/F, L504) */
    /* Helper lambda-style pattern: standalone B=30 SPARSE DPCM block */
    test_mgt1_cfg_t sp30cfg = make_base_cfg(30U, 30U, 30U, 1U, 0U);
    static int16_t b30q[900];
    /* 3a. L474: 12 zero bits */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U); /* SPARSE */
    bw_put_zeros(&pbw, 16U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    size_t spb = test_mgt1_pack(tbuf, &sp30cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("sparse L474 open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L474 12 zeros", !mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));

    /* 3b. L481 C1: gbits+2 > end_pos-p (gbits=3, end_pos-p=4) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_ueg0(&pbw, 2U); /* 3 bits */
    bw_put_bits(&pbw, 1U, 1U); /* total 4 bits < 3+2 */
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    spb = test_mgt1_pack(tbuf, &sp30cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("sparse L481 C1 open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L481 C1 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));

    /* 3c. L481 C2: step >= slot_limit - *nz_slot (B=2 slot_limit=4, step=4, plenty of bits) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_sparse_entry(&pbw, 4U, 1);
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    spb = test_mgt1_pack(tbuf, &rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("sparse L481 C2 open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L481 C2 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));

    /* 3d. L493 F (vw==0) + L494 C1 (vz>=12) + L498 T (repeek low 12 bits==0):
     *     gbits=19 (step=512 < 900), followed by 15 zeros */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_ueg0(&pbw, 512U); /* 19 bits */
    bw_put_zeros(&pbw, 15U);
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    spb = test_mgt1_pack(tbuf, &sp30cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("sparse L493/494C1/498T open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L493/494C1/498T fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));

    /* 3e. L494 C2 (vz=6 < 12, 2*6+2=14 > rem_avail=13 [and >6 in fast-le]) + L498 F (valid repeek)
     *     + L495 T (reader fail on repeek) + L465 T (reader fail on initial peek) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_sparse_entry(&pbw, 512U, 65); /* gbits=19, mag=65 => vz=6, vbits=14 */
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    /* Put blk 1 so first sparse entry starts at bit 276 (word 8, cached), and p+=19 -> bit 295 (word 9 -> reload!)
     * hdr for blk 1: dc=0 (3b), ac_bits=36 (k_ac=2: q=9 -> 10+2=12b) => 15b; +3b (mode+enc) = 18b.
     * So chk[1] = 276 - 18 = 258 (word 8)! */
    bw.bit_pos = 258U;
    chk[1] = 258U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t sp30_2cfg = make_base_cfg(30U, 60U, 30U, 1U, 0U);
    spb = test_mgt1_pack(tbuf, &sp30_2cfg, chk, 2U, bbuf, 14U);
    check_true("sparse L494C2 mmap open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L494C2 valid decode", mcu_geo_terrain_decode_block(&t, 0U, 1U, b30q));
    fr.data = (const uint8_t *)tbuf;
    fr.len = spb;
    fr.reads = 0U;
    fr.fail_on_read = -1;
    check_true("sparse L495 open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, spb, win, sizeof(win), &t));
    check_true("sparse L495 prime", mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));
    fr.fail_on_read = (int)(fr.reads + 1U); /* allow chk[1], fail word 9 reload at L495 */
    check_true("sparse L495 repeek fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, b30q));
    /* Shift blk 1 by +12 bits so sparse entry starts at bit 288 (word 9) -> fails at L465! */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    bw.bit_pos = 270U;
    chk[1] = 270U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    spb = test_mgt1_pack(tbuf, &sp30_2cfg, chk, 2U, bbuf, 14U);
    fr.data = (const uint8_t *)tbuf;
    fr.len = spb;
    fr.reads = 0U;
    fr.fail_on_read = -1;
    check_true("sparse L465 open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, spb, win, sizeof(win), &t));
    check_true("sparse L465 prime", mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));
    fr.fail_on_read = (int)(fr.reads + 1U); /* allow chk[1], fail word 9 at L465 */
    check_true("sparse L465 peek fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, b30q));
    fr.fail_on_read = -1;

    /* 3f. L504: vbits > end_pos - p (gbits=1, vz=3 => vbits=8, end_pos-p=5) */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U);
    bw_put_bits(&pbw, 0U, 1U);
    bw_put_bits(&pbw, 1U, 1U); /* gbits=1, step=1 */
    bw_put_bits(&pbw, 0x08U, 5U); /* vz=3 (00010), vbits=8 > 5 */
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    spb = test_mgt1_pack(tbuf, &sp30cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("sparse L504 open", mcu_geo_terrain_open(tbuf, spb, &t));
    check_true("sparse L504 vbits>rem", !mcu_geo_terrain_decode_block(&t, 0U, 0U, b30q));

    /* 4. terrain_read_block_hdr & terrain_seek_block (L538, L546, L549, L556, L560, L567, L570, L588, L594) */
    test_mgt1_cfg_t hcfg = make_base_cfg(2U, 4U, 2U, 2U, MCU_GEO_TERRAIN_FLAG_HAS_BMAX);
    hcfg.k_dc = 12U;
    hcfg.k_max = 12U;
    hcfg.k_ac = 4U;
    /* 4a. dc < -32768 (L538 C1) */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, -32769, 12U);
    bw_put_urice(&bw, 0U, 12U);
    bw_put_urice(&bw, 0U, 4U);
    size_t hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr dc<-32768 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr dc<-32768 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* Also seek_block L594: corrupt blk 0 when seeking blk 1 (sub_stride=2) */
    check_true("seek L594 skip corrupt blk0", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    /* 4b. dc > 32767 (L538 C2) */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 32768, 12U);
    bw_put_urice(&bw, 0U, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr dc>32767 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr dc>32767 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4c. L546: truncated before bmax_d */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 0, 12U); /* 13 bits */
    bw_put_ones(&bw, 19U); /* fills remaining 19 bits of word 0 -> bmax_d hits max_bits=32 */
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, 2U);
    check_true("hdr L546 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr L546 bmax_d trunc", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4d. L549 C1: bmax_d > 65535 */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 0, 12U);
    bw_put_urice(&bw, 65536U, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr L549 C1 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr L549 C1 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4e. L549 C2: bmax_d <= 65535 && dc + bmax_d > 32767 */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 30000, 12U);
    bw_put_urice(&bw, 5000U, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr L549 C2 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr L549 C2 fail", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4f. L567: truncated before ac_bits */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 0, 12U);   /* 13b */
    bw_put_urice(&bw, 0U, 12U); /* 13b -> 26b; 6 bits left < 1+4? put 6 ones -> fails */
    bw_put_ones(&bw, 6U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, 2U);
    check_true("hdr L567 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr L567 ac_bits trunc", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4g. L570: ac_bits > max_bits - pos */
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 0, 12U);
    bw_put_urice(&bw, 0U, 12U);
    bw_put_urice(&bw, 100U, 4U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr L570 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("hdr L570 ac_bits ovf", !mcu_geo_terrain_decode_block(&t, 0U, 0U, bq));
    /* 4h. seek_block L588 C2: chk_off[1] >= max_bits */
    hcfg.sub_stride = 1U;
    chk[0] = 0U;
    chk[1] = 64U;
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 0, 12U);
    bw_put_urice(&bw, 0U, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &hcfg, chk, 2U, bbuf, 3U); /* max_bits = 64 */
    check_true("seek L588 C2 open", mcu_geo_terrain_open(tbuf, hb, &t));
    check_true("seek L588 C2 fail", !mcu_geo_terrain_decode_block(&t, 0U, 1U, bq));
    /* 4i. HAS_BASE | HAS_BMAX: L556 (trunc), L560 C1 (<-32768), L560 C2 (>32767) */
    static uint32_t btile_buf[64];
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    test_mgt1_cfg_t minb = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    size_t minbb = test_mgt1_pack(btile_buf, &minb, chk, 1U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t base_t, res_t;
    check_true("hdr base open", mcu_geo_terrain_open(btile_buf, minbb, &base_t));
    test_mgt1_cfg_t rhcfg = make_base_cfg(2U, 2U, 2U, 1U,
                                          MCU_GEO_TERRAIN_FLAG_HAS_BASE | MCU_GEO_TERRAIN_FLAG_HAS_BMAX);
    rhcfg.k_dc = 12U;
    rhcfg.k_ac = 4U;
    bw_init(&bw, bbuf, 256U);
    bw_put_ones(&bw, 32U);
    hb = test_mgt1_pack(tbuf, &rhcfg, chk, 1U, bbuf, 2U);
    check_true("hdr L556 open", mcu_geo_terrain_open_with_base(tbuf, hb, &base_t, NULL, &res_t));
    check_true("hdr L556 fail", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, -32769, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &rhcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr L560 C1 open", mcu_geo_terrain_open_with_base(tbuf, hb, &base_t, NULL, &res_t));
    check_true("hdr L560 C1 fail", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
    bw_init(&bw, bbuf, 256U);
    bw_put_rice(&bw, 32768, 12U);
    bw_put_urice(&bw, 0U, 4U);
    hb = test_mgt1_pack(tbuf, &rhcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("hdr L560 C2 open", mcu_geo_terrain_open_with_base(tbuf, hb, &base_t, NULL, &res_t));
    check_true("hdr L560 C2 fail", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
}

/* @verifies REQ-TER-HLR-002, REQ-TER-LLR-011, REQ-TER-LLR-012, REQ-TER-LLR-013, REQ-TER-LLR-014 [normal, robustness] (test_terrain_modes_and_base) */
static void test_terrain_modes_and_base(void)
{
    static uint32_t bbuf[256];
    static uint32_t ptmp[64];
    static uint32_t base_words[256];
    static uint32_t res_words[256];
    static uint32_t win[16];
    static float out_m[900];
    static int16_t out_q[900];
    uint32_t chk[16];
    test_bw_t bw, pbw;
    mcu_geo_terrain_t base_t, res_t;
    float h = 0.0f;

    /* 1. 2x2-block (B=2, rows=4, cols=4) base tile + 8x8 (B=2) HAS_BASE residual (base_cache_q=NULL):
     *    Covers terrain_base_pred_m all 4 cases (interior, V-seam, H-seam, 4-way corner),
     *    terrain_base_fetch_cell, terrain_base_fetch_win, and terrain_base_fill_subblock. */
    bw_init(&bw, bbuf, 256U);
    /* Base blk (0,0): CONST dc=10 (ac_bits=0 -> hits fetch_win L814 F, decode_dpcm_q L709 F/L716 T, fill_subblock L996 T) */
    chk[0] = bw.bit_pos;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, 0U, 2U);
    /* Base blk (0,1), (1,0), (1,1): DPCM_MED SPARSE with 1 entry */
    for (unsigned bi = 1U; bi < 4U; ++bi) {
        chk[bi] = bw.bit_pos;
        bw_init(&pbw, ptmp, 64U);
        bw_put_bits(&pbw, 0U, 2U);
        bw_put_bits(&pbw, 0U, 1U);
        bw_put_sparse_entry(&pbw, 1U, (int32_t)bi);
        bw_put_rice(&bw, 20 + (int32_t)bi * 5, 2U);
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
    }
    test_mgt1_cfg_t b4cfg = make_base_cfg(4U, 4U, 2U, 1U, 0U);
    size_t b4bytes = test_mgt1_pack(base_words, &b4cfg, chk, 4U, bbuf, bw_words_with_guard(&bw));
    check_true("base4 open", mcu_geo_terrain_open(base_words, b4bytes, &base_t));

    /* Residual 8x8, B=2, sub_stride=1 (16 SKIP blocks) */
    bw_init(&bw, bbuf, 256U);
    for (unsigned i = 0U; i < 16U; ++i) {
        chk[i] = bw.bit_pos;
        bw_put_urice(&bw, 0U, 2U);
    }
    test_mgt1_cfg_t r8cfg = make_base_cfg(8U, 8U, 2U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
    size_t r8bytes = test_mgt1_pack(res_words, &r8cfg, chk, 16U, bbuf, bw_words_with_guard(&bw));
    check_true("res8 open", mcu_geo_terrain_open_with_base(res_words, r8bytes, &base_t, NULL, &res_t));

    /* Coordinate helper: cell (r, c) center on [0..10e6] 8x8 grid */
    int32_t lat_r1 = 10000000 - (1 * 10000000 + 5000000) / 8;
    int32_t lat_r3 = 10000000 - (3 * 10000000 + 5000000) / 8;
    int32_t lon_c1 = (1 * 10000000 + 5000000) / 8;
    int32_t lon_c3 = (3 * 10000000 + 5000000) / 8;
    /* All 4 base-seam cases valid */
    check_true("base_pred interior", mcu_geo_terrain_hae_e7_m(&res_t, lat_r1, lon_c1, &h));
    check_true("base_pred V-seam", mcu_geo_terrain_hae_e7_m(&res_t, lat_r1, lon_c3, &h));
    check_true("base_pred H-seam", mcu_geo_terrain_hae_e7_m(&res_t, lat_r3, lon_c1, &h));
    check_true("base_pred 4-corner", mcu_geo_terrain_hae_e7_m(&res_t, lat_r3, lon_c3, &h));
    /* decode_block_m on (0,0) fills base patch from CONST base block (0,0) -> L996-1002 */
    check_true("fill_subblock CONST", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));

    /* Corrupt each of the 4 base blocks in turn (chk_off[blk] = max_bits) to hit every MC/DC arm
     * of L923, L933-936, L945-948, L956-959, L810, L837, L989, L1088 */
    uint32_t bmut[256];
    for (unsigned bi = 0U; bi < 4U; ++bi) {
        test_copy_u32(bmut, base_words, b4bytes / 4U);
        /* For bi==0 we cannot set chk_off[0]!=0 before open; mutate after open via base_t copy or bad block payload */
        if (bi == 0U) {
            /* Set block 0 ac_bits = 1 (invalid < 2) or corrupt after open */
            bw_init(&bw, bbuf, 256U);
            uint32_t bchk[4];
            bchk[0] = 0U;
            bw_put_rice(&bw, 10, 2U);
            bw_put_urice(&bw, 1U, 2U); /* ac_bits=1 -> fetch_win L815 & fill_subblock L1004 */
            bw_put_bits(&bw, 0U, 1U);
            for (unsigned j = 1U; j < 4U; ++j) {
                bchk[j] = bw.bit_pos;
                bw_put_rice(&bw, 10, 2U);
                bw_put_urice(&bw, 0U, 2U);
            }
            size_t mb = test_mgt1_pack(bmut, &b4cfg, bchk, 4U, bbuf, bw_words_with_guard(&bw));
            mcu_geo_terrain_t bt_bad, rt_bad;
            check_true("base_bad0 open", mcu_geo_terrain_open(bmut, mb, &bt_bad));
            check_true("res_bad0 open",
                       mcu_geo_terrain_open_with_base(res_words, r8bytes, &bt_bad, NULL, &rt_bad));
            check_true("base_pred interior fail", !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r1, lon_c1, &h));
            check_true("base_pred V-seam C1 fail", !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r1, lon_c3, &h));
            check_true("base_pred H-seam C1 fail", !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c1, &h));
            check_true("base_pred 4-corner C1 fail", !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c3, &h));
            check_true("fill_subblock ac_bits==1", !mcu_geo_terrain_decode_block_m(&rt_bad, 0U, 0U, out_m));
        } else {
            bmut[MCU_GEO_TERRAIN_HEADER_WORDS + bi] = base_t.max_bits;
            mcu_geo_terrain_t bt_bad, rt_bad;
            check_true("base_bad_bi open", mcu_geo_terrain_open(bmut, b4bytes, &bt_bad));
            check_true("res_bad_bi open",
                       mcu_geo_terrain_open_with_base(res_words, r8bytes, &bt_bad, NULL, &rt_bad));
            if (bi == 1U) {
                check_true("base_pred V-seam C2 fail",
                           !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r1, lon_c3, &h));
                check_true("base_pred 4-corner C2 fail",
                           !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c3, &h));
                check_true("fill_subblock seek fail",
                           !mcu_geo_terrain_decode_block_m(&rt_bad, 0U, 2U, out_m));
            } else if (bi == 2U) {
                check_true("base_pred H-seam C2 fail",
                           !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c1, &h));
                check_true("base_pred 4-corner C3 fail",
                           !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c3, &h));
            } else {
                check_true("base_pred 4-corner C4 fail",
                           !mcu_geo_terrain_hae_e7_m(&rt_bad, lat_r3, lon_c3, &h));
            }
        }
    }

    /* Base block corruption variants for fetch_win (L819, L823) & fill_subblock (L1008, L1012, L1017, L1034, L1038) */
    /* mode=2 on base block (L823 & L1012) */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 2U, 2U);
    bw_put_bits(&bw, 2U, 2U); /* SPARSE_FIX rejected on base */
    test_mgt1_cfg_t b2cfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    size_t b2b = test_mgt1_pack(bmut, &b2cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t bt_m2, rt_m2;
    check_true("base mode2 open", mcu_geo_terrain_open(bmut, b2b, &bt_m2));
    check_true("res mode2 open",
               mcu_geo_terrain_open_with_base(res_words, r8bytes, &bt_m2, NULL, &rt_m2));
    check_true("fetch_win mode>1", !mcu_geo_terrain_hae_e7_m(&rt_m2, lat_r1, lon_c1, &h));
    check_true("fill_subblock mode>1", !mcu_geo_terrain_decode_block_m(&rt_m2, 0U, 0U, out_m));

    /* base bad dpcm_init (ac_bits=2, mode=0 -> L1017), truncated RICE (L1034), int16 ovf (L1038) */
    for (unsigned kind = 0U; kind < 3U; ++kind) {
        bw_init(&bw, bbuf, 256U);
        bw_init(&pbw, ptmp, 64U);
        bw_put_bits(&pbw, 0U, 2U); /* DPCM_MED */
        if (kind == 1U) {
            bw_put_bits(&pbw, 1U, 1U); /* RICE */
            bw_put_bits(&pbw, 0U, 4U); /* 0 pixel bits -> next_err fails */
        } else if (kind == 2U) {
            bw_put_bits(&pbw, 0U, 1U); /* SPARSE */
            bw_put_sparse_entry(&pbw, 1U, 5); /* dc=32767 + 5 => int16 overflow! */
        }
        chk[0] = 0U;
        bw_put_rice(&bw, (kind == 2U) ? 32767 : 0, 12U);
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
        test_mgt1_cfg_t kcfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
        kcfg.k_dc = 12U;
        size_t kb = test_mgt1_pack(bmut, &kcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
        mcu_geo_terrain_t btk, rtk;
        check_true("base kind open", mcu_geo_terrain_open(bmut, kb, &btk));
        check_true("res kind open",
                   mcu_geo_terrain_open_with_base(res_words, r8bytes, &btk, NULL, &rtk));
        check_true("fill_subblock kind fail", !mcu_geo_terrain_decode_block_m(&rtk, 0U, 0U, out_m));
        if (kind == 2U) {
            /* Also covers decode_dpcm_q L761 int16 overflow directly */
            check_true("decode_dpcm_q int16 ovf", !mcu_geo_terrain_decode_block(&btk, 0U, 0U, out_q));
        }
    }

    /* Base reader peek fail at hdr.pos for fetch_win (L819) & fill_subblock (L1008):
     * blk 0 at bit 0 (loads words 0..9); blk 1 hdr ends at bit 288 (word 9) so hdr.pos=288 triggers reload!
     * dc=0 (k_dc=2 -> 3b), ac_bits=3 (k_ac=2 -> 3b): hdr=6 bits -> chk[1] = 282! */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    bw.bit_pos = 282U;
    chk[1] = 282U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 3U, 2U); /* hdr.pos = 288 (word 9) */
    bw_put_bits(&bw, 0U, 3U);
    test_mgt1_cfg_t br2cfg = make_base_cfg(2U, 4U, 2U, 1U, 0U);
    size_t br2b = test_mgt1_pack(bmut, &br2cfg, chk, 2U, bbuf, 12U);
    test_fault_reader_t bfr = {(const uint8_t *)bmut, br2b, 0U, -1, 0U, 0U};
    mcu_geo_terrain_t br_t, rr_t;
    check_true("base peek fail open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &bfr, br2b, win, sizeof(win), &br_t));
    check_true("res for base peek fail",
               mcu_geo_terrain_open_with_base(res_words, r8bytes, &br_t, NULL, &rr_t));
    /* Prime window with blk 0 */
    check_true("base peek prime", mcu_geo_terrain_hae_e7_m(&rr_t, lat_r1, lon_c1, &h));
    bfr.fail_on_read = (int)(bfr.reads + 1U); /* allow chk[1], fail word 9 reload at hdr.pos=288 */
    check_true("fetch_win L819 peek fail", !mcu_geo_terrain_hae_e7_m(&rr_t, lat_r1, 8000000, &h));
    /* Re-prime and test fill_subblock L1008 */
    bfr.fail_on_read = -1;
    check_true("base peek reprime", mcu_geo_terrain_hae_e7_m(&rr_t, lat_r1, lon_c1, &h));
    bfr.fail_on_read = (int)(bfr.reads + 1U);
    check_true("fill_subblock L1008 peek fail",
               !mcu_geo_terrain_decode_block_m(&rr_t, 0U, 3U, out_m));
    bfr.fail_on_read = -1;

    /* 2. terrain_base_patch_init wide-span fallback (L1071 C1: r_span>8, L1072 C2: c_span>8)
     *    + corrupt base under fallback to cover !terrain_base_patch_pred_m at L1156, L1520, L1605, L1711, L2342, L2376! */
    /* 2a. c_span > 8, r_span <= 8: base 4x12 (B=2), res 4x6 (B=2? no, B=4 -> r_span=4<=8, c_span=8..9) -> use base 4x20 (B=2), res 4x8 (B=4): r_span=4<=8, c_span=11>8 */
    bw_init(&bw, bbuf, 256U);
    static uint32_t wchk[64];
    for (unsigned i = 0U; i < 20U; ++i) {
        wchk[i] = bw.bit_pos;
        bw_put_rice(&bw, 5, 2U);
        bw_put_urice(&bw, 0U, 2U);
    }
    test_mgt1_cfg_t wb_c = make_base_cfg(4U, 20U, 2U, 1U, 0U);
    size_t wbc_b = test_mgt1_pack(base_words, &wb_c, wchk, 20U, bbuf, bw_words_with_guard(&bw));
    check_true("wide c base open", mcu_geo_terrain_open(base_words, wbc_b, &base_t));
    bw_init(&bw, bbuf, 256U);
    wchk[0] = 0U;
    bw_put_urice(&bw, 0U, 2U);
    wchk[1] = bw.bit_pos;
    bw_put_urice(&bw, 0U, 2U);
    test_mgt1_cfg_t wr_c = make_base_cfg(4U, 8U, 4U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
    size_t wrc_b = test_mgt1_pack(res_words, &wr_c, wchk, 2U, bbuf, bw_words_with_guard(&bw));
    check_true("wide c res open", mcu_geo_terrain_open_with_base(res_words, wrc_b, &base_t, NULL, &res_t));
    check_true("wide c fallback ok (L1072 C2)", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));

    /* 2b. r_span > 8 (and base 15x15 B=15, res 15x15 B=15 -> r_span=15>8):
     *     With corrupt base block 0 (ac_bits=1), patch_init skips patch (L1071 C1) and returns true,
     *     so every mode's per-cell base_patch_pred_m fails cleanly! */
    bw_init(&bw, bbuf, 256U);
    wchk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 1U, 2U); /* corrupt base blk 0 */
    bw_put_bits(&bw, 0U, 1U);
    test_mgt1_cfg_t wb_15 = make_base_cfg(15U, 15U, 15U, 1U, 0U);
    size_t wb15_b = test_mgt1_pack(base_words, &wb_15, wchk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("wide15 bad base open", mcu_geo_terrain_open(base_words, wb15_b, &base_t));
    /* Build 4 residual modes over bad base (SKIP, SPARSE_FIX, DPCM_MED, DCT_GUARD) */
    for (unsigned m = 0U; m < 4U; ++m) {
        bw_init(&bw, bbuf, 256U);
        bw_init(&pbw, ptmp, 64U);
        if (m == 0U) {
            /* SKIP: ac_bits = 0 */
        } else if (m == 1U) {
            /* SPARSE_FIX: mode=2 + 1 entry */
            bw_put_bits(&pbw, 2U, 2U);
            bw_put_sparse_entry(&pbw, 1U, 1);
        } else if (m == 2U) {
            /* DPCM_MED SPARSE */
            bw_put_bits(&pbw, 0U, 2U);
            bw_put_bits(&pbw, 0U, 1U);
            bw_put_sparse_entry(&pbw, 1U, 1);
        } else {
            /* DCT_GUARD has_out=0 with 1 coeff */
            bw_put_bits(&pbw, 3U, 2U);
            bw_put_bits(&pbw, 0U, 1U);
            bw_put_sparse_entry(&pbw, 1U, 1);
        }
        wchk[0] = 0U;
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
        test_mgt1_cfg_t wr_15 = make_base_cfg(15U, 15U, 15U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
        wr_15.q_dct_mm = 1000U;
        size_t wr15_b = test_mgt1_pack(res_words, &wr_15, wchk, 1U, bbuf, bw_words_with_guard(&bw));
        check_true("wide15 res open",
                   mcu_geo_terrain_open_with_base(res_words, wr15_b, &base_t, NULL, &res_t));
        /* Covers L2342 (SKIP), L2376 (SPARSE_FIX), L1156 (DPCM_M), L1520 (DCT_BLK) */
        check_true("wide15 decode_block_m base fail",
                   !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
        /* Covers L1605 (SKIP/SPARSE_FIX), L1156 (DPCM_M), L1711 (DCT_MAX) */
        check_true("wide15 block_max base fail",
                   !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));
        /* Covers decode_cell_m L1337 (DPCM), L1366 (SPARSE_FIX), L1274 (DCT_CELL) */
        check_true("wide15 hae base fail", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
    }

    /* 3. DPCM error paths (terrain_dpcm_init, next_err, decode_dpcm_q, decode_dpcm_m) */
    /* 3a. Standalone DPCM block via decode_block_m (L1060 C1, L1140 [CCC], L1154 F)
     *     and single-cell queries at (0,0), (0,1), (1,0) for decode_dpcm_q L725 [CCCC] */
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 0U, 2U); /* DPCM_MED */
    bw_put_bits(&pbw, 0U, 1U); /* SPARSE */
    bw_put_sparse_entry(&pbw, 1U, 3);
    chk[0] = 0U;
    bw_put_rice(&bw, 20, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t dp4cfg = make_base_cfg(4U, 4U, 4U, 1U, 0U);
    size_t dp4b = test_mgt1_pack(res_words, &dp4cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("dpcm4 open", mcu_geo_terrain_open(res_words, dp4b, &res_t));
    check_true("dpcm4 decode_block_m standalone", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
    check_true("dpcm4 L725 (0,0)", mcu_geo_terrain_hae_e7_m(&res_t, 9000000, 1000000, &h));
    check_near("dpcm4 (0,0)==dc", h, 20.0f, 1e-4f);
    check_true("dpcm4 L725 (0,1)", mcu_geo_terrain_hae_e7_m(&res_t, 9000000, 3500000, &h));
    check_true("dpcm4 L725 (1,0)", mcu_geo_terrain_hae_e7_m(&res_t, 6500000, 1000000, &h));
    /* Also HAS_BASE DPCM cell (0,0) -> L725 (T, F, T, T) */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    size_t dp4_bb = test_mgt1_pack(base_words, &dp4cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("dpcm4 base open", mcu_geo_terrain_open(base_words, dp4_bb, &base_t));
    bw_init(&bw, bbuf, 256U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    test_mgt1_cfg_t dp4rcfg = make_base_cfg(4U, 4U, 4U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
    size_t dp4rb = test_mgt1_pack(res_words, &dp4rcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("dpcm4 res open", mcu_geo_terrain_open_with_base(res_words, dp4rb, &base_t, NULL, &res_t));
    check_true("dpcm4 L725 HAS_BASE (0,0)", mcu_geo_terrain_hae_e7_m(&res_t, 9000000, 1000000, &h));

    /* 3b. dpcm_init & decode_dpcm_{q,m} failure variants:
     *     0: ac_bits=2 (L626), 1: RICE ac_bits=6 (L649), 2: RICE k=14 (L658),
     *     3: SPARSE bad 2nd entry (L680), 4: RICE trailing padding bits (L795, L1174),
     *     5: int16 pixel overflow (L1148), 6: non-DPCM mode, 7: RICE unary run past the payload */
    for (unsigned knd = 0U; knd < 8U; ++knd) {
        bw_init(&bw, bbuf, 256U);
        bw_init(&pbw, ptmp, 64U);
        bw_put_bits(&pbw, (knd == 6U) ? 2U : 0U, 2U); /* SPARSE_FIX (needs HAS_BASE) or DPCM_MED */
        if (knd == 0U) {
            /* ac_bits=2 -> pos>=end_pos in dpcm_init */
        } else if (knd == 1U) {
            bw_put_bits(&pbw, 1U, 1U); /* RICE */
            bw_put_bits(&pbw, 0U, 3U); /* only 3 bits < 4 for k */
        } else if (knd == 2U) {
            bw_put_bits(&pbw, 1U, 1U);
            bw_put_bits(&pbw, 14U, 4U); /* k=14 > 13 */
        } else if (knd == 3U) {
            bw_put_bits(&pbw, 0U, 1U); /* SPARSE */
            bw_put_sparse_entry(&pbw, 1U, 1); /* valid 1st entry */
            bw_put_zeros(&pbw, 12U); /* invalid 2nd entry -> L680! */
        } else if (knd == 4U) {
            bw_put_bits(&pbw, 1U, 1U); /* RICE k=0 for B=2 (3 pixels) + 2 extra trailing bits */
            bw_put_bits(&pbw, 0U, 4U);
            bw_put_rice(&pbw, 0, 0U);
            bw_put_rice(&pbw, 0, 0U);
            bw_put_rice(&pbw, 0, 0U);
            bw_put_bits(&pbw, 0U, 2U); /* trailing bits -> st.pos != st.end_pos */
        } else if (knd == 6U) {
            bw_put_bits(&pbw, 3U, 2U);
        } else if (knd == 7U) {
            bw_put_bits(&pbw, 1U, 1U);
            bw_put_bits(&pbw, 0U, 4U);
            bw_put_ones(&pbw, 40U);
        } else {
            bw_put_bits(&pbw, 0U, 1U); /* SPARSE with dc=32767 + err=5 -> L1148 */
            bw_put_sparse_entry(&pbw, 1U, 5);
        }
        chk[0] = 0U;
        test_mgt1_cfg_t k2cfg = make_base_cfg(2U, 2U, 2U, 1U, 0U);
        k2cfg.k_dc = 12U;
        bw_put_rice(&bw, (knd == 5U) ? 32767 : 0, 12U);
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
        size_t kb = test_mgt1_pack(res_words, &k2cfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
        check_true("dpcm knd open", mcu_geo_terrain_open(res_words, kb, &res_t));
        check_true("dpcm knd decode_block fail", !mcu_geo_terrain_decode_block(&res_t, 0U, 0U, out_q));
        check_true("dpcm knd decode_block_m fail", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
        if (knd == 0U) {
            check_true("dpcm knd hae fail (L1331)", !mcu_geo_terrain_hae_e7_m(&res_t, 2000000, 8000000, &h));
            check_true("dpcm knd bmax fail (L1565)", !mcu_geo_terrain_block_max_e7_m(&res_t, 2000000, 8000000, &h));
        }
    }

    /* dpcm_init reader peek fails at L630 (pos=hdr.pos+2) and L653 (pos=hdr.pos+3) */
    for (unsigned step = 0U; step < 2U; ++step) {
        bw_init(&bw, bbuf, 256U);
        chk[0] = 0U;
        bw_put_rice(&bw, 0, 2U);
        bw_put_urice(&bw, 0U, 2U);
        /* hdr=6 bits (dc=0:3b, ac_bits=8:q=2->3+2=5b => hdr=8 bits).
         * Want hdr.pos+2+step == 288 (word 9) so chk[1] = 288 - 8 - 2 - step = 278 - step! */
        bw.bit_pos = 278U - step;
        chk[1] = bw.bit_pos;
        bw_put_rice(&bw, 0, 2U);
        bw_put_urice(&bw, 8U, 2U);
        bw_put_bits(&bw, 0U, 2U); /* DPCM_MED */
        bw_put_bits(&bw, 1U, 1U); /* RICE */
        bw_put_bits(&bw, 0U, 5U);
        test_mgt1_cfg_t dp2r = make_base_cfg(2U, 4U, 2U, 1U, 0U);
        size_t db = test_mgt1_pack(res_words, &dp2r, chk, 2U, bbuf, 12U);
        test_fault_reader_t dfr = {(const uint8_t *)res_words, db, 0U, -1, 0U, 0U};
        check_true("dpcm_init peek open",
                   mcu_geo_terrain_open_reader(test_fault_read_cb, &dfr, db, win, sizeof(win), &res_t));
        check_true("dpcm_init peek prime", mcu_geo_terrain_decode_block(&res_t, 0U, 0U, out_q));
        dfr.fail_on_read = (int)(dfr.reads + 1U);
        check_true("dpcm_init peek fail", !mcu_geo_terrain_decode_block(&res_t, 0U, 1U, out_q));
    }

    /* 4. DCT_GUARD full branch & MC/DC matrix (L1189-1209, L1232-1289, L1385-1526, L1631-1717) */
    /* 4a. L1189 C1 (q_dct_mm==0) and C2+C3 (q_dct_mm>0, B=4) */
    for (unsigned bad_dct = 0U; bad_dct < 2U; ++bad_dct) {
        bw_init(&bw, bbuf, 256U);
        chk[0] = 0U;
        bw_put_rice(&bw, 0, 2U);
        bw_put_urice(&bw, 3U, 2U);
        bw_put_bits(&bw, 3U, 2U); /* DCT_GUARD */
        bw_put_bits(&bw, 0U, 1U);
        test_mgt1_cfg_t dcfg = (bad_dct == 0U) ? make_base_cfg(15U, 15U, 15U, 1U, 0U)
                                               : make_base_cfg(4U, 4U, 4U, 1U, 0U);
        dcfg.q_dct_mm = (bad_dct == 0U) ? 0U : 1000U;
        size_t db = test_mgt1_pack(res_words, &dcfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
        check_true("dct bad cfg open", mcu_geo_terrain_open(res_words, db, &res_t));
        check_true("dct bad cfg cell fail", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
        check_true("dct bad cfg blk fail", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
        check_true("dct bad cfg bmax fail", !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));
    }

    /* 4b. Standalone B=15 DCT_GUARD valid cases:
     *     - has_out=0 + nonzero AC at slot 225 (cur_d = 28 >= 15) -> covers cur_d>=b, has_base=F, has_out=F
     *     - has_out=1 + dct_bits=0 (empty DCT -> max_u_cnt==0, u_mask==0) + 1 valid outlier */
    test_mgt1_cfg_t sd15 = make_base_cfg(15U, 15U, 15U, 1U, 0U);
    sd15.q_dct_mm = 1000U;
    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 3U, 2U); /* DCT_GUARD */
    bw_put_bits(&pbw, 0U, 1U); /* has_out=0 */
    bw_put_sparse_entry(&pbw, 225U, -2); /* slot 225 => cur_d=28 >= 15 (v=14,u=14) */
    chk[0] = 0U;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    size_t d15b = test_mgt1_pack(res_words, &sd15, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("dct15 cur_d>=b open", mcu_geo_terrain_open(res_words, d15b, &res_t));
    check_true("dct15 cur_d>=b cell", mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
    check_true("dct15 cur_d>=b blk", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
    check_true("dct15 cur_d>=b bmax", mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));

    bw_init(&bw, bbuf, 256U);
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 3U, 2U); /* DCT_GUARD */
    bw_put_bits(&pbw, 1U, 1U); /* has_out=1 */
    bw_put_urice(&pbw, 0U, 8U); /* dct_bits=0 -> empty DCT */
    bw_put_sparse_entry(&pbw, 1U, 4); /* outlier at slot 1 */
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    d15b = test_mgt1_pack(res_words, &sd15, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("dct15 empty open", mcu_geo_terrain_open(res_words, d15b, &res_t));
    check_true("dct15 empty blk", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
    check_true("dct15 empty bmax", mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));

    /* 4c. DCT_GUARD error cases:
     *     0: ac_bits=2 (L1194), 1: has_out=1 ac_bits=3 (L1206), 2: dct_bits>rem (L1209),
     *     3: bad 1st DCT entry (L1249, L1400, L1665), 4: bad 2nd DCT entry (L1420),
     *     5: bad 1st outlier (L1289, L1509, L1647), 6: bad 2nd outlier (L1526, L1717) */
    for (unsigned dk = 0U; dk < 7U; ++dk) {
        bw_init(&bw, bbuf, 256U);
        bw_init(&pbw, ptmp, 64U);
        bw_put_bits(&pbw, 3U, 2U);
        if (dk == 0U) {
            /* ac_bits=2 */
        } else if (dk == 1U) {
            bw_put_bits(&pbw, 1U, 1U); /* truncated before dct_bits */
        } else if (dk == 2U) {
            bw_put_bits(&pbw, 1U, 1U);
            bw_put_urice(&pbw, 50U, 8U); /* dct_bits=50 > rem=0 */
        } else if (dk == 3U) {
            bw_put_bits(&pbw, 0U, 1U);
            bw_put_zeros(&pbw, 12U); /* invalid 1st DCT sparse entry */
        } else if (dk == 4U) {
            bw_put_bits(&pbw, 0U, 1U);
            bw_put_sparse_entry(&pbw, 1U, 1);
            bw_put_zeros(&pbw, 12U); /* invalid 2nd DCT sparse entry */
        } else if (dk == 5U) {
            bw_put_bits(&pbw, 1U, 1U);
            bw_put_urice(&pbw, 0U, 8U);
            bw_put_zeros(&pbw, 12U); /* invalid 1st outlier */
        } else {
            bw_put_bits(&pbw, 1U, 1U);
            bw_put_urice(&pbw, 0U, 8U);
            bw_put_sparse_entry(&pbw, 1U, 1);
            bw_put_zeros(&pbw, 12U); /* invalid 2nd outlier */
        }
        chk[0] = 0U;
        bw_put_rice(&bw, 0, 2U);
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
        d15b = test_mgt1_pack(res_words, &sd15, chk, 1U, bbuf, bw_words_with_guard(&bw));
        check_true("dct err open", mcu_geo_terrain_open(res_words, d15b, &res_t));
        check_true("dct err cell", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 5000000, &h));
        check_true("dct err blk", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
        check_true("dct err bmax", !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));
    }

    /* 4d. DCT_GUARD surface against the analytic DCT-II sum
     *     10 + (2 / B) * sum(c * a_v * a_u * cos(pi*v*(2y+1)/(2B)) * cos(pi*u*(2x+1)/(2B))) with
     *     c(0,1) = 40, c(1,0) = -90, c(2,1) = 25, c(3,B-1) = -7: odd and even v and u, and the last
     *     column, which completes the zero-padded group of four of the horizontal pass. */
    for (unsigned big = 0U; big < 2U; ++big) {
        static const float ref[2][6] = {
            {8.46162f, -5.52479f, 25.52479f, 10.0f, 11.53838f, 4.12482f},
            {9.27735f, 2.24900f, 17.79925f, 8.10000f, 10.67440f, 6.14273f},
        };
        unsigned bs = (big != 0U) ? 30U : 15U;
        const unsigned cells[6][2] = {{0U, 0U},      {0U, bs - 1U},       {bs - 1U, 0U},
                                      {7U, 7U},      {bs - 1U, bs - 1U},  {4U, bs / 2U}};
        test_mgt1_cfg_t scfg = make_base_cfg((uint16_t)bs, (uint16_t)bs, (uint8_t)bs, 1U, 0U);
        scfg.q_dct_mm = 1000U;
        bw_init(&bw, bbuf, 256U);
        bw_init(&pbw, ptmp, 64U);
        bw_put_bits(&pbw, 3U, 2U); /* DCT_GUARD */
        bw_put_bits(&pbw, 0U, 1U); /* has_out=0 */
        bw_put_sparse_entry(&pbw, 2U, 40);
        bw_put_sparse_entry(&pbw, 1U, -90);
        bw_put_sparse_entry(&pbw, 6U, 25);
        bw_put_sparse_entry(&pbw, (big != 0U) ? 514U : 139U, -7);
        chk[0] = 0U;
        bw_put_rice(&bw, 10, 2U);
        bw_put_urice(&bw, pbw.bit_pos, 2U);
        for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
            bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
        }
        size_t sb = test_mgt1_pack(res_words, &scfg, chk, 1U, bbuf, bw_words_with_guard(&bw));
        check_true("dct surface open", mcu_geo_terrain_open(res_words, sb, &res_t));
        check_true("dct surface blk", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
        for (unsigned i = 0U; i < 6U; ++i) {
            check_near("dct surface value", out_m[(cells[i][0] * bs) + cells[i][1]], ref[big][i], 1e-4f);
        }
        float top = out_m[0];
        for (unsigned i = 0U; i < (bs * bs); ++i) {
            top = (out_m[i] > top) ? out_m[i] : top;
        }
        check_true("dct surface bmax", mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 5000000, &h));
        check_near("dct surface bmax val", h, top, 1e-5f);
        for (unsigned y = 0U; y < bs; ++y) {
            unsigned x = (y * 7U) % bs;
            int32_t half = 5000000 / (int32_t)bs;
            int32_t la = 10000000 - (((2 * (int32_t)y) + 1) * half);
            int32_t lo = ((2 * (int32_t)x) + 1) * half;
            check_true("dct surface cell", mcu_geo_terrain_hae_e7_m(&res_t, la, lo, &h));
            check_near("dct surface cell val", h, out_m[(y * bs) + x], 1e-5f);
        }
    }

    /* 4e. terrain_open_payload reader peek fail at hdr.pos */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    /* dc=0 (3b), ac_bits=3 (3b): hdr=6b; hdr.pos == 288 (word 9, past the window) => chk[1] = 282 */
    bw.bit_pos = 282U;
    chk[1] = 282U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 3U, 2U);
    bw_put_bits(&bw, 3U, 2U);
    bw_put_bits(&bw, 0U, 1U);
    test_mgt1_cfg_t sd15_2 = make_base_cfg(15U, 30U, 15U, 1U, 0U);
    sd15_2.q_dct_mm = 1000U;
    d15b = test_mgt1_pack(res_words, &sd15_2, chk, 2U, bbuf, 12U);
    test_fault_reader_t dfr = {(const uint8_t *)res_words, d15b, 0U, -1, 0U, 0U};
    check_true("dct peek open_reader",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &dfr, d15b, win, sizeof(win), &res_t));
    check_true("dct peek prime", mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
    dfr.fail_on_read = (int)(dfr.reads + 1U);
    check_true("dct peek fail", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 1U, out_m));
}

/* @verifies REQ-TER-HLR-003, REQ-TER-LLR-015, REQ-TER-LLR-016, REQ-TER-LLR-017, REQ-TER-LLR-018 [normal, robustness] (test_terrain_api_and_faults) */
static void test_terrain_api_and_faults(void)
{
    static uint32_t bbuf[256];
    static uint32_t ptmp[64];
    static uint32_t tbuf[256];
    static uint32_t rbuf[256];
    static uint32_t win[16];
    static float out_m[64];
    static int16_t out_q[64];
    uint32_t chk[16];
    test_bw_t bw, pbw;
    mcu_geo_terrain_t t, res_t;
    float h = 0.0f;

    /* Build 2x3-block (rows=4, cols=6, B=2, sub_stride=1, HAS_BMAX) tile with heights [50, 10, 80] on row 0 */
    const int32_t dcs[6] = {50, 10, 80, 20, 30, 40};
    bw_init(&bw, bbuf, 256U);
    for (unsigned i = 0U; i < 6U; ++i) {
        chk[i] = bw.bit_pos;
        bw_put_rice(&bw, dcs[i], 4U);
        bw_put_urice(&bw, 0U, 2U); /* bmax_d = 0 */
        bw_put_urice(&bw, 0U, 2U); /* CONST */
    }
    test_mgt1_cfg_t cfg = make_base_cfg(4U, 6U, 2U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BMAX);
    cfg.k_dc = 4U;
    size_t tb = test_mgt1_pack(tbuf, &cfg, chk, 6U, bbuf, bw_words_with_guard(&bw));
    check_true("api tile open", mcu_geo_terrain_open(tbuf, tb, &t));

    /* 1. NULL / out-of-bounds MC/DC guards on public APIs */
    check_true("hae NULL tile", !mcu_geo_terrain_hae_e7_m(NULL, 0, 0, &h));
    check_true("hae NULL out", !mcu_geo_terrain_hae_e7_m(&t, 0, 0, NULL));
    check_true("bmax NULL tile", !mcu_geo_terrain_block_max_e7_m(NULL, 0, 0, &h));
    check_true("bmax NULL out", !mcu_geo_terrain_block_max_e7_m(&t, 0, 0, NULL));
    check_true("bmax oob", !mcu_geo_terrain_block_max_e7_m(&t, -100, 0, &h));
    check_true("box_max NULL tile", !mcu_geo_terrain_box_max_e7_m(NULL, 0, 1, 0, 1, &h));
    check_true("box_max NULL out", !mcu_geo_terrain_box_max_e7_m(&t, 0, 1, 0, 1, NULL));
    check_true("box_max south disjoint", !mcu_geo_terrain_box_max_e7_m(&t, -200, -100, 0, 1000, &h));
    check_true("box_max north disjoint",
               !mcu_geo_terrain_box_max_e7_m(&t, 10000100, 10000200, 0, 1000, &h));
    check_true("decode_block NULL tile", !mcu_geo_terrain_decode_block(NULL, 0U, 0U, out_q));
    check_true("decode_block NULL out", !mcu_geo_terrain_decode_block(&t, 0U, 0U, NULL));
    check_true("decode_block tc>=nt_c", !mcu_geo_terrain_decode_block(&t, 0U, 3U, out_q));
    check_true("decode_block_m NULL tile", !mcu_geo_terrain_decode_block_m(NULL, 0U, 0U, out_m));
    check_true("decode_block_m NULL out", !mcu_geo_terrain_decode_block_m(&t, 0U, 0U, NULL));
    check_true("decode_block_m tr>=nt_r", !mcu_geo_terrain_decode_block_m(&t, 2U, 0U, out_m));
    check_true("decode_block_m tc>=nt_c", !mcu_geo_terrain_decode_block_m(&t, 0U, 3U, out_m));
    check_true("decode_tile NULL tile", !mcu_geo_terrain_decode_tile(NULL, out_q));
    check_true("decode_tile NULL out", !mcu_geo_terrain_decode_tile(&t, NULL));

    /* 2. box_max_e7_m full branch & MC/DC coverage */
    /* East-edge clip (L2178 T), exact south edge (L2194 T), exact east edge (L2202 T) */
    check_true("box_max east clip", mcu_geo_terrain_box_max_e7_m(&t, 6000000, 9000000, 5000000, 15000000, &h));
    check_true("box_max exact south+east",
               mcu_geo_terrain_box_max_e7_m(&t, 0, 0, 10000000, 10000000, &h));
    /* L2217 MC/DC: full rows with tc0>0 (tc=1..2) and with tc1<nt_c-1 (tc=0..1) */
    check_true("box_max full rows tc0>0",
               mcu_geo_terrain_box_max_e7_m(&t, 0, 10000000, 4000000, 10000000, &h));
    check_true("box_max full rows tc1<nt_c-1",
               mcu_geo_terrain_box_max_e7_m(&t, 0, 10000000, 0, 5000000, &h));
    /* L2244 (tc == next_chk_tc) & L2262 ([50, 10, 80] -> !have_best T, bmax>best F, bmax>best T) */
    check_true("box_max multi-chk 3-blk",
               mcu_geo_terrain_box_max_e7_m(&t, 6000000, 9000000, 0, 9500000, &h));
    check_near("box_max multi-chk val", h, 80.0f, 1e-4f);

    /* box_max_e7_m with sub_stride=2 starting at tc0=1 (L2236 skip loop valid & L2237 corrupt) */
    test_mgt1_cfg_t s2cfg = make_base_cfg(4U, 6U, 2U, 2U, MCU_GEO_TERRAIN_FLAG_HAS_BMAX);
    s2cfg.k_dc = 4U;
    bw_init(&bw, bbuf, 256U);
    for (unsigned tr = 0U; tr < 2U; ++tr) {
        chk[tr * 2U] = bw.bit_pos;
        bw_put_rice(&bw, 10, 4U);
        bw_put_urice(&bw, 0U, 2U);
        bw_put_urice(&bw, 0U, 2U);
        bw_put_rice(&bw, 5, 4U);
        bw_put_urice(&bw, 0U, 2U);
        bw_put_urice(&bw, 0U, 2U);
        chk[tr * 2U + 1U] = bw.bit_pos;
        bw_put_rice(&bw, 20, 4U);
        bw_put_urice(&bw, 0U, 2U);
        bw_put_urice(&bw, 0U, 2U);
    }
    size_t s2b = test_mgt1_pack(rbuf, &s2cfg, chk, 4U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t s2t;
    check_true("box_max s2 open", mcu_geo_terrain_open(rbuf, s2b, &s2t));
    check_true("box_max s2 tc0=1 skip ok",
               mcu_geo_terrain_box_max_e7_m(&s2t, 6000000, 9000000, 4000000, 6000000, &h));
    check_near("box_max s2 tc0=1 val", h, 15.0f, 1e-4f);
    /* Corrupt all payload words (except trailing zero guard) in s2 so blk (0,0) header fails */
    volatile uint32_t *vrbuf = rbuf;
    for (size_t wi = 12U + 4U; wi + 1U < s2b / 4U; ++wi) {
        vrbuf[wi] = 0xffffffffU;
    }
    check_true("box_max s2 corrupt open", mcu_geo_terrain_open(rbuf, s2b, &s2t));
    check_true("box_max s2 L2237 fail",
               !mcu_geo_terrain_box_max_e7_m(&s2t, 6000000, 9000000, 4000000, 6000000, &h));
    check_true("box_max s2 L2253 fail",
               !mcu_geo_terrain_box_max_e7_m(&s2t, 6000000, 9000000, 500000, 2000000, &h));
    check_true("decode_tile L2422 fail", !mcu_geo_terrain_decode_tile(&s2t, out_q));

    /* box_max_e7_m & decode_tile checkpoint faults (L2229-2230, L2246-2247, L2406, L2414-2415) */
    uint32_t mut[256];
    test_copy_u32(mut, tbuf, tb / 4U);
    mut[12U + 1U] = t.max_bits; /* chk(0,1) >= max_bits */
    mcu_geo_terrain_t tm;
    check_true("chk_oob1 open", mcu_geo_terrain_open(mut, tb, &tm));
    check_true("box_max L2230 init chk oob",
               !mcu_geo_terrain_box_max_e7_m(&tm, 6000000, 9000000, 4000000, 6000000, &h));
    check_true("box_max L2247 mid chk oob",
               !mcu_geo_terrain_box_max_e7_m(&tm, 6000000, 9000000, 500000, 6000000, &h));
    check_true("decode_tile L2415 mid chk oob", !mcu_geo_terrain_decode_tile(&tm, out_q));
    check_true("bmax_e7 L2135 seek fail", !mcu_geo_terrain_block_max_e7_m(&tm, 8000000, 5000000, &h));
    check_true("decode_block_m L2312 seek fail", !mcu_geo_terrain_decode_block_m(&tm, 0U, 1U, out_m));
    mut[12U + 1U] = tbuf[12U + 1U];
    mut[12U + 3U] = t.max_bits; /* chk(1,0) >= max_bits -> decode_tile L2406 C2 */
    check_true("chk_oob_r1 open", mcu_geo_terrain_open(mut, tb, &tm));
    check_true("decode_tile L2406 C2", !mcu_geo_terrain_decode_tile(&tm, out_q));

    /* Reader I/O failures on chk reads for L2229 C1, L2246 C1, L2406 C1, L2414 C1 */
    test_fault_reader_t fr = {(const uint8_t *)tbuf, tb, 0U, -1, 0U, 0U};
    check_true("box_chk_io open",
               mcu_geo_terrain_open_reader(test_fault_read_cb, &fr, tb, win, sizeof(win), &tm));
    fr.fail_off_lo = 48U + 1U * 4U; /* chk(0,1) */
    fr.fail_off_hi = fr.fail_off_lo + 4U;
    check_true("box_max L2229 C1",
               !mcu_geo_terrain_box_max_e7_m(&tm, 6000000, 9000000, 4000000, 6000000, &h));
    check_true("box_max L2246 C1",
               !mcu_geo_terrain_box_max_e7_m(&tm, 6000000, 9000000, 500000, 6000000, &h));
    check_true("decode_tile L2414 C1", !mcu_geo_terrain_decode_tile(&tm, out_q));
    fr.fail_off_lo = 48U + 3U * 4U; /* chk(1,0) */
    fr.fail_off_hi = fr.fail_off_lo + 4U;
    check_true("decode_tile L2406 C1", !mcu_geo_terrain_decode_tile(&tm, out_q));
    fr.fail_off_lo = 0U;
    fr.fail_off_hi = 0U;

    /* 3. !HAS_BMAX standalone tile: CONST block_max_m (L1545 [CC]), decode_block_m CONST (L2320 [CC] + L2322),
     *    box_max_e7_m !has_bmax valid (L2257 F) & corrupt (L2259 T), plus ac_bits=1 & mode=2 rejections */
    test_mgt1_cfg_t nbcfg = make_base_cfg(4U, 4U, 2U, 1U, 0U);
    bw_init(&bw, bbuf, 256U);
    /* blk 0: CONST dc=15 */
    chk[0] = bw.bit_pos;
    bw_put_rice(&bw, 15, 2U);
    bw_put_urice(&bw, 0U, 2U);
    /* blk 1: ac_bits=1 (L1320, L1549, L2288, L2327, L2427) */
    chk[1] = bw.bit_pos;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, 1U, 2U);
    bw_put_bits(&bw, 0U, 1U);
    /* blk 2: standalone mode=2 SPARSE_FIX (L1348, L1563 C2, L1587, L2296, L2361, L2435) */
    chk[2] = bw.bit_pos;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, 2U, 2U);
    bw_put_bits(&bw, 2U, 2U);
    /* blk 3: corrupt DPCM payload (L2440) */
    chk[3] = bw.bit_pos;
    bw_put_rice(&bw, 10, 2U);
    bw_put_urice(&bw, 2U, 2U);
    bw_put_bits(&bw, 0U, 2U); /* ac_bits=2 fails dpcm_init */
    size_t nbb = test_mgt1_pack(rbuf, &nbcfg, chk, 4U, bbuf, bw_words_with_guard(&bw));
    mcu_geo_terrain_t nbt;
    check_true("nb open", mcu_geo_terrain_open(rbuf, nbb, &nbt));
    check_true("nb blk0 bmax CONST (L1545)", mcu_geo_terrain_block_max_e7_m(&nbt, 8000000, 2000000, &h));
    check_near("nb blk0 bmax val", h, 15.0f, 1e-4f);
    check_true("nb blk0 decode_block_m CONST (L2320)", mcu_geo_terrain_decode_block_m(&nbt, 0U, 0U, out_m));
    check_near("nb blk0 m val", out_m[3], 15.0f, 1e-4f);
    check_true("nb blk0 box_max !has_bmax ok (L2257 F)",
               mcu_geo_terrain_box_max_e7_m(&nbt, 6000000, 9000000, 1000000, 4000000, &h));
    check_true("nb blk1 box_max !has_bmax fail (L2259)",
               !mcu_geo_terrain_box_max_e7_m(&nbt, 6000000, 9000000, 6000000, 9000000, &h));
    /* blk 1: ac_bits=1 */
    check_true("nb ac1 hae (L1320)", !mcu_geo_terrain_hae_e7_m(&nbt, 8000000, 8000000, &h));
    check_true("nb ac1 bmax (L1549)", !mcu_geo_terrain_block_max_e7_m(&nbt, 8000000, 8000000, &h));
    check_true("nb ac1 dec_blk (L2288)", !mcu_geo_terrain_decode_block(&nbt, 0U, 1U, out_q));
    check_true("nb ac1 dec_blk_m (L2327)", !mcu_geo_terrain_decode_block_m(&nbt, 0U, 1U, out_m));
    check_true("nb ac1 dec_tile (L2427)", !mcu_geo_terrain_decode_tile(&nbt, out_q));
    /* blk 2: mode=2 SPARSE_FIX on standalone */
    check_true("nb m2 hae (L1348)", !mcu_geo_terrain_hae_e7_m(&nbt, 2000000, 2000000, &h));
    check_true("nb m2 bmax (L1563/L1587)", !mcu_geo_terrain_block_max_e7_m(&nbt, 2000000, 2000000, &h));
    check_true("nb m2 dec_blk (L2296)", !mcu_geo_terrain_decode_block(&nbt, 1U, 0U, out_q));
    check_true("nb m2 dec_blk_m (L2361)", !mcu_geo_terrain_decode_block_m(&nbt, 1U, 0U, out_m));
    /* Patch blk 1 to CONST so decode_tile reaches blk 2 (L2435) then patch blk 2 to CONST so it reaches blk 3 (L2440) */
    rbuf[12U + 1U] = chk[0];
    check_true("nb tile m2 open", mcu_geo_terrain_open(rbuf, nbb, &nbt));
    check_true("nb tile L2435 mode>1", !mcu_geo_terrain_decode_tile(&nbt, out_q));
    rbuf[12U + 2U] = chk[0];
    check_true("nb tile dpcm open", mcu_geo_terrain_open(rbuf, nbb, &nbt));
    check_true("nb tile L2440 dpcm fail", !mcu_geo_terrain_decode_tile(&nbt, out_q));

    /* 4. HAS_BASE SPARSE_FIX errors (L1358, L1596, L1610, L2368, L2381) + patch_init fail (L1573, L2332) + decode_tile HAS_BASE (L2397) */
    test_mgt1_cfg_t hbcfg = make_base_cfg(2U, 4U, 2U, 1U, MCU_GEO_TERRAIN_FLAG_HAS_BASE);
    bw_init(&bw, bbuf, 256U);
    /* blk 0: SPARSE_FIX bad 1st entry (12 zeros) */
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 2U, 2U);
    bw_put_zeros(&pbw, 12U);
    chk[0] = bw.bit_pos;
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    /* blk 1: SPARSE_FIX valid 1st entry + bad 2nd entry (12 zeros) */
    bw_init(&pbw, ptmp, 64U);
    bw_put_bits(&pbw, 2U, 2U);
    bw_put_sparse_entry(&pbw, 1U, 2);
    bw_put_zeros(&pbw, 12U);
    chk[1] = bw.bit_pos;
    bw_put_urice(&bw, pbw.bit_pos, 2U);
    for (unsigned i = 0U; i < pbw.bit_pos; ++i) {
        bw_put_bits(&bw, (ptmp[i >> 5U] >> (i & 31U)) & 1U, 1U);
    }
    size_t hbb = test_mgt1_pack(rbuf, &hbcfg, chk, 2U, bbuf, bw_words_with_guard(&bw));
    check_true("hb sf open", mcu_geo_terrain_open_with_base(rbuf, hbb, &t, NULL, &res_t));
    check_true("decode_tile HAS_BASE (L2397)", !mcu_geo_terrain_decode_tile(&res_t, out_q));
    check_true("sf1 hae (L1358)", !mcu_geo_terrain_hae_e7_m(&res_t, 5000000, 2000000, &h));
    check_true("sf1 bmax (L1596)", !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 2000000, &h));
    check_true("sf1 dec_blk_m (L2368)", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));
    check_true("sf2 bmax (L1610)", !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 8000000, &h));
    check_true("sf2 dec_blk_m (L2381)", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 1U, out_m));
    /* Corrupt base blk (0,0) -> patch_init fail in block_max (L1573) & decode_block_m (L2332) */
    mcu_geo_terrain_t bad_b;
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 1U, 2U);
    bw_put_bits(&bw, 0U, 1U);
    test_mgt1_cfg_t bb2 = make_base_cfg(2U, 2U, 2U, 1U, 0U);
    size_t bbb = test_mgt1_pack(tbuf, &bb2, chk, 1U, bbuf, bw_words_with_guard(&bw));
    check_true("bad_b open", mcu_geo_terrain_open(tbuf, bbb, &bad_b));
    check_true("hb bad_b open", mcu_geo_terrain_open_with_base(rbuf, hbb, &bad_b, NULL, &res_t));
    check_true("bmax patch_init fail (L1573)", !mcu_geo_terrain_block_max_e7_m(&res_t, 5000000, 2000000, &h));
    check_true("dec_blk_m patch_init fail (L2332)", !mcu_geo_terrain_decode_block_m(&res_t, 0U, 0U, out_m));

    /* 5. Reader peek fail at hdr.pos for decode_cell_m (L1324), decode_block_max_m (L1556),
     *    decode_block (L2292), decode_block_m (L2351), decode_tile (L2431):
     *    blk 0 at bit 0 (CONST, loads words 0..9); blk 1 hdr at bit 282 (dc=0:3b, ac_bits=3:3b -> hdr.pos=288 word 9)! */
    bw_init(&bw, bbuf, 256U);
    chk[0] = 0U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 0U, 2U);
    bw.bit_pos = 282U;
    chk[1] = 282U;
    bw_put_rice(&bw, 0, 2U);
    bw_put_urice(&bw, 3U, 2U);
    bw_put_bits(&bw, 0U, 3U);
    test_mgt1_cfg_t pfcfg = make_base_cfg(2U, 4U, 2U, 1U, 0U);
    size_t pfb = test_mgt1_pack(tbuf, &pfcfg, chk, 2U, bbuf, 12U);
    for (unsigned op = 0U; op < 5U; ++op) {
        test_fault_reader_t pfr = {(const uint8_t *)tbuf, pfb, 0U, -1, 0U, 0U};
        mcu_geo_terrain_t pt;
        check_true("hdr_peek open",
                   mcu_geo_terrain_open_reader(test_fault_read_cb, &pfr, pfb, win, sizeof(win), &pt));
        if (op == 4U) {
            /* decode_tile: reads 0..2=open, read 3=win(0..9) for blk 0, read 4=chk[1], read 5=reload word 9 at hdr.pos=288 -> fail! */
            pfr.fail_on_read = 5;
            check_true("hdr_peek decode_tile (L2431)", !mcu_geo_terrain_decode_tile(&pt, out_q));
        } else {
            check_true("hdr_peek prime", mcu_geo_terrain_decode_block(&pt, 0U, 0U, out_q));
            pfr.fail_on_read = (int)(pfr.reads + 1U); /* allow chk[1], fail word 9 at hdr.pos=288 */
            if (op == 0U) {
                check_true("hdr_peek cell (L1324)", !mcu_geo_terrain_hae_e7_m(&pt, 5000000, 8000000, &h));
            } else if (op == 1U) {
                check_true("hdr_peek bmax (L1556)", !mcu_geo_terrain_block_max_e7_m(&pt, 5000000, 8000000, &h));
            } else if (op == 2U) {
                check_true("hdr_peek dec_blk (L2292)", !mcu_geo_terrain_decode_block(&pt, 0U, 1U, out_q));
            } else {
                check_true("hdr_peek dec_blk_m (L2351)", !mcu_geo_terrain_decode_block_m(&pt, 0U, 1U, out_m));
            }
        }
    }
}

/* @verifies REQ-CORE-HLR-003, REQ-CORE-LLR-011, REQ-WMM-HLR-002, REQ-WMM-LLR-008, REQ-WMM-LLR-009 [normal, robustness] (test_mag_validity) */
static void test_mag_validity(void)
{
    const float qnan = test_u32_to_f32(0x7fc00000U);
    const float pinf = test_u32_to_f32(0x7f800000U);
    mcu_geo_mag_elements_t el;

    /* Valid mid-latitude field */
    mcu_geo_mag_t m_ok = {21258.0f, 4431.0f, -55968.0f};
    check_true("mag_valid ok", mcu_geo_mag_elements_valid(&m_ok, &el));
    check_near("mag_valid H", el.horizontal_nt, 21714.9f, 1.0f);

    /* Blackout zone (H < 2000 nT) */
    mcu_geo_mag_t m_bo = {1000.0f, 1000.0f, 55000.0f};
    check_true("mag_valid blackout", !mcu_geo_mag_elements_valid(&m_bo, &el));

    /* Non-finite inputs (MC/DC for north, east, down) */
    mcu_geo_mag_t m_n = {qnan, 0.0f, 0.0f};
    mcu_geo_mag_t m_e = {20000.0f, pinf, 0.0f};
    mcu_geo_mag_t m_d = {20000.0f, 0.0f, qnan};
    check_true("mag_valid nan N", !mcu_geo_mag_elements_valid(&m_n, &el));
    check_true("mag_valid inf E", !mcu_geo_mag_elements_valid(&m_e, &el));
    check_true("mag_valid nan D", !mcu_geo_mag_elements_valid(&m_d, &el));
    /* The field from a NaN latitude is rejected as well */
    mcu_geo_mag_t m_lat;
    mcu_geo_wmm2025_sweet(qnan, 0.0f, 0.0f, 2026.0f, &m_lat);
    check_true("mag_valid nan lat field", !mcu_geo_mag_elements_valid(&m_lat, &el));
    /* Overflow in x*x + y*y -> non-finite horizontal_nt; overflow in z*z -> non-finite total_nt */
    mcu_geo_mag_t m_ovf = {1e25f, 1e25f, 0.0f};
    check_true("mag_valid ovf H", !mcu_geo_mag_elements_valid(&m_ovf, &el));
    check_true("mag_valid ovf H zeroed", el.horizontal_nt == 0.0f && el.total_nt == 0.0f);
    mcu_geo_mag_t m_ovf_f = {20000.0f, 0.0f, 1e25f};
    check_true("mag_valid ovf F", !mcu_geo_mag_elements_valid(&m_ovf_f, &el));
    check_true("mag_valid ovf F zeroed",
               el.horizontal_nt == 0.0f && el.total_nt == 0.0f &&
                   el.declination_deg == 0.0f && el.inclination_deg == 0.0f);

    /* WMM2025 parameter validity (full MC/DC) */
    check_true("wmm_params ok", mcu_geo_wmm2025_params_valid(-37.8f, 144.9f, 100.0f, 2026.5f));
    check_true("wmm_params min bounds",
               mcu_geo_wmm2025_params_valid(-90.0f, -180.0f, -1000.0f, 2025.0f));
    check_true("wmm_params max bounds",
               mcu_geo_wmm2025_params_valid(90.0f, 180.0f, 850000.0f, 2030.0f));
    check_true("wmm_params nan lat", !mcu_geo_wmm2025_params_valid(qnan, 0.0f, 0.0f, 2026.0f));
    check_true("wmm_params nan lon", !mcu_geo_wmm2025_params_valid(0.0f, qnan, 0.0f, 2026.0f));
    check_true("wmm_params nan alt", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, qnan, 2026.0f));
    check_true("wmm_params nan yr", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, 0.0f, qnan));
    check_true("wmm_params lat<-90", !mcu_geo_wmm2025_params_valid(-90.1f, 0.0f, 0.0f, 2026.0f));
    check_true("wmm_params lat>90", !mcu_geo_wmm2025_params_valid(90.1f, 0.0f, 0.0f, 2026.0f));
    check_true("wmm_params alt<-1000", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, -1001.0f, 2026.0f));
    check_true("wmm_params alt>850k", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, 850001.0f, 2026.0f));
    check_true("wmm_params yr<2025", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, 0.0f, 2024.9f));
    check_true("wmm_params yr>2030", !mcu_geo_wmm2025_params_valid(0.0f, 0.0f, 0.0f, 2030.1f));
}

/* @verifies REQ-WGS-HLR-001, REQ-WGS-HLR-002, REQ-WGS-HLR-003 [normal, robustness] (test_wgs84) */
static void test_wgs84(void)
{
    const float qnan = test_u32_to_f32(0x7fc00000U);

    /* @verifies REQ-WGS-LLR-001, REQ-WGS-LLR-002, REQ-WGS-LLR-003 [normal, robustness] (test_wgs84) */
    /* 1. Coordinate validation & wrapping (MC/DC) */
    check_true("lla_e7 valid", mcu_geo_lla_e7_valid(-378136000, 1449631000));
    check_true("lla_e7 lat low", !mcu_geo_lla_e7_valid(-900000001, 0));
    check_true("lla_e7 lat high", !mcu_geo_lla_e7_valid(900000001, 0));
    check_true("lla_e7 lon low", !mcu_geo_lla_e7_valid(0, -1800000001));
    check_true("lla_e7 lon high", !mcu_geo_lla_e7_valid(0, 1800000001));

    check_true("lla_e8 valid", mcu_geo_lla_e8_valid(-3781360000LL, 14496310000LL));
    check_true("lla_e8 lat low", !mcu_geo_lla_e8_valid(-9000000001LL, 0));
    check_true("lla_e8 lat high", !mcu_geo_lla_e8_valid(9000000001LL, 0));
    check_true("lla_e8 lon low", !mcu_geo_lla_e8_valid(0, -18000000001LL));
    check_true("lla_e8 lon high", !mcu_geo_lla_e8_valid(0, 18000000001LL));

    /* Antimeridian-safe dlon_e7 & dlon_e8 */
    check_true("dlon_e7 normal", mcu_geo_dlon_e7(100000000, 50000000) == 50000000);
    check_true("dlon_e7 wrap+", mcu_geo_dlon_e7(-1790000000, 1790000000) == 20000000);
    check_true("dlon_e7 wrap-", mcu_geo_dlon_e7(1790000000, -1790000000) == -20000000);
    check_true("dlon_e7 exact180", mcu_geo_dlon_e7(1800000000, 0) == 1800000000);
    check_true("dlon_e7 exact-180", mcu_geo_dlon_e7(-1800000000, 0) == 1800000000);

    check_true("dlon_e8 normal", mcu_geo_dlon_e8(1000000000LL, 500000000LL) == 500000000LL);
    check_true("dlon_e8 wrap+", mcu_geo_dlon_e8(1000000000LL, 20000000000LL) == 17000000000LL);
    check_true("dlon_e8 wrap-", mcu_geo_dlon_e8(20000000000LL, 1000000000LL) == -17000000000LL);
    check_true("dlon_e8 antimer+", mcu_geo_dlon_e8(-17900000000LL, 17900000000LL) == 200000000LL);
    check_true("dlon_e8 antimer-", mcu_geo_dlon_e8(17900000000LL, -17900000000LL) == -200000000LL);
    check_true("dlon_e8 multi-turn",
               mcu_geo_dlon_e8(72000000000LL + 100000000LL, -72000000000LL) == 100000000LL);
    check_true("dlon_e8 neg exact mult", mcu_geo_dlon_e8(-36000000000LL, 0) == 0);
    check_true("dlon_e8 orig neg exact mult", mcu_geo_dlon_e8(0, -36000000000LL) == 0);

    /* Zero-double degree conversions & wrapping */
    check_near("e7_to_deg +", mcu_geo_e7_to_deg(1449631000), 144.9631f, 1e-4f);
    check_near("e7_to_deg -", mcu_geo_e7_to_deg(-378136000), -37.8136f, 1e-4f);
    check_near("e8_to_deg +", mcu_geo_e8_to_deg(14496310000LL), 144.9631f, 1e-4f);
    check_near("e8_to_deg -", mcu_geo_e8_to_deg(-3781360000LL), -37.8136f, 1e-4f);
    check_true("deg_to_e7 +", mcu_geo_deg_to_e7(144.9631f) == 1449631042);
    check_true("deg_to_e7 -", mcu_geo_deg_to_e7(-37.5f) == -375000000);
    check_true("deg_to_e7 nan", mcu_geo_deg_to_e7(qnan) == 0);
    check_true("deg_to_e7 sat+", mcu_geo_deg_to_e7(300.0f) == 2140000000);
    check_true("deg_to_e7 sat-", mcu_geo_deg_to_e7(-300.0f) == -2140000000);
    check_near("wrap_lon_180 nan", mcu_geo_wrap_lon_180(qnan), 0.0f, 1e-6f);
    check_near("wrap_lon_180 270", mcu_geo_wrap_lon_180(270.0f), -90.0f, 1e-4f);
    check_near("wrap_lon_180 90", mcu_geo_wrap_lon_180(90.0f), 90.0f, 1e-4f);
    check_near("wrap_brg_360 nan", mcu_geo_wrap_bearing_360(qnan), 0.0f, 1e-6f);
    check_near("wrap_brg_360 -45", mcu_geo_wrap_bearing_360(-45.0f), 315.0f, 1e-4f);

    /* @verifies REQ-WGS-LLR-005, REQ-WGS-LLR-008 [normal, robustness] (test_wgs84) */
    /* 2. is_ecef_q10 boundary & MC/DC coverage */
    static const mcu_geo_ecef_q10_t p_zero = {0, 0, 0};
    static const mcu_geo_ecef_q10_t p_kx_hi = {20000LL << 20, 0, 0};
    static const mcu_geo_ecef_q10_t p_kx_lo = {-(20000LL << 20), 0, 0};
    static const mcu_geo_ecef_q10_t p_ky_hi = {0, 20000LL << 20, 0};
    static const mcu_geo_ecef_q10_t p_ky_lo = {0, -(20000LL << 20), 0};
    static const mcu_geo_ecef_q10_t p_kz_hi = {0, 0, 20000LL << 20};
    static const mcu_geo_ecef_q10_t p_kz_lo = {0, 0, -(20000LL << 20)};
    static const mcu_geo_ecef_q10_t p_far = {7000LL << 20, 0, 0};
    check_true("is_ecef zero", !mcu_geo_wgs84_is_ecef_q10(&p_zero));
    check_true("is_ecef kx_hi", !mcu_geo_wgs84_is_ecef_q10(&p_kx_hi));
    check_true("is_ecef kx_lo", !mcu_geo_wgs84_is_ecef_q10(&p_kx_lo));
    check_true("is_ecef ky_hi", !mcu_geo_wgs84_is_ecef_q10(&p_ky_hi));
    check_true("is_ecef ky_lo", !mcu_geo_wgs84_is_ecef_q10(&p_ky_lo));
    check_true("is_ecef kz_hi", !mcu_geo_wgs84_is_ecef_q10(&p_kz_hi));
    check_true("is_ecef kz_lo", !mcu_geo_wgs84_is_ecef_q10(&p_kz_lo));
    check_true("is_ecef far", !mcu_geo_wgs84_is_ecef_q10(&p_far));

    /* Exact squared radii 37250000 and 41545000 in 1024 m bins. A negative
     * axis one tick above a bin edge stays in that bin, one tick below drops. */
    mcu_geo_ecef_q10_t inner = {-(6100LL << 20), 192LL << 20, 56LL << 20};
    mcu_geo_ecef_q10_t outer = {-(6434LL << 20), 360LL << 20, 138LL << 20};
    check_true("is_ecef inner boundary", mcu_geo_wgs84_is_ecef_q10(&inner));
    check_true("is_ecef outer boundary", mcu_geo_wgs84_is_ecef_q10(&outer));
    inner.x_q10++;
    check_true("is_ecef signed floor", mcu_geo_wgs84_is_ecef_q10(&inner));
    inner.z_q10--;
    outer.x_q10--;
    check_true("is_ecef below inner boundary", !mcu_geo_wgs84_is_ecef_q10(&inner));
    check_true("is_ecef beyond outer boundary", !mcu_geo_wgs84_is_ecef_q10(&outer));

    /* Non-ECEF fallbacks */
    mcu_geo_lla_e7_t lla7_bad;
    mcu_geo_lla_e8_t lla8_bad;
    int32_t bad_height = 123;
    check_true("q10->hae invalid", !mcu_geo_wgs84_ecef_q10_to_hae_mm(&p_zero, &bad_height));
    check_true("q10->hae resets output", bad_height == 0);
    check_true("ecef_to_lla7 non-ecef", !mcu_geo_wgs84_ecef_q10_to_lla_e7(&p_zero, &lla7_bad));
    check_true("ecef_to_lla8 non-ecef", !mcu_geo_wgs84_ecef_q10_to_lla_e8(&p_zero, &lla8_bad));
    mcu_geo_mat3_t r_id;
    mcu_geo_wgs84_rot_ned_from_ecef_q10(&p_zero, &r_id);
    check_near("rot_id m0", r_id.m[0], 1.0f, 1e-6f);
    check_near("rot_id m4", r_id.m[4], 1.0f, 1e-6f);
    check_near("rot_id m8", r_id.m[8], 1.0f, 1e-6f);
    float down_id[3];
    mcu_geo_wgs84_down_ecef_q10(&p_zero, down_id);
    check_near("down_id z", down_id[2], 1.0f, 1e-6f);

    /* @verifies REQ-WGS-LLR-001, REQ-WGS-LLR-004, REQ-WGS-LLR-006, REQ-WGS-LLR-007 [normal, robustness] (test_wgs84) */
    /* 3. LLA <-> ECEF Q10 & mm round-trip across all quadrants, poles, antimeridian, altitudes */
    static const mcu_geo_lla_e7_t pts[] = {
        {0, 0, 0},                        /* Equator / Prime Meridian */
        {0, 900000000, 100000},           /* Q1 +90E, +100 m */
        {0, 1800000000, -50000},          /* Q2 +180E, -50 m */
        {0, -900000000, 12345},           /* Q3 -90W, +12.345 m */
        {-378136280, 1449630580, 50432},  /* Melbourne */
        {-338688200, 1512092960, 150000}, /* Sydney */
        {515073510, -1277583, 25000},     /* London */
        {407127760, -740059740, 10000000},/* New York, 10 km HAE */
        {641465820, -219426350, 50000000},/* Reykjavik, 50 km HAE */
        {899999999, 1234567890, 500},     /* Near North Pole */
        {-899999999, -1234567890, -500},  /* Near South Pole */
        {900000000, 0, 1000},             /* Exact North Pole */
        {-900000000, 0, -1000},           /* Exact South Pole */
        {-175000000, -1799999990, 20000}, /* Near antimeridian West */
        {-175000000, 1799999990, 20000},  /* Near antimeridian East */
    };
    for (size_t i = 0; i < sizeof(pts) / sizeof(pts[0]); ++i) {
        mcu_geo_ecef_q10_t q;
        mcu_geo_lla_e7_t rt7;
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&pts[i], &q);
        check_true("is_ecef valid", mcu_geo_wgs84_is_ecef_q10(&q));
        check_true("q10->lla7 ok", mcu_geo_wgs84_ecef_q10_to_lla_e7(&q, &rt7));
        int32_t height_mm = 0;
        check_true("q10->hae ok", mcu_geo_wgs84_ecef_q10_to_hae_mm(&q, &height_mm));
        check_true("q10->hae matches lla7", height_mm == rt7.hae_mm);
        int32_t dlat = rt7.lat_e7 - pts[i].lat_e7;
        if (dlat < 0) dlat = -dlat;
        check_true("rt7 lat <= 2e-7 deg", dlat <= 2);
        if (pts[i].lat_e7 < 899900000 && pts[i].lat_e7 > -899900000) {
            int32_t dlon = mcu_geo_dlon_e7(rt7.lon_e7, pts[i].lon_e7);
            if (dlon < 0) dlon = -dlon;
            check_true("rt7 lon", dlon <= 2);
        }
        int32_t dhae = rt7.hae_mm - pts[i].hae_mm;
        if (dhae < 0) dhae = -dhae;
        check_true("rt7 hae <= 12 mm", dhae <= 12);

        /* mm round-trip */
        mcu_geo_ecef_mm_t mm;
        mcu_geo_lla_e7_t rt7_mm;
        mcu_geo_wgs84_lla_e7_to_ecef_mm(&pts[i], &mm);
        check_true("mm->lla7 ok", mcu_geo_wgs84_ecef_mm_to_lla_e7(&mm, &rt7_mm));
        int32_t dhae_mm = rt7_mm.hae_mm - pts[i].hae_mm;
        if (dhae_mm < 0) dhae_mm = -dhae_mm;
        check_true("rt7_mm hae <= 15 mm", dhae_mm <= 15);

        /* Orthonormality of R_ned_from_ecef */
        mcu_geo_mat3_t r;
        mcu_geo_wgs84_rot_ned_from_ecef_q10(&q, &r);
        for (unsigned row = 0U; row < 3U; ++row) {
            for (unsigned col = 0U; col < 3U; ++col) {
                float dot = r.m[row * 3U + 0U] * r.m[col * 3U + 0U] +
                            r.m[row * 3U + 1U] * r.m[col * 3U + 1U] +
                            r.m[row * 3U + 2U] * r.m[col * 3U + 2U];
                check_near("R*R^T == I", dot, (row == col) ? 1.0f : 0.0f, 1e-5f);
            }
        }
        float dvec[3];
        mcu_geo_wgs84_down_ecef_q10(&q, dvec);
        check_near("down matches row2", dvec[0] - r.m[6] + dvec[1] - r.m[7] + dvec[2] - r.m[8],
                   0.0f, 1e-6f);
    }

    /* Reference ECEF check at Equator (0, -360, 0) -> (6378137 m, 0, 0) and North Pole -> (0, 0, 6356752.314 m) */
    static const mcu_geo_lla_e8_t eq8 = {0, -36000000000LL, 0};
    mcu_geo_ecef_mm_t eq_mm;
    mcu_geo_wgs84_lla_e8_to_ecef_mm(&eq8, &eq_mm);
    check_true("eq x_mm", eq_mm.x_mm >= 6378136990LL && eq_mm.x_mm <= 6378137010LL);
    check_true("eq y_mm", eq_mm.y_mm == 0);
    check_true("eq z_mm", eq_mm.z_mm == 0);
    static const mcu_geo_lla_e8_t np8 = {9000000000LL, 0, 0};
    mcu_geo_ecef_mm_t np_mm;
    mcu_geo_wgs84_lla_e8_to_ecef_mm(&np8, &np_mm);
    check_true("np z_mm", np_mm.z_mm >= 6356752300LL && np_mm.z_mm <= 6356752330LL);

    /* Positions against an 80-bit reference (ECEF in micrometres): the three-dimensional error stays
     * within the 3 mm (e8) and 10 mm (e7) of REQ-WGS-HLR-002, coordinate rounding included. */
    static const struct {
        int64_t lat_e8;
        int64_t lon_e8;
        int32_t hae_mm;
        int64_t xyz_um[3];
        float cos_lat;
    } refs[] = {
        {0LL, 0LL, 0, {6378137000000LL, 0LL, 0LL}, 1.0f},
        {-3781362837LL, 14496305812LL, 50432,
         {-4130901517273LL, 2896459459252LL, -3889153203590LL}, 0.7900092f},
        {1LL, -17999999999LL, -1, {-6378136999000LL, -1113LL, 1106LL}, 1.0f},
        {4515056123LL, -14207753077LL, 8848860,
         {-3559247879378LL, -2773041259888LL, 4505437923593LL}, 0.7052462f},
        {8999999999LL, 1234567891LL, 500123, {1091LL, 239LL, 6357252437245LL}, 1.745329e-10f},
        {-8999999950LL, -12345678901LL, 2835000,
         {-30803LL, -46614LL, -6359587314245LL}, 8.726646e-09f},
        {6414658213LL, -2194263509LL, 200000000,
         {2667751067642LL, -1074735679122LL, 5896841976209LL}, 0.4360703f},
        {-6599083012LL, -8997228034LL, 11451600,
         {1261309761LL, -2607092595839LL, -5813992402457LL}, 0.4068828f},
        {3150000000LL, 3550000000LL, -430000,
         {4431121217524LL, 3160688047471LL, 3313062343178LL}, 0.8526402f},
        {-4499999999LL, 4500000001LL, 1234567,
         {3195036428559LL, 3195036429674LL, -4488221378777LL}, 0.7071068f},
        {4500000001LL, -13500000001LL, -100000,
         {-3194369145062LL, -3194369143947LL, 4487277698974LL}, 0.7071068f},
        {520657LL, 9026713409LL, 120000000,
         {-30296605315LL, 6498066346236LL, 586617321LL}, 1.0f},
        {-1791690LL, 10369242510LL, -12345,
         {-1509763890468LL, 6196860750281LL, -1981144350LL}, 1.0f},
        {9000000000LL, 18000000000LL, 1000, {0LL, 0LL, 6356753314245LL}, 0.0f},
        {-9000000000LL, -18000000000LL, -1000, {0LL, 0LL, -6356751314245LL}, 0.0f},
    };
    for (size_t i = 0; i < sizeof(refs) / sizeof(refs[0]); ++i) {
        const mcu_geo_lla_e8_t in8 = {refs[i].lat_e8, refs[i].lon_e8, refs[i].hae_mm};
        mcu_geo_ecef_q10_t fq;
        mcu_geo_ecef_mm_t fm;
        mcu_geo_wgs84_lla_e8_to_ecef_q10(&in8, &fq);
        mcu_geo_wgs84_lla_e8_to_ecef_mm(&in8, &fm);
        const int64_t got_q10[3] = {fq.x_q10, fq.y_q10, fq.z_q10};
        const int64_t got_mm[3] = {fm.x_mm, fm.y_mm, fm.z_mm};
        int64_t in_q10[3];
        int64_t in_mm[3];
        float sq_q10 = 0.0f, sq_mm = 0.0f;
        for (unsigned k = 0U; k < 3U; ++k) {
            const int64_t um = refs[i].xyz_um[k];
            const float dq = (float)((got_q10[k] * 15625LL) / 16LL - um); /* 1e6 / 1024 */
            const float dm = (float)(got_mm[k] * 1000LL - um);
            sq_q10 += dq * dq;
            sq_mm += dm * dm;
            in_q10[k] = (um * 16LL + ((um < 0) ? -7812LL : 7812LL)) / 15625LL;
            in_mm[k] = (um + ((um < 0) ? -500LL : 500LL)) / 1000LL;
        }
        check_true("ref e8->q10 <= 3 mm", sq_q10 <= 9.0e6f);
        check_true("ref e8->mm <= 3 mm", sq_mm <= 9.0e6f);
        if ((in8.lat_e8 % 10LL) == 0 && (in8.lon_e8 % 10LL) == 0) {
            const mcu_geo_lla_e7_t in7 = {(int32_t)(in8.lat_e8 / 10LL), (int32_t)(in8.lon_e8 / 10LL),
                                          in8.hae_mm};
            mcu_geo_ecef_q10_t fq7;
            mcu_geo_ecef_mm_t fm7;
            mcu_geo_wgs84_lla_e7_to_ecef_q10(&in7, &fq7);
            mcu_geo_wgs84_lla_e7_to_ecef_mm(&in7, &fm7);
            check_true("ref e7 == e8 q10", fq7.x_q10 == fq.x_q10 && fq7.y_q10 == fq.y_q10 &&
                                               fq7.z_q10 == fq.z_q10);
            check_true("ref e7 == e8 mm",
                       fm7.x_mm == fm.x_mm && fm7.y_mm == fm.y_mm && fm7.z_mm == fm.z_mm);
        }

        const mcu_geo_ecef_q10_t rq = {in_q10[0], in_q10[1], in_q10[2]};
        const mcu_geo_ecef_mm_t rm3 = {in_mm[0], in_mm[1], in_mm[2]};
        mcu_geo_lla_e8_t o8;
        mcu_geo_lla_e7_t o7, o7m;
        check_true("ref q10->lla8", mcu_geo_wgs84_ecef_q10_to_lla_e8(&rq, &o8));
        check_true("ref q10->lla7", mcu_geo_wgs84_ecef_q10_to_lla_e7(&rq, &o7));
        check_true("ref mm->lla7", mcu_geo_wgs84_ecef_mm_to_lla_e7(&rm3, &o7m));
        check_true("ref lla8 in range", mcu_geo_lla_e8_valid(o8.lat_e8, o8.lon_e8));
        const mcu_geo_lla_e8_t outs[3] = {
            o8,
            {(int64_t)o7.lat_e7 * 10LL, (int64_t)o7.lon_e7 * 10LL, o7.hae_mm},
            {(int64_t)o7m.lat_e7 * 10LL, (int64_t)o7m.lon_e7 * 10LL, o7m.hae_mm},
        };
        for (unsigned k = 0U; k < 3U; ++k) {
            /* 1e-8 deg of arc is 1.152 mm at a height of 200 km and less below it. */
            const float north = (float)(outs[k].lat_e8 - in8.lat_e8) * 1.152f;
            const float east = (float)mcu_geo_dlon_e8(outs[k].lon_e8, in8.lon_e8) * 1.152f *
                               refs[i].cos_lat;
            const float up = (float)(outs[k].hae_mm - in8.hae_mm);
            const float limit_mm = (k == 0U) ? 3.0f : 10.0f;
            check_true((k == 0U) ? "ref inverse e8 <= 3 mm" : "ref inverse e7 <= 10 mm",
                       north * north + east * east + up * up <= limit_mm * limit_mm);
        }
    }

    /* Near-pole horizontal preservation (< 6.4 m from polar axis must preserve longitude & mm pos) */
    static const mcu_geo_lla_e7_t near_poles[] = {
        {899999500, 900000000, 0},         /* 89.99995 N, 90 E (~5.6 m from pole) */
        {899999500, -1350000000, 500000},  /* 89.99995 N, 135 W, 500 m HAE */
        {-899999500, 450000000, -100000},  /* 89.99995 S, 45 E, -100 m HAE */
    };
    for (size_t i = 0; i < sizeof(near_poles) / sizeof(near_poles[0]); ++i) {
        mcu_geo_ecef_q10_t pq, pq_rt;
        mcu_geo_lla_e7_t plla;
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&near_poles[i], &pq);
        check_true("near_pole q10->lla7", mcu_geo_wgs84_ecef_q10_to_lla_e7(&pq, &plla));
        int32_t dlat = plla.lat_e7 - near_poles[i].lat_e7;
        if (dlat < 0) dlat = -dlat;
        int32_t dlon = mcu_geo_dlon_e7(plla.lon_e7, near_poles[i].lon_e7);
        if (dlon < 0) dlon = -dlon;
        int32_t dhae = plla.hae_mm - near_poles[i].hae_mm;
        if (dhae < 0) dhae = -dhae;
        check_true("near_pole lat <= 2e-7", dlat <= 2);
        check_true("near_pole lon <= 0.02 deg", dlon <= 200000);
        check_true("near_pole hae <= 12 mm", dhae <= 12);
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&plla, &pq_rt);
        int64_t dx = pq_rt.x_q10 - pq.x_q10;
        int64_t dy = pq_rt.y_q10 - pq.y_q10;
        int64_t dz = pq_rt.z_q10 - pq.z_q10;
        check_true("near_pole ecef err <= 20 mm", dx * dx + dy * dy + dz * dz <= 20LL * 20LL);
    }

    /* On the axis the latitude is exactly +/-90 deg. A few ticks (0.98 mm) away it already differs,
     * and it never passes 90 deg, from the bottom of the ECEF shell to the top. */
    static const struct {
        int64_t x;
        int64_t y;
        int64_t z_m;
        int32_t colat_e8; /* (distance / (R_pole + height)) in 1e-8 deg */
    } near_axis[] = {
        {0, 0, 6356752LL, 0},
        {0, 0, 6255000LL, 0},
        {1, 0, 6356752LL, 1},
        {-2, -2, 6255000LL, 3},
        {0, -3, 6255000LL, 3},
        {300, -400, 6590000LL, 422},
    };
    mcu_geo_lla_e8_t pole_out;
    for (size_t i = 0; i < 2U * (sizeof(near_axis) / sizeof(near_axis[0])); ++i) {
        const int64_t sign = ((i & 1U) != 0U) ? -1LL : 1LL;
        const size_t row = i / 2U;
        const mcu_geo_ecef_q10_t pole_q = {near_axis[row].x, near_axis[row].y,
                                           sign * near_axis[row].z_m * 1024LL};
        check_true("near axis lla8", mcu_geo_wgs84_ecef_q10_to_lla_e8(&pole_q, &pole_out));
        const int64_t colat = MCU_GEO_LAT_MAX_E8 - (sign * pole_out.lat_e8);
        const int64_t miss = colat - (int64_t)near_axis[row].colat_e8;
        const int64_t tol = (near_axis[row].colat_e8 == 0) ? 0LL : 1LL;
        check_true("near axis lat <= 90 deg", colat >= 0);
        check_true("near axis lat", miss >= -tol && miss <= tol);
    }
    static const mcu_geo_ecef_q10_t axis_cases[] = {
        {0, -1, 6356752LL * 1024LL},
        {-1, 0, -6356752LL * 1024LL},
        {-(6378137LL * 1024LL), 1, -1},
        {0, 0, -6356752LL * 1024LL},
    };
    for (size_t i = 0; i < sizeof(axis_cases) / sizeof(axis_cases[0]); ++i) {
        int32_t axis_height = 0;
        check_true("axis lla8", mcu_geo_wgs84_ecef_q10_to_lla_e8(&axis_cases[i], &pole_out));
        check_true("axis hae", mcu_geo_wgs84_ecef_q10_to_hae_mm(&axis_cases[i], &axis_height));
        check_true("axis height parity", axis_height == pole_out.hae_mm);
    }

    /* @verifies REQ-WGS-LLR-008, REQ-WGS-LLR-009 [normal, robustness] (test_wgs84) */
    /* At (0 deg, 0 deg), N/E/D map to +Z/+Y/-X. Half ticks round away from zero. */
    static const mcu_geo_ecef_q10_t eq_origin = {6378137LL * 1024LL, 0, 0};
    static const mcu_geo_ned_t tick_step = {0.5f / 1024.0f, -0.5f / 1024.0f, 0.25f / 1024.0f};
    mcu_geo_ecef_q10_t tick_q;
    mcu_geo_wgs84_ecef_q10_offset_ned_m(&eq_origin, &tick_step, &tick_q);
    check_true("offset +half tick", tick_q.z_q10 == 1);
    check_true("offset -half tick", tick_q.y_q10 == -1);
    check_true("offset sub-half tick", tick_q.x_q10 == eq_origin.x_q10);
    /* An offset below 2e9 m counts in full */
    static const float long_steps[] = {1.0e9f, -1.0e9f, 1.9e9f, -1.9e9f};
    for (size_t i = 0; i < sizeof(long_steps) / sizeof(long_steps[0]); ++i) {
        const mcu_geo_ned_t long_step = {long_steps[i], 0.0f, 0.0f};
        mcu_geo_wgs84_ecef_q10_offset_ned_m(&eq_origin, &long_step, &tick_q);
        check_true("offset below 2e9 m", tick_q.x_q10 == eq_origin.x_q10 && tick_q.y_q10 == 0 &&
                                             tick_q.z_q10 == ((int64_t)long_steps[i] * 1024LL));
    }

    /* 4. LLA e8 delta NED & offset NED round-trip + antimeridian */
    static const mcu_geo_lla_e8_t orig8 = {-3780000000LL, 14490000000LL, 50000};
    static const mcu_geo_ned_t step_ned = {1200.0f, -850.0f, -120.0f};
    mcu_geo_lla_e8_t dst8;
    mcu_geo_ned_t back_ned;
    mcu_geo_wgs84_lla_e8_offset_ned_m(&orig8, &step_ned, &dst8);
    mcu_geo_wgs84_lla_e8_delta_ned_m(&orig8, &dst8, &back_ned);
    check_near("lla_e8 ned N", back_ned.north_m, step_ned.north_m, 0.05f);
    check_near("lla_e8 ned E", back_ned.east_m, step_ned.east_m, 0.05f);
    check_near("lla_e8 ned D", back_ned.down_m, step_ned.down_m, 0.05f);

    /* An offset that is not finite, or is 2e9 m or longer, ends far from the Earth */
    const float bad_steps[] = {qnan, test_u32_to_f32(0xffc00000U), test_u32_to_f32(0x7f800000U),
                               test_u32_to_f32(0xff800000U), 2.0e9f, -3.0e9f, 1.0e20f, -3.4e38f};
    for (size_t i = 0; i < 3U * (sizeof(bad_steps) / sizeof(bad_steps[0])); ++i) {
        const float bad = bad_steps[i / 3U];
        const mcu_geo_ned_t far_step = {(i % 3U == 0U) ? bad : 10.0f, (i % 3U == 1U) ? bad : 20.0f,
                                        (i % 3U == 2U) ? bad : 30.0f};
        mcu_geo_ecef_q10_t far_q = {1, 2, 3};
        mcu_geo_lla_e8_t far8 = {1, 2, 3};
        mcu_geo_wgs84_ecef_q10_offset_ned_m(&eq_origin, &far_step, &far_q);
        mcu_geo_wgs84_lla_e8_offset_ned_m(&orig8, &far_step, &far8);
        check_true("bad offset is outside the shell", !mcu_geo_wgs84_is_ecef_q10(&far_q));
        check_true("bad lla offset gives 0", far8.lat_e8 == 0 && far8.lon_e8 == 0 && far8.hae_mm == 0);
    }

    /* @verifies REQ-WGS-LLR-009 [normal, robustness] (test_wgs84) */
    /* 5. Rigid NED transform between Melbourne and Sydney */
    static const mcu_geo_lla_e7_t melb = {-378136280, 1449630580, 50000};
    static const mcu_geo_lla_e7_t syd = {-338688200, 1512092960, 150000};
    mcu_geo_ned_transform_t xf;
    mcu_geo_wgs84_ned_transform(&melb, &syd, &xf);
    /* Verify transformed Melbourne point (0, 0, 0) equals delta from Sydney to Melbourne */
    mcu_geo_ecef_q10_t melb_q, syd_q;
    mcu_geo_ned_t direct_d;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&melb, &melb_q);
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&syd, &syd_q);
    mcu_geo_wgs84_ecef_q10_delta_ned_m(&syd_q, &melb_q, &direct_d);
    check_near("ned_xf N", xf.trans_m.north_m, direct_d.north_m, 0.01f);
    check_near("ned_xf E", xf.trans_m.east_m, direct_d.east_m, 0.01f);
    check_near("ned_xf D", xf.trans_m.down_m, direct_d.down_m, 0.01f);

    /* @verifies REQ-WGS-LLR-010 [normal, robustness] (test_wgs84) */
    /* 6. Curvature radii & Somigliana normal gravity */
    float rm = 0.0f, rn = 0.0f;
    mcu_geo_wgs84_radii_m(0.0f, &rm, &rn);
    check_near("radii eq M", rm, 6335439.3f, 2.0f);
    check_near("radii eq N", rn, 6378137.0f, 2.0f);
    mcu_geo_wgs84_radii_m(90.0f, &rm, &rn);
    check_near("radii pole M", rm, 6399593.6f, 2.0f);
    check_near("radii pole N", rn, 6399593.6f, 2.0f);
    mcu_geo_wgs84_radii_m(qnan, &rm, &rn);
    check_nan("radii NaN M", rm);
    check_nan("radii NaN N", rn);

    /* @verifies REQ-WGS-LLR-013 [normal, robustness] (test_wgs84) */
    check_near("tangent origin", mcu_geo_wgs84_tangent_correction_m(0.0f, 0.0f), 0.0f, 0.0f);
    check_near("tangent bound origin", mcu_geo_wgs84_tangent_bound_m(0.0f, 0.0f), 0.0f, 0.0f);
    check_true("tangent tiny north", mcu_geo_wgs84_tangent_bound_m(1e-24f, 0.0f) > 0.0f);
    check_true("tangent tiny east", mcu_geo_wgs84_tangent_bound_m(0.0f, 1e-24f) > 0.0f);
    check_near("tangent signed 3-4-5 km", mcu_geo_wgs84_tangent_correction_m(-3000.0f, 4000.0f),
               1.96201267f, 3e-7f);
    const float box_bound = mcu_geo_wgs84_tangent_bound_m(3000.0f, 4000.0f);
    check_near("tangent 3-4-5 km bound", box_bound, 1.97302813f, 4e-6f);
    /* Due north on the equator attains the smallest principal radius. */
    check_true("tangent equator enclosure",
               mcu_geo_wgs84_tangent_bound_m(5000.0f, 0.0f) >= 1.97302813f);
    for (int deg = -90; deg <= 90; deg += 15) {
        mcu_geo_wgs84_radii_m((float)deg, &rm, &rn);
        float local = 4500000.0f / rm + 8000000.0f / rn;
        check_true("tangent box covers corner", box_bound >= local);
        check_true("tangent box covers east edge", box_bound >= 8000000.0f / rn);
    }

    check_near("grav eq", mcu_geo_wgs84_gravity_mps2(0.0f, 0.0f), 9.780325f, 1e-4f);
    check_near("grav 45", mcu_geo_wgs84_gravity_mps2(45.0f, 0.0f), 9.806199f, 1e-4f);
    check_near("grav pole", mcu_geo_wgs84_gravity_mps2(90.0f, 0.0f), 9.832185f, 1e-4f);
    check_near("grav 10km", mcu_geo_wgs84_gravity_mps2(45.0f, 10000.0f), 9.775339f, 1e-4f);
    check_near("grav nan lat", mcu_geo_wgs84_gravity_mps2(qnan, 0.0f), MCU_GEO_STD_GRAVITY_MPS2, 1e-5f);
    check_near("grav nan alt", mcu_geo_wgs84_gravity_mps2(0.0f, qnan), MCU_GEO_STD_GRAVITY_MPS2, 1e-5f);
    check_near("grav clamp0", mcu_geo_wgs84_gravity_mps2(0.0f, 1e7f), 0.0f, 1e-6f);

    /* @verifies REQ-WGS-LLR-011 [normal, robustness] (test_wgs84) */
    /* 7. Great-circle interpolation (short, long chord-inside-Earth, antipodal, non-ECEF, large den) */
    mcu_geo_ecef_q10_t mid_q;
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &syd_q, 50000, 150000, 0, 2, &mid_q);
    check_true("gc num<=0", mid_q.x_q10 == melb_q.x_q10);
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &syd_q, 50000, 150000, 1, 0, &mid_q);
    check_true("gc den<=0", mid_q.x_q10 == melb_q.x_q10);
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &syd_q, 50000, 150000, 2, 2, &mid_q);
    check_true("gc num>=den", mid_q.x_q10 == syd_q.x_q10);
    /* Midpoint Melbourne -> Sydney (approx -35.9 deg, 148.2 deg, 100 m HAE) */
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &syd_q, 50000, 150000, 1, 2, &mid_q);
    mcu_geo_lla_e7_t mid_lla;
    check_true("gc mid lla", mcu_geo_wgs84_ecef_q10_to_lla_e7(&mid_q, &mid_lla));
    check_true("gc mid hae", mid_lla.hae_mm >= 99985 && mid_lla.hae_mm <= 100015);
    /* Equal-latitude endpoints. Compute the reference midpoint in binary64
     * by dividing tan(geocentric latitude) by cos(half longitude span) and
     * solving for geodetic latitude at the specified ellipsoid height.
     * Projection from a sphere of radius a used to miss by 17 m and 3.6 m. */
    static const struct {
        mcu_geo_lla_e7_t start;
        mcu_geo_lla_e7_t end;
        int32_t mid_lat_e7;
    } arcs[] = {
        {{-320000000, 1480000000, 300000}, {-320000000, 1485300000, 300000}, -320002754},
        {{-180000000, 1799000000, 200000}, {-180000000, -1799000000, 200000}, -180000256},
    };
    for (size_t i = 0U; i < sizeof(arcs) / sizeof(arcs[0]); ++i) {
        mcu_geo_ecef_q10_t start_q, end_q;
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&arcs[i].start, &start_q);
        mcu_geo_wgs84_lla_e7_to_ecef_q10(&arcs[i].end, &end_q);
        mcu_geo_wgs84_great_circle_interp_q10(&start_q, &end_q, arcs[i].start.hae_mm,
                                             arcs[i].end.hae_mm, 1, 2, &mid_q);
        check_true("gc off-equator midpoint", mcu_geo_wgs84_ecef_q10_to_lla_e7(&mid_q, &mid_lla));
        int32_t lat_error = mid_lla.lat_e7 - arcs[i].mid_lat_e7;
        int32_t h_error = mid_lla.hae_mm - arcs[i].start.hae_mm;
        check_true("gc stays in plane", lat_error >= -10 && lat_error <= 10);
        check_true("gc preserves height", h_error >= -15 && h_error <= 15);
    }
    /* Non-ECEF fallback (both p0 non-ECEF and p1 non-ECEF) */
    static const mcu_geo_ecef_q10_t flat0 = {0, 0, 0};
    static const mcu_geo_ecef_q10_t flat1 = {10000, -10000, 5000};
    mcu_geo_wgs84_great_circle_interp_q10(&flat0, &flat1, 0, 0, 1, 2, &mid_q);
    check_true("gc flat x", mid_q.x_q10 == 5000 && mid_q.y_q10 == -5000);
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &flat1, 0, 0, 1, 2, &mid_q);
    check_true("gc p1 non-ecef", mid_q.x_q10 != 0);
    /* Exact angular interpolation on 90 deg equatorial arc: num=1, den=4 -> 22.5 deg (not 18.43 deg) */
    static const mcu_geo_lla_e7_t eq_0 = {0, 0, 0};
    static const mcu_geo_lla_e7_t eq_90 = {0, 900000000, 0};
    mcu_geo_ecef_q10_t eq0_q, eq90_q;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&eq_0, &eq0_q);
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&eq_90, &eq90_q);
    mcu_geo_wgs84_great_circle_interp_q10(&eq0_q, &eq90_q, 0, 40000, 1, 4, &mid_q);
    check_true("gc eq 1/4 lla", mcu_geo_wgs84_ecef_q10_to_lla_e7(&mid_q, &mid_lla));
    check_near("gc eq 1/4 lat", mcu_geo_e7_to_deg(mid_lla.lat_e7), 0.0f, 1e-4f);
    check_near("gc eq 1/4 lon", mcu_geo_e7_to_deg(mid_lla.lon_e7), 22.5f, 1e-3f);
    check_true("gc eq 1/4 hae", mid_lla.hae_mm >= 9985 && mid_lla.hae_mm <= 10015);
    /* Large denominator (> INT32_MAX) exercises 64-bit ratio downshift in SLERP branch */
    mcu_geo_wgs84_great_circle_interp_q10(&eq0_q, &eq90_q, 0, 0, 3000000000LL, 4000000000LL, &mid_q);
    check_true("gc eq 3/4 den64 lla", mcu_geo_wgs84_ecef_q10_to_lla_e7(&mid_q, &mid_lla));
    check_near("gc eq 3/4 den64 lon", mcu_geo_e7_to_deg(mid_lla.lon_e7), 67.5f, 1e-3f);
    /* Short-arc valid ECEF (< 640 m) exercises exact int64 short-arc branch */
    static const mcu_geo_lla_e7_t melb_200m = {-378118280, 1449630580, 70000};
    mcu_geo_ecef_q10_t melb_200m_q;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&melb_200m, &melb_200m_q);
    mcu_geo_wgs84_great_circle_interp_q10(&melb_q, &melb_200m_q, 50000, 70000, 1, 2, &mid_q);
    check_true("gc short lla", mcu_geo_wgs84_ecef_q10_to_lla_e7(&mid_q, &mid_lla));
    check_true("gc short lat", mid_lla.lat_e7 >= -378127285 && mid_lla.lat_e7 <= -378127275);
    check_true("gc short hae", mid_lla.hae_mm >= 59985 && mid_lla.hae_mm <= 60015);
    /* Long chord (London -> Sydney ~17,000 km: chord midpoint dives inside Earth shell!) */
    static const mcu_geo_lla_e7_t lon_lla = {515073510, -1277583, 25000};
    mcu_geo_ecef_q10_t lon_q;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&lon_lla, &lon_q);
    mcu_geo_wgs84_great_circle_interp_q10(&lon_q, &syd_q, 25000, 150000, 1, 2, &mid_q);
    check_true("gc long chord valid", mcu_geo_wgs84_is_ecef_q10(&mid_q));
    /* Exact antipodal points have no unique great circle: returns p0 */
    static const mcu_geo_lla_e7_t anti0 = {0, 0, 0};
    static const mcu_geo_lla_e7_t anti1 = {0, 1800000000, 0};
    mcu_geo_ecef_q10_t anti0_q, anti1_q;
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&anti0, &anti0_q);
    mcu_geo_wgs84_lla_e7_to_ecef_q10(&anti1, &anti1_q);
    mcu_geo_wgs84_great_circle_interp_q10(&anti0_q, &anti1_q, 0, 0, 1, 2, &mid_q);
    check_true("gc antipodal fallback", mid_q.x_q10 == anti0_q.x_q10);
    /* Linear fallback: ratios below and above INT32_MAX, and one that rounds to exactly 1 */
    static const mcu_geo_ecef_q10_t big_a = {0, 1000000000LL, 0};
    static const mcu_geo_ecef_q10_t big_b = {1000000000LL, 0, 5000000000LL};
    mcu_geo_wgs84_great_circle_interp_q10(&big_a, &big_b, 0, 0, 1000000000LL, 2000000001LL, &mid_q);
    check_true("gc lerp ratio", mid_q.x_q10 > 499999990LL && mid_q.x_q10 < 500000010LL &&
                                    mid_q.y_q10 > 499999990LL && mid_q.y_q10 < 500000010LL);
    mcu_geo_wgs84_great_circle_interp_q10(&big_a, &big_b, 0, 0, 1500000000LL, 3000000000LL, &mid_q);
    check_true("gc lerp den64", mid_q.z_q10 == 2500000000LL && mid_q.y_q10 == 500000000LL);
    mcu_geo_wgs84_great_circle_interp_q10(&big_a, &big_b, 0, 0, 1000000000LL, 3000000000LL, &mid_q);
    check_true("gc lerp one third", mid_q.x_q10 >= 333333332LL && mid_q.x_q10 <= 333333334LL &&
                                        mid_q.y_q10 >= 666666666LL && mid_q.y_q10 <= 666666668LL);
    mcu_geo_wgs84_great_circle_interp_q10(&big_a, &big_b, 0, 0, 8589934592LL, 8589934593LL, &mid_q);
    check_true("gc lerp num == den - 1", mid_q.x_q10 == big_b.x_q10 && mid_q.y_q10 == big_b.y_q10 &&
                                             mid_q.z_q10 == big_b.z_q10);
    /* Heights that leave the ECEF shell are still interpolated along the great circle */
    mcu_geo_wgs84_great_circle_interp_q10(&eq0_q, &eq90_q, -300000000, -300000000, 1, 2, &mid_q);
    check_true("gc below shell", !mcu_geo_wgs84_is_ecef_q10(&mid_q));
    /* (6378137 - 300000) m * cos(45 deg) = 4401041295 ticks, within 2 m */
    check_true("gc below shell xy", mid_q.x_q10 >= 4401039247LL && mid_q.x_q10 <= 4401043343LL &&
                                        mid_q.y_q10 >= 4401039247LL && mid_q.y_q10 <= 4401043343LL);
    check_true("gc below shell z", mid_q.z_q10 >= -2048LL && mid_q.z_q10 <= 2048LL);

    /* @verifies REQ-WGS-LLR-012 [normal, robustness] (test_wgs84) */
    /* 8. Geodesic distance, bearing & destination */
    float brg = -1.0f;
    check_near("dist identical", mcu_geo_wgs84_distance_bearing_e7(0, 0, 0, 0, &brg), 0.0f, 1e-6f);
    check_near("brg identical", brg, 0.0f, 1e-4f);
    check_near("dist identical null brg", mcu_geo_wgs84_distance_bearing_e7(0, 0, 0, 0, NULL), 0.0f, 1e-6f);

    /* Short 10 km due North from Melbourne */
    int32_t dlat2 = 0, dlon2 = 0;
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 0.0f, 10000.0f, &dlat2, &dlon2);
    float d_short = mcu_geo_wgs84_distance_bearing_e7(melb.lat_e7, melb.lon_e7, dlat2, dlon2, &brg);
    check_near("dist 10km N", d_short, 10000.0f, 1.0f);
    check_near("brg 10km N", brg, 0.0f, 0.05f);
    check_near("dist 10km N null brg",
               mcu_geo_wgs84_distance_bearing_e7(melb.lat_e7, melb.lon_e7, dlat2, dlon2, NULL),
               10000.0f, 1.0f);

    /* Short negative distance (South-West) */
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 45.0f, -5000.0f, &dlat2, &dlon2);
    d_short = mcu_geo_wgs84_distance_bearing_e7(melb.lat_e7, melb.lon_e7, dlat2, dlon2, &brg);
    check_near("dist -5km", d_short, 5000.0f, 1.0f);
    check_near("brg -5km", brg, 225.0f, 0.1f);

    /* Legs solved by GeographicLib 2.1, in both directions of the problem */
    static const struct {
        int32_t lat1, lon1, lat2, lon2;
        float dist_m, brg_deg, dist_tol, brg_tol, dest_tol;
    } legs[] = {
        /* Melbourne -> Sydney, London -> Sydney */
        {-378136280, 1449630580, -338688200, 1512092960, 713860.7843f, 54.065391f, 3.0f, 5e-4f, 3.0f},
        {515073510, -1277583, -338688200, 1512092960, 16989297.3904f, 60.361860f, 100.0f, 0.02f, 10.0f},
        /* Either side of the 50 km switch */
        {-378000000, 1449000000, -374808384, 1452996493, 49990.0005f, 45.000003f, 0.02f, 1e-4f, 0.1f},
        {-378000000, 1449000000, -374807104, 1452998085, 50010.0027f, 44.999999f, 0.2f, 1e-4f, 3.0f},
        /* Each quadrant, across the antimeridian and the equator */
        {-175000000, 1782000000, -231560489, -1743289142, 999999.9967f, 130.0f, 3.0f, 5e-4f, 3.0f},
        {641000000, -219000000, 649016264, -278624059, 299999.9992f, 290.000001f, 3.0f, 5e-4f, 3.0f},
        {386000000, -670000000, -3028088, -918239332, 5000000.0f, 216.5f, 20.0f, 5e-4f, 10.0f},
        {-441000000, 213000000, 386996223, 609704842, 10000000.0f, 30.0f, 20.0f, 5e-4f, 10.0f},
        {500000000, 100000000, 100000000, 100000000, 4434992.2084f, 180.0f, 20.0f, 0.0f, 10.0f},
        {0, 1700000000, 0, -1700000000, 2226389.8159f, 90.0f, 3.0f, 1e-5f, 10.0f},
        /* A bearing at a pole counts from the lon1 meridian */
        {900000000, 900000000, 899000000, 900000000, 11169.3978f, 180.0f, 0.02f, 1e-4f, 0.1f},
        {900000000, 900000000, 899000000, 0, 11169.3978f, 270.0f, 0.02f, 1e-4f, 0.1f},
        {-900000000, 450000000, -899000000, 1350000000, 11169.3978f, 90.0f, 0.02f, 1e-4f, 0.1f},
        {900000000, 900000000, 810000000, 1200000000, 1005162.6564f, 150.0f, 3.0f, 1e-4f, 3.0f},
        {899000000, 900000000, 900000000, 0, 11169.3978f, 0.0f, 0.02f, 0.0f, 0.1f},
        /* 149, 77 and 22 km from the antipode, where distance and bearing are rough */
        {-5000000, 0, 15000000, -1791100000, 19867025.0074f, 329.543141f, 4000.0f, 4.5f, 10.0f},
        {217000000, 0, -213850000, -1793400000, 19945265.6232f, 318.998882f, 6000.0f, 15.0f, 10.0f},
        {300000000, 0, -299000000, 1798000000, 19989832.8276f, 18.109475f, 12000.0f, 6.0f, 10.0f},
        {300000000, 0, -299000000, -1798000000, 19989832.8276f, 341.890525f, 12000.0f, 6.0f, 10.0f},
    };
    for (size_t i = 0; i < sizeof(legs) / sizeof(legs[0]); ++i) {
        check_near("leg dist",
                   mcu_geo_wgs84_distance_bearing_e7(legs[i].lat1, legs[i].lon1, legs[i].lat2, legs[i].lon2, &brg),
                   legs[i].dist_m, legs[i].dist_tol);
        check_near("leg brg", brg, legs[i].brg_deg, legs[i].brg_tol);
        mcu_geo_wgs84_destination_e7(legs[i].lat1, legs[i].lon1, legs[i].brg_deg, legs[i].dist_m, &dlat2, &dlon2);
        check_near("leg dest",
                   mcu_geo_wgs84_distance_bearing_e7(dlat2, dlon2, legs[i].lat2, legs[i].lon2, NULL),
                   0.0f, legs[i].dest_tol);
    }

    /* Antipodal points: the guard */
    float d_anti = mcu_geo_wgs84_distance_bearing_e7(0, 0, 0, 1800000000, &brg);
    check_near("dist antipodal", d_anti, 20003931.0f, 50.0f);
    check_near("brg antipodal", brg, 0.0f, 0.0f);

    /* Two longitudes at a pole are one point: distance 0, bearing defined as 0 */
    static const int32_t poles[] = {900000000, -900000000};
    for (size_t i = 0; i < 2U; ++i) {
        check_near("dist same pole",
                   mcu_geo_wgs84_distance_bearing_e7(poles[i], 0, poles[i], 900000000, &brg), 0.0f, 0.0f);
        check_near("brg same pole", brg, 0.0f, 0.0f);
    }

    /* Destination edge cases: zero, NaN, long hop across antimeridian & pole */
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, qnan, 1000.0f, &dlat2, &dlon2);
    check_true("dest nan brg", dlat2 == melb.lat_e7 && dlon2 == melb.lon_e7);
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 90.0f, qnan, &dlat2, &dlon2);
    check_true("dest nan dist", dlat2 == melb.lat_e7 && dlon2 == melb.lon_e7);
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 90.0f, 0.0f, &dlat2, &dlon2);
    check_true("dest zero dist", dlat2 == melb.lat_e7 && dlon2 == melb.lon_e7);
    /* 24.5 and 25 laps, solved by GeographicLib 2.1.  The first two longitude differences are
     * -206 and 206 deg before wrapping. */
    static const struct {
        int32_t lat1, lon1;
        float brg_deg, dist_m;
        int32_t lat2, lon2;
    } laps[] = {
        {50000000, -1620000000, 108.0f, 9.79e8f, -41983122, -75715062},
        {50000000, -60000000, 285.0f, 9.79e8f, -57702493, -1604405903},
        {-20000000, -430000000, 121.0f, 1.0e9f, -67901429, -608192525},
    };
    for (size_t i = 0; i < sizeof(laps) / sizeof(laps[0]); ++i) {
        mcu_geo_wgs84_destination_e7(laps[i].lat1, laps[i].lon1, laps[i].brg_deg, laps[i].dist_m, &dlat2, &dlon2);
        check_near("dest laps",
                   mcu_geo_wgs84_distance_bearing_e7(dlat2, dlon2, laps[i].lat2, laps[i].lon2, NULL), 0.0f, 250.0f);
    }
    /* Anything beyond 1e9 m returns the start point; 1000000064 is the next float32 */
    const float too_far_m[] = {1000000064.0f, -1000000064.0f, 5.0e16f, -3.0e38f,
                               test_u32_to_f32(0x7f800000U), test_u32_to_f32(0xff800000U)};
    for (size_t i = 0; i < sizeof(too_far_m) / sizeof(too_far_m[0]); ++i) {
        mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 90.0f, too_far_m[i], &dlat2, &dlon2);
        check_true("dest too far", dlat2 == melb.lat_e7 && dlon2 == melb.lon_e7);
    }
    /* Continuity across 50 km branch boundary and long-range WGS84 ellipsoidal accuracy */
    int32_t lat50k = 0, lon50k = 0, lat50k1 = 0, lon50k1 = 0;
    mcu_geo_wgs84_destination_e7(0, 0, 90.0f, 50000.0f, &lat50k, &lon50k);
    mcu_geo_wgs84_destination_e7(0, 0, 90.0f, 50001.0f, &lat50k1, &lon50k1);
    check_true("dest 50000m eq lon", lon50k >= 4491570 && lon50k <= 4491585);
    check_true("dest 50001m eq lon", lon50k1 >= 4491660 && lon50k1 <= 4491675);
    check_near("dest 50001m inv dist",
               mcu_geo_wgs84_distance_bearing_e7(0, 0, lat50k1, lon50k1, NULL), 50001.0f, 2.0f);
    mcu_geo_wgs84_destination_e7(0, 0, 90.0f, 1000000.0f, &dlat2, &dlon2);
    check_true("dest 1000km eq lon", dlon2 >= 89831480 && dlon2 <= 89831580);
    check_near("dest 1000km eq inv dist",
               mcu_geo_wgs84_distance_bearing_e7(0, 0, dlat2, dlon2, NULL), 1000000.0f, 10.0f);
    mcu_geo_wgs84_destination_e7(0, 0, 0.0f, 1000000.0f, &dlat2, &dlon2);
    check_true("dest 1000km N lat", dlat2 >= 90429390 && dlat2 <= 90429495);
    check_near("dest 1000km N inv dist",
               mcu_geo_wgs84_distance_bearing_e7(0, 0, dlat2, dlon2, NULL), 1000000.0f, 10.0f);
    mcu_geo_wgs84_destination_e7(melb.lat_e7, melb.lon_e7, 54.065f, 713860.8f, &dlat2, &dlon2);
    check_near("dest melb->syd err",
               mcu_geo_wgs84_distance_bearing_e7(dlat2, dlon2, syd.lat_e7, syd.lon_e7, NULL),
               0.0f, 20.0f);
    mcu_geo_wgs84_destination_e7(0, 1790000000, 90.0f, 500000.0f, &dlat2, &dlon2);
    check_true("dest long antimeridian", dlon2 < 0);
    float d_long = mcu_geo_wgs84_distance_bearing_e7(0, 1790000000, dlat2, dlon2, NULL);
    check_near("dest long 500km", d_long, 500000.0f, 10.0f);

    /* Exercise atan2_rad edge quadrants (vertical axis +Y/-Y, negative X +/-Y, ax > 2.414) */
    mcu_geo_wgs84_destination_e7(0, 0, 90.0f, -200000.0f, &dlat2, &dlon2);
    check_true("dest neg long west", dlon2 < 0);
    check_near("dest neg long dist",
               mcu_geo_wgs84_distance_bearing_e7(0, 0, dlat2, dlon2, NULL), 200000.0f, 10.0f);
    mcu_geo_wgs84_destination_e7(0, 0, 180.0f, 10000000.0f, &dlat2, &dlon2);
    check_true("dest south pole", dlat2 < -899000000);
}

/* @verifies REQ-ISA-HLR-003, REQ-ISA-LLR-008, REQ-ISA-LLR-010 [normal, robustness] (test_isa) */
static void test_isa76_profile(void)
{
    /* Independent binary64 hydrostatic reference, with g = 9.80665 m/s^2,
     * R = 287.05287 J/(kg K) and geometric heights in metres. The two
     * nominal 11 and 20 km rows still lie BELOW the geopotential seams. */
    static const struct {
        float h;
        mcu_geo_isa_offsets_t offsets;
        mcu_geo_isa_state_t state;
    } cases[] = {
        {-2000.0f, {0.0f, 0.0f}, {301.154091f, 127782.854f, 1.47816163f, 347.887920f}},
        {0.0f, {0.0f, 0.0f}, {288.15f, 101325.0f, 1.225f, 340.293988f}},
        {5000.0f, {0.0f, 0.0f}, {255.675543f, 54048.2622f, 0.736428613f, 320.545407f}},
        {11000.0f, {0.0f, 0.0f}, {216.773513f, 22699.9368f, 0.364801437f, 295.153591f}},
        {15000.0f, {0.0f, 0.0f}, {216.65f, 12111.8076f, 0.194754892f, 295.069494f}},
        {20000.0f, {0.0f, 0.0f}, {216.65f, 5529.30057f, 0.088909796f, 295.069494f}},
        {25000.0f, {0.0f, 0.0f}, {221.552065f, 2549.21638f, 0.040083811f, 298.389039f}},
        {32000.0f, {0.0f, 0.0f}, {228.489719f, 889.061454f, 0.013555116f, 303.024886f}},
        {5000.0f, {20.0f, 1500.0f}, {275.675543f, 57266.9032f, 0.723674994f, 332.846569f}},
        {15000.0f, {-20.0f, -1800.0f}, {196.65f, 9793.12517f, 0.173486410f, 281.120127f}},
        {25000.0f, {20.0f, 1500.0f}, {241.552065f, 3475.56067f, 0.050124751f, 311.566203f}},
        /* Upper layer, where the pressure sums the rounding errors of three layers. */
        {24000.0f, {0.0f, 0.0f}, {220.559729f, 2971.73943f, 0.0469377874f, 297.720044f}},
        {28367.0f, {0.0f, 0.0f}, {224.890975f, 1529.23676f, 0.0236886771f, 300.629073f}},
        {26000.0f, {-35.0f, 5000.0f}, {187.54409f, 1148.57231f, 0.0213350205f, 274.534327f}},
        {31566.0f, {-50.0f, -51325.0f}, {178.060026f, 125.95803f, 0.00246432246f, 267.502707f}},
        {31566.0f, {50.0f, 18675.0f}, {278.060026f, 2597.16756f, 0.032538649f, 334.282964f}},
        /* All three inputs saturated at opposite extremes. */
        {40000.0f, {-60.0f, -90000.0f}, {178.489719f, 116.001808f, 0.002264069f, 267.825280f}},
        {-3000.0f, {70.0f, 30000.0f}, {351.154091f, 146324.281f, 1.45163279f, 375.659028f}},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const mcu_geo_isa_state_t *ref = &cases[i].state;
        const float h = cases[i].h;
        mcu_geo_isa_state_t s;
        mcu_geo_isa76_at(h, &cases[i].offsets, &s);
        check_near("isa76 T", s.temperature_k, ref->temperature_k, 0.001f);
        check_near("isa76 P", s.pressure_pa, ref->pressure_pa, 2e-6f * ref->pressure_pa);
        check_near("isa76 density", s.density_kg_m3, ref->density_kg_m3, 2e-6f * ref->density_kg_m3);
        check_near("isa76 sound", s.speed_of_sound_mps, ref->speed_of_sound_mps, 0.001f);

        float k, kh;
        const float dt = cases[i].offsets.temperature_offset_k;
        mcu_geo_isa76_density_gradient(h, dt, &k, &kh);
        if (h < -2000.0f || h > 32000.0f) {
            check_near("isa76 clamped k", k, 0.0f, 0.0f);
            check_near("isa76 clamped kh", kh, 0.0f, 0.0f);
        } else {
            check_true("isa76 k at in-domain heights", k < 0.0f);
            /* Central differences for d(ln rho)/dh = (d rho/dh)/rho and
             * d k/dh. Keep both stencils within one atmospheric layer. */
            if (h > -2000.0f && h < 32000.0f && h != 11000.0f && h != 20000.0f) {
                mcu_geo_isa_state_t minus, plus;
                mcu_geo_isa76_at(h - 32.0f, &cases[i].offsets, &minus);
                mcu_geo_isa76_at(h + 32.0f, &cases[i].offsets, &plus);
                const float fd = (plus.density_kg_m3 - minus.density_kg_m3) / (64.0f * s.density_kg_m3);
                check_near("isa76 k vs density", k, fd, 1.5e-7f);
                float km, kp, unused;
                mcu_geo_isa76_density_gradient(h - 128.0f, dt, &km, &unused);
                mcu_geo_isa76_density_gradient(h + 128.0f, dt, &kp, &unused);
                check_near("isa76 kh vs k", kh, (kp - km) / 256.0f, 1.0e-12f);
            }
        }
    }

    const float qnan = test_u32_to_f32(0x7fc00000U);
    const float pinf = test_u32_to_f32(0x7f800000U);
    const mcu_geo_isa_offsets_t invalid_temp = {qnan, 1000.0f};
    const mcu_geo_isa_offsets_t invalid_press = {-10.0f, pinf};
    mcu_geo_isa_state_t s;
    mcu_geo_isa76_at(qnan, &invalid_temp, &s);
    check_near("isa76 bad T", s.temperature_k, 288.15f, 0.001f);
    check_near("isa76 valid P", s.pressure_pa, 102325.0f, 0.05f);
    mcu_geo_isa76_at(-pinf, &invalid_press, &s);
    check_near("isa76 valid T", s.temperature_k, 278.15f, 0.001f);
    check_near("isa76 bad P", s.pressure_pa, 101325.0f, 0.05f);
    float k, kh;
    mcu_geo_isa76_density_gradient(qnan, 0.0f, &k, &kh);
    check_near("isa76 nonfinite k", k, 0.0f, 0.0f);
    check_near("isa76 nonfinite kh", kh, 0.0f, 0.0f);
    mcu_geo_isa76_density_gradient(15000.0f, pinf, &k, &kh);
    check_near("isa76 default k", k, -1.56946958e-4f, 1e-9f);
    check_near("isa76 default kh", kh, 4.92632523e-11f, 1e-15f);
    mcu_geo_isa76_density_gradient(32000.0f, -60.0f, &k, &kh);
    check_near("isa76 cold limit k", k, -1.95035606e-4f, 1e-9f);
    check_near("isa76 cold limit kh", kh, 1.14283639e-9f, 1e-14f);
    mcu_geo_isa76_density_gradient(-2000.0f, 60.0f, &k, &kh);
    check_near("isa76 hot limit k", k, -7.88275996e-5f, 1e-9f);
    check_near("isa76 hot limit kh", kh, -1.43523942e-9f, 1e-14f);

    /* Bracket each geopotential transition in geometric metres. The
     * state is continuous while the lapse-rate change makes k jump. */
    static const float seams[] = {11019.06836f, 20063.12305f};
    const mcu_geo_isa_offsets_t warm = {20.0f, 1500.0f};
    for (size_t i = 0U; i < sizeof(seams) / sizeof(seams[0]); ++i) {
        const float a = seams[i] - 0.125f;
        const float b = seams[i] + 0.125f;
        mcu_geo_isa_state_t left, right;
        mcu_geo_isa76_at(a, &warm, &left);
        mcu_geo_isa76_at(b, &warm, &right);
        check_near("isa76 seam T", left.temperature_k, right.temperature_k, 0.001f);
        check_near("isa76 seam P", left.pressure_pa, right.pressure_pa, 5e-5f * left.pressure_pa);
        check_near("isa76 seam rho", left.density_kg_m3, right.density_kg_m3, 5e-5f * left.density_kg_m3);
        float before, after;
        mcu_geo_isa76_density_gradient(a, warm.temperature_offset_k, &before, &kh);
        mcu_geo_isa76_density_gradient(b, warm.temperature_offset_k, &after, &kh);
        check_true("isa76 seam k jump", before - after > 4.0e-6f);
    }
    /* Pressure has no step at 11 km: 1 m there is worth 3.5565 Pa on the standard day. */
    mcu_geo_isa_state_t below, above;
    mcu_geo_isa76_at(seams[0] - 0.5f, NULL, &below);
    mcu_geo_isa76_at(seams[0] + 0.5f, NULL, &above);
    check_near("isa76 seam P step", below.pressure_pa - above.pressure_pa, 3.5565f, 0.01f);
}

/* @verifies REQ-ISA-LLR-009, REQ-ISA-LLR-011 [normal, robustness] (test_isa) */
static void test_isa76_bounds(void)
{
    /* The first two three-float intervals catch density under-enclosures
     * near the two layer boundaries. The next two catch reversals from
     * rounded geopotential height in temperature and sound speed. */
    static const float ranges[][2] = {
        {11019.007812500f, 11019.009765625f}, {20063.121093750f, 20063.125000000f},
        {10959.2490234375f, 10959.2509765625f}, {31997.248046875f, 31997.251953125f},
        {11018.0f, 11020.0f}, {20062.0f, 20064.0f}, {0.0f, 25000.0f},
        {32000.0f, -2000.0f}, {0.0f, 0.0f}, {12000.0f, 18000.0f},
        {-4000.0f, -3000.0f}, {-3000.0f, 1000.0f}, {31000.0f, 33000.0f},
        {35000.0f, 34000.0f}, {-2500.0f, 36000.0f}
    };
    static const mcu_geo_isa_offsets_t offsets[] = {{-60.0f, -52000.0f}, {60.0f, 19000.0f}};
    mcu_geo_isa_state_t lo, hi, s;
    float k_lo, k_hi, k, kh;
    for (size_t i = 0; i < sizeof(ranges) / sizeof(ranges[0]); ++i) {
        const float a = ranges[i][0];
        const float b = ranges[i][1];
        for (size_t j = 0; j <= sizeof(offsets) / sizeof(offsets[0]); ++j) {
            const mcu_geo_isa_offsets_t *day = (j == 0U) ? NULL : &offsets[j - 1U];
            const float dt = (day == NULL) ? 0.0f : day->temperature_offset_k;
            mcu_geo_isa76_bounds(a, b, day, &lo, &hi);
            mcu_geo_isa76_gradient_bounds(a, b, dt, &k_lo, &k_hi);
            for (unsigned n = 0U; n <= 32U; ++n) {
                const float h = a + ((b - a) * ((float)n / 32.0f));
                mcu_geo_isa76_at(h, day, &s);
                mcu_geo_isa76_density_gradient(h, dt, &k, &kh);
                /* No test epsilon. The bounds themselves must enclose every sample. */
                check_true("isa76 T bounds", lo.temperature_k <= s.temperature_k && s.temperature_k <= hi.temperature_k);
                check_true("isa76 P bounds", lo.pressure_pa <= s.pressure_pa && s.pressure_pa <= hi.pressure_pa);
                check_true("isa76 rho bounds", lo.density_kg_m3 <= s.density_kg_m3 && s.density_kg_m3 <= hi.density_kg_m3);
                check_true("isa76 sound bounds", lo.speed_of_sound_mps <= s.speed_of_sound_mps &&
                           s.speed_of_sound_mps <= hi.speed_of_sound_mps);
                check_true("isa76 k bounds", k_lo <= k && k <= k_hi);
            }
        }
    }

    /* Check the interior minimum and reject vacuously wide bounds. */
    mcu_geo_isa76_bounds(25000.0f, 0.0f, NULL, &lo, &hi);
    check_near("isa76 plateau T", lo.temperature_k, 216.65f, 0.001f);
    check_near("isa76 plateau sound", lo.speed_of_sound_mps, 295.0695f, 0.001f);
    check_near("isa76 max P", hi.pressure_pa, 101325.0f, 0.6f);
    check_near("isa76 min rho", lo.density_kg_m3, 0.040083811f, 3e-7f);
    mcu_geo_isa76_gradient_bounds(15000.0f, 15000.0f, 0.0f, &k_lo, &k_hi);
    check_near("isa76 lower k point", k_lo, -1.56946958e-4f, 5e-9f);
    check_near("isa76 upper k point", k_hi, -1.56946958e-4f, 5e-9f);

    const float qnan = test_u32_to_f32(0x7fc00000U);
    const float pinf = test_u32_to_f32(0x7f800000U);
    mcu_geo_isa76_bounds(qnan, 5000.0f, NULL, &lo, &hi);
    check_near("isa76 first endpoint fallback", hi.temperature_k, 288.15f, 0.001f);
    check_near("isa76 second endpoint retained", lo.temperature_k, 255.675543f, 0.001f);
    mcu_geo_isa76_bounds(-2000.0f, pinf, NULL, &lo, &hi);
    check_near("isa76 first endpoint retained", hi.temperature_k, 301.154091f, 0.001f);
    check_near("isa76 second endpoint fallback", lo.temperature_k, 288.15f, 0.001f);
    mcu_geo_isa76_gradient_bounds(qnan, 0.0f, 0.0f, &k_lo, &k_hi);
    check_true("isa76 first endpoint full k range", k_lo < -1.6e-4f && k_hi >= 0.0f);
    mcu_geo_isa76_gradient_bounds(0.0f, pinf, qnan, &k_lo, &k_hi);
    check_true("isa76 second endpoint full k range", k_lo < -1.6e-4f && k_hi >= 0.0f);
}

/* @verifies REQ-ISA-HLR-001, REQ-ISA-HLR-002, REQ-ISA-LLR-001, REQ-ISA-LLR-002, REQ-ISA-LLR-003, REQ-ISA-LLR-004, REQ-ISA-LLR-005 [normal] (test_isa) */
static void test_isa_accuracy(void)
{
    /* References in 40-digit decimal arithmetic, with g = 9.80665 m/s^2 and R = 287.05287
     * J/(kg K).  Altitudes are geopotential metres. */
    static const struct {
        float alt_m, pressure_pa, density_ratio;
    } profile[] = {
        {-5000.0f, 177687.046f, 1.5758923f},     {-1000.0f, 113929.092f, 1.09958854f},
        {1.0f, 101312.987f, 0.999904001f},       {1000.0f, 89874.5629f, 0.907463252f},
        {5000.0f, 54019.8882f, 0.600910642f},    {8848.0f, 31443.9693f, 0.387711347f},
        {11000.0f, 22632.0401f, 0.297075627f},   {11001.0f, 22628.4716f, 0.297028785f},
        {15000.0f, 12044.5528f, 0.158100775f},   {20000.0f, 5474.87742f, 0.0718650477f},
        {47000.0f, 77.5044234f, 0.00101734864f}, {80000.0f, 0.425970029f, 5.59142317e-06f},
    };
    for (size_t i = 0; i < sizeof(profile) / sizeof(profile[0]); ++i) {
        const float tol = (profile[i].alt_m <= 11000.0f) ? 6e-7f : 2.5e-6f;
        check_near("isa P ref", mcu_geo_isa_pressure_pa(profile[i].alt_m), profile[i].pressure_pa,
                   tol * profile[i].pressure_pa);
        check_near("isa sigma ref", mcu_geo_isa_density_ratio(profile[i].alt_m), profile[i].density_ratio,
                   tol * profile[i].density_ratio);
    }
    /* Pressure has no step at 11 km, where 1 m is worth 3.5688 Pa. */
    check_near("isa P step", mcu_geo_isa_pressure_pa(10999.5f) - mcu_geo_isa_pressure_pa(11000.5f),
               3.5688f, 0.01f);
    check_near("isa tropopause macro", MCU_GEO_ISA_TROPOPAUSE_PA, 22632.0401f, 0.002f);
    check_near("isa76 tropopause macro", MCU_GEO_ISA76_TROP_PA, 22632.0401f, 0.002f);
    check_near("isa76 20 km macro", MCU_GEO_ISA76_STRAT_PA, 5474.87742f, 0.0005f);

    /* Altitude within 3 mm over 15..125 kPa, and within 4e-7 of itself near the datum. */
    static const struct {
        float static_pa, ref_pa, alt_m;
    } baro[] = {
        {15125.354f, 116451.719f, 14266.6578f},   {16065.413f, 101325.0f, 13103.9222f},
        {15265.25f, 116056.297f, 14194.4524f},    {15000.0f, 50001.0f, 9075.90209f},
        {22632.04f, 101325.0f, 11000.0003f},      {50000.0f, 101325.0f, 5574.43381f},
        {67550.0f, 101325.0f, 3291.31298f},       {75993.75f, 101325.0f, 2361.24601f},
        {99000.0f, 103000.0f, 332.827962f},       {101324.9921875f, 101325.0f, 0.000650329228f},
        {101325.0f, 101325.0f, 0.0f},             {101325.0078125f, 101325.0f, -0.000650329188f},
        {103000.0f, 99000.0f, -335.345681f},      {125000.0f, 119999.0f, -345.724941f},
        {125000.0f, 50001.0f, -8442.85439f},
    };
    for (size_t i = 0; i < sizeof(baro) / sizeof(baro[0]); ++i) {
        const float rel = 4e-7f * test_fabsf(baro[i].alt_m);
        check_near("baro ref", mcu_geo_isa_pressure_to_alt_m(baro[i].static_pa, baro[i].ref_pa),
                   baro[i].alt_m, (rel < 0.003f) ? rel : 0.003f);
    }
    /* Altitude never rises with pressure, across a change of the logarithm's power of two. */
    float prev = mcu_geo_isa_pressure_to_alt_m(68556.0f, 101325.0f);
    bool falling = true;
    for (float p = 68556.0f; p < 68558.0f; p += 0.0078125f) {
        const float alt = mcu_geo_isa_pressure_to_alt_m(p, 101325.0f);
        falling = falling && (alt <= prev);
        prev = alt;
    }
    check_true("baro monotonic", falling);

    static const struct {
        float u, ref;
    } pow27[] = {
        {1e-07f, 2.85714279e-08f},     {0.001f, 0.000285612317f}, {0.0327808f, 0.00925830112f},
        {0.1136624f, 0.0312362219f},   {0.25f, 0.0658315583f},    {0.5f, 0.122824262f},
        {0.50944728f, 0.124840235f},   {1.0f, 0.219013654f},      {3.0924861f, 0.495730986f},
        {10.0f, 0.983995886f},         {64.0f, 2.29590925f},      {1e6f, 50.7947616f},
        {1e15f, 19305.9772f},          {1e30f, 372759373.0f},     {3.4e38f, 1.02092532e+11f},
    };
    for (size_t i = 0; i < sizeof(pow27) / sizeof(pow27[0]); ++i) {
        const float tol = (pow27[i].u <= 64.0f) ? 4e-7f : 6e-6f;
        check_near("pow27 ref", mcu_geo_pow_two_sevenths_m1(pow27[i].u), pow27[i].ref, tol * pow27[i].ref);
    }

    static const struct {
        float q_pa, static_pa, temp_k, tas_mps;
    } tas[] = {
        {0.01f, 10000.0f, 180.0f, 0.32146383f},
        {1.0f, 101325.0f, 288.15f, 1.27775086f},
        {552.7f, 101325.0f, 288.15f, 30.0102462f},
        {552.7f, 54000.0f, 255.65f, 38.6879843f},
        {8000.0f, 30000.0f, 230.0f, 179.699797f},
        {8657.46094f, 24630.084f, 190.220505f, 185.341927f}, /* the largest errors found */
        {36988.9375f, 99427.9922f, 329.251953f, 250.139778f},
        {30000.0f, 120000.0f, 350.0f, 215.169671f},
        {40000.0f, 22632.0f, 216.65f, 383.329034f},
    };
    for (size_t i = 0; i < sizeof(tas) / sizeof(tas[0]); ++i) {
        check_near("tas ref", mcu_geo_airspeed_tas_mps(tas[i].q_pa, tas[i].static_pa, tas[i].temp_k),
                   tas[i].tas_mps, 4e-7f * tas[i].tas_mps);
    }
}

/* @verifies REQ-ISA-LLR-001, REQ-ISA-LLR-002, REQ-ISA-LLR-004, REQ-ISA-LLR-005, REQ-ISA-LLR-006, REQ-ISA-LLR-007 [robustness] (test_isa) */
static void test_isa_extremes(void)
{
    const float subnormal = test_u32_to_f32(0x000116c2U); /* 1e-40 */
    const float pinf = test_u32_to_f32(0x7f800000U);

    /* The profile stays finite and above zero, so a density or an altitude computed from it
     * never meets a zero or infinite pressure. */
    static const float alts[] = {-3.4e38f, -1e11f, 5e5f, 6e5f, 3.4e38f};
    for (size_t i = 0; i < sizeof(alts) / sizeof(alts[0]); ++i) {
        const float p = mcu_geo_isa_pressure_pa(alts[i]);
        const float sigma = mcu_geo_isa_density_ratio(alts[i]);
        check_finite("isa extreme T", mcu_geo_isa_temperature_k(alts[i]));
        check_finite("isa extreme P", p);
        check_finite("isa extreme sigma", sigma);
        check_true("isa extreme > 0", (p > 0.0f) && (sigma > 0.0f));
    }
    check_true("isa P limit", mcu_geo_isa_pressure_pa(3.4e38f) == mcu_geo_isa_pressure_pa(5e5f));

    check_near("pow27 subnormal", mcu_geo_pow_two_sevenths_m1(subnormal), 0.0f, 0.0f);
    check_near("pow27 inf", mcu_geo_pow_two_sevenths_m1(pinf), 0.0f, 0.0f);
    check_near("tas inf", mcu_geo_airspeed_tas_mps(pinf, 101325.0f, 288.15f), 0.0f, 0.0f);
    check_near("tas subnormal", mcu_geo_airspeed_tas_mps(subnormal, 101325.0f, 288.15f), 0.0f, 0.0f);
    check_near("tas smallest", mcu_geo_airspeed_tas_mps(1.2e-38f, 101325.0f, 288.15f), 0.0f, 1e-16f);
    check_finite("tas huge", mcu_geo_airspeed_tas_mps(3.4e38f, 10000.0f, 350.0f));

    /* A subnormal density counts as invalid: rho0 / rho would overflow and 0 * inf is NaN. */
    check_near("eas_to_tas 0 subnormal", mcu_geo_eas_to_tas_mps(0.0f, subnormal), 0.0f, 0.0f);
    check_near("eas_to_tas subnormal", mcu_geo_eas_to_tas_mps(20.0f, subnormal), 20.0f, 1e-4f);
    check_near("tas_to_eas subnormal", mcu_geo_tas_to_eas_mps(20.0f, subnormal), 20.0f, 1e-4f);

    /* Static pressure and temperature above their limits fall back to sea level as well. */
    const float var_sl = mcu_geo_airspeed_variance_mps2(25.0f, 4.0f, 101325.0f, 0.0f, 288.15f, 0.0f);
    check_near("var P high", mcu_geo_airspeed_variance_mps2(25.0f, 4.0f, 120001.0f, 0.0f, 288.15f, 0.0f),
               var_sl, 1e-9f);
    check_near("var T high", mcu_geo_airspeed_variance_mps2(25.0f, 4.0f, 101325.0f, 0.0f, 351.0f, 0.0f),
               var_sl, 1e-9f);
    check_near("var sea level", var_sl, 0.0042593263f, 2e-9f);
}

/* @verifies REQ-ISA-HLR-001, REQ-ISA-HLR-002 [normal, robustness] (test_isa) */
static void test_isa(void)
{
    const float qnan = test_u32_to_f32(0x7fc00000U);
    const float pinf = test_u32_to_f32(0x7f800000U);

    /* @verifies REQ-ISA-LLR-001, REQ-ISA-LLR-002 [normal, robustness] (test_isa) */
    /* 1. Temperature, pressure, density ratio across troposphere & stratosphere */
    check_near("isa T 0m", mcu_geo_isa_temperature_k(0.0f), 288.15f, 1e-4f);
    check_near("isa T 5km", mcu_geo_isa_temperature_k(5000.0f), 255.65f, 1e-3f);
    check_near("isa T 11km", mcu_geo_isa_temperature_k(11000.0f), 216.65f, 1e-3f);
    check_near("isa T 15km", mcu_geo_isa_temperature_k(15000.0f), 216.65f, 1e-3f);
    check_near("isa T nan", mcu_geo_isa_temperature_k(qnan), MCU_GEO_ISA_TEMP_K, 1e-4f);

    check_near("isa P 0m", mcu_geo_isa_pressure_pa(0.0f), 101325.0f, 0.5f);
    check_near("isa P 1km", mcu_geo_isa_pressure_pa(1000.0f), 89874.6f, 2.0f);
    check_near("isa P 11km", mcu_geo_isa_pressure_pa(11000.0f), 22632.06f, 5.0f);
    check_near("isa P 15km", mcu_geo_isa_pressure_pa(15000.0f), 12044.6f, 5.0f);
    check_near("isa P 600km underflow", mcu_geo_isa_pressure_pa(600000.0f), 0.0f, 1e-6f);
    check_true("isa P huge neg overflow", mcu_geo_isa_pressure_pa(-1e15f) > 1e30f);
    check_near("isa P nan", mcu_geo_isa_pressure_pa(qnan), MCU_GEO_ISA_PRESSURE_PA, 1e-3f);

    check_near("isa sigma 0m", mcu_geo_isa_density_ratio(0.0f), 1.0f, 1e-5f);
    check_near("isa sigma 5km", mcu_geo_isa_density_ratio(5000.0f), 0.6009f, 5e-4f);
    check_near("isa sigma 11km", mcu_geo_isa_density_ratio(11000.0f), 0.29708f, 5e-4f);
    check_near("isa sigma 15km", mcu_geo_isa_density_ratio(15000.0f), 0.1581f, 5e-4f);
    check_near("isa sigma nan", mcu_geo_isa_density_ratio(qnan), 1.0f, 1e-5f);

    /* @verifies REQ-ISA-LLR-001, REQ-ISA-LLR-003 [normal, robustness] (test_isa) */
    /* 2. Barometric pressure -> altitude & QNH offset (including round-trip and MC/DC guards) */
    check_near("baro 0m", mcu_geo_isa_pressure_to_alt_m(101325.0f, 101325.0f), 0.0f, 1e-3f);
    check_near("baro 1km", mcu_geo_isa_pressure_to_alt_m(89874.6f, 101325.0f), 1000.0f, 0.1f);
    check_near("baro 11km", mcu_geo_isa_pressure_to_alt_m(22632.06f, 101325.0f), 11000.0f, 1.0f);
    /* High-altitude x >= 0.35f (static_pa / ref_pa ~ 0.10 -> x ~ 0.438) */
    check_true("baro high x>=0.35", mcu_geo_isa_pressure_to_alt_m(10000.0f, 101325.0f) > 15000.0f);
    /* Negative altitude (static_pa > ref_pa) */
    check_near("baro neg", mcu_geo_isa_pressure_to_alt_m(105000.0f, 101325.0f), -301.5187f, 0.02f);
    /* QNH offsets */
    check_true("qnh high > 0", mcu_geo_isa_qnh_offset_m(103000.0f) > 130.0f);
    check_true("qnh low < 0", mcu_geo_isa_qnh_offset_m(99000.0f) < -190.0f);
    /* Invalid guards (full MC/DC) */
    check_near("baro nan sp", mcu_geo_isa_pressure_to_alt_m(qnan, 101325.0f), 0.0f, 1e-6f);
    check_near("baro low sp", mcu_geo_isa_pressure_to_alt_m(5000.0f, 101325.0f), 0.0f, 1e-6f);
    check_near("baro high sp", mcu_geo_isa_pressure_to_alt_m(150000.0f, 101325.0f), 0.0f, 1e-6f);
    check_near("baro nan rp", mcu_geo_isa_pressure_to_alt_m(101325.0f, qnan), 0.0f, 1e-6f);
    check_near("baro low rp", mcu_geo_isa_pressure_to_alt_m(101325.0f, 50000.0f), 0.0f, 1e-6f);
    check_near("baro high rp", mcu_geo_isa_pressure_to_alt_m(101325.0f, 120000.0f), 0.0f, 1e-6f);

    /* @verifies REQ-ISA-LLR-003, REQ-ISA-LLR-004, REQ-ISA-LLR-005, REQ-ISA-LLR-006, REQ-ISA-LLR-007 [normal, robustness] (test_isa) */
    /* 3. Air density, pow_two_sevenths_m1, compressible IAS/TAS, variance, EAS/TAS, Mach */
    check_near("rho SL", mcu_geo_air_density_kg_m3(101325.0f, 288.15f), 1.225f, 1e-4f);
    check_near("rho nan P", mcu_geo_air_density_kg_m3(qnan, 288.15f), MCU_GEO_ISA_DENSITY_KG_M3, 1e-5f);
    check_near("rho nan T", mcu_geo_air_density_kg_m3(101325.0f, qnan), MCU_GEO_ISA_DENSITY_KG_M3, 1e-5f);
    check_near("rho P<=0", mcu_geo_air_density_kg_m3(0.0f, 288.15f), MCU_GEO_ISA_DENSITY_KG_M3, 1e-5f);
    check_near("rho T<=0", mcu_geo_air_density_kg_m3(101325.0f, 0.0f), MCU_GEO_ISA_DENSITY_KG_M3, 1e-5f);

    check_near("pow27 nan", mcu_geo_pow_two_sevenths_m1(qnan), 0.0f, 1e-6f);
    check_near("pow27 neg", mcu_geo_pow_two_sevenths_m1(-0.1f), 0.0f, 1e-6f);
    check_near("pow27 0.1", mcu_geo_pow_two_sevenths_m1(0.1f), 0.027606f, 1e-5f);
    check_near("pow27 1.0", mcu_geo_pow_two_sevenths_m1(1.0f), 0.2190136f, 1e-5f);
    check_true("pow27 huge doublings==8", mcu_geo_pow_two_sevenths_m1(1e30f) > 1e6f);

    check_near("ias 0", mcu_geo_airspeed_ias_mps(0.0f), 0.0f, 1e-6f);
    check_near("ias nan", mcu_geo_airspeed_ias_mps(qnan), 0.0f, 1e-6f);
    /* ~30 m/s IAS -> qc ~ 552.7 Pa */
    check_near("ias 552.7Pa", mcu_geo_airspeed_ias_mps(552.7f), 30.0f, 0.05f);
    /* TAS fallback checks (invalid Ps / Ts) */
    check_near("tas nan P", mcu_geo_airspeed_tas_mps(552.7f, qnan, 288.15f), 30.0f, 0.05f);
    check_near("tas low P", mcu_geo_airspeed_tas_mps(552.7f, 5000.0f, 288.15f), 30.0f, 0.05f);
    check_near("tas high P", mcu_geo_airspeed_tas_mps(552.7f, 150000.0f, 288.15f), 30.0f, 0.05f);
    check_near("tas nan T", mcu_geo_airspeed_tas_mps(552.7f, 101325.0f, qnan), 30.0f, 0.05f);
    check_near("tas low T", mcu_geo_airspeed_tas_mps(552.7f, 101325.0f, 100.0f), 30.0f, 0.05f);
    check_near("tas high T", mcu_geo_airspeed_tas_mps(552.7f, 101325.0f, 400.0f), 30.0f, 0.05f);
    /* High-altitude TAS > IAS */
    check_true("tas 5km > ias", mcu_geo_airspeed_tas_mps(552.7f, 54000.0f, 255.65f) > 38.0f);

    /* Variance propagation + all guard/clamp branches */
    float v_cruise = mcu_geo_airspeed_variance_mps2(25.0f, 4.0f, 101325.0f, 2500.0f, 288.15f, 100.0f);
    check_true("var cruise", v_cruise > 1e-4f && v_cruise < 10.0f);
    check_near("var clamp lo",
               mcu_geo_airspeed_variance_mps2(1000.0f, 0.25f, 101325.0f, 0.0f, 288.15f, 0.0f),
               1e-4f, 1e-6f);
    check_near("var clamp hi",
               mcu_geo_airspeed_variance_mps2(0.0f, 1e8f, 101325.0f, 0.0f, 288.15f, 0.0f),
               1000.0f, 1e-4f);
    /* An overflow, or a pressure variance that is NaN or infinite, gives the least confident value */
    check_near("var overflow",
               mcu_geo_airspeed_variance_mps2(1e20f, 1.0f, 101325.0f, 1e20f, 288.15f, 0.0f),
               1000.0f, 0.0f);
    check_near("var all nan", mcu_geo_airspeed_variance_mps2(qnan, qnan, qnan, qnan, qnan, qnan), 1000.0f, 0.0f);
    check_near("var nan dq", mcu_geo_airspeed_variance_mps2(25.0f, qnan, 101325.0f, 0.0f, 288.15f, 0.0f),
               1000.0f, 0.0f);
    check_near("var inf dq", mcu_geo_airspeed_variance_mps2(25.0f, pinf, 101325.0f, 0.0f, 288.15f, 0.0f),
               1000.0f, 0.0f);
    check_near("var -inf dq", mcu_geo_airspeed_variance_mps2(25.0f, -pinf, 101325.0f, 0.0f, 288.15f, 0.0f),
               1000.0f, 0.0f);
    check_near("var huge dq", mcu_geo_airspeed_variance_mps2(25.0f, 3e38f, 101325.0f, 0.0f, 288.15f, 0.0f),
               1000.0f, 0.0f);
    /* A smaller one counts as 0.25 Pa^2, and an invalid static or temperature variance as none */
    const float v_floor = mcu_geo_airspeed_variance_mps2(25.0f, 0.25f, 101325.0f, 0.0f, 288.15f, 0.0f);
    check_near("var floor", v_floor, 0.000266468584f, 1e-10f);
    check_near("var zero dq", mcu_geo_airspeed_variance_mps2(25.0f, 0.0f, 101325.0f, 0.0f, 288.15f, 0.0f),
               v_floor, 0.0f);
    check_near("var negative dq", mcu_geo_airspeed_variance_mps2(25.0f, -4.0f, 101325.0f, 0.0f, 288.15f, 0.0f),
               v_floor, 0.0f);
    check_near("var inf optional", mcu_geo_airspeed_variance_mps2(25.0f, 0.0f, 101325.0f, pinf, 288.15f, pinf),
               v_floor, 0.0f);
    check_near("var nan optional", mcu_geo_airspeed_variance_mps2(25.0f, 0.0f, 101325.0f, qnan, 288.15f, qnan),
               v_floor, 0.0f);
    check_finite("var bad2", mcu_geo_airspeed_variance_mps2(-5.0f, 0.1f, 5000.0f, -1.0f, 100.0f, -1.0f));

    /* EAS <-> TAS and speed of sound */
    check_near("eas_to_tas", mcu_geo_eas_to_tas_mps(20.0f, 0.25f * MCU_GEO_ISA_DENSITY_KG_M3), 40.0f, 1e-3f);
    check_near("eas_to_tas nan v", mcu_geo_eas_to_tas_mps(qnan, 1.225f), 0.0f, 1e-6f);
    check_near("eas_to_tas nan r", mcu_geo_eas_to_tas_mps(20.0f, qnan), 20.0f, 1e-3f);
    check_near("eas_to_tas r<=0", mcu_geo_eas_to_tas_mps(20.0f, 0.0f), 20.0f, 1e-3f);

    check_near("tas_to_eas", mcu_geo_tas_to_eas_mps(40.0f, 0.25f * MCU_GEO_ISA_DENSITY_KG_M3), 20.0f, 1e-3f);
    check_near("tas_to_eas nan v", mcu_geo_tas_to_eas_mps(qnan, 1.225f), 0.0f, 1e-6f);
    check_near("tas_to_eas nan r", mcu_geo_tas_to_eas_mps(20.0f, qnan), 20.0f, 1e-3f);
    check_near("tas_to_eas r<=0", mcu_geo_tas_to_eas_mps(20.0f, -1.0f), 20.0f, 1e-3f);

    check_near("sos SL", mcu_geo_speed_of_sound_mps(288.15f), 340.294f, 0.05f);
    check_near("sos nan", mcu_geo_speed_of_sound_mps(qnan), 340.294f, 0.05f);
    check_near("sos <=0", mcu_geo_speed_of_sound_mps(0.0f), 340.294f, 0.05f);

    test_isa_accuracy();
    test_isa_extremes();
    test_isa76_profile();
    test_isa76_bounds();
}

/* @verifies REQ-TIME-HLR-001 [normal, robustness] (test_gnss_time) */
static void test_gnss_time(void)
{
    /* @verifies REQ-TIME-LLR-002 [normal, robustness] (test_gnss_time) */
    /* 1. days_from_civil <-> civil_from_days round-trip (including Jan/Feb, Mar..Dec, negative eras) */
    static const struct {
        int32_t y;
        uint32_t m, d;
        int64_t expected_days;
    } dates[] = {
        {1970, 1, 1, 0},
        {1980, 1, 6, 3657},
        {2000, 2, 29, 11016},
        {2025, 1, 1, 20089},
        {2026, 7, 4, 20638},
        {-400, 1, 15, -865611}, /* negative era + m<=2 */
        {-1, 12, 31, -719529},  /* negative era + m>2 */
    };
    for (size_t i = 0; i < sizeof(dates) / sizeof(dates[0]); ++i) {
        int64_t days = mcu_geo_days_from_civil(dates[i].y, dates[i].m, dates[i].d);
        check_true("days_from_civil", days == dates[i].expected_days);
        int32_t ry = 0;
        uint32_t rm = 0, rd = 0;
        mcu_geo_civil_from_days((int32_t)days, &ry, &rm, &rd);
        check_true("civil_from_days", ry == dates[i].y && rm == dates[i].m && rd == dates[i].d);
    }
    /* Every int32 day number and year works, up to both ends of the range */
    static const struct {
        int32_t days, y;
        uint32_t m, d;
    } ends[] = {
        {INT32_MAX, 5881580, 7, 11},
        {INT32_MAX - 719467, 5879610, 9, 10}, /* the first past int32 counted from year 0 */
        {INT32_MIN, -5877641, 6, 23},
    };
    for (size_t i = 0; i < sizeof(ends) / sizeof(ends[0]); ++i) {
        int32_t ry = 0;
        uint32_t rm = 0, rd = 0;
        mcu_geo_civil_from_days(ends[i].days, &ry, &rm, &rd);
        check_true("civil_from_days end", ry == ends[i].y && rm == ends[i].m && rd == ends[i].d);
        check_true("days_from_civil end", mcu_geo_days_from_civil(ry, rm, rd) == ends[i].days);
    }
    check_true("days_from_civil max year", mcu_geo_days_from_civil(INT32_MAX, 12, 31) == 784351576776LL);
    check_true("days_from_civil min year", mcu_geo_days_from_civil(INT32_MIN, 1, 1) == -784353015833LL);
    /* Day by day over the 400-year cycle that starts on 1 March 1600, against a counter */
    static const uint32_t month_days[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    int32_t cy = 1600;
    uint32_t cm = 3U, cd = 1U;
    bool same = true;
    for (int32_t day = -135080; day < 11017; ++day) {
        int32_t ry = 0;
        uint32_t rm = 0, rd = 0;
        mcu_geo_civil_from_days(day, &ry, &rm, &rd);
        same = same && (ry == cy) && (rm == cm) && (rd == cd) && (mcu_geo_days_from_civil(cy, cm, cd) == day);
        const bool leap = ((cy % 4) == 0) && (((cy % 100) != 0) || ((cy % 400) == 0));
        const uint32_t last = month_days[cm - 1U] + (((cm == 2U) && leap) ? 1U : 0U);
        if (cd < last) {
            cd += 1U;
        } else {
            cd = 1U;
            cy += (cm == 12U) ? 1 : 0;
            cm = (cm == 12U) ? 1U : (cm + 1U);
        }
    }
    check_true("civil 400-year cycle", same && (cy == 2000) && (cm == 3U) && (cd == 1U));

    /* @verifies REQ-TIME-LLR-001, REQ-TIME-LLR-003 [normal, robustness] (test_gnss_time) */
    /* 2. civil_to_utc_us (valid, leap sec, +/- nano rounding, MC/DC invalid bounds) */
    check_true("civil 2025-01-01",
               mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 0, 0) == 1735689600000000ULL);
    check_true("civil nano +500",
               mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 0, 1500) == 1735689600000002ULL);
    check_true("civil nano +499",
               mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 0, 1499) == 1735689600000001ULL);
    check_true("civil nano -500",
               mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 0, -1500) == 1735689599999998ULL);
    check_true("civil nano -499",
               mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 0, -1499) == 1735689599999999ULL);
    check_true("civil epoch neg nano -> 0",
               mcu_geo_civil_to_utc_us(1970, 1, 1, 0, 0, 0, -500) == 0ULL);
    check_true("civil leap sec 60",
               mcu_geo_civil_to_utc_us(2016, 12, 31, 23, 59, 60, 0) == 1483228800000000ULL);
    check_true("civil bad year", mcu_geo_civil_to_utc_us(1969, 12, 31, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad m0", mcu_geo_civil_to_utc_us(2025, 0, 1, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad m13", mcu_geo_civil_to_utc_us(2025, 13, 1, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad d0", mcu_geo_civil_to_utc_us(2025, 1, 0, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad d32", mcu_geo_civil_to_utc_us(2025, 1, 32, 0, 0, 0, 0) == 0ULL);
    /* Dates past the end of a month do not exist; the last day of each kind of month does */
    check_true("civil bad 29 Feb", mcu_geo_civil_to_utc_us(2025, 2, 29, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad 29 Feb 2100", mcu_geo_civil_to_utc_us(2100, 2, 29, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad 30 Feb", mcu_geo_civil_to_utc_us(2028, 2, 30, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad 31 Feb", mcu_geo_civil_to_utc_us(2025, 2, 31, 0, 0, 0, 0) == 0ULL);
    check_true("civil bad 31 Apr", mcu_geo_civil_to_utc_us(2025, 4, 31, 0, 0, 0, 0) == 0ULL);
    check_true("civil 29 Feb 2000", mcu_geo_civil_to_utc_us(2000, 2, 29, 0, 0, 0, 0) == 951782400000000ULL);
    check_true("civil 29 Feb 2028", mcu_geo_civil_to_utc_us(2028, 2, 29, 0, 0, 0, 0) == 1835395200000000ULL);
    check_true("civil 30 Apr", mcu_geo_civil_to_utc_us(2025, 4, 30, 0, 0, 0, 0) == 1745971200000000ULL);
    check_true("civil max", mcu_geo_civil_to_utc_us(65535, 12, 31, 23, 59, 60, 999999999) ==
                                2005949145601000000ULL);
    check_true("civil bad hr", mcu_geo_civil_to_utc_us(2025, 1, 1, 24, 0, 0, 0) == 0ULL);
    check_true("civil bad min", mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 60, 0, 0) == 0ULL);
    check_true("civil bad sec", mcu_geo_civil_to_utc_us(2025, 1, 1, 0, 0, 61, 0) == 0ULL);

    /* @verifies REQ-TIME-LLR-001, REQ-TIME-LLR-004, REQ-TIME-LLR-005 [normal, robustness] (test_gnss_time) */
    /* 3. GPS week/iTOW/fTOW & UBX leap seconds */
    check_true("gps 0,0 -> 0", mcu_geo_gps_to_gps_epoch_us(0, 0, 0) == 0ULL);
    check_true("gps 0,1000", mcu_geo_gps_to_gps_epoch_us(0, 1000, 0) == 315964801000000ULL);
    check_true("gps 1,0", mcu_geo_gps_to_gps_epoch_us(1, 0, 500) == 316569600000001ULL);
    check_true("gps_to_utc 0 -> 0", mcu_geo_gps_to_utc_us(0, 0, 0, 18) == 0ULL);
    check_true("gps_to_utc valid",
               mcu_geo_gps_to_utc_us(2347, 259218000U, 0, 18) == 1735689600000000ULL);

    check_true("ubx_leap 18", mcu_geo_ubx_leap_to_dronecan(18, true) == 27U);
    check_true("ubx_leap invalid", mcu_geo_ubx_leap_to_dronecan(18, false) == 0U);
    check_true("ubx_leap neg", mcu_geo_ubx_leap_to_dronecan(-1, true) == 0U);

    /* @verifies REQ-TIME-LLR-005 [normal, robustness] (test_gnss_time) */
    /* 4. DroneCAN gnss_to_utc_us */
    uint64_t u = 0ULL;
    check_true("gnss_utc 0", !mcu_geo_gnss_to_utc_us(0ULL, MCU_GEO_GNSS_TIME_UTC, 27U, &u));
    check_true("gnss_utc UTC", mcu_geo_gnss_to_utc_us(1735689600000000ULL, MCU_GEO_GNSS_TIME_UTC, 0U, &u) &&
                                   u == 1735689600000000ULL);
    check_true("gnss_utc TAI ok",
               mcu_geo_gnss_to_utc_us(1735689637000000ULL, MCU_GEO_GNSS_TIME_TAI, 27U, &u) &&
                   u == 1735689600000000ULL);
    check_true("gnss_utc TAI leap0",
               !mcu_geo_gnss_to_utc_us(1735689637000000ULL, MCU_GEO_GNSS_TIME_TAI, 0U, &u));
    check_true("gnss_utc TAI underflow",
               !mcu_geo_gnss_to_utc_us(1000000ULL, MCU_GEO_GNSS_TIME_TAI, 27U, &u));
    check_true("gnss_utc GPS ok",
               mcu_geo_gnss_to_utc_us(1735689618000000ULL, MCU_GEO_GNSS_TIME_GPS, 27U, &u) &&
                   u == 1735689600000000ULL);
    check_true("gnss_utc GPS leap<9",
               !mcu_geo_gnss_to_utc_us(1735689618000000ULL, MCU_GEO_GNSS_TIME_GPS, 8U, &u));
    check_true("gnss_utc GPS underflow",
               !mcu_geo_gnss_to_utc_us(1000000ULL, MCU_GEO_GNSS_TIME_GPS, 27U, &u));
    check_true("gnss_utc NONE", !mcu_geo_gnss_to_utc_us(1735689600000000ULL, MCU_GEO_GNSS_TIME_NONE, 27U, &u));
    /* 0 us UTC means "no time" to the other functions, so it is no valid result here */
    u = 123ULL;
    check_true("gnss_utc TAI epoch", !mcu_geo_gnss_to_utc_us(37000000ULL, MCU_GEO_GNSS_TIME_TAI, 27U, &u));
    check_true("gnss_utc GPS epoch", !mcu_geo_gnss_to_utc_us(18000000ULL, MCU_GEO_GNSS_TIME_GPS, 27U, &u));
    check_true("gnss_utc output kept", u == 123ULL);
    check_true("gnss_utc TAI epoch + 1", mcu_geo_gnss_to_utc_us(37000001ULL, MCU_GEO_GNSS_TIME_TAI, 27U, &u) &&
                                             u == 1ULL);

    /* @verifies REQ-TIME-LLR-006 [normal, robustness] (test_gnss_time) */
    /* 5. WMM2025 decimal year */
    check_near("wmm_yr 0", mcu_geo_wmm2025_utc_us_to_decimal_year(0ULL), 2026.0f, 1e-6f);
    check_near("wmm_yr pre-2025", mcu_geo_wmm2025_utc_us_to_decimal_year(1700000000000000ULL), 2025.0f, 1e-6f);
    check_near("wmm_yr post-2030", mcu_geo_wmm2025_utc_us_to_decimal_year(1950000000000000ULL), 2030.0f, 1e-6f);
    check_near("wmm_yr mid-2025",
               mcu_geo_wmm2025_utc_us_to_decimal_year(1735689600000000ULL + 15768000000000ULL),
               2025.5f, 1e-4f);
    check_near("wmm_yr leap mid-2028",
               mcu_geo_wmm2025_utc_us_to_decimal_year(1830297600000000ULL + 15811200000000ULL),
               2028.5f, 1e-4f);
    check_near("wmm_yr mid-2029",
               mcu_geo_wmm2025_utc_us_to_decimal_year(1861920000000000ULL + 15768000000000ULL),
               2029.5f, 1e-4f);
    /* Within 0.6 h of the calendar (float32 steps are 1.07 h) and never backwards, every 9.7 h */
    static const uint64_t year_start_us[6] = {
        1735689600000000ULL, 1767225600000000ULL, 1798761600000000ULL,
        1830297600000000ULL, 1861920000000000ULL, 1893456000000000ULL,
    };
    float prev_yr = 2025.0f;
    bool steady = true;
    for (unsigned yr = 0U; yr < 5U; ++yr) {
        const float span_h = (yr == 3U) ? 8784.0f : 8760.0f;
        for (uint64_t t = year_start_us[yr]; t < year_start_us[yr + 1U]; t += 35000000000ULL) {
            const float got = mcu_geo_wmm2025_utc_us_to_decimal_year(t);
            const float into_h = (float)(uint32_t)((t - year_start_us[yr]) / 1000000ULL) / 3600.0f;
            check_near("wmm_yr calendar", ((got - 2025.0f) - (float)yr) * span_h, into_h, 0.6f);
            steady = steady && (got >= prev_yr);
            prev_yr = got;
        }
    }
    check_true("wmm_yr steady", steady);
}

#if !defined(MCU_GEO_QEMU_TEST) && !defined(SFWA_QA_TARGET_TEST)
static bool test_streq(const char *a, const char *b)
{
    while (*a != '\0' && *a == *b) {
        ++a;
        ++b;
    }
    return *a == *b;
}

typedef struct {
    const char *name;
    void (*fn)(void);
} test_case_entry_t;

int main(int argc, char **argv)
{
    static const test_case_entry_t k_cases[] = {
        {"test_mag_elements_octants", test_mag_elements_octants},
        {"test_mag_validity", test_mag_validity},
        {"test_wmm2025_vectors", test_wmm2025_vectors},
        {"test_wmm2025_sweet_accuracy", test_wmm2025_sweet_accuracy},
        {"test_egm2008_edge_cases", test_egm2008_edge_cases},
        {"test_wgs84", test_wgs84},
        {"test_isa", test_isa},
        {"test_gnss_time", test_gnss_time},
        {"test_sparse_entry", test_sparse_entry},
        {"test_terrain", test_terrain},
        {"test_terrain_validation_mcdc", test_terrain_validation_mcdc},
        {"test_terrain_coords_and_predictors", test_terrain_coords_and_predictors},
        {"test_terrain_bitstream_and_hdrs", test_terrain_bitstream_and_hdrs},
        {"test_terrain_modes_and_base", test_terrain_modes_and_base},
        {"test_terrain_api_and_faults", test_terrain_api_and_faults},
    };
    const size_t n_cases = sizeof(k_cases) / sizeof(k_cases[0]);

    if (argc > 1) {
        for (int a = 1; a < argc; ++a) {
            bool found = false;
            for (size_t i = 0U; i < n_cases; ++i) {
                if (test_streq(argv[a], k_cases[i].name)) {
                    k_cases[i].fn();
                    found = true;
                    break;
                }
            }
            if (!found) {
                fprintf(stderr, "Unknown test case: %s\n", argv[a]);
                return 2;
            }
        }
    } else {
        for (size_t i = 0U; i < n_cases; ++i) {
            k_cases[i].fn();
        }
    }

    if (failures != 0) {
        fprintf(stderr, "%d test failure(s)\n", failures);
        return 1;
    }
    printf("All mcu-geo C tests passed.\n");
    return 0;
}
#else
int main(void)
{
    test_mag_elements_octants();
    test_mag_validity();
    test_wmm2025_vectors();
    test_wmm2025_sweet_accuracy();
    test_egm2008_edge_cases();
    test_wgs84();
    test_isa();
    test_gnss_time();
    test_sparse_entry();
    test_terrain();
    test_terrain_validation_mcdc();
    test_terrain_coords_and_predictors();
    test_terrain_bitstream_and_hdrs();
    test_terrain_modes_and_base();
    test_terrain_api_and_faults();
    if (failures != 0) {
#ifdef MCU_GEO_QEMU_TEST
        qemu_print("MCU_GEO_QEMU_FAIL count=");
        qemu_print_u64((uint64_t)failures);
        qemu_print("\n");
#else
        fprintf(stderr, "%d test failure(s)\n", failures);
#endif
        return 1;
    }
#ifdef MCU_GEO_QEMU_TEST
    qemu_print("MCU_GEO_QEMU_PASS\n");
#else
    printf("All mcu-geo C tests passed.\n");
#endif
    return 0;
}
#endif
