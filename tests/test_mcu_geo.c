/*
 * Unit and edge-case tests for sfwa/mcu-geo.  MIT licence.
 *
 * Builds both on host (zero libm required when MCU_GEO_NO_LIBM=1) and bare-metal
 * Cortex-M under QEMU (-DMCU_GEO_QEMU_TEST, linked with tools/qemu/startup.c).
 */
#include "mcu_geo.h"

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
    check_near("Melb sweet X", ms.north_nt, 21256.86f, 250.0f);
    check_near("Melb sweet Y", ms.east_nt, 4483.41f, 250.0f);
    check_near("Melb sweet Z", ms.down_nt, -55868.61f, 250.0f);

    mcu_geo_wmm2025_coarse(-37.8f, 144.9f, 50.0f, 2026.5f, &mc);
    check_near("Melb coarse X", mc.north_nt, 21256.86f, 2500.0f);
    check_near("Melb coarse Y", mc.east_nt, 4483.41f, 2500.0f);
    check_near("Melb coarse Z", mc.down_nt, -55868.61f, 2500.0f);

    /* Near-pole bounds for sweet and coarse */
    mcu_geo_wmm2025_sweet(-89.98f, 0.0f, 0.0f, 2025.0f, &ms);
    check_near("S pole 89.98S sweet X", ms.north_nt, 14344.0368f, 250.0f);
    check_near("S pole 89.98S sweet Z", ms.down_nt, -51697.7686f, 250.0f);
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
}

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

int main(void)
{
    test_mag_elements_octants();
    test_wmm2025_vectors();
    test_egm2008_edge_cases();
    test_terrain();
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
