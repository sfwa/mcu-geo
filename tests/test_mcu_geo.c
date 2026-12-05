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

int main(void)
{
    test_mag_elements_octants();
    test_wmm2025_vectors();
    test_egm2008_edge_cases();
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
