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

static void test_terrain(void)
{
    /* Tile 1: 24x24, B=8, s=2, [34..35N, -120..-119E], q=2 m ceil, HAS_BMAX=1 (3 const, 3 sparse, 3 rice). */
    static const uint32_t tile1_words[74] = {
        0x3154474dU, 0x1443fd00U, 0xb8797400U, 0x00989680U, 0x00180018U, 0x76770208U, 0x02dcffeeU, 0x000007d0U,
        0x0000003bU, 0x00000000U, 0x000000adU, 0x0000028bU, 0x000004b4U, 0x0000050eU, 0x0000056cU, 0x80000042U,
        0x3a507e1aU, 0x046c051fU, 0x89b03936U, 0xca609302U, 0x7dff34c1U, 0x244e5c07U, 0xa52364ecU, 0x8b13b88dU,
        0x25cf65edU, 0x489d348fU, 0xc9cf7510U, 0x8180160fU, 0x649e0d10U, 0x18d44806U, 0x348f544fU, 0x277909e7U,
        0xb326d663U, 0x28d499faU, 0x695a84ceU, 0xbf4cfecbU, 0x34add8e4U, 0x22306020U, 0x8c8b8ec9U, 0x60a261b0U,
        0x52662838U, 0x1c951d80U, 0xc9acc891U, 0xf138b08fU, 0xb8e0a021U, 0x1e6b794fU, 0x720b46d6U, 0x10801d5cU,
        0xb87b6724U, 0xa4d6c909U, 0x0835241cU, 0x53d31ac9U, 0xcc80000cU, 0x4a850430U, 0x9b321a73U, 0x00118ce1U,
        0x06078000U, 0x9e85d024U, 0xdc583f43U, 0xdb6d9691U, 0xe35b880dU, 0x081350a2U, 0x5402a4ecU, 0xc734ce3dU,
        0x208c184dU, 0x03f2501cU, 0x865288c5U, 0xd19a9645U, 0x0015493aU, 0x4a0a1687U, 0x76c279a4U, 0x86e98cf8U,
        0x00001044U, 0x00000000U,
    };
    /* Tile 2: 16x16, B=8, s=1, [-10..-9S, +179.5..-179.5W] (antimeridian), q=2 m, HAS_BMAX=0. */
    static const uint32_t tile2_words[28] = {
        0x3154474dU, 0xfa0a1f00U, 0x6afd86c0U, 0x00989680U, 0x00100010U, 0x20660108U, 0x00c8fff6U, 0x000007d0U,
        0x0000000fU, 0x00000000U, 0x0000000eU, 0x00000166U, 0x000001a8U, 0x47e44026U, 0x4a52949cU, 0xa5290d29U,
        0x29ca5294U, 0x1a5294a5U, 0xa5294a52U, 0x294a5394U, 0x94a434a5U, 0xa7294a52U, 0x694a5294U, 0x94a52948U,
        0x0e0d0992U, 0x0e5504a8U, 0x00083faaU, 0x00000000U,
    };

    mcu_geo_terrain_t t1;
    check_true("terrain open tile1", mcu_geo_terrain_open(tile1_words, sizeof(tile1_words), &t1));
    check_true("terrain tile1 dims", t1.rows == 24U && t1.cols == 24U && t1.block_size == 8U);
    check_near("terrain tile1 q_step", t1.q_step_m, 2.0f, 1e-6f);
    check_true("terrain tile1 minmax", t1.tile_min_q == -18 && t1.tile_max_q == 732);

    /* Exact cell center queries covering CONST, SPARSE, RICE, skipped and checkpoint blocks */
    static const struct {
        unsigned r, c;
        float exp_m;
    } pts1[] = {
        { 0U,  0U,  -34.0f},
        { 4U, 12U,  120.0f},
        { 6U, 14U,   48.0f},
        { 0U, 23U,  378.0f},
        { 7U, 23U,  660.0f},
        {12U,  4U, 1420.0f},
        {10U, 10U,  500.0f},
        {14U, 22U,   90.0f},
        {23U, 23U,  356.0f},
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
    check_near("terrain south-east val", h, 356.0f, 1e-4f);
    check_true("terrain float wrapper +360",
               mcu_geo_terrain_hae_m(&t1, 34.4791667f, 240.1875f, &h)); /* cell (12, 4) */
    check_near("terrain float wrapper val", h, 1420.0f, 1e-4f);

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
    check_near("terrain bmax(0,2) val", bm, 700.0f, 1e-4f);
    check_true("terrain bmax(1,0)", mcu_geo_terrain_block_max_e7_m(&t1, 345000000, -1199000000, &bm));
    check_near("terrain bmax(1,0) val", bm, 1464.0f, 1e-4f);
    check_true("terrain box top-left 2 blks",
               mcu_geo_terrain_box_max_e7_m(&t1, 348000000, 349500000, -1199500000, -1195000000, &bm));
    check_near("terrain box top-left val", bm, 120.0f, 1e-4f);
    check_true("terrain box clipped west",
               mcu_geo_terrain_box_max_e7_m(&t1, 344000000, 346000000, -1205000000, -1198000000, &bm));
    check_near("terrain box clipped val", bm, 1464.0f, 1e-4f);
    check_true("terrain box full-tile fast path",
               mcu_geo_terrain_box_max_e7_m(&t1, 330000000, 360000000, -1210000000, -1180000000, &bm));
    check_near("terrain box full-tile val", bm, 1464.0f, 1e-4f);
    check_true("terrain box disjoint",
               !mcu_geo_terrain_box_max_e7_m(&t1, 340000000, 350000000, -1220000000, -1210000000, &bm));
    check_true("terrain box swapped lat",
               !mcu_geo_terrain_box_max_e7_m(&t1, 348000000, 342000000, -1198000000, -1192000000, &bm));
    check_true("terrain box swapped lon",
               !mcu_geo_terrain_box_max_e7_m(&t1, 342000000, 348000000, -1192000000, -1198000000, &bm));

    /* Full decode_block consistency against point queries for every block in tile 1 */
    int16_t blk[64];
    for (unsigned tr = 0U; tr < 3U; ++tr) {
        for (unsigned tc = 0U; tc < 3U; ++tc) {
            check_true("terrain decode_block", mcu_geo_terrain_decode_block(&t1, tr, tc, blk));
            unsigned r = tr * 8U + 5U;
            unsigned c = tc * 8U + 3U;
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
    check_near("terrain nobmax block_max(0,1) val", bm, 276.0f, 1e-4f);
    check_true("terrain antimeridian box_max",
               mcu_geo_terrain_box_max_e7_m(&t2, -99000000, -91000000, 1796000000, -1799000000, &bm));
    check_near("terrain antimeridian box_max val", bm, 400.0f, 1e-4f);

    /* Malformed / unaligned / truncated / corrupted buffer guards */
    mcu_geo_terrain_t bad_t;
    check_true("terrain open NULL", !mcu_geo_terrain_open(NULL, sizeof(tile1_words), &bad_t));
    check_true("terrain open unaligned",
               !mcu_geo_terrain_open((const uint8_t *)tile1_words + 1, sizeof(tile1_words) - 1U, &bad_t));
    check_true("terrain open truncated",
               !mcu_geo_terrain_open(tile1_words, sizeof(tile1_words) - 4U, &bad_t));

    uint32_t mut[28];
    volatile uint32_t *vmut = mut;
    for (size_t i = 0; i < 28; ++i) {
        vmut[i] = tile2_words[i];
    }
    mut[0] ^= 1U; /* bad magic */
    check_true("terrain bad magic", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[0] = tile2_words[0];
    mut[5] |= 0x80000000U; /* reserved flag bit */
    check_true("terrain reserved flag", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[5] = tile2_words[5];
    mut[27] = 1U; /* missing trailing zero guard word */
    check_true("terrain missing guard word", !mcu_geo_terrain_open(mut, sizeof(mut), &bad_t));
    mut[27] = 0U;

    /* Corrupt bitstream payload with all-1s (except guard word) -> must fail safely without OOB/loop */
    for (size_t i = 13; i < 27; ++i) {
        vmut[i] = 0xffffffffU;
    }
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
