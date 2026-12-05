/*
 * Unit and edge-case tests for sfwa/mcu-geo.  MIT licence.
 *
 * Builds both on host (standard libc) and bare-metal Cortex-M under QEMU
 * (-DMCU_GEO_QEMU_TEST, linked with tools/qemu/startup.c).
 */
#include "mcu_geo.h"

#ifdef MCU_GEO_QEMU_TEST
void qemu_print(const char *s);
void qemu_print_u64(uint64_t v);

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
#else
#include <math.h>
#include <stdio.h>
#define test_isfinite(x) isfinite(x)
#define test_fabsf(x)    fabsf(x)
#endif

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
    check_near("NOAA lossless D", el.declination_deg, 1.28f, 0.03f);
    check_near("NOAA lossless I", el.inclination_deg, 83.21f, 0.03f);

    /* Melbourne (-37.8, 144.9, 50 m, 2026.5) reference from pygeomag 1.1.0 */
    mcu_geo_wmm2025_lossless(-37.8f, 144.9f, 50.0f, 2026.5f, &m);
    mcu_geo_mag_elements(&m, &el);
    check_near("Melb lossless X", m.north_nt, 21256.86f, 0.2f);
    check_near("Melb lossless Y", m.east_nt, 4483.41f, 0.2f);
    check_near("Melb lossless Z", m.down_nt, -55868.61f, 0.2f);
    check_near("Melb lossless I", el.inclination_deg, -68.7514f, 0.03f);

    /* High altitude (500 km): (80.0, -72.5, 500000 m, 2027-07-04) */
    mcu_geo_wmm2025_lossless(80.0f, -72.5f, 500000.0f, 2027.50411f, &m);
    mcu_geo_mag_elements(&m, &el);
    check_near("500km lossless D", el.declination_deg, -31.7721f, 0.03f);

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

    /* Longitude wrap invariance */
    mcu_geo_mag_t m_pos, m_neg, m_wrap;
    mcu_geo_wmm2025_lossless(35.68f, 139.69f, 40.0f, 2028.0f, &m_pos);
    mcu_geo_wmm2025_lossless(35.68f, 139.69f - 360.0f, 40.0f, 2028.0f, &m_neg);
    mcu_geo_wmm2025_lossless(35.68f, 139.69f + 720.0f, 40.0f, 2028.0f, &m_wrap);
    check_near("WMM wrap -360 X", m_neg.north_nt, m_pos.north_nt, 0.05f);
    check_near("WMM wrap +720 Y", m_wrap.east_nt, m_pos.east_nt, 0.05f);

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
    /* Known EGM2008 pole values from egm2008-1.pgm: N pole ~+14.898 m, S pole ~-30.150 m */
    const float lons[] = {0.0f, 77.7f, 180.0f, -123.0f, 359.99f, -1e-6f, 720.0f};
    for (size_t i = 0; i < sizeof(lons) / sizeof(lons[0]); ++i) {
        check_near("dct32 N pole", mcu_geo_egm2008_dct32(90.0f, lons[i]), 14.898f, 0.5f);
        check_near("dct32 S pole", mcu_geo_egm2008_dct32(-90.0f, lons[i]), -30.150f, 0.5f);
        check_near("dct15 N pole", mcu_geo_egm2008_dct15(90.0f, lons[i]), 14.898f, 1.0f);
        check_near("dct15 S pole", mcu_geo_egm2008_dct15(-90.0f, lons[i]), -30.150f, 0.01f);
        check_near("sh N pole", mcu_geo_egm2008_sh(90.0f, lons[i]), 14.898f, 3.0f);
        check_near("sh S pole", mcu_geo_egm2008_sh(-90.0f, lons[i]), -30.150f, 3.0f);
        check_near("tiny N pole", mcu_geo_egm2008_tiny(90.0f, lons[i]), 14.898f, 1.0f);
        check_near("tiny S pole", mcu_geo_egm2008_tiny(-90.0f, lons[i]), -30.150f, 1.0f);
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

    /* DCT interior fast-path vs. tile-boundary continuity check */
    check_near("dct15 tile seam lat",
               mcu_geo_egm2008_dct15(90.0f - 7.499f, 15.1f),
               mcu_geo_egm2008_dct15(90.0f - 7.501f, 15.1f), 0.05f);
    check_near("dct15 tile seam lon",
               mcu_geo_egm2008_dct15(10.1f, 7.499f),
               mcu_geo_egm2008_dct15(10.1f, 7.501f), 0.05f);

    float b32 = 32.0f / 12.0f;
    check_near("dct32 tile seam lat",
               mcu_geo_egm2008_dct32(90.0f - b32 + 0.001f, 10.1f),
               mcu_geo_egm2008_dct32(90.0f - b32 - 0.001f, 10.1f), 0.05f);
    check_near("dct32 tile seam lon",
               mcu_geo_egm2008_dct32(10.1f, b32 - 0.001f),
               mcu_geo_egm2008_dct32(10.1f, b32 + 0.001f), 0.05f);

    /* Indian Ocean low (~-106 m) and Iceland high (~+68 m) sanity checks */
    check_near("India low dct32", mcu_geo_egm2008_dct32(4.7f, 78.8f), -106.5f, 2.0f);
    check_near("Iceland high dct32", mcu_geo_egm2008_dct32(64.5f, -18.0f), 68.5f, 3.0f);
    check_near("India low dct15", mcu_geo_egm2008_dct15(4.7f, 78.8f), -106.5f, 3.0f);
    check_near("India low sh", mcu_geo_egm2008_sh(4.7f, 78.8f), -106.5f, 5.0f);
    check_near("India low tiny", mcu_geo_egm2008_tiny(4.7f, 78.8f), -106.5f, 25.0f);
}

int main(void)
{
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
