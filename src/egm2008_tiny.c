/*
 * EGM2008 ultra-tiny evaluator: 15 deg x 15 deg uint8 bilinear grid (~650 B total).
 * Zero trigonometry, zero square root, zero libm calls.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_tiny_data.h"

/* @implements REQ-EGM-LLR-001 */
float mcu_geo_egm2008_tiny(float lat_deg, float lon_deg)
{
    lat_deg = mcu_geo_clamp_lat(lat_deg, 90.0f);
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);

    float down = (90.0f - lat_deg) * ((float)(EGM2008_TINY_ROWS - 1U) / 180.0f);
    float across = lon_deg * ((float)EGM2008_TINY_COLS / 360.0f);

    unsigned r = (unsigned)down;
    float v = down - (float)r;
    if (r >= EGM2008_TINY_ROWS - 1U) {
        r = EGM2008_TINY_ROWS - 2U;
        v = 1.0f;
    }

    unsigned c = (unsigned)across;
    float u = across - (float)c;
    if (c >= EGM2008_TINY_COLS) {
        c = 0U;
        u = 0.0f;
    }
    unsigned cn = (c + 1U == EGM2008_TINY_COLS) ? 0U : c + 1U;

    const uint8_t *p0 = egm2008_tiny_grid + r * EGM2008_TINY_COLS;
    const uint8_t *p1 = p0 + EGM2008_TINY_COLS;
    float north = (float)p0[c] + u * (float)((int)p0[cn] - (int)p0[c]);
    float south = (float)p1[c] + u * (float)((int)p1[cn] - (int)p1[c]);
    return EGM2008_TINY_OFFSET + EGM2008_TINY_SCALE * (north + v * (south - north));
}
