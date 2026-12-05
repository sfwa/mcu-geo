/*
 * EGM2008 ultra-tiny evaluator: 15 deg x 15 deg uint8 bilinear grid (~580 B total).
 * Zero trigonometry, zero square root, zero libm calls.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_tiny_data.h"

float mcu_geo_egm2008_tiny(float lat_deg, float lon_deg)
{
    lat_deg = mcu_geo_clamp_lat(lat_deg, 90.0f);
    lon_deg = mcu_geo_wrap_lon_360(lon_deg);

    float down = (90.0f - lat_deg) * ((float)(EGM2008_TINY_ROWS - 1U) / 180.0f);
    float across = lon_deg * ((float)EGM2008_TINY_COLS / 360.0f);

    unsigned r = (unsigned)down;
    if (r > EGM2008_TINY_ROWS - 2U) {
        r = EGM2008_TINY_ROWS - 2U;
    }
    unsigned c = (unsigned)across;
    if (c >= EGM2008_TINY_COLS) {
        c = 0U;
    }
    unsigned cn = (c + 1U == EGM2008_TINY_COLS) ? 0U : c + 1U;

    float v = down - (float)r;
    float u = across - (float)c;

    const uint8_t *p0 = egm2008_tiny_grid + r * EGM2008_TINY_COLS;
    const uint8_t *p1 = p0 + EGM2008_TINY_COLS;
    float north = (float)p0[c] + u * (float)((int)p0[cn] - (int)p0[c]);
    float south = (float)p1[c] + u * (float)((int)p1[cn] - (int)p1[c]);
    return EGM2008_TINY_OFFSET + EGM2008_TINY_SCALE * (north + v * (south - north));
}
