/*
 * EGM2008 ultra-tiny evaluator: 15 deg x 15 deg uint8 bilinear grid (~0.7 KiB total).
 * Zero trigonometry, zero square root, zero libm calls.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_tiny_data.h"

/* @implements REQ-EGM-LLR-001 */
float mcu_geo_egm2008_tiny(float lat_deg, float lon_deg)
{
    float lon = mcu_geo_wrap_lon_360(lon_deg);

    /* Rows run from the north pole (0) to the south pole (row_max).  180 * (row_max / 180) rounds
     * above row_max, so clamp the row position instead of the latitude: both poles are exact. */
    unsigned row_max = EGM2008_TINY_ROWS - 1U;
    float down = (90.0f - lat_deg) * ((float)row_max / 180.0f);
    if (down < 0.0f) {
        down = 0.0f;
    }
    if (down > (float)row_max) {
        down = (float)row_max;
    }
    float across = lon * ((float)EGM2008_TINY_COLS / 360.0f);

    /* The last cell also takes the south pole and NaN, which v carries into the result. */
    float row = (float)row_max - 1.0f;
    if (down < row) {
        row = down;
    }
    unsigned r = (unsigned)row;
    float v = down - (float)r;

    unsigned c = (unsigned)across;
    float u = across - (float)c;
    if (c >= EGM2008_TINY_COLS) {
        c = 0U;
        u = 0.0f;
    }
    unsigned cn = ((c + 1U) == EGM2008_TINY_COLS) ? 0U : (c + 1U);

    const uint8_t *p0 = &egm2008_tiny_grid[r * EGM2008_TINY_COLS];
    const uint8_t *p1 = &p0[EGM2008_TINY_COLS];
    int32_t d_north = (int32_t)p0[cn] - (int32_t)p0[c];
    int32_t d_south = (int32_t)p1[cn] - (int32_t)p1[c];
    float north = (float)p0[c] + (u * (float)d_north);
    float south = (float)p1[c] + (u * (float)d_south);
    return EGM2008_TINY_OFFSET + (EGM2008_TINY_SCALE * (north + (v * (south - north))));
}
