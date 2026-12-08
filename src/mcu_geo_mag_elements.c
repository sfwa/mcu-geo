/*
 * Derived geomagnetic elements (H, F, D, I) and WMM2025 validity/blackout helpers.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

/* @implements REQ-WMM-LLR-007 */
void mcu_geo_mag_elements(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out)
{
    float x = field->north_nt;
    float y = field->east_nt;
    float z = field->down_nt;
    float h = mcu_geo_sqrtf((x * x) + (y * y));
    out->horizontal_nt = h;
    out->total_nt = mcu_geo_sqrtf((h * h) + (z * z));
    out->declination_deg = mcu_geo_atan2_deg(y, x);
    out->inclination_deg = mcu_geo_atan2_deg(z, h);
}

/* @implements REQ-WMM-LLR-008 */
bool mcu_geo_mag_elements_valid(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out)
{
    bool ok;
    if ((!mcu_geo_isfinite(field->north_nt)) || (!mcu_geo_isfinite(field->east_nt)) ||
        (!mcu_geo_isfinite(field->down_nt))) {
        out->horizontal_nt = 0.0f;
        out->total_nt = 0.0f;
        out->declination_deg = 0.0f;
        out->inclination_deg = 0.0f;
        ok = false;
    } else {
        mcu_geo_mag_elements(field, out);
        if ((!mcu_geo_isfinite(out->horizontal_nt)) || (!mcu_geo_isfinite(out->total_nt))) {
            out->horizontal_nt = 0.0f;
            out->total_nt = 0.0f;
            out->declination_deg = 0.0f;
            out->inclination_deg = 0.0f;
            ok = false;
        } else {
            ok = out->horizontal_nt >= MCU_GEO_WMM2025_BLACKOUT_H_NT;
        }
    }
    return ok;
}

/* @implements REQ-WMM-LLR-009 */
bool mcu_geo_wmm2025_params_valid(float lat_deg, float lon_deg, float alt_m, float year)
{
    bool ok;
    if ((!mcu_geo_isfinite(lat_deg)) || (!mcu_geo_isfinite(lon_deg)) ||
        (!mcu_geo_isfinite(alt_m)) || (!mcu_geo_isfinite(year))) {
        ok = false;
    } else if ((lat_deg < -90.0f) || (lat_deg > 90.0f)) {
        ok = false;
    } else if ((alt_m < MCU_GEO_WMM2025_MIN_ALT_M) || (alt_m > MCU_GEO_WMM2025_MAX_ALT_M)) {
        ok = false;
    } else {
        ok = (year >= MCU_GEO_WMM2025_MIN_YEAR) && (year <= MCU_GEO_WMM2025_MAX_YEAR);
    }
    return ok;
}
