/*
 * Derived geomagnetic elements (H, F, D, I) from a NED magnetic field vector.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

void mcu_geo_mag_elements(const mcu_geo_mag_t *field, mcu_geo_mag_elements_t *out)
{
    float x = field->north_nt;
    float y = field->east_nt;
    float z = field->down_nt;
    float h = mcu_geo_sqrtf(x * x + y * y);
    out->horizontal_nt = h;
    out->total_nt = mcu_geo_sqrtf(h * h + z * z);
    out->declination_deg = mcu_geo_atan2_deg(y, x);
    out->inclination_deg = mcu_geo_atan2_deg(z, h);
}
