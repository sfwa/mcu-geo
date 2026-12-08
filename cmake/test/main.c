#include <math.h>
#include <stdio.h>
#include <string.h>

#include "mcu_geo.h"

int main(void) {
    if (MCU_GEO_VERSION < 10000 || MCU_GEO_VERSION_STRING[0] == '\0') {
        fprintf(stderr, "unexpected version: %d (%s)\n", MCU_GEO_VERSION, MCU_GEO_VERSION_STRING);
        return 1;
    }

    mcu_geo_mag_t b;
    mcu_geo_mag_elements_t el;
    mcu_geo_wmm2025_lossless(-37.8f, 144.9f, 50.0f, 2026.5f, &b);
    mcu_geo_mag_elements(&b, &el);
    float n = mcu_geo_egm2008_dct15(-37.8f, 144.9f);

    if (!isfinite(el.total_nt) || el.total_nt < 10000.0f || !isfinite(n)) {
        fprintf(stderr, "unexpected evaluation: F=%f N=%f\n", (double)el.total_nt, (double)n);
        return 1;
    }
    return 0;
}
