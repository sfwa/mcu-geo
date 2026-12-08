/*
 * EGM2008 random-access 15x15 2D-DCT evaluator on a 30' grid (q=4.0 m, bilinear).
 * ~15 KiB flash, ~210 B stack RAM, ~0.53 m RMS vs. 1' EGM2008.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_dct15_data.h"

#define DCT_EVAL_IMPL      egm2008_dct15_eval_impl
#define DCT_UPPER_TRI_ONLY 0
#define DCT_FILL_COS       egm2008_dct15_fill_cos
#define DCT_FILL_COS_BLEND egm2008_dct15_fill_cos_blend
#define DCT_EVAL_TILE      egm2008_dct15_eval_tile
#define DCT_COS1           egm2008_dct15_cos1
#define DCT_B              EGM2008_DCT15_B
#define DCT_LAT_STEPS      EGM2008_DCT15_LAT_STEPS
#define DCT_GRID_COLS      EGM2008_DCT15_GRID_COLS
#define DCT_SUB_STRIDE     EGM2008_DCT15_SUB_STRIDE
#define DCT_SUB_COUNT      EGM2008_DCT15_SUB_COUNT
#define DCT_K_DC           EGM2008_DCT15_K_DC
#define DCT_K_AC           EGM2008_DCT15_K_AC
#ifdef EGM2008_DCT15_FORMAT
#define DCT_FORMAT         EGM2008_DCT15_FORMAT
#endif
#ifdef EGM2008_DCT15_MAX_ENTRY_BITS
#define DCT_MAX_ENTRY_BITS EGM2008_DCT15_MAX_ENTRY_BITS
#endif
#define DCT_NPOLE_M        EGM2008_DCT15_NPOLE_M
#define DCT_SPOLE_M        EGM2008_DCT15_SPOLE_M
#define DCT_SCALE_FINAL    EGM2008_DCT15_SCALE_FINAL
#define DCT_BITS           egm2008_dct15_bits
#define DCT_ROW_OFF        egm2008_dct15_row_off
#define DCT_SUB_OFF        egm2008_dct15_sub_off
/* Precomputed cos((idx + 0.5) * pi / 15) starting cosines for Chebyshev basis recurrence. */
#define DCT_COS1_INIT                                                                             \
    {                                                                                             \
        +9.945219159e-01f, +9.510565400e-01f, +8.660253882e-01f, +7.431448102e-01f,               \
        +5.877852440e-01f, +4.067366421e-01f, +2.079116851e-01f, +0.000000000e+00f,               \
        -2.079116851e-01f, -4.067366421e-01f, -5.877852440e-01f, -7.431448102e-01f,               \
        -8.660253882e-01f, -9.510565400e-01f, -9.945219159e-01f,                                  \
    }

#include "egm2008_dct_impl.h"

/* @implements REQ-EGM-LLR-006 */
float mcu_geo_egm2008_dct15(float lat_deg, float lon_deg)
{
    return egm2008_dct15_eval_impl(lat_deg, lon_deg);
}
