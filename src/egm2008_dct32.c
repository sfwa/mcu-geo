/*
 * EGM2008 random-access 32x32 2D-DCT evaluator on a 5' grid (q=1.45 m, bilinear).
 * ~162 KiB flash, ~392 B stack RAM, ~0.11 m RMS vs. 1' EGM2008.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_dct32_data.h"

#define DCT_EVAL_IMPL      egm2008_dct32_eval_impl
#define DCT_UPPER_TRI_ONLY 1
#define DCT_FILL_COS       egm2008_dct32_fill_cos
#define DCT_FILL_COS_BLEND egm2008_dct32_fill_cos_blend
#define DCT_EVAL_TILE      egm2008_dct32_eval_tile
#define DCT_COS1           egm2008_dct32_cos1
#define DCT_B              EGM2008_DCT32_B
#define DCT_LAT_STEPS      EGM2008_DCT32_LAT_STEPS
#define DCT_GRID_COLS      EGM2008_DCT32_GRID_COLS
#define DCT_SUB_STRIDE     EGM2008_DCT32_SUB_STRIDE
#define DCT_SUB_COUNT      EGM2008_DCT32_SUB_COUNT
#define DCT_K_DC           EGM2008_DCT32_K_DC
#define DCT_K_AC           EGM2008_DCT32_K_AC
#ifdef EGM2008_DCT32_FORMAT
#define DCT_FORMAT         EGM2008_DCT32_FORMAT
#endif
#ifdef EGM2008_DCT32_MAX_ENTRY_BITS
#define DCT_MAX_ENTRY_BITS EGM2008_DCT32_MAX_ENTRY_BITS
#endif
#define DCT_NPOLE_M        EGM2008_DCT32_NPOLE_M
#define DCT_SPOLE_M        EGM2008_DCT32_SPOLE_M
#define DCT_SCALE_FINAL    EGM2008_DCT32_SCALE_FINAL
#define DCT_BITS           egm2008_dct32_bits
#define DCT_ROW_OFF        egm2008_dct32_row_off
#define DCT_SUB_OFF        egm2008_dct32_sub_off
/* Precomputed cos((idx + 0.5) * pi / 32) starting cosines for Chebyshev basis recurrence. */
#define DCT_COS1_INIT                                                                             \
    {                                                                                             \
        +9.987954497e-01f, +9.891765118e-01f, +9.700312614e-01f, +9.415440559e-01f,               \
        +9.039893150e-01f, +8.577286005e-01f, +8.032075167e-01f, +7.409511209e-01f,               \
        +6.715589762e-01f, +5.956993103e-01f, +5.141027570e-01f, +4.275550842e-01f,               \
        +3.368898630e-01f, +2.429801822e-01f, +1.467304677e-01f, +4.906767607e-02f,               \
        -4.906767607e-02f, -1.467304677e-01f, -2.429801822e-01f, -3.368898630e-01f,               \
        -4.275550842e-01f, -5.141027570e-01f, -5.956993103e-01f, -6.715589762e-01f,               \
        -7.409511209e-01f, -8.032075167e-01f, -8.577286005e-01f, -9.039893150e-01f,               \
        -9.415440559e-01f, -9.700312614e-01f, -9.891765118e-01f, -9.987954497e-01f,               \
    }

#include "egm2008_dct_impl.h"

/* @implements REQ-EGM-LLR-007 */
float mcu_geo_egm2008_dct32(float lat_deg, float lon_deg)
{
    return egm2008_dct32_eval_impl(lat_deg, lon_deg);
}
