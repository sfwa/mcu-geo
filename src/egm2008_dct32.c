/*
 * EGM2008 random-access 32x32 2D-DCT evaluator on a 5' grid (q=1.5 m, bilinear).
 * ~170 KiB flash, ~350 B stack RAM, ~0.11 m RMS vs. 1' EGM2008.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_dct32_data.h"

#define DCT_FUNC_NAME      mcu_geo_egm2008_dct32
#define DCT_FILL_COS       egm2008_dct32_fill_cos
#define DCT_FILL_COS_BLEND egm2008_dct32_fill_cos_blend
#define DCT_EVAL_TILE      egm2008_dct32_eval_tile
#define DCT_B              EGM2008_DCT32_B
#define DCT_LAT_STEPS      EGM2008_DCT32_LAT_STEPS
#define DCT_GRID_COLS      EGM2008_DCT32_GRID_COLS
#define DCT_SUB_STRIDE     EGM2008_DCT32_SUB_STRIDE
#define DCT_SUB_COUNT      EGM2008_DCT32_SUB_COUNT
#define DCT_K_DC           EGM2008_DCT32_K_DC
#define DCT_LNZ_BITS       EGM2008_DCT32_LNZ_BITS
#define DCT_NPOLE_M        EGM2008_DCT32_NPOLE_M
#define DCT_SPOLE_M        EGM2008_DCT32_SPOLE_M
#define DCT_SCALE_FINAL    EGM2008_DCT32_SCALE_FINAL
#define DCT_BITS           egm2008_dct32_bits
#define DCT_ROW_OFF        egm2008_dct32_row_off
#define DCT_SUB_OFF        egm2008_dct32_sub_off

#include "egm2008_dct_impl.h"
