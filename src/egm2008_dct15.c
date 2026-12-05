/*
 * EGM2008 random-access 15x15 2D-DCT evaluator on a 30' grid (q=4.0 m, bilinear).
 * ~15 KiB flash, ~250 B stack RAM, ~0.53 m RMS vs. 1' EGM2008.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_dct15_data.h"

#define DCT_FUNC_NAME       mcu_geo_egm2008_dct15
#define DCT_FILL_COS        egm2008_dct15_fill_cos
#define DCT_FILL_COS_BLEND  egm2008_dct15_fill_cos_blend
#define DCT_EVAL_TILE       egm2008_dct15_eval_tile
#define DCT_SAMPLE_RC       egm2008_dct15_sample_rc
#define DCT_B               EGM2008_DCT15_B
#define DCT_LAT_STEPS       EGM2008_DCT15_LAT_STEPS
#define DCT_GRID_COLS       EGM2008_DCT15_GRID_COLS
#define DCT_SUB_STRIDE      EGM2008_DCT15_SUB_STRIDE
#define DCT_SUB_COUNT       EGM2008_DCT15_SUB_COUNT
#define DCT_K_DC            EGM2008_DCT15_K_DC
#define DCT_LNZ_BITS        EGM2008_DCT15_LNZ_BITS
#define DCT_HAS_SPOLE_CONST 1
#define DCT_SPOLE_M         EGM2008_DCT15_SPOLE_M
#define DCT_SCALE_FINAL     EGM2008_DCT15_SCALE_FINAL
#define DCT_BITS            egm2008_dct15_bits
#define DCT_ROW_OFF         egm2008_dct15_row_off
#define DCT_SUB_OFF         egm2008_dct15_sub_off

#include "egm2008_dct_impl.h"
