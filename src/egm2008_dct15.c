/*
 * EGM2008 random-access 15x15 2D-DCT evaluator on a 30' grid (tile interiors at the exact query
 * position, linear across tile seams).  ~13.3 KiB flash, 216 B stack.  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/egm2008_dct15_data.h"

#define DCT_EVAL_IMPL      egm2008_dct15_eval_impl
#define DCT_FILL_COS       egm2008_dct15_fill_cos
#define DCT_EVAL_TILE      egm2008_dct15_eval_tile
#define DCT_B              EGM2008_DCT15_B
#define DCT_N_BASIS        EGM2008_DCT15_N_BASIS
#define DCT_UPPER_TRI_ONLY EGM2008_DCT15_UPPER_TRI_ONLY
#define DCT_LAT_STEPS      EGM2008_DCT15_LAT_STEPS
#define DCT_GRID_COLS      EGM2008_DCT15_GRID_COLS
#define DCT_SUB_STRIDE     EGM2008_DCT15_SUB_STRIDE
#define DCT_SUB_COUNT      EGM2008_DCT15_SUB_COUNT
#define DCT_K_DC           EGM2008_DCT15_K_DC
#define DCT_K_AC           EGM2008_DCT15_K_AC
#ifdef EGM2008_DCT15_FORMAT
#define DCT_FORMAT         EGM2008_DCT15_FORMAT
#endif
#define DCT_MAX_ENTRY_BITS EGM2008_DCT15_MAX_ENTRY_BITS
#define DCT_NPOLE_M        EGM2008_DCT15_NPOLE_M
#define DCT_SPOLE_M        EGM2008_DCT15_SPOLE_M
#define DCT_SCALE_FINAL    EGM2008_DCT15_SCALE_FINAL
#define DCT_BITS           egm2008_dct15_bits
#define DCT_ROW_OFF        egm2008_dct15_row_off
#define DCT_SUB_OFF        egm2008_dct15_sub_off

#include "egm2008_dct_impl.h"

/* @implements REQ-EGM-LLR-006 */
float mcu_geo_egm2008_dct15(float lat_deg, float lon_deg)
{
    return egm2008_dct15_eval_impl(lat_deg, lon_deg);
}
