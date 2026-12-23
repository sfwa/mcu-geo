/*
 * WMM2025 lossless bit-packed evaluator (N=12 main, N_sv=12 secular variation at exact
 * 0.1 nT / 0.1 nT/yr WMM.COF precision, epoch 2025.0, full WGS84 ellipsoid and altitude).
 * MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_lossless_data.h"

#define WMM_EVAL_IMPL   wmm2025_lossless_eval_impl
#define WMM_READ_COEFF  wmm2025_lossless_read_coeff
#define WMM_NMAX        WMM2025_LOSSLESS_NMAX
#define WMM_BASE_M      WMM2025_LOSSLESS_BASE_M
#define WMM_SINGLE_PEEK WMM2025_LOSSLESS_SINGLE_PEEK
#define WMM_Q_MAIN      WMM2025_LOSSLESS_Q_MAIN
#define WMM_REF_YEAR    WMM2025_LOSSLESS_REF_YEAR
#define WMM_SV_RATIO    WMM2025_LOSSLESS_SV_RATIO
#define WMM_DATA_ARR    wmm2025_lossless_data
#define WMM_META_ARR    wmm2025_lossless_meta
#define WMM_RSQRT       wmm2025_lossless_rsqrt

#include "wmm2025_bitpack_impl.h"

/* @implements REQ-WMM-LLR-006 */
void mcu_geo_wmm2025_lossless(float lat_deg, float lon_deg, float alt_m, float year,
                              mcu_geo_mag_t *out)
{
    wmm2025_lossless_eval_impl(lat_deg, lon_deg, alt_m, year, out);
}
