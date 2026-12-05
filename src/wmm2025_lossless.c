/*
 * WMM2025 lossless bit-packed evaluator (N=12 main, N_sv=12 secular variation at exact
 * 0.1 nT / 0.1 nT/yr WMM.COF precision, epoch 2025.0, full WGS84 ellipsoid and altitude).
 * MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_lossless_data.h"

#define WMM_FUNC_NAME  mcu_geo_wmm2025_lossless
#define WMM_READ_COEFF wmm2025_lossless_read_coeff
#define WMM_NMAX       WMM2025_LOSSLESS_NMAX
#define WMM_BASE_M     WMM2025_LOSSLESS_BASE_M
#define WMM_Q_MAIN     WMM2025_LOSSLESS_Q_MAIN
#define WMM_REF_YEAR   WMM2025_LOSSLESS_REF_YEAR
#define WMM_SV_RATIO   WMM2025_LOSSLESS_SV_RATIO
#define WMM_DATA_ARR   wmm2025_lossless_data
#define WMM_META_ARR   wmm2025_lossless_meta

#include "wmm2025_bitpack_impl.h"
