/*
 * WMM2025 bit-packed sweet spot (N=10 main, N_sv=4 secular variation centred at 2027.5,
 * q_main=8 nT, q_sv=3 nT/yr, full WGS84 ellipsoid and altitude).  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_sweet_data.h"

#define WMM_FUNC_NAME  mcu_geo_wmm2025_sweet
#define WMM_READ_COEFF wmm2025_sweet_read_coeff
#define WMM_NMAX       WMM2025_SWEET_NMAX
#define WMM_BASE_M     WMM2025_SWEET_BASE_M
#define WMM_Q_MAIN     WMM2025_SWEET_Q_MAIN
#define WMM_REF_YEAR   WMM2025_SWEET_REF_YEAR
#define WMM_SV_RATIO   WMM2025_SWEET_SV_RATIO
#define WMM_DATA_ARR   wmm2025_sweet_data
#define WMM_META_ARR   wmm2025_sweet_meta

#include "wmm2025_bitpack_impl.h"
