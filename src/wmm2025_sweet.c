/*
 * WMM2025 bit-packed sweet spot (N=10 main, N_sv=5 secular variation centred at 2027.5,
 * q_main=3.64 nT, q_sv=2.73 nT/yr, full WGS84 ellipsoid and altitude).  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_sweet_data.h"

#define WMM_EVAL_IMPL   wmm2025_sweet_eval_impl
#define WMM_READ_COEFF  wmm2025_sweet_read_coeff
#define WMM_NMAX        WMM2025_SWEET_NMAX
#define WMM_BASE_M      WMM2025_SWEET_BASE_M
#define WMM_SINGLE_PEEK WMM2025_SWEET_SINGLE_PEEK
#define WMM_Q_MAIN      WMM2025_SWEET_Q_MAIN
#define WMM_REF_YEAR    WMM2025_SWEET_REF_YEAR
#define WMM_SV_RATIO    WMM2025_SWEET_SV_RATIO
#define WMM_DATA_ARR    wmm2025_sweet_data
#define WMM_META_ARR    wmm2025_sweet_meta
#define WMM_RSQRT       wmm2025_sweet_rsqrt

#include "wmm2025_bitpack_impl.h"

/* @implements REQ-WMM-LLR-005 */
void mcu_geo_wmm2025_sweet(float lat_deg, float lon_deg, float alt_m, float year,
                           mcu_geo_mag_t *out)
{
    wmm2025_sweet_eval_impl(lat_deg, lon_deg, alt_m, year, out);
}
