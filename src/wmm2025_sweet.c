/*
 * WMM2025 bit-packed sweet spot (N=10 main, N_sv=4 secular variation centred at 2027.5,
 * q_main=8 nT, q_sv=3 nT/yr, full WGS84 ellipsoid and altitude).  MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_sweet_data.h"

#define WMM_EVAL_IMPL     wmm2025_sweet_eval_impl
#define WMM_READ_COEFF    wmm2025_sweet_read_coeff
#define WMM_ALWAYS_HAS_SV 0
#define WMM_NMAX       WMM2025_SWEET_NMAX
#define WMM_BASE_M     WMM2025_SWEET_BASE_M
#ifdef WMM2025_SWEET_MAX_PAIR_BITS
#define WMM_MAX_PAIR_BITS WMM2025_SWEET_MAX_PAIR_BITS
#endif
#define WMM_Q_MAIN     WMM2025_SWEET_Q_MAIN
#define WMM_REF_YEAR   WMM2025_SWEET_REF_YEAR
#define WMM_SV_RATIO   WMM2025_SWEET_SV_RATIO
#define WMM_DATA_ARR   wmm2025_sweet_data
#define WMM_META_ARR   wmm2025_sweet_meta

#if MCU_GEO_WMM_NORM_LUT && (WMM2025_SWEET_NMAX == 10U)
static const float wmm2025_sweet_diag_lut[9] = {
    8.660253882e-01f, 9.128709435e-01f, 9.354143739e-01f, 9.486833215e-01f,
    9.574270844e-01f, 9.636241198e-01f, 9.682458639e-01f, 9.718253016e-01f,
    9.746794105e-01f,
};
static const float wmm2025_sweet_snm_lut[55] = {
    1.000000000e+00f, 2.000000000e+00f, 3.000000000e+00f, 4.000000000e+00f,
    5.000000000e+00f, 6.000000000e+00f, 7.000000000e+00f, 8.000000000e+00f,
    9.000000000e+00f, 1.000000000e+01f, 1.732050776e+00f, 2.828427076e+00f,
    3.872983456e+00f, 4.898979664e+00f, 5.916079998e+00f, 6.928203106e+00f,
    7.937253952e+00f, 8.944272041e+00f, 9.949873924e+00f, 2.236068010e+00f,
    3.464101553e+00f, 4.582575798e+00f, 5.656854153e+00f, 6.708203793e+00f,
    7.745966911e+00f, 8.774964333e+00f, 9.797959328e+00f, 2.645751238e+00f,
    4.000000000e+00f, 5.196152210e+00f, 6.324555397e+00f, 7.416198254e+00f,
    8.485280991e+00f, 9.539392471e+00f, 3.000000000e+00f, 4.472136021e+00f,
    5.744562626e+00f, 6.928203106e+00f, 8.062257767e+00f, 9.165151596e+00f,
    3.316624880e+00f, 4.898979664e+00f, 6.244997978e+00f, 7.483314991e+00f,
    8.660254478e+00f, 3.605551243e+00f, 5.291502476e+00f, 6.708203793e+00f,
    8.000000000e+00f, 3.872983456e+00f, 5.656854153e+00f, 7.141428471e+00f,
    4.123105526e+00f, 6.000000000e+00f, 4.358899117e+00f,
};
#define WMM_DIAG_LUT   wmm2025_sweet_diag_lut
#define WMM_SNM_LUT    wmm2025_sweet_snm_lut
#endif

#include "wmm2025_bitpack_impl.h"

/* @implements REQ-WMM-LLR-005 */
void mcu_geo_wmm2025_sweet(float lat_deg, float lon_deg, float alt_m, float year,
                           mcu_geo_mag_t *out)
{
    wmm2025_sweet_eval_impl(lat_deg, lon_deg, alt_m, year, out);
}
