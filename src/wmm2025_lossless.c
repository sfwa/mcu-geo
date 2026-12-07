/*
 * WMM2025 lossless bit-packed evaluator (N=12 main, N_sv=12 secular variation at exact
 * 0.1 nT / 0.1 nT/yr WMM.COF precision, epoch 2025.0, full WGS84 ellipsoid and altitude).
 * MIT licence.
 */
#include "mcu_geo_internal.h"
#include "data/wmm2025_lossless_data.h"

#define WMM_EVAL_IMPL     wmm2025_lossless_eval_impl
#define WMM_READ_COEFF    wmm2025_lossless_read_coeff
#define WMM_ALWAYS_HAS_SV 1
#define WMM_NMAX       WMM2025_LOSSLESS_NMAX
#define WMM_BASE_M     WMM2025_LOSSLESS_BASE_M
#ifdef WMM2025_LOSSLESS_MAX_PAIR_BITS
#define WMM_MAX_PAIR_BITS WMM2025_LOSSLESS_MAX_PAIR_BITS
#endif
#define WMM_Q_MAIN     WMM2025_LOSSLESS_Q_MAIN
#define WMM_REF_YEAR   WMM2025_LOSSLESS_REF_YEAR
#define WMM_SV_RATIO   WMM2025_LOSSLESS_SV_RATIO
#define WMM_DATA_ARR   wmm2025_lossless_data
#define WMM_META_ARR   wmm2025_lossless_meta

#if MCU_GEO_WMM_NORM_LUT && (WMM2025_LOSSLESS_NMAX == 12U)
static const float wmm2025_lossless_diag_lut[11] = {
    8.660253882e-01f, 9.128709435e-01f, 9.354143739e-01f, 9.486833215e-01f,
    9.574270844e-01f, 9.636241198e-01f, 9.682458639e-01f, 9.718253016e-01f,
    9.746794105e-01f, 9.770084023e-01f, 9.789450169e-01f,
};
static const float wmm2025_lossless_snm_lut[78] = {
    1.000000000e+00f, 2.000000000e+00f, 3.000000000e+00f, 4.000000000e+00f,
    5.000000000e+00f, 6.000000000e+00f, 7.000000000e+00f, 8.000000000e+00f,
    9.000000000e+00f, 1.000000000e+01f, 1.100000000e+01f, 1.200000000e+01f,
    1.732050776e+00f, 2.828427076e+00f, 3.872983456e+00f, 4.898979664e+00f,
    5.916079998e+00f, 6.928203106e+00f, 7.937253952e+00f, 8.944272041e+00f,
    9.949873924e+00f, 1.095445156e+01f, 1.195826054e+01f, 2.236068010e+00f,
    3.464101553e+00f, 4.582575798e+00f, 5.656854153e+00f, 6.708203793e+00f,
    7.745966911e+00f, 8.774964333e+00f, 9.797959328e+00f, 1.081665421e+01f,
    1.183216000e+01f, 2.645751238e+00f, 4.000000000e+00f, 5.196152210e+00f,
    6.324555397e+00f, 7.416198254e+00f, 8.485280991e+00f, 9.539392471e+00f,
    1.058300495e+01f, 1.161894989e+01f, 3.000000000e+00f, 4.472136021e+00f,
    5.744562626e+00f, 6.928203106e+00f, 8.062257767e+00f, 9.165151596e+00f,
    1.024695110e+01f, 1.131370831e+01f, 3.316624880e+00f, 4.898979664e+00f,
    6.244997978e+00f, 7.483314991e+00f, 8.660254478e+00f, 9.797959328e+00f,
    1.090871239e+01f, 3.605551243e+00f, 5.291502476e+00f, 6.708203793e+00f,
    8.000000000e+00f, 9.219544411e+00f, 1.039230442e+01f, 3.872983456e+00f,
    5.656854153e+00f, 7.141428471e+00f, 8.485280991e+00f, 9.746794701e+00f,
    4.123105526e+00f, 6.000000000e+00f, 7.549834251e+00f, 8.944272041e+00f,
    4.358899117e+00f, 6.324555397e+00f, 7.937253952e+00f, 4.582575798e+00f,
    6.633249760e+00f, 4.795831680e+00f,
};
#define WMM_DIAG_LUT   wmm2025_lossless_diag_lut
#define WMM_SNM_LUT    wmm2025_lossless_snm_lut
#endif

#include "wmm2025_bitpack_impl.h"

/* @implements REQ-WMM-LLR-006 */
void mcu_geo_wmm2025_lossless(float lat_deg, float lon_deg, float alt_m, float year,
                              mcu_geo_mag_t *out)
{
    wmm2025_lossless_eval_impl(lat_deg, lon_deg, alt_m, year, out);
}
