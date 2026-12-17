#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_dirac_py {

void dxdotdp_explicit_model_dirac_py(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w){
    const realtype &x1_ = x[0];
    const realtype &x2_ = x[1];

    realtype &ddx1dt_dp1_ = dxdotdp_explicit[0];
    realtype &ddx2dt_dp3_ = dxdotdp_explicit[1];
    realtype &ddx2dt_dp4_ = dxdotdp_explicit[2];
    ddx1dt_dp1_ = -x1_;  // dxdotdp_explicit[0]
    ddx2dt_dp3_ = x1_;  // dxdotdp_explicit[1]
    ddx2dt_dp4_ = -x2_;  // dxdotdp_explicit[2]
}

} // namespace model_model_dirac_py
} // namespace amici
