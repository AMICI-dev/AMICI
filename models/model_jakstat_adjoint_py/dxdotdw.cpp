#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

void dxdotdw_model_jakstat_adjoint_py(realtype *dxdotdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    const realtype &STAT_ = x[0];
    const realtype &p1_ = p[0];

    realtype &ddSTATdt_du_ = dxdotdw[0];
    realtype &ddpSTATdt_du_ = dxdotdw[1];
    ddSTATdt_du_ = -STAT_*p1_;  // dxdotdw[0]
    ddpSTATdt_du_ = STAT_*p1_;  // dxdotdw[1]
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
