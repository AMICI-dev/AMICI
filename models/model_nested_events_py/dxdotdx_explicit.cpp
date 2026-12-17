#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_nested_events_py {

void dxdotdx_explicit_model_nested_events_py(realtype *dxdotdx_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    const realtype &rho_V_ = p[3];
    const realtype &delta_V_ = p[4];
    const realtype &Heaviside_1_ = h[0];

    realtype &ddVirusdt_dVirus_ = dxdotdx_explicit[0];
    ddVirusdt_dVirus_ = Heaviside_1_*rho_V_ - delta_V_;  // dxdotdx_explicit[0]
}

} // namespace model_model_nested_events_py
} // namespace amici
