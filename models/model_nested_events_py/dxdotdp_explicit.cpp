#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_nested_events_py {

void dxdotdp_explicit_model_nested_events_py(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w){
    const realtype &Virus_ = x[0];
    const realtype &Heaviside_1_ = h[0];

    realtype &ddVirusdt_drho_V_ = dxdotdp_explicit[0];
    realtype &ddVirusdt_ddelta_V_ = dxdotdp_explicit[1];
    ddVirusdt_drho_V_ = Heaviside_1_*Virus_;  // dxdotdp_explicit[0]
    ddVirusdt_ddelta_V_ = -Virus_;  // dxdotdp_explicit[1]
}

} // namespace model_model_nested_events_py
} // namespace amici
