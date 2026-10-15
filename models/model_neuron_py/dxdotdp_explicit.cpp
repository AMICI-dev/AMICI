#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_neuron_py {

void dxdotdp_explicit_model_neuron_py(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w){
    const realtype &v_ = x[0];
    const realtype &u_ = x[1];
    const realtype &a_ = p[0];
    const realtype &b_ = p[1];

    realtype &ddudt_da_ = dxdotdp_explicit[0];
    realtype &ddudt_db_ = dxdotdp_explicit[1];
    ddudt_da_ = b_*v_ - u_;  // dxdotdp_explicit[0]
    ddudt_db_ = a_*v_;  // dxdotdp_explicit[1]
}

} // namespace model_model_neuron_py
} // namespace amici
