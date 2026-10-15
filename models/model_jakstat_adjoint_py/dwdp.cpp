#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

void dwdp_model_jakstat_adjoint_py(realtype *dwdp, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl, bool include_static){
    const realtype &sspl_0_5_ = sspl[5];
    const realtype &sspl_0_6_ = sspl[6];
    const realtype &sspl_0_7_ = sspl[7];
    const realtype &sspl_0_8_ = sspl[8];
    const realtype &sspl_0_9_ = sspl[9];

    realtype &du_dsp1_ = dwdp[0];
    realtype &du_dsp2_ = dwdp[1];
    realtype &du_dsp3_ = dwdp[2];
    realtype &du_dsp4_ = dwdp[3];
    realtype &du_dsp5_ = dwdp[4];

    // dynamic expressions
    du_dsp1_ = sspl_0_5_;  // dwdp[0]
    du_dsp2_ = sspl_0_6_;  // dwdp[1]
    du_dsp3_ = sspl_0_7_;  // dwdp[2]
    du_dsp4_ = sspl_0_8_;  // dwdp[3]
    du_dsp5_ = sspl_0_9_;  // dwdp[4]
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
