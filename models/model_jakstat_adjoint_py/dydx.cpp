#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

void dydx_model_jakstat_adjoint_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    const realtype &init_STAT_ = p[4];
    const realtype &scale_tSTAT_ = p[12];
    const realtype &scale_pSTAT_ = p[13];

    switch(iy) {
        case 0:
            dydx[0] = scale_pSTAT_/init_STAT_;
            dydx[1] = 2*scale_pSTAT_/init_STAT_;
            break;
        case 1:
            dydx[0] = scale_tSTAT_/init_STAT_;
            dydx[1] = scale_tSTAT_/init_STAT_;
            dydx[2] = 2*scale_tSTAT_/init_STAT_;
            break;
    }
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
