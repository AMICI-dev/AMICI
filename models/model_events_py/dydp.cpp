#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_events_py {

void dydp_model_events_py(realtype *dydp, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl){
    const realtype &x1_ = x[0];
    const realtype &x2_ = x[1];
    const realtype &x3_ = x[2];

    switch(iy) {
        case 0:
            dydp[0] = x1_ + x2_ + x3_;
            break;
    }
}

} // namespace model_model_events_py
} // namespace amici
