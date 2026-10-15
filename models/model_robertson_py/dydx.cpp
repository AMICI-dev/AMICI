#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_robertson_py {

void dydx_model_robertson_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    switch(iy) {
        case 0:
        case 2:
            dydx[0] = 1;
            break;
        case 1:
            dydx[0] = 10000.0;
            break;
    }
}

} // namespace model_model_robertson_py
} // namespace amici
