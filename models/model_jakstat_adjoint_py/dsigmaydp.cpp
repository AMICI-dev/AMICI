#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

void dsigmaydp_model_jakstat_adjoint_py(realtype *dsigmaydp, const int iy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *y){
    switch(iy) {
        case 0:
        case 1:
        case 2:
            dsigmaydp[0] = 1;
            break;
    }
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
