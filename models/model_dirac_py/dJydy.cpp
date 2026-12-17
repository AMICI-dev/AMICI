#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_dirac_py {

void dJydy_model_dirac_py(realtype *dJydy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my){
    const realtype &obs_x2_ = y[0];
    const realtype &sigma_obs_x2_ = sigmay[0];
    const realtype &mobs_x2_ = my[0];

    switch(iy) {
        case 0:
            dJydy[0] = (-1.0*mobs_x2_ + 1.0*obs_x2_)/std::pow(sigma_obs_x2_, 2);
            break;
    }
}

} // namespace model_model_dirac_py
} // namespace amici
