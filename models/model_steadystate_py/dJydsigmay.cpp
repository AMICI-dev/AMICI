#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_steadystate_py {

static constexpr std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_steadystate_py_ = {{
    {0, 1}, 
    {0, 1}, 
    {0, 1}, 
}};

void dJydsigmay_colptrs_model_steadystate_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexptrs(gsl::make_span(dJydsigmay_colptrs_model_steadystate_py_[index]).first(dJydsigmay.num_indexptrs() + 1));
}
} // namespace model_model_steadystate_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_steadystate_py {

static constexpr std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_steadystate_py_ = {{
    {0}, 
    {1}, 
    {2}, 
}};

void dJydsigmay_rowvals_model_steadystate_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexvals(gsl::make_span(dJydsigmay_rowvals_model_steadystate_py_[index]).first(dJydsigmay.capacity()));
}
} // namespace model_model_steadystate_py
} // namespace amici




#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>
#include <sundials/sundials_types.h>
#include <gsl/gsl-lite.hpp>

namespace amici {
namespace model_model_steadystate_py {

void dJydsigmay_model_steadystate_py(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *y, const realtype *sigmay, const realtype *my){
    const realtype obs_x1_ = y[0];
    const realtype obs_x2_ = y[1];
    const realtype obs_x3_ = y[2];
    const realtype sigma_obs_x1_ = sigmay[0];
    const realtype sigma_obs_x2_ = sigmay[1];
    const realtype sigma_obs_x3_ = sigmay[2];
    const realtype mobs_x1_ = my[0];
    const realtype mobs_x2_ = my[1];
    const realtype mobs_x3_ = my[2];

    switch(iy) {
        case 0:
            dJydsigmay[0] = 1.0/sigma_obs_x1_ - 1.0*std::pow(-mobs_x1_ + obs_x1_, 2)/std::pow(sigma_obs_x1_, 3);
            break;
        case 1:
            dJydsigmay[0] = 1.0/sigma_obs_x2_ - 1.0*std::pow(-mobs_x2_ + obs_x2_, 2)/std::pow(sigma_obs_x2_, 3);
            break;
        case 2:
            dJydsigmay[0] = 1.0/sigma_obs_x3_ - 1.0*std::pow(-mobs_x3_ + obs_x3_, 2)/std::pow(sigma_obs_x3_, 3);
            break;
    }
}

} // namespace model_model_steadystate_py
} // namespace amici
