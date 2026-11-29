#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_jakstat_adjoint_py_ = {{
    {0, 1}, 
    {0, 1}, 
    {0, 1}, 
}};

void dJydsigmay_colptrs_model_jakstat_adjoint_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexptrs(gsl::make_span(dJydsigmay_colptrs_model_jakstat_adjoint_py_[index]).first(dJydsigmay.num_indexptrs() + 1));
}
} // namespace model_model_jakstat_adjoint_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_jakstat_adjoint_py_ = {{
    {0}, 
    {1}, 
    {2}, 
}};

void dJydsigmay_rowvals_model_jakstat_adjoint_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexvals(gsl::make_span(dJydsigmay_rowvals_model_jakstat_adjoint_py_[index]).first(dJydsigmay.capacity()));
}
} // namespace model_model_jakstat_adjoint_py
} // namespace amici




#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>
#include <sundials/sundials_types.h>
#include <gsl/gsl-lite.hpp>

namespace amici {
namespace model_model_jakstat_adjoint_py {

void dJydsigmay_model_jakstat_adjoint_py(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *y, const realtype *sigmay, const realtype *my){
    const realtype obs_pSTAT_ = y[0];
    const realtype obs_tSTAT_ = y[1];
    const realtype obs_spline_ = y[2];
    const realtype sigma_obs_pSTAT_ = sigmay[0];
    const realtype sigma_obs_tSTAT_ = sigmay[1];
    const realtype sigma_obs_spline_ = sigmay[2];
    const realtype mobs_pSTAT_ = my[0];
    const realtype mobs_tSTAT_ = my[1];
    const realtype mobs_spline_ = my[2];

    switch(iy) {
        case 0:
            dJydsigmay[0] = 1.0/sigma_obs_pSTAT_ - 1.0*std::pow(-mobs_pSTAT_ + obs_pSTAT_, 2)/std::pow(sigma_obs_pSTAT_, 3);
            break;
        case 1:
            dJydsigmay[0] = 1.0/sigma_obs_tSTAT_ - 1.0*std::pow(-mobs_tSTAT_ + obs_tSTAT_, 2)/std::pow(sigma_obs_tSTAT_, 3);
            break;
        case 2:
            dJydsigmay[0] = 1.0/sigma_obs_spline_ - 1.0*std::pow(-mobs_spline_ + obs_spline_, 2)/std::pow(sigma_obs_spline_, 3);
            break;
    }
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
