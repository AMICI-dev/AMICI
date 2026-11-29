#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_nested_events_py {

static constexpr std::array<std::array<sunindextype, 2>, 1> dJydsigmay_colptrs_model_nested_events_py_ = {{
    {0, 1}, 
}};

void dJydsigmay_colptrs_model_nested_events_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexptrs(gsl::make_span(dJydsigmay_colptrs_model_nested_events_py_[index]).first(dJydsigmay.num_indexptrs() + 1));
}
} // namespace model_model_nested_events_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_nested_events_py {

static constexpr std::array<std::array<sunindextype, 1>, 1> dJydsigmay_rowvals_model_nested_events_py_ = {{
    {0}, 
}};

void dJydsigmay_rowvals_model_nested_events_py(SUNMatrixWrapper &dJydsigmay, int index){
    dJydsigmay.set_indexvals(gsl::make_span(dJydsigmay_rowvals_model_nested_events_py_[index]).first(dJydsigmay.capacity()));
}
} // namespace model_model_nested_events_py
} // namespace amici




#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>
#include <sundials/sundials_types.h>
#include <gsl/gsl-lite.hpp>

namespace amici {
namespace model_model_nested_events_py {

void dJydsigmay_model_nested_events_py(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *y, const realtype *sigmay, const realtype *my){
    const realtype obs_Virus_ = y[0];
    const realtype sigma_obs_Virus_ = sigmay[0];
    const realtype mobs_Virus_ = my[0];

    switch(iy) {
        case 0:
            dJydsigmay[0] = 1.0/sigma_obs_Virus_ - 1.0*std::pow(-mobs_Virus_ + obs_Virus_, 2)/std::pow(sigma_obs_Virus_, 3);
            break;
    }
}

} // namespace model_model_nested_events_py
} // namespace amici
