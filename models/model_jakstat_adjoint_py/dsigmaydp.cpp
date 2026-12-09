#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 4> dsigmaydp_colptrs_model_jakstat_adjoint_py_ = {
    0, 1, 2, 3
};

void dsigmaydp_colptrs_model_jakstat_adjoint_py(SUNMatrixWrapper &dsigmaydp){
    dsigmaydp.set_indexptrs(gsl::make_span(dsigmaydp_colptrs_model_jakstat_adjoint_py_));
}
} // namespace model_model_jakstat_adjoint_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 3> dsigmaydp_rowvals_model_jakstat_adjoint_py_ = {
    14, 15, 16
};

void dsigmaydp_rowvals_model_jakstat_adjoint_py(SUNMatrixWrapper &dsigmaydp){
    dsigmaydp.set_indexvals(gsl::make_span(dsigmaydp_rowvals_model_jakstat_adjoint_py_));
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
