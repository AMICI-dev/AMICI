#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 4> dydx_colptrs_model_jakstat_adjoint_py_ = {
    0, 2, 5, 5
};

void dydx_colptrs_model_jakstat_adjoint_py(SUNMatrixWrapper &dydx){
    dydx.set_indexptrs(gsl::make_span(dydx_colptrs_model_jakstat_adjoint_py_));
}
} // namespace model_model_jakstat_adjoint_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 5> dydx_rowvals_model_jakstat_adjoint_py_ = {
    1, 2, 0, 1, 2
};

void dydx_rowvals_model_jakstat_adjoint_py(SUNMatrixWrapper &dydx){
    dydx.set_indexvals(gsl::make_span(dydx_rowvals_model_jakstat_adjoint_py_));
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

void dydx_model_jakstat_adjoint_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    const realtype init_STAT_ = p[4];
    const realtype scale_tSTAT_ = p[12];
    const realtype scale_pSTAT_ = p[13];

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
