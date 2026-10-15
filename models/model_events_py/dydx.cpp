#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_events_py {

static constexpr std::array<sunindextype, 2> dydx_colptrs_model_events_py_ = {
    0, 3
};

void dydx_colptrs_model_events_py(SUNMatrixWrapper &dydx){
    dydx.set_indexptrs(gsl::make_span(dydx_colptrs_model_events_py_));
}
} // namespace model_model_events_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_events_py {

static constexpr std::array<sunindextype, 3> dydx_rowvals_model_events_py_ = {
    0, 1, 2
};

void dydx_rowvals_model_events_py(SUNMatrixWrapper &dydx){
    dydx.set_indexvals(gsl::make_span(dydx_rowvals_model_events_py_));
}
} // namespace model_model_events_py
} // namespace amici




#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>
#include <sundials/sundials_types.h>
#include <gsl/gsl-lite.hpp>

namespace amici {
namespace model_model_events_py {

void dydx_model_events_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w){
    const realtype p4_ = p[3];

    switch(iy) {
        case 0:
            dydx[0] = p4_;
            dydx[1] = p4_;
            dydx[2] = p4_;
            break;
    }
}

} // namespace model_model_events_py
} // namespace amici
