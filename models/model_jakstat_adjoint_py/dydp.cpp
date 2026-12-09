#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 4> dydp_colptrs_model_jakstat_adjoint_py_ = {
    0, 3, 6, 11
};

void dydp_colptrs_model_jakstat_adjoint_py(SUNMatrixWrapper &dydp){
    dydp.set_indexptrs(gsl::make_span(dydp_colptrs_model_jakstat_adjoint_py_));
}
} // namespace model_model_jakstat_adjoint_py
} // namespace amici

#include "amici/sundials_matrix_wrapper.h"
#include "sundials/sundials_types.h"

#include <array>
#include <algorithm>

namespace amici {
namespace model_model_jakstat_adjoint_py {

static constexpr std::array<sunindextype, 11> dydp_rowvals_model_jakstat_adjoint_py_ = {
    4, 11, 13, 4, 10, 12, 5, 6, 7, 8, 9
};

void dydp_rowvals_model_jakstat_adjoint_py(SUNMatrixWrapper &dydp){
    dydp.set_indexvals(gsl::make_span(dydp_rowvals_model_jakstat_adjoint_py_));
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

void dydp_model_jakstat_adjoint_py(realtype *dydp, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl){
    const realtype STAT_ = x[0];
    const realtype pSTAT_ = x[1];
    const realtype pSTAT_pSTAT_ = x[2];
    const realtype init_STAT_ = p[4];
    const realtype scale_tSTAT_ = p[12];
    const realtype scale_pSTAT_ = p[13];
    const realtype sspl_0_5_ = sspl[5];
    const realtype sspl_0_6_ = sspl[6];
    const realtype sspl_0_7_ = sspl[7];
    const realtype sspl_0_8_ = sspl[8];
    const realtype sspl_0_9_ = sspl[9];

    switch(iy) {
        case 0:
            dydp[0] = -scale_pSTAT_*(pSTAT_ + 2*pSTAT_pSTAT_)/std::pow(init_STAT_, 2);
            dydp[1] = 1;
            dydp[2] = (pSTAT_ + 2*pSTAT_pSTAT_)/init_STAT_;
            break;
        case 1:
            dydp[0] = -scale_tSTAT_*(STAT_ + pSTAT_ + 2*pSTAT_pSTAT_)/std::pow(init_STAT_, 2);
            dydp[1] = 1;
            dydp[2] = (STAT_ + pSTAT_ + 2*pSTAT_pSTAT_)/init_STAT_;
            break;
        case 2:
            dydp[0] = sspl_0_5_;
            dydp[1] = sspl_0_6_;
            dydp[2] = sspl_0_7_;
            dydp[3] = sspl_0_8_;
            dydp[4] = sspl_0_9_;
            break;
    }
}

} // namespace model_model_jakstat_adjoint_py
} // namespace amici
