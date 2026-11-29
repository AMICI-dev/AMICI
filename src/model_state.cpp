#include "amici/model_state.h"
#include "amici/symbolic_functions.h"

#include <numeric>

namespace amici {

ModelStateDerived::ModelStateDerived(ModelDimensions const& dim)
    : sunctx_(sundials::Context())
    , J_(dim.nx_solver, dim.nx_solver, dim.nnz, CSC_MAT, sunctx_)
    , JB_(dim.nx_solver, dim.nx_solver, dim.nnz, CSC_MAT, sunctx_)
    , dxdotdw_(dim.nx_solver, dim.nw, dim.ndxdotdw, CSC_MAT, sunctx_)
    , dx_rdatadx_solver(
          dim.nx_rdata, dim.nx_solver, dim.ndxrdatadxsolver, CSC_MAT, sunctx_
      )
    , dx_rdatadtcl(
          dim.nx_rdata, dim.nx_rdata - dim.nx_solver, dim.ndxrdatadtcl, CSC_MAT,
          sunctx_
      )
    , dtotal_cldx_rdata(
          dim.nx_rdata - dim.nx_solver, dim.nx_rdata, dim.ndtotal_cldx_rdata,
          CSC_MAT, sunctx_
      )
    , w_(dim.nw)
    , x_rdata_(dim.nx_rdata, 0.0)
    , sx_rdata_(dim.nx_rdata, 0.0)
    , x_pos_tmp_(dim.nx_solver, sunctx_)
    , w_vector_(dim.nw)
    , w_vector_tmp_(dim.nw)
    , w_vector_tmp2_(dim.nw) {
    dwdw_ = SUNMatrixWrapper(dim.nw, dim.nw, dim.ndwdw, CSC_MAT, sunctx_);
    // size dynamically adapted for dwdx_ and dwdp_
    dwdx_ = SUNMatrixWrapper(dim.nw, dim.nx_solver, 0, CSC_MAT, sunctx_);
    dwdp_ = SUNMatrixWrapper(dim.nw, dim.np, 0, CSC_MAT, sunctx_);

    /* for the first element we know the exact size, while for all
       others we guess the size*/
    for (int irec = 0; irec <= dim.w_recursion_depth; ++irec) {
        dwdp_hierarchical_.emplace_back(
            dim.nw, dim.np, irec * dim.ndwdw + dim.ndwdp, CSC_MAT, sunctx_
        );
    }
    // only expressions depending on x contribute to dwdx
    for (int irec = 0; irec <= dim.dwdx_recursion_depth(); ++irec) {
        dwdx_hierarchical_.emplace_back(
            dim.nw, dim.nx_solver, irec * dim.ndwdw + dim.ndwdx, CSC_MAT,
            sunctx_
        );
    }
    assert(
        gsl::narrow<int>(dwdp_hierarchical_.size()) == dim.w_recursion_depth + 1
    );
    assert(
        gsl::narrow<int>(dwdx_hierarchical_.size())
        == dim.dwdx_recursion_depth() + 1
    );

    dxdotdp_explicit = SUNMatrixWrapper(
        dim.nx_solver, dim.np, dim.ndxdotdp_explicit, CSC_MAT, sunctx_
    );
    // guess size, will be dynamically reallocated
    dxdotdp_implicit = SUNMatrixWrapper(
        dim.nx_solver, dim.np, dim.ndwdp + dim.ndxdotdw, CSC_MAT, sunctx_
    );
    dxdotdx_explicit = SUNMatrixWrapper(
        dim.nx_solver, dim.nx_solver, dim.ndxdotdx_explicit, CSC_MAT, sunctx_
    );
    // guess size, will be dynamically reallocated
    dxdotdx_implicit = SUNMatrixWrapper(
        dim.nx_solver, dim.nx_solver, dim.ndwdx + dim.ndxdotdw, CSC_MAT, sunctx_
    );
    // dynamically allocate on first call
    dxdotdp_full = SUNMatrixWrapper(dim.nx_solver, dim.np, 0, CSC_MAT, sunctx_);

    // compressed rows: the index arrays are proportional to the number of
    //  nonzeros, compressed columns would need `ny + 1` column pointers
    for (int iytrue = 0; iytrue < dim.nytrue; ++iytrue)
        dJydy_.emplace_back(
            dim.nJ, dim.ny, dim.ndJydy.at(iytrue), CSR_MAT, sunctx_
        );

    for (int iytrue = 0; iytrue < dim.nytrue; ++iytrue)
        dJydsigmay_.emplace_back(
            dim.nJ, dim.ny, dim.ndJydsigmay.at(iytrue), CSR_MAT, sunctx_
        );
    dsigmaydy_
        = SUNMatrixWrapper(dim.ny, dim.ny, dim.ndsigmaydy, CSR_MAT, sunctx_);
    dJydy_sigma_part_ = SUNMatrixWrapper(dim.nJ, dim.ny, 0, CSR_MAT, sunctx_);
    dJydy_total_ = SUNMatrixWrapper(dim.nJ, dim.ny, 0, CSR_MAT, sunctx_);
    dJydx_observable_
        = SUNMatrixWrapper(dim.nJ, dim.nx_solver, 0, CSR_MAT, sunctx_);
    dJydp_observable_ = SUNMatrixWrapper(dim.nJ, dim.np, 0, CSR_MAT, sunctx_);
    dydx_
        = SUNMatrixWrapper(dim.ny, dim.nx_solver, dim.ndydx, CSR_MAT, sunctx_);
    dydp_ = SUNMatrixWrapper(dim.ny, dim.np, dim.ndydp, CSR_MAT, sunctx_);
    dsigmaydp_
        = SUNMatrixWrapper(dim.ny, dim.np, dim.ndsigmaydp, CSR_MAT, sunctx_);
    my_.assign(dim.nytrue, get_nan());
    all_observables_.resize(dim.ny);
    std::iota(all_observables_.begin(), all_observables_.end(), 0);
}

} // namespace amici
