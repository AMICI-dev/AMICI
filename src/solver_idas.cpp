#include "amici/solver_idas.h"

#include "amici/exception.h"
#include "amici/model_dae.h"
#include "amici/sundials_linsol_wrapper.h"

#include <idas/idas.h>
#include <idas/idas_impl.h>

#include <amd.h>
#include <btf.h>
#include <colamd.h>
#include <klu.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <sstream>

namespace amici {

constexpr auto ONE = SUN_RCONST(1.0);

/*
 * Interpolation of the forward solution at its discontinuities.
 *
 * At a discontinuity, two data points with the same time hold the forward
 * solution before and after the discontinuity (see
 * `IDASolver::store_post_discontinuity_point`). Backward problems that are
 * integrated to a discontinuity must be evaluated with the solution after
 * the discontinuity there, and backward problems that are integrated from a
 * discontinuity with the solution before it.
 *
 * IDAS interpolates the forward solution between two consecutive data
 * points: those of the previous interpolation, if the time is not outside
 * of their interval, and otherwise those whose interval contains the time or
 * ends at it (`IDAAfindIndex` in idaa.c). At a discontinuity, the result
 * thus depends on the previous interpolation. IDAS calls the function that
 * interpolates through a pointer in its adjoint memory. The function below
 * replaces it.
 */
namespace {

/**
 * The IDAS functions that interpolate the forward solution, by interpolation
 * type. They are internal to IDAS and taken from its adjoint memory.
 */
std::atomic<IDAAGetYFn> idas_get_hermite{nullptr};
std::atomic<IDAAGetYFn> idas_get_polynomial{nullptr};

/**
 * Times of discontinuities of the forward solution at which the backward
 * problems that are integrated in this thread are evaluated with the forward
 * solution before and after the discontinuity, respectively (NaN: none).
 */
struct AdjSolutionSides {
    /** time that the backward problems are integrated from */
    realtype before{std::numeric_limits<realtype>::quiet_NaN()};
    /** time that the backward problems are integrated to */
    realtype after{std::numeric_limits<realtype>::quiet_NaN()};
};
thread_local AdjSolutionSides adj_solution_sides;

/**
 * @brief Interpolate the forward solution, on the side of a discontinuity
 * given by `adj_solution_sides` (wraps `IDAAhermiteGetY` and
 * `IDAApolynomialGetY`).
 * @param ida_mem IDAS memory
 * @param t time
 * @param yy forward solution
 * @param yp derivative of the forward solution
 * @param yyS forward sensitivities, or nullptr
 * @param ypS derivatives of the forward sensitivities, or nullptr
 * @return IDA_SUCCESS, or the error of the IDAS function
 */
int adj_data_get(
    IDAMem const ida_mem, sunrealtype const t, N_Vector const yy,
    N_Vector const yp, N_Vector* const yyS, N_Vector* const ypS
) {
    auto const& get = ida_mem->ida_adj_mem->ia_interpType == IDA_HERMITE
                          ? idas_get_hermite
                          : idas_get_polynomial;
    auto const& sides = adj_solution_sides;
    if (t == sides.before || t == sides.after) {
        // Interpolating at the next representable time on the respective
        // side selects the data points on that side. `t` is at the end of
        // their interval, so that they are used for `t`, too.
        constexpr auto inf = std::numeric_limits<realtype>::infinity();
        auto const t_side = std::nextafter(t, t == sides.before ? -inf : inf);
        if (auto const status = get.load()(ida_mem, t_side, yy, yp, yyS, ypS);
            status != IDA_SUCCESS)
            return status;
    }
    return get.load()(ida_mem, t, yy, yp, yyS, ypS);
}

/**
 * @brief Interpolate the forward solution with `adj_data_get`.
 * @param ida_mem IDAS memory for which `IDAAdjInit` was called
 */
void select_adj_solution_side_at_discontinuities(IDAMem const ida_mem) {
    auto const ia_mem = ida_mem->ida_adj_mem;
    if (ia_mem->ia_getY == adj_data_get)
        return;
    auto& get = ia_mem->ia_interpType == IDA_HERMITE ? idas_get_hermite
                                                     : idas_get_polynomial;
    get.store(ia_mem->ia_getY);
    ia_mem->ia_getY = adj_data_get;
}

} // namespace

// Ensure AMICI options and return codes are in sync with SUNDIALS
static_assert((int)InternalSensitivityMethod::simultaneous == IDA_SIMULTANEOUS);
static_assert((int)InternalSensitivityMethod::staggered == IDA_STAGGERED);

static_assert((int)InterpolationType::hermite == IDA_HERMITE);
static_assert((int)InterpolationType::polynomial == IDA_POLYNOMIAL);

#define STATIC_ASSERT_EQUAL(amici_constant, ida_constant)                      \
    static_assert(                                                             \
        amici_constant == ida_constant, #amici_constant " != " #ida_constant   \
    )

STATIC_ASSERT_EQUAL(amici::AMICI_SUCCESS, IDA_SUCCESS);
STATIC_ASSERT_EQUAL(amici::AMICI_ROOT_RETURN, IDA_ROOT_RETURN);
STATIC_ASSERT_EQUAL(amici::AMICI_DATA_RETURN, IDA_TSTOP_RETURN);
STATIC_ASSERT_EQUAL(amici::AMICI_ILL_INPUT, IDA_ILL_INPUT);
STATIC_ASSERT_EQUAL(amici::AMICI_NORMAL, IDA_NORMAL);
STATIC_ASSERT_EQUAL(amici::AMICI_ONE_STEP, IDA_ONE_STEP);
STATIC_ASSERT_EQUAL(amici::AMICI_TOO_MUCH_ACC, IDA_TOO_MUCH_ACC);
STATIC_ASSERT_EQUAL(amici::AMICI_TOO_MUCH_WORK, IDA_TOO_MUCH_WORK);
STATIC_ASSERT_EQUAL(amici::AMICI_ERR_FAILURE, IDA_ERR_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_CONV_FAILURE, IDA_CONV_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_LSETUP_FAIL, IDA_LSETUP_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_LINESEARCH_FAIL, IDA_LINESEARCH_FAIL);
// This does not match the CVODE code, we need separate return values
STATIC_ASSERT_EQUAL(amici::AMICI_IDAS_CONSTR_FAIL, IDA_CONSTR_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_WARNING, IDA_WARNING);

/**
 * @brief Get an output time for `IDACalcIC` that is distinct from `t`.
 *
 * `IDACalcIC` only uses `tout1` for the direction and scale of the first
 * step, but fails if it is within roundoff of the current time or not
 * finite.
 *
 * @param t Current time
 * @param tout1 Next output time
 * @param direction Integration direction (1: forward, -1: backward)
 * @return `tout1` if it is finite and sufficiently distinct from `t`,
 * otherwise a time in the integration direction from `t`.
 */
static realtype
distinct_tout1(realtype const t, realtype const tout1, int const direction) {
    auto const min_dist
        = 100 * SUN_UNIT_ROUNDOFF * (std::abs(t) + std::abs(tout1));
    if (std::isfinite(tout1) && std::abs(tout1 - t) > min_dist)
        return tout1;
    return t + direction * std::max(1.0, 1e-6 * std::abs(t));
}

/*
 * The following static members are callback function to IDAS.
 * Their signatures must not be changes.
 */

static int
fxdot(realtype t, N_Vector x, N_Vector dx, N_Vector xdot, void* user_data);

static int
fJ(realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xdot, SUNMatrix J,
   void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3);

static int fJSparse(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xdot,
    SUNMatrix J, void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int
fJB(realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, SUNMatrix JB, void* user_data, N_Vector tmp1B,
    N_Vector tmp2B, N_Vector tmp3B);

static int fJSparseB(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, SUNMatrix JB, void* user_data, N_Vector tmp1B,
    N_Vector tmp2B, N_Vector tmp3B
);

static int fJBand(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xdot,
    SUNMatrix J, void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int fJBandB(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, SUNMatrix JB, void* user_data, N_Vector tmp1B,
    N_Vector tmp2B, N_Vector tmp3B
);

static int
fJv(realtype t, N_Vector x, N_Vector dx, N_Vector xdot, N_Vector v, N_Vector Jv,
    realtype cj, void* user_data, N_Vector tmp1, N_Vector tmp2);

static int fJvB(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, N_Vector vB, N_Vector JvB, realtype cj, void* user_data,
    N_Vector tmpB1, N_Vector tmpB2
);

static int
froot(realtype t, N_Vector x, N_Vector dx, realtype* root, void* user_data);

static int fxBdot(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, void* user_data
);

static int fqBdot(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector qBdot, void* user_data
);

static int fxBdot_ss(
    realtype t, N_Vector xB, N_Vector dxB, N_Vector xBdot, void* user_data
);

static int fqBdot_ss(
    realtype t, N_Vector xB, N_Vector dxB, N_Vector qBdot, void* user_data
);

static int fJSparseB_ss(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xBdot,
    SUNMatrix JB, void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int fsxdot(
    int Ns, realtype t, N_Vector x, N_Vector dx, N_Vector xdot, N_Vector* sx,
    N_Vector* sdx, N_Vector* sxdot, void* user_data, N_Vector tmp1,
    N_Vector tmp2, N_Vector tmp3
);

/* Function implementations */

void IDASolver::init(
    realtype const t0, AmiVector const& x0, AmiVector const& dx0
) const {
    int status;
    solver_was_called_F_ = false;
    force_reinit_postprocess_F_ = false;
    t_ = t0;
    x_ = x0;
    dx_ = dx0;
    if (get_init_done()) {
        status = IDAReInit(
            solver_memory_.get(), t_, x_.get_nvector(), dx_.get_nvector()
        );
    } else {
        status = IDAInit(
            solver_memory_.get(), fxdot, t_, x_.get_nvector(), dx_.get_nvector()
        );
        set_init_done();
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAInit");
    // IDAReInit keeps a stop time that was not reached, e.g., after an
    // aborted integration. `Solver::run` sets the stop time again,
    // but `Solver::step` does not.
    status = IDAClearStopTime(solver_memory_.get());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAClearStopTime");
}

void IDASolver::init_steady_state(
    realtype const /*t0*/, AmiVector const& /*x0*/, AmiVector const& /*dx0*/
) const {
    /* We need to set the steadystate rhs function. SUndials doesn't have this
       in its public api, so we have to change it in the solver memory,
       as re-calling init would unset solver settings. */
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    ida_mem->ida_res = fxBdot_ss;
}

void IDASolver::sens_init_1(
    AmiVectorArray const& sx0, AmiVectorArray const& sdx0
) const {
    int status = IDA_SUCCESS;
    sx_ = sx0;
    sdx_ = sdx0;
    if (get_sensitivity_method() == SensitivityMethod::forward
        && !integrated_sens_idxs_.empty()) {
        auto sx_integrated = get_integrated_sensitivities(sx_);
        auto sdx_integrated = get_integrated_sensitivities(sdx_);
        if (get_sens_init_done()) {
            status = IDASensReInit(
                solver_memory_.get(),
                static_cast<int>(get_internal_sensitivity_method()),
                sx_integrated.data(), sdx_integrated.data()
            );
        } else {
            status = IDASensInit(
                solver_memory_.get(), gsl::narrow<int>(sx_integrated.size()),
                static_cast<int>(get_internal_sensitivity_method()), fsxdot,
                sx_integrated.data(), sdx_integrated.data()
            );
            set_sens_init_done();
        }
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASensInit");
}

void IDASolver::b_init(
    int const which, realtype const tf, AmiVector const& xB0,
    AmiVector const& dxB0
) const {
    int status;
    solver_was_called_B_ = false;
    force_reinit_postprocess_B_ = false;
    xB_ = xB0;
    dxB_ = dxB0;
    if (get_init_done_b(which))
        status = IDAReInitB(
            solver_memory_.get(), which, tf, xB_.get_nvector(),
            dxB_.get_nvector()
        );
    else {

        status = IDAInitB(
            solver_memory_.get(), which, fxBdot, tf, xB_.get_nvector(),
            dxB_.get_nvector()
        );
        set_init_done_b(which);
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAInitB");
}

void IDASolver::qb_init(int const which, AmiVector const& xQB0) const {
    int status;
    xQB_.copy(xQB0);
    if (get_quad_init_done_b(which))
        status
            = IDAQuadReInitB(solver_memory_.get(), which, xQB_.get_nvector());
    else {
        status = IDAQuadInitB(
            solver_memory_.get(), which, fqBdot, xQB_.get_nvector()
        );
        set_quad_init_done_b(which);
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAQuadInitB");
}

void IDASolver::set_root_direction(std::vector<int> const& rootdir) const {
    // the directions are copied, not modified
    int const status = IDASetRootDirection(
        solver_memory_.get(), const_cast<int*>(rootdir.data())
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetRootDirection");
}

void IDASolver::root_init(int const ne) const {
    // For an unchanged number of root functions, `IDARootInit` keeps the
    // root functions deactivated during a previous simulation (a root
    // function that is zero at the initial time stays deactivated until it is
    // nonzero at the end of a step). Free the root-finding memory first, so
    // that all root functions are active, as for a new solver.
    int status = IDARootInit(solver_memory_.get(), 0, nullptr);
    if (status == IDA_SUCCESS)
        status = IDARootInit(solver_memory_.get(), ne, froot);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDARootInit");
}

void IDASolver::set_dense_jac_fn() const {
    int status = IDASetJacFn(solver_memory_.get(), fJ);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFn");
}

void IDASolver::set_sparse_jac_fn() const {
    int status = IDASetJacFn(solver_memory_.get(), fJSparse);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFn");
}

void IDASolver::set_band_jac_fn() const {
    int status = IDASetJacFn(solver_memory_.get(), fJBand);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFn");
}

void IDASolver::set_jac_times_vec_fn() const {
    int status = IDASetJacTimes(solver_memory_.get(), nullptr, fJv);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacTimes");
}

void IDASolver::set_dense_jac_fn_b(int const which) const {
    int status = IDASetJacFnB(solver_memory_.get(), which, fJB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFnB");
}

void IDASolver::set_sparse_jac_fn_b(int const which) const {
    int status = IDASetJacFnB(solver_memory_.get(), which, fJSparseB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFnB");
}

void IDASolver::set_band_jac_fn_b(int const which) const {
    int status = IDASetJacFnB(solver_memory_.get(), which, fJBandB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFnB");
}

void IDASolver::set_jac_times_vec_fn_b(int const which) const {
    int status = IDASetJacTimesB(solver_memory_.get(), which, nullptr, fJvB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacTimesB");
}

void IDASolver::set_sparse_jac_fn_ss() const {
    int status = IDASetJacFn(solver_memory_.get(), fJSparseB_ss);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetJacFn");
}

void IDASolver::apply_max_nonlin_iters() const {
    int status
        = IDASetMaxNonlinIters(solver_memory_.get(), get_max_nonlin_iters());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetMaxNonlinIters");
}

void IDASolver::apply_max_conv_fails() const {
    int status = IDASetMaxConvFails(solver_memory_.get(), get_max_conv_fails());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetMaxConvFails");
}

void IDASolver::apply_constraints() const {
    Solver::apply_constraints();

    int status = IDASetConstraints(
        solver_memory_.get(),
        constraints_.size() > 0 ? constraints_.get_nvector() : nullptr
    );
    if (status != IDA_SUCCESS) {
        throw IDAException(status, "IDASetConstraints");
    }
}

void IDASolver::apply_max_step_size() const {
    int status = IDASetMaxStep(solver_memory_.get(), get_max_step_size());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetMaxStep");
}

Solver* IDASolver::clone() const { return new IDASolver(*this); }

void IDASolver::set_internal_sensitivity_method(
    InternalSensitivityMethod const ism
) {
    if (ism == InternalSensitivityMethod::staggered1)
        throw AmiException(
            "InternalSensitivityMethod::staggered1 is not supported for DAE "
            "models (IDAS). Use simultaneous or staggered."
        );
    Solver::set_internal_sensitivity_method(ism);
}

void IDASolver::allocate_solver() const {
    if (!solver_memory_)
        solver_memory_ = std::unique_ptr<void, std::function<void(void*)>>(
            IDACreate(sunctx_), [](void* ptr) { IDAFree(&ptr); }
        );
}

void IDASolver::set_ss_tolerances(
    realtype const rtol, realtype const atol
) const {
    int status = IDASStolerances(solver_memory_.get(), rtol, atol);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASStolerances");
}
void IDASolver::set_sens_ss_tolerances(
    realtype const rtol, realtype const* atol
) const {
    int status = IDASensSStolerances(
        solver_memory_.get(), rtol, const_cast<realtype*>(atol)
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASensSStolerances");
}

void IDASolver::set_sens_err_con(bool const error_corr) const {
    int status = IDASetSensErrCon(solver_memory_.get(), error_corr);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetSensErrCon");
}

void IDASolver::set_quad_err_con_b(int const which, bool const flag) const {
    int status = IDASetQuadErrConB(solver_memory_.get(), which, flag);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetQuadErrConB");
}

void IDASolver::set_quad_err_con(bool const flag) const {
    int status = IDASetQuadErrCon(solver_memory_.get(), flag);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetQuadErrCon");
}

void IDASolver::get_root_info(int* rootsfound) const {
    int status = IDAGetRootInfo(solver_memory_.get(), rootsfound);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetRootInfo");
}

realtype IDASolver::get_root_time_tolerance() const {
    // as in IDARcheck2/IDARcheck3
    auto const* ida_mem = static_cast<IDAMem>(solver_memory_.get());
    if (!ida_mem)
        return 0.0;
    // The step size is not reset at reinitialization.
    if (ida_mem->ida_nst == 0)
        return 0.0;
    return 100 * ida_mem->ida_uround
           * (std::abs(ida_mem->ida_tn) + std::abs(ida_mem->ida_hh));
}

void IDASolver::set_user_data() const {
    int status = IDASetUserData(solver_memory_.get(), &user_data_);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetUserData");
}

void IDASolver::set_user_data_b(int const which) const {
    int status = IDASetUserDataB(solver_memory_.get(), which, &user_data_);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetUserDataB");
}

void IDASolver::set_max_num_steps(long int const mxsteps) const {
    int status = IDASetMaxNumSteps(solver_memory_.get(), mxsteps);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetMaxNumSteps");
}

void IDASolver::set_stab_lim_det(int const /*stldet*/) const {}

void IDASolver::
    set_stab_lim_det_b(int const /*which*/, int const /*stldet*/) const {}

void IDASolver::set_id(Model const* model) const {

    N_Vector id = N_VMake_Serial(
        model->nx_solver, const_cast<realtype*>(model->get_id_list().data()),
        sunctx_
    );

    int status = IDASetId(solver_memory_.get(), id);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetId");

    N_VDestroy_Serial(id);
}

void IDASolver::set_id_b(int const which, Model const* model) const {
    N_Vector id = N_VMake_Serial(
        model->nx_solver, const_cast<realtype*>(model->get_id_list().data()),
        sunctx_
    );

    int status = IDASetIdB(solver_memory_.get(), which, id);
    N_VDestroy_Serial(id);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetIdB");
}

void IDASolver::set_suppress_alg(bool const flag) const {
    int status = IDASetSuppressAlg(solver_memory_.get(), flag);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetSuppressAlg");
}

void IDASolver::reset_state(
    void* ami_mem, const_N_Vector yy0, const_N_Vector yp0
) const {

    auto ida_mem = static_cast<IDAMem>(ami_mem);
    /* here we force the order in the next step to zero, and update the
     phi arrays, this is largely copied from IDAReInit with
     explanations from idas_impl.h
     */

    /* Initialize the phi array */

    N_VScale(ONE, const_cast<N_Vector>(yy0), ida_mem->ida_phi[0]);
    N_VScale(ONE, const_cast<N_Vector>(yp0), ida_mem->ida_phi[1]);

    /* Set step parameters */

    /* current order */
    ida_mem->ida_kk = 0;
}

bool IDASolver::reinit_post_process_f(realtype const tnext) const {
    // After reinitialization (e.g., event assignments), the algebraic states
    // and the derivatives of the differential states are generally
    // inconsistent. Recompute them from the differential states.
    if (int const ic_status
        = IDACalcIC(solver_memory_.get(), IDA_YA_YDP_INIT, tnext);
        ic_status != IDA_SUCCESS)
        throw IDAException(ic_status, "IDACalcIC");

    // The new consistent initial state is set. Store it for the adjoint
    // interpolation before `reinit_post_process` takes the first step,
    // which stores the next data point.
    if (store_post_discontinuity_point_) {
        store_post_discontinuity_point_ = false;
        if (static_cast<IDAMem>(solver_memory_.get())->ida_adjMallocDone
            == SUNTRUE)
            store_post_discontinuity_point();
    }

    int const status
        = reinit_post_process(solver_memory_.get(), &t_, &x_, &dx_, tnext);
    force_reinit_postprocess_F_ = false;

    return status == IDA_ROOT_RETURN;
}

void IDASolver::reinit_post_process_b(realtype const tnext) const {
    realtype tBret;
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    auto idaadj_mem = ida_mem->ida_adj_mem;
    auto idaB_mem = idaadj_mem->IDAB_mem;
    // loop over all backward problems
    while (idaB_mem != nullptr) {
        // store current backward problem in ca_mem to make it accessible in
        // adjoint rhs wrapper functions
        idaadj_mem->ia_bckpbCrt = idaB_mem;
        reinit_post_process(
            static_cast<void*>(idaB_mem->IDA_mem), &tBret, &xB_, &dxB_, tnext
        );
        // IDASolveB returns the solution in ida_yy/ida_yp. If tnext is within
        // IDAS' stop time roundoff, the step above already reached it, and
        // IDASolveB's IDASolve(tnext) returns early (tout == tretlast)
        // without updating them.
        N_VScale(ONE, xB_.get_nvector(), idaB_mem->ida_yy);
        N_VScale(ONE, dxB_.get_nvector(), idaB_mem->ida_yp);
        idaB_mem = idaB_mem->ida_next;
    }
    force_reinit_postprocess_B_ = false;
}

int IDASolver::reinit_post_process(
    void* ami_mem, realtype* t, AmiVector* yout, AmiVector* ypout, realtype tout
) const {
    auto ida_mem = static_cast<IDAMem>(ami_mem);
    auto nst_tmp = ida_mem->ida_nst;
    ida_mem->ida_nst = 0;

    auto status = IDASetStopTime(ida_mem, tout);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetStopTime");

    status = IDASolve(
        ami_mem, tout, t, yout->get_nvector(), ypout->get_nvector(),
        IDA_ONE_STEP
    );

    // IDA_TSTOP_RETURN: the next stop time (e.g. the next discontinuity to
    // be handled) lies within the first step after reinitialization.
    if (status != IDA_SUCCESS && status != IDA_ROOT_RETURN
        && status != IDA_TSTOP_RETURN)
        throw IDAException(status, "reInitPostProcess");

    ida_mem->ida_nst = nst_tmp + 1;
    if (ida_mem->ida_adjMallocDone == SUNTRUE) {
        /* add new step to history array, this is copied from CVodeF */
        auto ia_mem = ida_mem->ida_adj_mem;
        auto dt_mem = ia_mem->dt_mem;

        if (ida_mem->ida_nst % ia_mem->ia_nsteps == 0) {
            /* currently not implemented, we should never get here as we
             limit IDA_mem->cv_nst < ca_mem->ca_nsteps, keeping this for
             future regression */
            throw IDAException(AMICI_ERROR, "reInitPostProcess");
        }

        /* Load next point in dt_mem. As in IDASolveF, the stored data belongs
         to the end of the internal step (ida_tn), not to the root time *t
         on a root return. */
        dt_mem[ida_mem->ida_nst % ia_mem->ia_nsteps]->t = ida_mem->ida_tn;
        ia_mem->ia_storePnt(
            ida_mem, dt_mem[ida_mem->ida_nst % ia_mem->ia_nsteps]
        );

        /* Set t1 field of the current ckeck point structure
         for the case in which there will be no future
         check points */
        ia_mem->ck_mem->ck_t1 = ida_mem->ida_tn;

        /* tfinal is now set to tn */
        ia_mem->ia_tfinal = ida_mem->ida_tn;
    }

    return status;
}

bool IDASolver::store_pre_discontinuity_point(realtype const t_disc) const {
    // Background: For adjoint sensitivity analysis, IDAS stores a data
    // point of the forward solution after each internal step, in
    // `ia_mem->dt_mem[ida_nst % ia_nsteps]`, where `ida_nst` is the number
    // of steps taken so far. Each data point holds the time `t`, the state
    // `y`, and, depending on the interpolation type, the time derivative
    // `yd` (Hermite) or the method order of the step that ended at this
    // point (polynomial). During backward integration, the forward solution
    // at time t in (t_{i-1}, t_i] is interpolated from data point i and its
    // predecessor(s).
    //
    // The interpolation data must not span the discontinuity. The last
    // stored point belongs to the end of the step in which the
    // discontinuity was located (ida_tn >= t_disc). Replace it by the
    // solution at t_disc.
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    auto ia_mem = ida_mem->ida_adj_mem;
    if (ida_mem->ida_nst % ia_mem->ia_nsteps == 0) {
        // This is the initial point, keep it. All forward data is kept in
        // a single check point (see adj_init), so this only happens before
        // the first step.
        return false;
    }
    if (t_disc > ida_mem->ida_tn
        || t_disc < ida_mem->ida_tn - ida_mem->ida_hused) {
        // Not a discontinuity within the last step, e.g., reinitialization
        // after pre-equilibration.
        return false;
    }
    // The data point stored at the end of the last step
    auto const dt_pnt = ia_mem->dt_mem[ida_mem->ida_nst % ia_mem->ia_nsteps];
    if (dt_pnt->t == t_disc) {
        // The last step ended exactly at the discontinuity, nothing to do
        return true;
    }

    // Overwrite the data point with the solution at t_disc. `IDAGetDky`
    // evaluates the interpolating polynomial of the last step, which is
    // valid within that step, i.e., for t_disc in [ida_tn - ida_hused,
    // ida_tn].
    N_Vector y;
    if (ia_mem->ia_interpType == IDA_HERMITE) {
        // Hermite: also replace the derivative (k=1)
        auto content = static_cast<IDAhermiteDataMem>(dt_pnt->content);
        if (auto const status = IDAGetDky(ida_mem, t_disc, 1, content->yd);
            status != IDA_SUCCESS)
            throw IDAException(status, "IDAGetDky");
        y = content->y;
    } else {
        // Polynomial: only the state is replaced. The order of the last
        // step is kept, the preceding points are all before t_disc.
        y = static_cast<IDApolynomialDataMem>(dt_pnt->content)->y;
    }
    if (auto const status = IDAGetDky(ida_mem, t_disc, 0, y);
        status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetDky");
    dt_pnt->t = t_disc;
    return true;
}

void IDASolver::store_post_discontinuity_point() const {
    // Add the (consistent) post-discontinuity solution at the time of the
    // discontinuity (ida_tn), following the pre-discontinuity point at the
    // same time (see `store_pre_discontinuity_point` for the layout of the
    // data points). Backward integration then interpolates from the
    // post-discontinuity point and its successors for t > t_disc, and from
    // the pre-discontinuity point and its predecessors for t < t_disc.
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    auto ia_mem = ida_mem->ida_adj_mem;
    if ((ida_mem->ida_nst + 1) % ia_mem->ia_nsteps == 0) {
        // This would require a new check point (see reinit_post_process).
        // Skip the point, interpolation will span the discontinuity.
        // Only possible close to maxsteps (see adj_init).
        return;
    }
    // Storing the point follows `IDASolveF` (idaa.c), which stores a point
    // after each step, and `IDAAhermiteStorePnt`/`IDAApolynomialStorePnt`.
    // Forward sensitivities are not stored, since they are not computed
    // during forward integration for adjoint sensitivity analysis
    // (`ia_storeSensi` is false).
    //
    // The data point index is derived from the step counter. Count the
    // new point as a step, so that the point stored after the next step
    // (`reinit_post_process`) follows it instead of overwriting it.
    ++ida_mem->ida_nst;
    auto const dt_pnt = ia_mem->dt_mem[ida_mem->ida_nst % ia_mem->ia_nsteps];
    dt_pnt->t = ida_mem->ida_tn;
    // Before the first step after reinitialization, the first two columns
    // of IDAS' history array, `ida_phi[0]` and `ida_phi[1]`, hold y and y'
    // (set by `reinit` and `IDACalcIC`).
    if (ia_mem->ia_interpType == IDA_HERMITE) {
        // Hermite: state and its derivative, as in `IDAAhermiteStorePnt`
        // and `IDAAGettnSolutionYp` for a point before the first step
        // (`ida_nst == 0`)
        auto content = static_cast<IDAhermiteDataMem>(dt_pnt->content);
        N_VScale(ONE, ida_mem->ida_phi[0], content->y);
        N_VScale(ONE, ida_mem->ida_phi[1], content->yd);
    } else {
        // Polynomial: interpolation for t in (t_{i-1}, t_i] uses point i and
        // as many predecessors as point i's order. With order 0 (instead of
        // the order of the last step, `ida_kused`, as in
        // `IDAApolynomialStorePnt`), this point is not interpolated together
        // with the pre-discontinuity point.
        auto content = static_cast<IDApolynomialDataMem>(dt_pnt->content);
        N_VScale(ONE, ida_mem->ida_phi[0], content->y);
        content->order = 0;
    }
    // The stored forward data now end at this point. The end time of the
    // current check point and the final time of the forward integration
    // were set to the end of the last step (>= t_disc) and bound the times
    // for which the forward solution can be interpolated. As in
    // `IDASolveF`.
    ia_mem->ck_mem->ck_t1 = ida_mem->ida_tn;
    ia_mem->ia_tfinal = ida_mem->ida_tn;
    add_adj_discontinuity(ida_mem->ida_tn);
}

void IDASolver::reinit(
    realtype const t0, AmiVector const& yy0, AmiVector const& yp0
) const {

    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    if (solver_was_called_F_ && ida_mem->ida_adjMallocDone == SUNTRUE) {
        // Reinitialization during forward integration with adjoint memory,
        // i.e., a discontinuity at t0. Fix the last stored data point while
        // the interpolating polynomial of the last step is still available.
        // The post-discontinuity point is stored in `reinit_post_process_f`.
        store_post_discontinuity_point_ = store_pre_discontinuity_point(t0);
    }
    ida_mem->ida_tn = t0;
    if (solver_was_called_F_)
        force_reinit_postprocess_F_ = true;
    x_.copy(yy0);
    dx_.copy(yp0);
    reset_state(ida_mem, x_.get_nvector(), dx_.get_nvector());
}

void IDASolver::sens_reinit(
    AmiVectorArray const& yyS0, AmiVectorArray const& ypS0
) const {
    if (computing_fsa()) {
        check_non_integrated_sensitivities(yyS0);
        check_non_integrated_sensitivities(ypS0);
    }

    if (!sens_initialized_) {
        return;
    }

    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    auto const nsens = gsl::narrow<int>(integrated_sens_idxs_.size());
    /* Initialize znS[0] in the history array */
    for (int is = 0; is < nsens; is++)
        ida_mem->ida_cvals[is] = ONE;
    if (solver_was_called_F_)
        force_reinit_postprocess_F_ = true;
    sx_.copy(yyS0);
    sdx_.copy(ypS0);
    auto sx_integrated = get_integrated_sensitivities(sx_);
    auto sdx_integrated = get_integrated_sensitivities(sdx_);
    auto status = N_VScaleVectorArray(
        nsens, ida_mem->ida_cvals, sx_integrated.data(), ida_mem->ida_phiS[0]
    );
    if (status != IDA_SUCCESS)
        throw IDAException(IDA_VECTOROP_ERR, "IDASensReInit");
    status = N_VScaleVectorArray(
        nsens, ida_mem->ida_cvals, sdx_integrated.data(), ida_mem->ida_phiS[1]
    );
    if (status != IDA_SUCCESS)
        throw IDAException(IDA_VECTOROP_ERR, "IDASensReInit");
}

void IDASolver::sens_toggle_off() const {
    auto status = IDASensToggleOff(solver_memory_.get());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASensToggleOff");
    IDASensFree(solver_memory_.get());
    /* need to deallocate sensi memory, otherwise can't reenable */
    sens_initialized_ = false;
    // Unlike CVODES, IDASolve checks the sensitivity error control flag
    // without checking whether sensitivities are enabled, and would access
    // the freed sensitivity vectors.
    set_sens_err_con(false);
}

void IDASolver::reinit_b(
    int const which, realtype const tB0, AmiVector const& yyB0,
    AmiVector const& ypB0
) const {

    auto ida_memB
        = static_cast<IDAMem>(IDAGetAdjIDABmem(solver_memory_.get(), which));
    if (solver_was_called_B_)
        force_reinit_postprocess_B_ = true;
    ida_memB->ida_tn = tB0;
    xB_.copy(yyB0);
    dxB_.copy(ypB0);
    reset_state(ida_memB, xB_.get_nvector(), dxB_.get_nvector());
}

void IDASolver::reinit_quad_b(int const which, AmiVector const& yQB0) const {
    auto ida_memB
        = static_cast<IDAMem>(IDAGetAdjIDABmem(solver_memory_.get(), which));
    if (solver_was_called_B_)
        force_reinit_postprocess_B_ = true;
    xQB_.copy(yQB0);
    N_VScale(ONE, xQB_.get_nvector(), ida_memB->ida_phiQ[0]);
}

void IDASolver::set_sens_params(
    realtype const* p, realtype const* pbar, int const* plist
) const {
    int status = IDASetSensParams(
        solver_memory_.get(), const_cast<realtype*>(p),
        const_cast<realtype*>(pbar), const_cast<int*>(plist)
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetSensParams");
}

void IDASolver::get_dky(realtype const t, int const k) const {
    int status = IDAGetDky(solver_memory_.get(), t, k, dky_.get_nvector());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetDky");
}

void IDASolver::get_sens() const {
    realtype tDummy = 0;
    int status = IDAGetSens(
        solver_memory_.get(), &tDummy, get_integrated_sensitivities(sx_).data()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetSens");
}

void IDASolver::get_sens_dky(realtype const t, int const k) const {
    int status = IDAGetSensDky(
        solver_memory_.get(), t, k, get_integrated_sensitivities(sx_).data()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetSensDky");
}

void IDASolver::get_b(int const which) const {
    realtype tDummy = 0;
    int status = IDAGetB(
        solver_memory_.get(), which, &tDummy, xB_.get_nvector(),
        dxB_.get_nvector()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetB");
}

void IDASolver::get_dky_b(
    realtype const t, int const k, int const which
) const {
    int status = IDAGetDky(
        IDAGetAdjIDABmem(solver_memory_.get(), which), t, k, dky_.get_nvector()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetDky");
}
void IDASolver::get_quad_b(int const which) const {
    realtype tDummy = 0;
    int status
        = IDAGetQuadB(solver_memory_.get(), which, &tDummy, xQB_.get_nvector());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetQuadB");
}

void IDASolver::get_quad(realtype& t) const {
    int status = IDAGetQuad(solver_memory_.get(), &t, xQ_.get_nvector());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetQuad");
}

void IDASolver::get_quad_dky_b(
    realtype const t, int const k, int const which
) const {
    int status = IDAGetQuadDky(
        IDAGetAdjIDABmem(solver_memory_.get(), which), t, k, xQB_.get_nvector()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetQuadDky");
}

void IDASolver::get_quad_dky(realtype const t, int const k) const {
    int status = IDAGetQuadDky(solver_memory_.get(), t, k, xQ_.get_nvector());
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetQuadDky");
}

void IDASolver::adj_init() const {
    int status;
    if (get_adj_init_done()) {
        status = IDAAdjReInit(solver_memory_.get());
    } else {
        status = IDAAdjInit(
            solver_memory_.get(), static_cast<int>(maxsteps_ + 1),
            static_cast<int>(interp_type_)
        );
        if (status == IDA_SUCCESS)
            select_adj_solution_side_at_discontinuities(
                static_cast<IDAMem>(solver_memory_.get())
            );
        set_adj_init_done();
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAAdjInit");
}

void IDASolver::quad_init(AmiVector const& xQ0) const {
    int status;
    xQ_.copy(xQ0);
    if (get_quad_init_done()) {
        status = IDAQuadReInit(
            solver_memory_.get(), const_cast<N_Vector>(xQ0.get_nvector())
        );
    } else {
        status
            = IDAQuadInit(solver_memory_.get(), fqBdot_ss, xQ_.get_nvector());
        set_quad_init_done();
    }
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAQuadInit");
}

void IDASolver::allocate_solver_b(int* which) const {
    if (!solver_memory_B_.empty()) {
        *which = 0;
        return;
    }
    int status = IDACreateB(solver_memory_.get(), which);
    if (*which + 1 > static_cast<int>(solver_memory_B_.size()))
        solver_memory_B_.resize(*which + 1);
    solver_memory_B_.at(*which)
        = std::unique_ptr<void, std::function<void(void*)>>(
            get_adj_b_mem(solver_memory_.get(), *which), [](void* /*ptr*/) {}
        );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDACreateB");
}

void IDASolver::set_ss_tolerances_b(
    int const which, realtype const relTolB, realtype const absTolB
) const {
    int status
        = IDASStolerancesB(solver_memory_.get(), which, relTolB, absTolB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASStolerancesB");
}

void IDASolver::quad_ss_tolerances_b(
    int const which, realtype const reltolQB, realtype const abstolQB
) const {
    int status
        = IDAQuadSStolerancesB(solver_memory_.get(), which, reltolQB, abstolQB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAQuadSStolerancesB");
}

void IDASolver::quad_ss_tolerances(
    realtype const reltolQ, realtype const abstolQ
) const {
    int status = IDAQuadSStolerances(solver_memory_.get(), reltolQ, abstolQ);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAQuadSStolerances");
}

int IDASolver::solve(realtype const tout, int const itask) const {
    if (force_reinit_postprocess_F_) {
        if (reinit_post_process_f(tout)) {
            // report that a genuine root was found
            solver_was_called_F_ = true;
            return IDA_ROOT_RETURN;
        }
    }
    int status = IDASolve(
        solver_memory_.get(), tout, &t_, x_.get_nvector(), dx_.get_nvector(),
        itask
    );
    solver_was_called_F_ = true;
    if (status < 0) // status > 0 is okay and is used for e.g. root return
        throw IntegrationFailure(status, t_);
    return status;
}

int IDASolver::solve_f(
    realtype const tout, int const itask, int* ncheckPtr
) const {
    if (force_reinit_postprocess_F_) {
        if (reinit_post_process_f(tout)) {
            // report that a genuine root was found
            solver_was_called_F_ = true;
            return IDA_ROOT_RETURN;
        }
    }
    int status = IDASolveF(
        solver_memory_.get(), tout, &t_, x_.get_nvector(), dx_.get_nvector(),
        itask, ncheckPtr
    );
    solver_was_called_F_ = true;
    if (status < 0) // status > 0 is okay and is used for e.g. root return
        throw IntegrationFailure(status, t_);
    return status;
}

void IDASolver::solve_b(realtype const tBout, int const itaskB) const {
    auto const ida_mem = static_cast<IDAMem>(solver_memory_.get());
    auto const ia_mem = ida_mem->ida_adjMallocDone == SUNTRUE
                            ? ida_mem->ida_adj_mem
                            : nullptr;
    auto const idaB_mem = ia_mem ? ia_mem->IDAB_mem : nullptr;

    // Evaluate the backward problems with the forward solution before a
    // discontinuity at the time they are integrated from, and after a
    // discontinuity at the time they are integrated to (see `adj_data_get`).
    if (idaB_mem) {
        auto const [before, after]
            = get_adj_discontinuities(idaB_mem->IDA_mem->ida_tn, tBout);
        adj_solution_sides = {.before = before, .after = after};
    }
    auto const t_disc = adj_solution_sides.after;

    // `IDASolveB` integrates the backward problems to `tBout` by steps that
    // may go beyond it, up to the start of the check point that holds the
    // forward solution, and interpolates their solution at `tBout`. A step
    // beyond a discontinuity of the forward solution would evaluate the
    // backward problems with the forward solution on the other side of it,
    // and the error test may then prevent any step from reaching `tBout`.
    // For this call, let the check point start at the discontinuity, so
    // that `IDASolveB` stops there.
    auto const ck_mem = ia_mem ? ia_mem->ck_mem : nullptr;
    bool const stop_at_disc = itaskB == IDA_NORMAL && ck_mem
                              && ck_mem == ia_mem->ia_ckpntData
                              && t_disc > ck_mem->ck_t0;
    auto const ck_t0 = ck_mem ? ck_mem->ck_t0 : t_disc;
    auto const restore = gsl::finally([&] {
        adj_solution_sides = {};
        if (stop_at_disc)
            ck_mem->ck_t0 = ck_t0;
    });
    if (stop_at_disc)
        ck_mem->ck_t0 = t_disc;

    if (force_reinit_postprocess_B_)
        reinit_post_process_b(tBout);
    int status = IDASolveB(solver_memory_.get(), tBout, itaskB);
    solver_was_called_B_ = true;
    // This does not seem to be documented, but IDASolveB may also return
    // IDA_TSTOP_RETURN
    // https://github.com/LLNL/sundials/issues/580
    if (status != IDA_SUCCESS && status != IDA_TSTOP_RETURN) {
        gsl_Expects(status < 0);
        throw IntegrationFailureB(status, tBout);
    }
}

void IDASolver::set_max_num_steps_b(
    int const which, long int const mxstepsB
) const {
    int status = IDASetMaxNumStepsB(solver_memory_.get(), which, mxstepsB);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetMaxNumStepsB");
}

void IDASolver::diag() const {
    throw AmiException("Diag Solver was not implemented for DAEs");
}

void IDASolver::diag_b(int const /*which*/) const {
    throw AmiException("Diag Solver was not implemented for DAEs");
}

void IDASolver::get_num_steps(void const* ami_mem, long int* numsteps) const {
    int status = IDAGetNumSteps(const_cast<void*>(ami_mem), numsteps);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetNumSteps");
}

void IDASolver::get_num_rhs_evals(
    void const* ami_mem, long int* numrhsevals
) const {
    int status = IDAGetNumResEvals(const_cast<void*>(ami_mem), numrhsevals);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetNumResEvals");
}

void IDASolver::get_num_err_test_fails(
    void const* ami_mem, long int* numerrtestfails
) const {
    int status
        = IDAGetNumErrTestFails(const_cast<void*>(ami_mem), numerrtestfails);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetNumErrTestFails");
}

void IDASolver::get_num_non_lin_solv_conv_fails(
    void const* ami_mem, long int* numnonlinsolvconvfails
) const {
    int status = IDAGetNumNonlinSolvConvFails(
        const_cast<void*>(ami_mem), numnonlinsolvconvfails
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetNumNonlinSolvConvFails");
}

void IDASolver::get_last_order(void const* ami_mem, int* order) const {
    int status = IDAGetLastOrder(const_cast<void*>(ami_mem), order);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetLastOrder");
}

void* IDASolver::get_adj_b_mem(void* ami_mem, int which) const {
    return IDAGetAdjIDABmem(ami_mem, which);
}

void IDASolver::calc_ic(realtype tout1) const {
    auto const t = static_cast<IDAMem>(solver_memory_.get())->ida_tn;
    int status = IDACalcIC(
        solver_memory_.get(), IDA_YA_YDP_INIT, distinct_tout1(t, tout1, 1)
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDACalcIC");

    // IDAGetConsistentIC and IDAGetSensConsistentIC only work before the
    // first step, so read the consistent values directly
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    N_VScale(ONE, ida_mem->ida_phi[0], x_.get_nvector());
    N_VScale(ONE, ida_mem->ida_phi[1], dx_.get_nvector());

    // IDACalcIC also computes consistent sensitivity initial conditions
    if (get_sensitivity_order() >= SensitivityOrder::first
        && get_sensitivity_method() == SensitivityMethod::forward
        && get_sens_init_done()) {
        for (std::size_t is = 0; is < integrated_sens_idxs_.size(); ++is) {
            auto const ip = integrated_sens_idxs_[is];
            N_VScale(ONE, ida_mem->ida_phiS[0][is], sx_.get_nvector(ip));
            N_VScale(ONE, ida_mem->ida_phiS[1][is], sdx_.get_nvector(ip));
        }
    }
}

void IDASolver::calc_consistent_state(
    realtype const t, AmiVector& x, AmiVector& dx, realtype const tout1
) const {
    reinit(t, x, dx);
    // The sensitivities are not up to date at this point; they are made
    // consistent after the subsequent `sens_reinit`.
    auto ida_mem = static_cast<IDAMem>(solver_memory_.get());
    // `IDACalcIC` resets `ida_errconS` (via `IDAInitialSetup`) if
    // `ida_sensi` is false.
    auto const sensi = ida_mem->ida_sensi;
    auto const errconS = ida_mem->ida_errconS;
    ida_mem->ida_sensi = SUNFALSE;
    int const status
        = IDACalcIC(ida_mem, IDA_YA_YDP_INIT, distinct_tout1(t, tout1, 1));
    ida_mem->ida_sensi = sensi;
    ida_mem->ida_errconS = errconS;
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDACalcIC");
    // `IDAGetConsistentIC` is only available before the first step
    N_VScale(ONE, ida_mem->ida_phi[0], x.get_nvector());
    N_VScale(ONE, ida_mem->ida_phi[1], dx.get_nvector());
}

void IDASolver::calc_ic_b(int const which, realtype const tout1) const {
    // IDACalcICB requires the forward solution at the current backward time
    auto const tB
        = static_cast<IDAMem>(IDAGetAdjIDABmem(solver_memory_.get(), which))
              ->ida_tn;
    AmiVector x(x_.size(), sunctx_);
    AmiVector dx(x_.size(), sunctx_);
    // The backward problem is integrated from `tB`. At a discontinuity,
    // this is the forward solution before it (see `adj_data_get`).
    adj_solution_sides.before = get_adj_discontinuities(tB, tB).first;
    auto const reset_sides = gsl::finally([] { adj_solution_sides = {}; });
    int status = IDAGetAdjY(
        solver_memory_.get(), tB, x.get_nvector(), dx.get_nvector()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDAGetAdjY");

    status = IDACalcICB(
        solver_memory_.get(), which, distinct_tout1(tB, tout1, -1),
        x.get_nvector(), dx.get_nvector()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDACalcICB");
}

void IDASolver::set_stop_time(realtype const tstop) const {
    int status = IDASetStopTime(solver_memory_.get(), tstop);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetStopTime");
}

void IDASolver::turn_off_root_finding() const {
    root_directions_.clear();
    int status = IDARootInit(solver_memory_.get(), 0, nullptr);
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDARootInit");
}

Model const* IDASolver::get_model() const {
    if (!solver_memory_)
        throw AmiException(
            "Solver has not been allocated, information is not available"
        );
    auto const ida_mem = static_cast<IDAMem>(solver_memory_.get());
    if (auto user_data = static_cast<user_data_type*>(ida_mem->ida_user_data))
        return user_data->first;
    return nullptr;
}

void IDASolver::set_linear_solver() const {
    int status = IDASetLinearSolver(
        solver_memory_.get(), linear_solver_->get(), linear_solver_->getMatrix()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "setLinearSolver");
}

void IDASolver::set_linear_solver_b(int const which) const {
    int status = IDASetLinearSolverB(
        solver_memory_.get(), which, linear_solver_B_->get(),
        linear_solver_B_->getMatrix()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "setLinearSolverB");
}

void IDASolver::set_non_linear_solver() const {
    int status = IDASetNonlinearSolver(
        solver_memory_.get(), non_linear_solver_->get()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetNonlinearSolver");
}

void IDASolver::set_non_linear_solver_sens() const {
    if (get_sensitivity_order() < SensitivityOrder::first)
        return;
    if (get_sensitivity_method() != SensitivityMethod::forward)
        return;

    int status = IDA_SUCCESS;

    switch (ism_) {
    case InternalSensitivityMethod::staggered:
        status = IDASetNonlinearSolverSensStg(
            solver_memory_.get(), non_linear_solver_sens_->get()
        );
        break;
    case InternalSensitivityMethod::simultaneous:
        status = IDASetNonlinearSolverSensSim(
            solver_memory_.get(), non_linear_solver_sens_->get()
        );
        break;
    case InternalSensitivityMethod::staggered1:
    default:
        throw AmiException(
            "Unsupported internal sensitivity method selected: %d", ism_
        );
    }

    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASolver::setNonLinearSolverSens");
}

void IDASolver::set_non_linear_solver_b(int which) const {
    int status = IDASetNonlinearSolverB(
        solver_memory_.get(), which, non_linear_solver_B_->get()
    );
    if (status != IDA_SUCCESS)
        throw IDAException(status, "IDASetNonlinearSolverB");
}

/**
 * @brief Jacobian of xdot with respect to states x
 * @param N number of state variables
 * @param t timepoint
 * @param cj scaling factor, inverse of the step size
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 **/
int fJ(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xdot,
    SUNMatrix J, void* user_data, N_Vector /*tmp1*/, N_Vector /*tmp2*/,
    N_Vector /*tmp3*/
) {
    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);
    model->fJ(t, cj, x, dx, xdot, J);
    return model->check_finite(J, ModelQuantity::J, t);
}

/**
 * @brief Jacobian of xBdot with respect to adjoint state xB
 * @param t timepoint
 * @param cj scaling factor, inverse of the step size
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input @type Model_DAE
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 **/
int fJB(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector /*xBdot*/, SUNMatrix JB, void* user_data, N_Vector /*tmp1B*/,
    N_Vector /*tmp2B*/, N_Vector /*tmp3B*/
) {
    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJB(t, cj, x, dx, xB, dxB, JB);
    return model->check_finite(JB, ModelQuantity::JB, t);
}

/**
 * @brief J in sparse form (for sparse solvers from the SuiteSparse Package)
 * @param t timepoint
 * @param cj scalar in Jacobian (inverse stepsize)
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
int fJSparse(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector /*xdot*/,
    SUNMatrix J, void* user_data, N_Vector /*tmp1*/, N_Vector /*tmp2*/,
    N_Vector /*tmp3*/
) {
    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJSparse(t, cj, x, dx, J);
    return model->check_finite(J, ModelQuantity::J, t);
}

/**
 * @brief JB in sparse form (for sparse solvers from the SuiteSparse Package)
 * @param t timepoint
 * @param cj scalar in Jacobian
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 */
int fJSparseB(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector /*xBdot*/, SUNMatrix JB, void* user_data, N_Vector /*tmp1B*/,
    N_Vector /*tmp2B*/, N_Vector /*tmp3B*/
) {
    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJSparseB(t, cj, x, dx, xB, dxB, JB);
    return model->check_finite(JB, ModelQuantity::JB, t);
}

/**
 * @brief J in banded form (for banded solvers)
 * @param t timepoint
 * @param cj scalar in Jacobian (inverse stepsize)
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
int fJBand(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xdot,
    SUNMatrix J, void* user_data, N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
) {
    return fJ(t, cj, x, dx, xdot, J, user_data, tmp1, tmp2, tmp3);
}

/**
 * @brief JB in banded form (for banded solvers)
 * @param t timepoint
 * @param cj scalar in Jacobian (inverse stepsize)
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 */
int fJBandB(
    realtype t, realtype cj, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, SUNMatrix JB, void* user_data, N_Vector tmp1B,
    N_Vector tmp2B, N_Vector tmp3B
) {
    return fJB(
        t, cj, x, dx, xB, dxB, xBdot, JB, user_data, tmp1B, tmp2B, tmp3B
    );
}

/**
 * @brief Matrix vector product of J with a vector v (for iterative solvers)
 * @param t timepoint @type realtype
 * @param cj scaling factor, inverse of the step size
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param v Vector with which the Jacobian is multiplied
 * @param Jv Vector to which the Jacobian vector product will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @return status flag indicating successful execution
 **/
int fJv(
    realtype t, N_Vector x, N_Vector dx, N_Vector /*xdot*/, N_Vector v,
    N_Vector Jv, realtype cj, void* user_data, N_Vector /*tmp1*/,
    N_Vector /*tmp2*/
) {

    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJv(t, x, dx, v, Jv, cj);
    return model->check_finite(gsl::make_span(Jv), ModelQuantity::Jv, t);
}

/**
 * @brief Matrix vector product of JB with a vector v (for iterative solvers)
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param vB Vector with which the Jacobian is multiplied
 * @param JvB Vector to which the Jacobian vector product will be written
 * @param cj scalar in Jacobian (inverse stepsize)
 * @param user_data object with user input
 * @param tmpB1 temporary storage vector
 * @param tmpB2 temporary storage vector
 * @return status flag indicating successful execution
 **/
int fJvB(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector /*xBdot*/, N_Vector vB, N_Vector JvB, realtype cj, void* user_data,
    N_Vector /*tmpB1*/, N_Vector /*tmpB2*/
) {

    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJvB(t, x, dx, xB, dxB, vB, JvB, cj);
    return model->check_finite(gsl::make_span(JvB), ModelQuantity::JvB, t);
}

/**
 * @brief Event trigger function for events
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param root array with root function values
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
int froot(
    realtype t, N_Vector x, N_Vector dx, realtype* root, void* user_data
) {
    auto typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    if (model->ne != model->ne_solver) {
        // temporary buffer to store all root function values, not only the ones
        // tracked by the solver
        thread_local static std::vector<realtype> root_buffer(model->ne, 0.0);
        root_buffer.resize(model->ne);
        model->froot(t, x, dx, root_buffer);
        std::copy_n(root_buffer.begin(), model->ne_solver, root);
    } else {
        model->froot(
            t, x, dx, gsl::make_span<realtype>(root, model->ne_solver)
        );
    }
    return model->check_finite(
        gsl::make_span<realtype>(root, model->ne_solver), ModelQuantity::root, t
    );
}

/**
 * @brief Residual function of the DAE
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
int fxdot(realtype t, N_Vector x, N_Vector dx, N_Vector xdot, void* user_data) {
    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);
    auto const solver = dynamic_cast<IDASolver const*>(typed_udata->second);
    Expects(model);

    if (solver->time_exceeded(500)) {
        return AMICI_MAX_TIME_EXCEEDED;
    }

    if (t > 1e200
        && !model->check_finite(gsl::make_span(x), ModelQuantity::xdot, t)) {
        /* when t is large (typically ~1e300), CVODES may pass all NaN x
           to fxdot from which we typically cannot recover. To save time
           on normal execution, we do not always want to check finiteness
           of x, but only do so when t is large and we expect problems. */
        return AMICI_UNRECOVERABLE_ERROR;
    }

    model->fxdot(t, x, dx, xdot);
    return model->check_finite(gsl::make_span(xdot), ModelQuantity::xdot, t);
}

/**
 * @brief Right hand side of differential equation for adjoint state xB
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
int fxBdot(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector xBdot, void* user_data
) {
    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);
    auto const solver = dynamic_cast<IDASolver const*>(typed_udata->second);
    Expects(model);

    if (solver->time_exceeded(500)) {
        return AMICI_MAX_TIME_EXCEEDED;
    }

    model->fxBdot(t, x, dx, xB, dxB, xBdot);
    return model->check_finite(gsl::make_span(xBdot), ModelQuantity::xBdot, t);
}

/**
 * @brief Right hand side of integral equation for quadrature states qB
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param qBdot Vector with the adjoint quadrature right hand side
 * @param user_data pointer to temp data object
 * @return status flag indicating successful execution
 */
int fqBdot(
    realtype t, N_Vector x, N_Vector dx, N_Vector xB, N_Vector dxB,
    N_Vector qBdot, void* user_data
) {

    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fqBdot(t, x, dx, xB, dxB, qBdot);
    return model->check_finite(gsl::make_span(qBdot), ModelQuantity::qBdot, t);
}

/**
 * @brief Right hand side of differential equation for adjoint state xB
 * when simulating in steadystate mode
 * @param t timepoint
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
static int fxBdot_ss(
    realtype t, N_Vector xB, N_Vector dxB, N_Vector xBdot, void* user_data
) {
    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fxBdot_ss(t, xB, dxB, xBdot);
    return model->check_finite(
        gsl::make_span(xBdot), ModelQuantity::xBdot_ss, t
    );
}

/**
 * @brief Right hand side of integral equation for quadrature states qB
 * when simulating in steadystate mode
 * @param t timepoint
 * @param xB Vector with the adjoint states
 * @param dxB Vector with the adjoint derivative states
 * @param qBdot Vector with the adjoint quadrature right hand side
 * @param user_data pointer to temp data object
 * @return status flag indicating successful execution
 */
static int fqBdot_ss(
    realtype t, N_Vector xB, N_Vector dxB, N_Vector qBdot, void* user_data
) {
    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fqBdot_ss(t, xB, dxB, qBdot);
    return model->check_finite(
        gsl::make_span(qBdot), ModelQuantity::qBdot_ss, t
    );
}

/**
 * @brief JB in sparse form for steady state case
 * @param t timepoint
 * @param cj scalar in Jacobian (inverse stepsize)
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the backwards Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJSparseB_ss(
    realtype t, realtype /*cj*/, N_Vector /*x*/, N_Vector /*dx*/,
    N_Vector xBdot, SUNMatrix JB, void* user_data, N_Vector /*tmp1*/,
    N_Vector /*tmp2*/, N_Vector /*tmp3*/
) {
    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);

    model->fJSparseB_ss(JB);
    return model->check_finite(
        gsl::make_span(xBdot), ModelQuantity::JSparseB_ss, t
    );
}

/**
 * @brief Right hand side of differential equation for state sensitivities sx
 * @param Ns number of parameters
 * @param t timepoint
 * @param x Vector with the states
 * @param dx Vector with the derivative states
 * @param xdot Vector with the right hand side
 * @param sx Vector with the state sensitivities
 * @param sdx Vector with the derivative state sensitivities
 * @param sxdot Vector with the sensitivity right hand side
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
int fsxdot(
    int Ns, realtype t, N_Vector x, N_Vector dx, N_Vector /*xdot*/,
    N_Vector* sx, N_Vector* sdx, N_Vector* sxdot, void* user_data,
    N_Vector /*tmp1*/, N_Vector /*tmp2*/, N_Vector /*tmp3*/
) {

    auto const typed_udata = static_cast<IDASolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto const model = dynamic_cast<Model_DAE*>(typed_udata->first);
    Expects(model);
    auto const solver = dynamic_cast<IDASolver const*>(typed_udata->second);
    Expects(solver);
    auto const& integrated_sens_idxs
        = solver->get_integrated_sensitivity_indices();

    for (int is = 0; is < Ns; is++) {
        model->fsxdot(
            t, x, dx, integrated_sens_idxs.at(is), sx[is], sdx[is], sxdot[is],
            is == 0
        );
        if (model->check_finite(
                gsl::make_span(sxdot[is]), ModelQuantity::sxdot, t
            )
            != AMICI_SUCCESS)
            return AMICI_RECOVERABLE_ERROR;
    }

    return AMICI_SUCCESS;
}

} // namespace amici
