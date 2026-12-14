#include "amici/solver_cvodes.h"

#include "amici/exception.h"
#include "amici/model_ode.h"
#include "amici/sundials_linsol_wrapper.h"

#include <cvodes/cvodes.h>
#include <cvodes/cvodes_diag.h>
#include <cvodes/cvodes_impl.h>

#include <amd.h>
#include <btf.h>
#include <colamd.h>
#include <klu.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>

#define ZERO SUN_RCONST(0.0)
#define ONE SUN_RCONST(1.0)
#define FOUR SUN_RCONST(4.0)

namespace amici {

// Ensure AMICI options and return codes are in sync with SUNDIALS
static_assert((int)InternalSensitivityMethod::simultaneous == CV_SIMULTANEOUS);
static_assert((int)InternalSensitivityMethod::staggered == CV_STAGGERED);
static_assert((int)InternalSensitivityMethod::staggered1 == CV_STAGGERED1);

static_assert((int)InterpolationType::hermite == CV_HERMITE);
static_assert((int)InterpolationType::polynomial == CV_POLYNOMIAL);

static_assert((int)LinearMultistepMethod::adams == CV_ADAMS);
static_assert((int)LinearMultistepMethod::BDF == CV_BDF);

#define STATIC_ASSERT_EQUAL(amici_constant, cv_constant)                       \
    static_assert(                                                             \
        amici_constant == cv_constant, #amici_constant " != " #cv_constant     \
    )

STATIC_ASSERT_EQUAL(amici::AMICI_SUCCESS, CV_SUCCESS);
STATIC_ASSERT_EQUAL(amici::AMICI_ROOT_RETURN, CV_ROOT_RETURN);
STATIC_ASSERT_EQUAL(amici::AMICI_DATA_RETURN, CV_TSTOP_RETURN);
STATIC_ASSERT_EQUAL(amici::AMICI_ILL_INPUT, CV_ILL_INPUT);
STATIC_ASSERT_EQUAL(amici::AMICI_NORMAL, CV_NORMAL);
STATIC_ASSERT_EQUAL(amici::AMICI_ONE_STEP, CV_ONE_STEP);
STATIC_ASSERT_EQUAL(amici::AMICI_TOO_MUCH_ACC, CV_TOO_MUCH_ACC);
STATIC_ASSERT_EQUAL(amici::AMICI_TOO_MUCH_WORK, CV_TOO_MUCH_WORK);
STATIC_ASSERT_EQUAL(amici::AMICI_ERR_FAILURE, CV_ERR_FAILURE);
STATIC_ASSERT_EQUAL(amici::AMICI_CONV_FAILURE, CV_CONV_FAILURE);
STATIC_ASSERT_EQUAL(amici::AMICI_LSETUP_FAIL, CV_LSETUP_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_CONSTR_FAIL, CV_CONSTR_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_RHSFUNC_FAIL, CV_RHSFUNC_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_FIRST_RHSFUNC_ERR, CV_FIRST_RHSFUNC_ERR);
STATIC_ASSERT_EQUAL(amici::AMICI_FIRST_QRHSFUNC_ERR, CV_FIRST_QRHSFUNC_ERR);
STATIC_ASSERT_EQUAL(amici::AMICI_BAD_T, CV_BAD_T);
STATIC_ASSERT_EQUAL(amici::AMICI_BAD_DKY, CV_BAD_DKY);
STATIC_ASSERT_EQUAL(amici::AMICI_SRHSFUNC_FAIL, CV_SRHSFUNC_FAIL);
STATIC_ASSERT_EQUAL(amici::AMICI_FIRST_SRHSFUNC_ERR, CV_FIRST_SRHSFUNC_ERR);
STATIC_ASSERT_EQUAL(amici::AMICI_REPTD_SRHSFUNC_ERR, CV_REPTD_SRHSFUNC_ERR);
STATIC_ASSERT_EQUAL(amici::AMICI_UNREC_SRHSFUNC_ERR, CV_UNREC_SRHSFUNC_ERR);
STATIC_ASSERT_EQUAL(amici::AMICI_RTFUNC_FAIL, CV_RTFUNC_FAIL);

/*
 * Storage of the forward solution for adjoint sensitivity analysis.
 *
 * CVODES stores the forward solution after each step in one of
 * `ca_nsteps + 1` data points per check point, and allocates the data of all
 * of them when the first point is stored (`CVAhermiteMalloc` and
 * `CVApolynomialMalloc` in cvodea.c). AMICI keeps all forward data in a
 * single check point (see `CVodeSolver::adj_init`), i.e., `ca_nsteps` is the
 * maximum number of steps, of which a simulation typically takes a small
 * fraction.
 *
 * CVODES calls the functions that allocate, free and store the data points
 * through pointers in its adjoint memory. The functions below replace them,
 * so that the data of a point is allocated when the point is stored for the
 * first time. A data point without data has `content == nullptr`.
 */
namespace {

/**
 * The CVODES functions that store a data point, by interpolation type. They
 * are internal to CVODES and taken from its adjoint memory.
 */
std::atomic<cvaIMStorePntFn> cvodes_store_hermite{nullptr};
std::atomic<cvaIMStorePntFn> cvodes_store_polynomial{nullptr};

/**
 * Whether allocating the data of a data point failed in this thread. `CVodeF`
 * ignores the return value of the function that stores a point.
 */
thread_local bool adj_data_point_alloc_failed = false;

/**
 * @brief Free the data of a data point of the forward solution, if any.
 * @param cv_mem CVODES memory
 * @param d data point
 */
void free_adj_data_point(CVodeMem const cv_mem, CVdtpntMem const d) {
    if (!d->content)
        return;
    auto const ca_mem = cv_mem->cv_adj_mem;
    if (ca_mem->ca_IMtype == CV_HERMITE) {
        auto const content = static_cast<CVhermiteDataMem>(d->content);
        N_VDestroy(content->y);
        N_VDestroy(content->yd);
        if (ca_mem->ca_IMstoreSensi) {
            N_VDestroyVectorArray(content->yS, cv_mem->cv_Ns);
            N_VDestroyVectorArray(content->ySd, cv_mem->cv_Ns);
        }
    } else {
        auto const content = static_cast<CVpolynomialDataMem>(d->content);
        N_VDestroy(content->y);
        if (ca_mem->ca_IMstoreSensi)
            N_VDestroyVectorArray(content->yS, cv_mem->cv_Ns);
    }
    std::free(d->content);
    d->content = nullptr;
}

/**
 * @brief Allocate the data of a data point of the forward solution, unless
 * it is allocated already.
 * @param cv_mem CVODES memory
 * @param d data point
 * @return CV_SUCCESS or CV_MEM_FAIL
 */
int alloc_adj_data_point(CVodeMem const cv_mem, CVdtpntMem const d) {
    if (d->content)
        return CV_SUCCESS;
    auto const ca_mem = cv_mem->cv_adj_mem;
    auto const store_sensi = ca_mem->ca_IMstoreSensi;
    bool complete;
    if (ca_mem->ca_IMtype == CV_HERMITE) {
        auto const content = static_cast<CVhermiteDataMem>(
            std::calloc(1, sizeof(struct CVhermiteDataMemRec))
        );
        if (!content)
            return CV_MEM_FAIL;
        d->content = content;
        content->y = N_VClone(cv_mem->cv_tempv);
        content->yd = N_VClone(cv_mem->cv_tempv);
        complete = content->y && content->yd;
        if (store_sensi) {
            content->yS = N_VCloneVectorArray(cv_mem->cv_Ns, cv_mem->cv_tempv);
            content->ySd = N_VCloneVectorArray(cv_mem->cv_Ns, cv_mem->cv_tempv);
            complete = complete && content->yS && content->ySd;
        }
    } else {
        auto const content = static_cast<CVpolynomialDataMem>(
            std::calloc(1, sizeof(struct CVpolynomialDataMemRec))
        );
        if (!content)
            return CV_MEM_FAIL;
        d->content = content;
        content->y = N_VClone(cv_mem->cv_tempv);
        complete = content->y != nullptr;
        if (store_sensi) {
            content->yS = N_VCloneVectorArray(cv_mem->cv_Ns, cv_mem->cv_tempv);
            complete = complete && content->yS;
        }
    }
    if (!complete) {
        free_adj_data_point(cv_mem, d);
        return CV_MEM_FAIL;
    }
    return CV_SUCCESS;
}

/**
 * @brief Allocate what interpolating the forward solution needs besides the
 * data points (replaces `CVAhermiteMalloc` and `CVApolynomialMalloc`).
 * @param cv_mem CVODES memory
 * @return whether the allocation succeeded
 */
sunbooleantype adj_data_malloc(CVodeMem const cv_mem) {
    auto const ca_mem = cv_mem->cv_adj_mem;
    ca_mem->ca_ytmp = N_VClone(cv_mem->cv_tempv);
    if (!ca_mem->ca_ytmp)
        return SUNFALSE;
    if (ca_mem->ca_IMstoreSensi) {
        ca_mem->ca_yStmp = N_VCloneVectorArray(cv_mem->cv_Ns, cv_mem->cv_tempv);
        if (!ca_mem->ca_yStmp) {
            N_VDestroy(ca_mem->ca_ytmp);
            return SUNFALSE;
        }
    }
    for (long int i = 0; i <= ca_mem->ca_nsteps; ++i)
        ca_mem->dt_mem[i]->content = nullptr;
    return SUNTRUE;
}

/**
 * @brief Free what `adj_data_malloc` and `adj_data_store` allocated
 * (replaces `CVAhermiteFree` and `CVApolynomialFree`).
 * @param cv_mem CVODES memory
 */
void adj_data_free(CVodeMem const cv_mem) {
    auto const ca_mem = cv_mem->cv_adj_mem;
    N_VDestroy(ca_mem->ca_ytmp);
    if (ca_mem->ca_IMstoreSensi)
        N_VDestroyVectorArray(ca_mem->ca_yStmp, cv_mem->cv_Ns);
    for (long int i = 0; i <= ca_mem->ca_nsteps; ++i)
        free_adj_data_point(cv_mem, ca_mem->dt_mem[i]);
}

/**
 * @brief Store the forward solution in a data point, allocating its data if
 * necessary (wraps `CVAhermiteStorePnt` and `CVApolynomialStorePnt`).
 * @param cv_mem CVODES memory
 * @param d data point
 * @return CV_SUCCESS, CV_MEM_FAIL, or the error of the CVODES function
 */
int adj_data_store(CVodeMem const cv_mem, CVdtpntMem const d) {
    if (alloc_adj_data_point(cv_mem, d) != CV_SUCCESS) {
        adj_data_point_alloc_failed = true;
        return CV_MEM_FAIL;
    }
    auto const& store = cv_mem->cv_adj_mem->ca_IMtype == CV_HERMITE
                            ? cvodes_store_hermite
                            : cvodes_store_polynomial;
    return store.load()(cv_mem, d);
}

/**
 * @brief Allocate the data of the data points of the forward solution when
 * they are stored, instead of all of them up front.
 * @param cv_mem CVODES memory for which `CVodeAdjInit` was called
 */
void allocate_adj_data_points_when_stored(CVodeMem const cv_mem) {
    auto const ca_mem = cv_mem->cv_adj_mem;
    if (ca_mem->ca_IMstore == adj_data_store)
        return;
    auto& store = ca_mem->ca_IMtype == CV_HERMITE ? cvodes_store_hermite
                                                  : cvodes_store_polynomial;
    store.store(ca_mem->ca_IMstore);
    ca_mem->ca_IMmalloc = adj_data_malloc;
    ca_mem->ca_IMfree = adj_data_free;
    ca_mem->ca_IMstore = adj_data_store;
}

/*
 * Interpolation of the forward solution at its discontinuities.
 *
 * At a discontinuity, two data points with the same time hold the forward
 * solution before and after the discontinuity (see
 * `CVodeSolver::store_post_discontinuity_point`). Backward problems that are
 * integrated to a discontinuity must be evaluated with the solution after
 * the discontinuity there, and backward problems that are integrated from a
 * discontinuity with the solution before it.
 *
 * CVODES interpolates the forward solution between two consecutive data
 * points: those of the previous interpolation, if the time is not outside
 * of their interval, and otherwise those whose interval contains the time or
 * ends at it (`CVAfindIndex` in cvodea.c). At a discontinuity, the result
 * thus depends on the previous interpolation. CVODES calls the function that
 * interpolates through a pointer in its adjoint memory, as it does for those
 * that store the data points. The function below replaces it.
 */

/**
 * The CVODES functions that interpolate the forward solution, by
 * interpolation type. They are internal to CVODES and taken from its adjoint
 * memory.
 */
std::atomic<cvaIMGetYFn> cvodes_get_hermite{nullptr};
std::atomic<cvaIMGetYFn> cvodes_get_polynomial{nullptr};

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
 * given by `adj_solution_sides` (wraps `CVAhermiteGetY` and
 * `CVApolynomialGetY`).
 * @param cv_mem CVODES memory
 * @param t time
 * @param y forward solution
 * @param yS forward sensitivities, or nullptr
 * @return CV_SUCCESS, or the error of the CVODES function
 */
int adj_data_get(
    CVodeMem const cv_mem, sunrealtype const t, N_Vector const y,
    N_Vector* const yS
) {
    auto const& get = cv_mem->cv_adj_mem->ca_IMtype == CV_HERMITE
                          ? cvodes_get_hermite
                          : cvodes_get_polynomial;
    auto const& sides = adj_solution_sides;
    if (t == sides.before || t == sides.after) {
        // Interpolating at the next representable time on the respective
        // side selects the data points on that side. `t` is at the end of
        // their interval, so that they are used for `t`, too.
        constexpr auto inf = std::numeric_limits<realtype>::infinity();
        auto const t_side = std::nextafter(t, t == sides.before ? -inf : inf);
        if (auto const status = get.load()(cv_mem, t_side, y, yS);
            status != CV_SUCCESS)
            return status;
    }
    return get.load()(cv_mem, t, y, yS);
}

/**
 * @brief Interpolate the forward solution with `adj_data_get`.
 * @param cv_mem CVODES memory for which `CVodeAdjInit` was called
 */
void select_adj_solution_side_at_discontinuities(CVodeMem const cv_mem) {
    auto const ca_mem = cv_mem->cv_adj_mem;
    if (ca_mem->ca_IMget == adj_data_get)
        return;
    auto& get = ca_mem->ca_IMtype == CV_HERMITE ? cvodes_get_hermite
                                                : cvodes_get_polynomial;
    get.store(ca_mem->ca_IMget);
    ca_mem->ca_IMget = adj_data_get;
}

} // namespace

/*
 * The following static members are callback function to CVODES.
 * Their signatures must not be changes.
 */
static int fxdot(realtype t, N_Vector x, N_Vector xdot, void* user_data);

static int fJSparse(
    realtype t, N_Vector x, N_Vector xdot, SUNMatrix J, void* user_data,
    N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int
fJ(realtype t, N_Vector x, N_Vector xdot, SUNMatrix J, void* user_data,
   N_Vector tmp1, N_Vector tmp2, N_Vector tmp3);

static int
fJB(realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector tmp1B, N_Vector tmp2B, N_Vector tmp3B);

static int fJSparseB(
    realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector tmp1B, N_Vector tmp2B, N_Vector tmp3B
);

static int fJBand(
    realtype t, N_Vector x, N_Vector xdot, SUNMatrix J, void* user_data,
    N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int fJBandB(
    realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector tmp1B, N_Vector tmp2B, N_Vector tmp3B
);

static int
fJv(N_Vector v, N_Vector Jv, realtype t, N_Vector x, N_Vector xdot,
    void* user_data, N_Vector tmp);

static int fJvB(
    N_Vector vB, N_Vector JvB, realtype t, N_Vector x, N_Vector xB,
    N_Vector xBdot, void* user_data, N_Vector tmpB
);

static int froot(realtype t, N_Vector x, realtype* root, void* user_data);

static int
fxBdot(realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, void* user_data);

static int
fqBdot(realtype t, N_Vector x, N_Vector xB, N_Vector qBdot, void* user_data);

static int fxBdot_ss(realtype t, N_Vector xB, N_Vector xBdot, void* user_data);

static int fqBdot_ss(realtype t, N_Vector xB, N_Vector qBdot, void* user_data);

static int fJSparseB_ss(
    realtype t, N_Vector x, N_Vector xBdot, SUNMatrix JB, void* user_data,
    N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
);

static int fsxdot(
    int Ns, realtype t, N_Vector x, N_Vector xdot, int ip, N_Vector sx,
    N_Vector sxdot, void* user_data, N_Vector tmp1, N_Vector tmp2
);

/* Function implementations */

void CVodeSolver::init(
    realtype const t0, AmiVector const& x0, AmiVector const& /*dx0*/
) const {
    solver_was_called_F_ = false;
    force_reinit_postprocess_F_ = false;
    t_ = t0;
    x_ = x0;
    int status;
    if (get_init_done()) {
        status = CVodeReInit(solver_memory_.get(), t0, x_.get_nvector());
    } else {
        status = CVodeInit(solver_memory_.get(), fxdot, t0, x_.get_nvector());
        set_init_done();
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeInit");
    // CVodeReInit keeps a stop time that was not reached, e.g., after an
    // aborted integration. `Solver::run` sets the stop time again,
    // but `Solver::step` does not.
    status = CVodeClearStopTime(solver_memory_.get());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeClearStopTime");
}

void CVodeSolver::init_steady_state(
    realtype const /*t0*/, AmiVector const& /*x0*/, AmiVector const& /*dx0*/
) const {
    // We need to set the steadystate rhs function. Sundials doesn't have this
    // in its public API, so we have to change it in the solver memory,
    // as re-calling init would unset solver settings.
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    cv_mem->cv_f = fxBdot_ss;

    // Since SUNDIALS v5.8.0, we also need to update the NlsRhs function,
    // otherwise the old value of `cv_mem->cv_f` would still be used there and
    // lead to incorrect simulation results.
    CVodeSetNlsRhsFn(solver_memory_.get(), fxBdot_ss);
}

void CVodeSolver::sens_init_1(
    AmiVectorArray const& sx0, AmiVectorArray const& /*sdx0*/
) const {
    int status = CV_SUCCESS;
    sx_ = sx0;
    if (get_sensitivity_method() == SensitivityMethod::forward
        && !integrated_sens_idxs_.empty()) {
        auto sx_integrated = get_integrated_sensitivities(sx_);
        if (get_sens_init_done()) {
            status = CVodeSensReInit(
                solver_memory_.get(),
                static_cast<int>(get_internal_sensitivity_method()),
                sx_integrated.data()
            );
        } else {
            status = CVodeSensInit1(
                solver_memory_.get(), gsl::narrow<int>(sx_integrated.size()),
                static_cast<int>(get_internal_sensitivity_method()), fsxdot,
                sx_integrated.data()
            );
            set_sens_init_done();
        }
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSensInit1");
}

void CVodeSolver::b_init(
    int const which, realtype const tf, AmiVector const& xB0,
    AmiVector const& /*dxB0*/
) const {
    solver_was_called_B_ = false;
    force_reinit_postprocess_B_ = false;
    xB_ = xB0;
    int status;
    if (get_init_done_b(which)) {
        status
            = CVodeReInitB(solver_memory_.get(), which, tf, xB_.get_nvector());
    } else {
        status = CVodeInitB(
            solver_memory_.get(), which, fxBdot, tf, xB_.get_nvector()
        );
        set_init_done_b(which);
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeInitB");
}

void CVodeSolver::qb_init(int const which, AmiVector const& xQB0) const {
    xQB_ = xQB0;
    int status;
    if (get_quad_init_done_b(which)) {
        status
            = CVodeQuadReInitB(solver_memory_.get(), which, xQB_.get_nvector());
    } else {
        status = CVodeQuadInitB(
            solver_memory_.get(), which, fqBdot, xQB_.get_nvector()
        );
        set_quad_init_done_b(which);
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeQuadInitB");
}

void CVodeSolver::set_root_direction(std::vector<int> const& rootdir) const {
    // the directions are copied, not modified
    int const status = CVodeSetRootDirection(
        solver_memory_.get(), const_cast<int*>(rootdir.data())
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetRootDirection");
}

void CVodeSolver::root_init(int ne) const {
    // For an unchanged number of root functions, `CVodeRootInit` keeps the
    // root functions deactivated during a previous simulation (a root
    // function that is zero at the initial time stays deactivated until it is
    // nonzero at the end of a step). Free the root-finding memory first, so
    // that all root functions are active, as for a new solver.
    int status = CVodeRootInit(solver_memory_.get(), 0, nullptr);
    if (status == CV_SUCCESS)
        status = CVodeRootInit(solver_memory_.get(), ne, froot);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeRootInit");
}

void CVodeSolver::set_dense_jac_fn() const {
    int status = CVodeSetJacFn(solver_memory_.get(), fJ);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFn");
}

void CVodeSolver::set_sparse_jac_fn() const {
    int status = CVodeSetJacFn(solver_memory_.get(), fJSparse);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFn");
}

void CVodeSolver::set_band_jac_fn() const {
    int status = CVodeSetJacFn(solver_memory_.get(), fJBand);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFn");
}

void CVodeSolver::set_jac_times_vec_fn() const {
    int status = CVodeSetJacTimes(solver_memory_.get(), nullptr, fJv);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacTimes");
}

void CVodeSolver::set_dense_jac_fn_b(int which) const {
    int status = CVodeSetJacFnB(solver_memory_.get(), which, fJB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFnB");
}

void CVodeSolver::set_sparse_jac_fn_b(int which) const {
    int status = CVodeSetJacFnB(solver_memory_.get(), which, fJSparseB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFnB");
}

void CVodeSolver::set_band_jac_fn_b(int which) const {
    int status = CVodeSetJacFnB(solver_memory_.get(), which, fJBandB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFnB");
}

void CVodeSolver::set_jac_times_vec_fn_b(int which) const {
    int status = CVodeSetJacTimesB(solver_memory_.get(), which, nullptr, fJvB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacTimesB");
}

void CVodeSolver::set_sparse_jac_fn_ss() const {
    int status = CVodeSetJacFn(solver_memory_.get(), fJSparseB_ss);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetJacFn");
}

void CVodeSolver::apply_max_nonlin_iters() const {
    int status
        = CVodeSetMaxNonlinIters(solver_memory_.get(), get_max_nonlin_iters());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetMaxNonlinIters");
}

void CVodeSolver::apply_max_conv_fails() const {
    int status
        = CVodeSetMaxConvFails(solver_memory_.get(), get_max_conv_fails());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetMaxConvFails");
}

void CVodeSolver::apply_constraints() const {
    Solver::apply_constraints();

    int status = CVodeSetConstraints(
        solver_memory_.get(),
        constraints_.size() > 0 ? constraints_.get_nvector() : nullptr
    );
    if (status != CV_SUCCESS) {
        throw CvodeException(status, "CVodeSetConstraints");
    }
}

void CVodeSolver::apply_max_step_size() const {
    int status = CVodeSetMaxStep(solver_memory_.get(), get_max_step_size());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetMaxStep");
}

Solver* CVodeSolver::clone() const { return new CVodeSolver(*this); }

void CVodeSolver::allocate_solver() const {
    if (!solver_memory_)
        solver_memory_ = std::unique_ptr<void, std::function<void(void*)>>(
            CVodeCreate(static_cast<int>(lmm_), sunctx_),
            [](void* ptr) { CVodeFree(&ptr); }
        );
}

void CVodeSolver::set_ss_tolerances(
    double const rtol, double const atol
) const {
    int status = CVodeSStolerances(solver_memory_.get(), rtol, atol);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSStolerances");
}

void CVodeSolver::set_sens_ss_tolerances(
    double const rtol, double const* atol
) const {
    int status = CVodeSensSStolerances(
        solver_memory_.get(), rtol, const_cast<double*>(atol)
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSensSStolerances");
}

void CVodeSolver::set_sens_err_con(bool const error_corr) const {
    int status = CVodeSetSensErrCon(solver_memory_.get(), error_corr);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetSensErrCon");
}

void CVodeSolver::set_quad_err_con_b(int const which, bool const flag) const {
    int status = CVodeSetQuadErrConB(solver_memory_.get(), which, flag);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetQuadErrConB");
}

void CVodeSolver::set_quad_err_con(bool const flag) const {
    int status = CVodeSetQuadErrCon(solver_memory_.get(), flag);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetQuadErrCon");
}

void CVodeSolver::get_root_info(int* rootsfound) const {
    int status = CVodeGetRootInfo(solver_memory_.get(), rootsfound);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetRootInfo");
}

realtype CVodeSolver::get_root_time_tolerance() const {
    // as in cvRcheck2/cvRcheck3
    auto const* cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    if (!cv_mem)
        return 0.0;
    // The step size is not reset at reinitialization.
    if (cv_mem->cv_nst == 0)
        return 0.0;
    return 100 * cv_mem->cv_uround
           * (std::abs(cv_mem->cv_tn) + std::abs(cv_mem->cv_h));
}

void CVodeSolver::set_linear_solver() const {
    int status = CVodeSetLinearSolver(
        solver_memory_.get(), linear_solver_->get(), linear_solver_->getMatrix()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "setLinearSolver");
}

void CVodeSolver::set_linear_solver_b(int which) const {
    int status = CVodeSetLinearSolverB(
        solver_memory_.get(), which, linear_solver_B_->get(),
        linear_solver_B_->getMatrix()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "setLinearSolverB");
}

void CVodeSolver::set_non_linear_solver() const {
    int status = CVodeSetNonlinearSolver(
        solver_memory_.get(), non_linear_solver_->get()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetNonlinearSolver");
}

void CVodeSolver::set_non_linear_solver_sens() const {
    if (get_sensitivity_order() < SensitivityOrder::first)
        return;
    if (get_sensitivity_method() != SensitivityMethod::forward)
        return;

    int status = CV_SUCCESS;

    switch (ism_) {
    case InternalSensitivityMethod::staggered:
        status = CVodeSetNonlinearSolverSensStg(
            solver_memory_.get(), non_linear_solver_sens_->get()
        );
        break;
    case InternalSensitivityMethod::simultaneous:
        status = CVodeSetNonlinearSolverSensSim(
            solver_memory_.get(), non_linear_solver_sens_->get()
        );
        break;
    case InternalSensitivityMethod::staggered1:
        status = CVodeSetNonlinearSolverSensStg1(
            solver_memory_.get(), non_linear_solver_sens_->get()
        );
        break;
    default:
        throw AmiException(
            "Unsupported internal sensitivity method selected: %d", ism_
        );
    }

    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSolver::setNonLinearSolverSens");
}

void CVodeSolver::set_non_linear_solver_b(int const which) const {
    int status = CVodeSetNonlinearSolverB(
        solver_memory_.get(), which, non_linear_solver_B_->get()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetNonlinearSolverB");
}

void CVodeSolver::set_user_data() const {
    int status = CVodeSetUserData(solver_memory_.get(), &user_data_);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetUserData");
}

void CVodeSolver::set_user_data_b(int const which) const {
    int status = CVodeSetUserDataB(solver_memory_.get(), which, &user_data_);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetUserDataB");
}

void CVodeSolver::set_max_num_steps(long const mxsteps) const {
    int status = CVodeSetMaxNumSteps(solver_memory_.get(), mxsteps);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetMaxNumSteps");
}

void CVodeSolver::set_stab_lim_det(int const stldet) const {
    int status = CVodeSetStabLimDet(solver_memory_.get(), stldet);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetStabLimDet");
}

void CVodeSolver::set_stab_lim_det_b(int const which, int const stldet) const {
    int status = CVodeSetStabLimDetB(solver_memory_.get(), which, stldet);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetStabLimDetB");
}

void CVodeSolver::set_id(Model const* /*model*/) const {}

void CVodeSolver::set_id_b(int /*which*/, Model const* /*model*/) const {}

void CVodeSolver::set_suppress_alg(bool const /*flag*/) const {}

void CVodeSolver::reset_state(void* ami_mem, const_N_Vector y0) const {

    auto cv_mem = static_cast<CVodeMem>(ami_mem);
    /* here we force the order in the next step to zero, and update the
     Nordsieck history array, this is largely copied from CVodeReInit with
     explanations from cvodes_impl.h
     */

    /* Set step parameters */

    /* current order */
    cv_mem->cv_q = 1;
    /* L = q + 1 */
    cv_mem->cv_L = 2;
    /* number of steps to wait before updating in q */
    cv_mem->cv_qwait = cv_mem->cv_L;
    /* last successful q value used                */
    cv_mem->cv_qu = 0;
    /* last successful h value used                */
    cv_mem->cv_hu = ZERO;
    /* tolerance scale factor                      */
    cv_mem->cv_tolsf = ONE;

    /* Initialize other integrator optional outputs */

    /* actual initial stepsize                     */
    cv_mem->cv_h0u = ZERO;
    /* step size to be used on the next step       */
    cv_mem->cv_next_h = ZERO;
    /* order to be used on the next step           */
    cv_mem->cv_next_q = 0;

    /* write updated state to Nordsieck history array  */
    N_VScale(ONE, const_cast<N_Vector>(y0), cv_mem->cv_zn[0]);
}

bool CVodeSolver::reinit_post_process_f(realtype const tnext) const {
    // The new initial state is set (see `reinit`). Store it for the adjoint
    // interpolation before `reInit_post_process` takes the first step, which
    // stores the next data point.
    if (store_post_discontinuity_point_) {
        store_post_discontinuity_point_ = false;
        if (static_cast<CVodeMem>(solver_memory_.get())->cv_adjMallocDone
            == SUNTRUE)
            store_post_discontinuity_point();
    }
    int const status
        = reInit_post_process(solver_memory_.get(), &t_, &x_, tnext);
    force_reinit_postprocess_F_ = false;

    return status == CV_ROOT_RETURN;
}

void CVodeSolver::reinit_post_process_b(realtype const tnext) const {
    realtype tBret;
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    auto ca_mem = cv_mem->cv_adj_mem;
    auto cvB_mem = ca_mem->cvB_mem;
    // loop over all backward problems
    while (cvB_mem != nullptr) {
        // store current backward problem in ca_mem to make it accessible in
        // adjoint rhs wrapper functions
        ca_mem->ca_bckpbCrt = cvB_mem;
        reInit_post_process(
            static_cast<void*>(cvB_mem->cv_mem), &tBret, &xB_, tnext
        );
        cvB_mem->cv_tout = tBret;
        cvB_mem = cvB_mem->cv_next;
    }
    force_reinit_postprocess_B_ = false;
}

int CVodeSolver::reInit_post_process(
    void* ami_mem, realtype* t, AmiVector* yout, realtype const tout
) const {
    auto cv_mem = static_cast<CVodeMem>(ami_mem);
    auto nst_tmp = cv_mem->cv_nst;
    cv_mem->cv_nst = 0;

    auto status = CVodeSetStopTime(cv_mem, tout);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetStopTime");

    status = CVode(ami_mem, tout, yout->get_nvector(), t, CV_ONE_STEP);

    // CV_TSTOP_RETURN: the next stop time (e.g. the next discontinuity to
    // be handled) lies within the first step after reinitialization.
    if (status != CV_SUCCESS && status != CV_ROOT_RETURN
        && status != CV_TSTOP_RETURN) {
        std::stringstream msg;
        msg << "tout: " << tout << ", t: " << *t << ".";
        throw CvodeException(status, "reInitPostProcess", msg.str().c_str());
    }

    cv_mem->cv_nst = nst_tmp + 1;
    if (cv_mem->cv_adjMallocDone == SUNTRUE) {
        /* add new step to history array, this is copied from CVodeF */
        auto ca_mem = cv_mem->cv_adj_mem;
        auto dt_mem = ca_mem->dt_mem;

        if (cv_mem->cv_nst % ca_mem->ca_nsteps == 0) {
            /* currently not implemented, we should never get here as we
             limit cv_mem->cv_nst < ca_mem->ca_nsteps, keeping this for
             future regression */
            throw CvodeException(AMICI_ERROR, "reInitPostProcess");
        }

        /* Load next point in dt_mem. As in CVodeF, the stored data belongs
         to the end of the internal step (cv_tn), not to the root time *t
         on a root return. */
        dt_mem[cv_mem->cv_nst % ca_mem->ca_nsteps]->t = cv_mem->cv_tn;
        if (ca_mem->ca_IMstore(
                cv_mem, dt_mem[cv_mem->cv_nst % ca_mem->ca_nsteps]
            )
            != CV_SUCCESS)
            throw CvodeException(CV_MEM_FAIL, "reInitPostProcess");

        /* Set t1 field of the current check point structure
         for the case in which there will be no future
         check points */
        ca_mem->ck_mem->ck_t1 = cv_mem->cv_tn;

        /* tfinal is now set to tn */
        ca_mem->ca_tfinal = cv_mem->cv_tn;
    }

    return status;
}

bool CVodeSolver::store_pre_discontinuity_point(realtype const t_disc) const {
    // Background: For adjoint sensitivity analysis, CVODES stores a data
    // point of the forward solution after each internal step, in
    // `ca_mem->dt_mem[cv_nst % ca_nsteps]`, where `cv_nst` is the number of
    // steps taken so far. Each data point holds the time `t`, the state `y`,
    // and, depending on the interpolation type, the time derivative `yd`
    // (Hermite) or the method order of the step that ended at this point
    // (polynomial). During backward integration, the forward solution at
    // time t in (t_{i-1}, t_i] is interpolated from data point i and
    // its predecessor(s).
    //
    // The interpolation data must not span the discontinuity. The last
    // stored point belongs to the end of the step in which the
    // discontinuity was located (cv_tn >= t_disc). Replace it by the
    // solution at t_disc.
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    auto ca_mem = cv_mem->cv_adj_mem;
    if (cv_mem->cv_nst % ca_mem->ca_nsteps == 0) {
        // This is the initial point, keep it. All forward data is kept in
        // a single check point (see adj_init), so this only happens before
        // the first step.
        return false;
    }
    if (t_disc > cv_mem->cv_tn || t_disc < cv_mem->cv_tn - cv_mem->cv_hu) {
        // Not a discontinuity within the last step, e.g., reinitialization
        // after pre-equilibration.
        return false;
    }
    // The data point stored at the end of the last step
    auto const dt_pnt = ca_mem->dt_mem[cv_mem->cv_nst % ca_mem->ca_nsteps];
    if (dt_pnt->t == t_disc) {
        // The last step ended exactly at the discontinuity, nothing to do
        return true;
    }

    // Overwrite the data point with the solution at t_disc. `CVodeGetDky`
    // evaluates the interpolating polynomial of the last step, which is
    // valid within that step, i.e., for t_disc in [cv_tn - cv_hu, cv_tn].
    N_Vector y;
    if (ca_mem->ca_IMtype == CV_HERMITE) {
        // Hermite: also replace the derivative (k=1)
        auto content = static_cast<CVhermiteDataMem>(dt_pnt->content);
        if (auto const status = CVodeGetDky(cv_mem, t_disc, 1, content->yd);
            status != CV_SUCCESS)
            throw CvodeException(status, "CVodeGetDky");
        y = content->y;
    } else {
        // Polynomial: only the state is replaced. The order of the last
        // step is kept, the preceding points are all before t_disc.
        y = static_cast<CVpolynomialDataMem>(dt_pnt->content)->y;
    }
    if (auto const status = CVodeGetDky(cv_mem, t_disc, 0, y);
        status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetDky");
    dt_pnt->t = t_disc;
    return true;
}

void CVodeSolver::store_post_discontinuity_point() const {
    // Add the post-discontinuity solution at the time of the discontinuity
    // (cv_tn), following the pre-discontinuity point at the same time (see
    // `store_pre_discontinuity_point` for the layout of the data points).
    // Backward integration then interpolates from the post-discontinuity
    // point and its successors for t > t_disc, and from the
    // pre-discontinuity point and its predecessors for t < t_disc.
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    auto ca_mem = cv_mem->cv_adj_mem;
    if ((cv_mem->cv_nst + 1) % ca_mem->ca_nsteps == 0) {
        // This would require a new check point (see reInit_post_process).
        // Skip the point, interpolation will span the discontinuity.
        // Only possible close to maxsteps (see adj_init).
        return;
    }
    // Storing the point follows `CVodeF` (cvodea.c), which stores a point
    // after each step, and `CVAhermiteStorePnt`/`CVApolynomialStorePnt`.
    // Forward sensitivities are not stored, since they are not computed
    // during forward integration for adjoint sensitivity analysis
    // (`ca_IMstoreSensi` is false).
    //
    // The data point index is derived from the step counter. Count the
    // new point as a step, so that the point stored after the next step
    // (`reInit_post_process`) follows it instead of overwriting it.
    ++cv_mem->cv_nst;
    auto const dt_pnt = ca_mem->dt_mem[cv_mem->cv_nst % ca_mem->ca_nsteps];
    // The data of a data point are allocated when it is first stored
    if (alloc_adj_data_point(cv_mem, dt_pnt) != CV_SUCCESS)
        throw CvodeException(CV_MEM_FAIL, "store_post_discontinuity_point");
    dt_pnt->t = cv_mem->cv_tn;
    // After `reinit`, the first column of the Nordsieck array, `cv_zn[0]`,
    // holds the new state.
    if (ca_mem->ca_IMtype == CV_HERMITE) {
        // Hermite: state and its derivative, i.e., the right-hand side, as
        // in `CVAhermiteStorePnt` for a point before the first step
        // (`cv_nst == 0`)
        auto content = static_cast<CVhermiteDataMem>(dt_pnt->content);
        N_VScale(ONE, cv_mem->cv_zn[0], content->y);
        if (cv_mem->cv_f(
                cv_mem->cv_tn, content->y, content->yd, cv_mem->cv_user_data
            )
            != 0)
            throw CvodeException(AMICI_ERROR, "store_post_discontinuity_point");
    } else {
        // Polynomial: interpolation for t in (t_{i-1}, t_i] uses point i and
        // as many predecessors as point i's order. With order 0 (instead of
        // the order of the last step, `cv_qu`, as in
        // `CVApolynomialStorePnt`), this point is not interpolated together
        // with the pre-discontinuity point.
        auto content = static_cast<CVpolynomialDataMem>(dt_pnt->content);
        N_VScale(ONE, cv_mem->cv_zn[0], content->y);
        content->order = 0;
    }
    // The stored forward data now end at this point. The end time of the
    // current check point and the final time of the forward integration
    // were set to the end of the last step (>= t_disc) and bound the times
    // for which the forward solution can be interpolated. As in `CVodeF`.
    ca_mem->ck_mem->ck_t1 = cv_mem->cv_tn;
    ca_mem->ca_tfinal = cv_mem->cv_tn;
    add_adj_discontinuity(cv_mem->cv_tn);
}

void CVodeSolver::reinit(
    realtype const t0, AmiVector const& yy0, AmiVector const& /*yp0*/
) const {
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    if (solver_was_called_F_ && cv_mem->cv_adjMallocDone == SUNTRUE) {
        // Reinitialization during forward integration with adjoint memory,
        // i.e., a discontinuity at t0. Fix the last stored data point while
        // the interpolating polynomial of the last step is still available.
        // The post-discontinuity point is stored in `reinit_post_process_f`.
        store_post_discontinuity_point_ = store_pre_discontinuity_point(t0);
    }
    cv_mem->cv_tn = t0;
    if (solver_was_called_F_)
        force_reinit_postprocess_F_ = true;
    x_.copy(yy0);
    reset_state(cv_mem, x_.get_nvector());
}

void CVodeSolver::sens_reinit(
    AmiVectorArray const& yyS0, AmiVectorArray const& /*ypS0*/
) const {
    if (computing_fsa())
        check_non_integrated_sensitivities(yyS0);

    if (!sens_initialized_) {
        return;
    }

    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    auto const nsens = gsl::narrow<int>(integrated_sens_idxs_.size());
    /* Initialize znS[0] in the history array */
    for (int is = 0; is < nsens; is++)
        cv_mem->cv_cvals[is] = ONE;
    if (solver_was_called_F_)
        force_reinit_postprocess_F_ = true;
    sx_.copy(yyS0);
    auto sx_integrated = get_integrated_sensitivities(sx_);
    int status = N_VScaleVectorArray(
        nsens, cv_mem->cv_cvals, sx_integrated.data(), cv_mem->cv_znS[0]
    );
    if (status != CV_SUCCESS)
        throw CvodeException(CV_VECTOROP_ERR, "CVodeSensReInit");
}

void CVodeSolver::reinit_b(
    int const which, realtype const tB0, AmiVector const& yyB0,
    AmiVector const& /*ypB0*/
) const {
    auto cv_memB = static_cast<CVodeMem>(
        CVodeGetAdjCVodeBmem(solver_memory_.get(), which)
    );
    if (solver_was_called_B_)
        force_reinit_postprocess_B_ = true;
    cv_memB->cv_tn = tB0;
    xB_.copy(yyB0);
    reset_state(cv_memB, xB_.get_nvector());
}

void CVodeSolver::sens_toggle_off() const {
    auto status = CVodeSensToggleOff(solver_memory_.get());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSensToggleOff");
    /* need to deallocate sensi memory, otherwise can't reenable */
    CVodeSensFree(solver_memory_.get());
    sens_initialized_ = false;
}

void CVodeSolver::reinit_quad_b(int which, AmiVector const& yQB0) const {
    auto cv_memB = static_cast<CVodeMem>(
        CVodeGetAdjCVodeBmem(solver_memory_.get(), which)
    );
    if (solver_was_called_B_)
        force_reinit_postprocess_B_ = true;
    xQB_.copy(yQB0);
    N_VScale(ONE, xQB_.get_nvector(), cv_memB->cv_znQ[0]);
}

void CVodeSolver::set_sens_params(
    realtype const* p, realtype const* pbar, int const* plist
) const {
    int status = CVodeSetSensParams(
        solver_memory_.get(), const_cast<realtype*>(p),
        const_cast<realtype*>(pbar), const_cast<int*>(plist)
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetSensParams");
}

void CVodeSolver::get_dky(realtype t, int k) const {
    int status = CVodeGetDky(solver_memory_.get(), t, k, dky_.get_nvector());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetDky");
}

void CVodeSolver::get_sens() const {
    realtype tDummy = 0;
    int status = CVodeGetSens(
        solver_memory_.get(), &tDummy, get_integrated_sensitivities(sx_).data()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetSens");
}

void CVodeSolver::get_sens_dky(realtype const t, int const k) const {
    int status = CVodeGetSensDky(
        solver_memory_.get(), t, k, get_integrated_sensitivities(sx_).data()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetSensDky");
}

void CVodeSolver::get_dky_b(
    realtype const t, int const k, int const which
) const {
    int status = CVodeGetDky(
        CVodeGetAdjCVodeBmem(solver_memory_.get(), which), t, k,
        dky_.get_nvector()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetDkyB");
}

void CVodeSolver::get_quad_b(int which) const {
    realtype tDummy = 0;
    int status = CVodeGetQuadB(
        solver_memory_.get(), which, &tDummy, xQB_.get_nvector()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetQuadB");
}

void CVodeSolver::get_quad(realtype& t) const {
    int status = CVodeGetQuad(solver_memory_.get(), &t, xQ_.get_nvector());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetQuad");
}

void CVodeSolver::get_quad_dky_b(
    realtype const t, int const k, int which
) const {
    int status = CVodeGetQuadDky(
        CVodeGetAdjCVodeBmem(solver_memory_.get(), which), t, k,
        xQB_.get_nvector()
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetQuadDkyB");
}

void CVodeSolver::get_quad_dky(realtype const t, int const k) const {
    int status = CVodeGetQuadDky(solver_memory_.get(), t, k, xQ_.get_nvector());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetQuadDky");
}

void CVodeSolver::adj_init() const {
    int status;
    if (get_adj_init_done()) {
        status = CVodeAdjReInit(solver_memory_.get());
    } else {
        status = CVodeAdjInit(
            solver_memory_.get(), static_cast<int>(maxsteps_ + 1),
            static_cast<int>(interp_type_)
        );
        if (status == CV_SUCCESS) {
            auto const cv_mem = static_cast<CVodeMem>(solver_memory_.get());
            allocate_adj_data_points_when_stored(cv_mem);
            select_adj_solution_side_at_discontinuities(cv_mem);
        }
        set_adj_init_done();
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeAdjInit");
}

void CVodeSolver::quad_init(AmiVector const& xQ0) const {
    int status;
    xQ_.copy(xQ0);
    if (get_quad_init_done()) {
        status = CVodeQuadReInit(
            solver_memory_.get(), const_cast<N_Vector>(xQ0.get_nvector())
        );
    } else {
        status
            = CVodeQuadInit(solver_memory_.get(), fqBdot_ss, xQ_.get_nvector());
        set_quad_init_done();
    }
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeQuadInit");
}

void CVodeSolver::allocate_solver_b(int* which) const {
    if (!solver_memory_B_.empty()) {
        *which = 0;
        return;
    }
    int status
        = CVodeCreateB(solver_memory_.get(), static_cast<int>(lmm_), which);
    if (*which + 1 > static_cast<int>(solver_memory_B_.size()))
        solver_memory_B_.resize(*which + 1);
    solver_memory_B_.at(*which)
        = std::unique_ptr<void, std::function<void(void*)>>(
            get_adj_b_mem(solver_memory_.get(), *which), [](void* /*ptr*/) {}
        );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeCreateB");
}

void CVodeSolver::set_ss_tolerances_b(
    int const which, realtype const relTolB, realtype const absTolB
) const {
    int status
        = CVodeSStolerancesB(solver_memory_.get(), which, relTolB, absTolB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSStolerancesB");
}

void CVodeSolver::quad_ss_tolerances_b(
    int const which, realtype const reltolQB, realtype const abstolQB
) const {
    int status = CVodeQuadSStolerancesB(
        solver_memory_.get(), which, reltolQB, abstolQB
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeQuadSStolerancesB");
}

void CVodeSolver::quad_ss_tolerances(
    realtype const reltolQB, realtype const abstolQB
) const {
    int status
        = CVodeQuadSStolerances(solver_memory_.get(), reltolQB, abstolQB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeQuadSStolerances");
}

void CVodeSolver::get_b(int const which) const {
    realtype tDummy = 0;
    int status
        = CVodeGetB(solver_memory_.get(), which, &tDummy, xB_.get_nvector());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetB");
}

int CVodeSolver::solve(realtype const tout, int const itask) const {
    if (force_reinit_postprocess_F_) {
        if (reinit_post_process_f(tout)) {
            // report that a genuine root was found
            solver_was_called_F_ = true;
            return CV_ROOT_RETURN;
        }
    }
    int status
        = CVode(solver_memory_.get(), tout, x_.get_nvector(), &t_, itask);
    if (status < 0) // status > 0 is okay and is used for e.g. root return
        throw IntegrationFailure(status, t_);
    solver_was_called_F_ = true;
    return status;
}

int CVodeSolver::solve_f(
    realtype const tout, int const itask, int* ncheckPtr
) const {
    if (force_reinit_postprocess_F_) {
        if (reinit_post_process_f(tout)) {
            // report that a genuine root was found
            solver_was_called_F_ = true;
            return CV_ROOT_RETURN;
        }
    }
    adj_data_point_alloc_failed = false;
    int status = CVodeF(
        solver_memory_.get(), tout, x_.get_nvector(), &t_, itask, ncheckPtr
    );
    if (adj_data_point_alloc_failed)
        throw CvodeException(CV_MEM_FAIL, "CVodeF");
    if (status < 0) // status > 0 is okay and is used for e.g. root return
        throw IntegrationFailure(status, t_);
    solver_was_called_F_ = true;
    return status;
}

void CVodeSolver::solve_b(realtype const tBout, int const itaskB) const {
    auto const cv_mem = static_cast<CVodeMem>(solver_memory_.get());
    auto const ca_mem
        = cv_mem->cv_adjMallocDone == SUNTRUE ? cv_mem->cv_adj_mem : nullptr;
    auto const cvB_mem = ca_mem ? ca_mem->cvB_mem : nullptr;

    // Evaluate the backward problems with the forward solution before a
    // discontinuity at the time they are integrated from, and after a
    // discontinuity at the time they are integrated to (see `adj_data_get`).
    if (cvB_mem) {
        auto const [before, after]
            = get_adj_discontinuities(cvB_mem->cv_mem->cv_tn, tBout);
        adj_solution_sides = {.before = before, .after = after};
    }
    auto const t_disc = adj_solution_sides.after;

    // `CVodeB` integrates the backward problems to `tBout` by steps that may
    // go beyond it, up to the start of the check point that holds the
    // forward solution, and interpolates their solution at `tBout`. A step
    // beyond a discontinuity of the forward solution would evaluate the
    // backward problems with the forward solution on the other side of it,
    // and the error test may then prevent any step from reaching `tBout`.
    // For this call, let the check point start at the discontinuity, so
    // that `CVodeB` stops there, and have CVODES return the solution at the
    // stop time, instead of that at the end of the last step, which is only
    // within rounding distance of it (see `CVodeSetInterpolateStopTime`).
    auto const ck_mem = ca_mem ? ca_mem->ck_mem : nullptr;
    bool const stop_at_disc = itaskB == CV_NORMAL && ck_mem
                              && ck_mem == ca_mem->ca_ckpntData
                              && t_disc > ck_mem->ck_t0;
    auto const ck_t0 = ck_mem ? ck_mem->ck_t0 : t_disc;
    auto const set_stop_at_disc = [&](bool const stop) {
        ck_mem->ck_t0 = stop ? t_disc : ck_t0;
        for (auto b = cvB_mem; b; b = b->cv_next)
            b->cv_mem->cv_tstopinterp = stop ? SUNTRUE : SUNFALSE;
    };
    auto const restore = gsl::finally([&] {
        adj_solution_sides = {};
        if (stop_at_disc)
            set_stop_at_disc(false);
    });
    if (stop_at_disc)
        set_stop_at_disc(true);

    if (force_reinit_postprocess_B_)
        reinit_post_process_b(tBout);
    int status = CVodeB(solver_memory_.get(), tBout, itaskB);
    // This does not seem to be documented, but CVodeB may also return
    // CV_TSTOP_RETURN
    // https://github.com/LLNL/sundials/issues/580
    if (status != CV_SUCCESS && status != CV_TSTOP_RETURN) {
        gsl_Expects(status < 0);
        throw IntegrationFailureB(status, tBout);
    }
    solver_was_called_B_ = true;
}

void CVodeSolver::set_max_num_steps_b(
    int const which, long const mxstepsB
) const {
    int status = CVodeSetMaxNumStepsB(solver_memory_.get(), which, mxstepsB);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetMaxNumStepsB");
}

void CVodeSolver::diag() const {
    int status = CVDiag(solver_memory_.get());
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVDiag");
}

void CVodeSolver::diag_b(int const which) const {
    int status = CVDiagB(solver_memory_.get(), which);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVDiagB");
}

void CVodeSolver::get_num_steps(void const* ami_mem, long int* numsteps) const {
    int status = CVodeGetNumSteps(const_cast<void*>(ami_mem), numsteps);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetNumSteps");
}

void CVodeSolver::get_num_rhs_evals(
    void const* ami_mem, long int* numrhsevals
) const {
    int status = CVodeGetNumRhsEvals(const_cast<void*>(ami_mem), numrhsevals);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetNumRhsEvals");
}

void CVodeSolver::get_num_err_test_fails(
    void const* ami_mem, long int* numerrtestfails
) const {
    int status
        = CVodeGetNumErrTestFails(const_cast<void*>(ami_mem), numerrtestfails);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetNumErrTestFails");
}

void CVodeSolver::get_num_non_lin_solv_conv_fails(
    void const* ami_mem, long int* numnonlinsolvconvfails
) const {
    int status = CVodeGetNumNonlinSolvConvFails(
        const_cast<void*>(ami_mem), numnonlinsolvconvfails
    );
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetNumNonlinSolvConvFails");
}

void CVodeSolver::get_last_order(void const* ami_mem, int* order) const {
    int status = CVodeGetLastOrder(const_cast<void*>(ami_mem), order);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeGetLastOrder");
}

void* CVodeSolver::get_adj_b_mem(void* ami_mem, int which) const {
    return CVodeGetAdjCVodeBmem(ami_mem, which);
}

void CVodeSolver::calc_ic(realtype const /*tout1*/) const {};

void CVodeSolver::calc_consistent_state(
    realtype const /*t*/, AmiVector& /*x*/, AmiVector& /*dx*/,
    realtype const /*tout1*/
) const {}

void CVodeSolver::
    calc_ic_b(int const /*which*/, realtype const /*tout1*/) const {};

void CVodeSolver::set_stop_time(realtype const tstop) const {
    int status = CVodeSetStopTime(solver_memory_.get(), tstop);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeSetStopTime");
}

void CVodeSolver::turn_off_root_finding() const {
    root_directions_.clear();
    int status = CVodeRootInit(solver_memory_.get(), 0, nullptr);
    if (status != CV_SUCCESS)
        throw CvodeException(status, "CVodeRootInit");
}

Model const* CVodeSolver::get_model() const {
    if (!solver_memory_)
        throw AmiException(
            "Solver has not been allocated, information is not "
            "available"
        );
    auto cv_mem = static_cast<CVodeMem>(solver_memory_.get());

    auto typed_udata = static_cast<user_data_type*>(cv_mem->cv_user_data);
    Expects(typed_udata);
    return typed_udata->first;
}

/**
 * @brief Jacobian of xdot with respect to states x
 * @param t timepoint
 * @param x Vector with the states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 **/
static int
fJ(realtype t, N_Vector x, N_Vector xdot, SUNMatrix J, void* user_data,
   N_Vector /*tmp1*/, N_Vector /*tmp2*/, N_Vector /*tmp3*/) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJ(t, x, xdot, J);
    return model->check_finite(J, ModelQuantity::J, t);
}

/**
 * @brief Jacobian of xBdot with respect to adjoint state xB
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 **/
static int
fJB(realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector /*tmp1B*/, N_Vector /*tmp2B*/,
    N_Vector /*tmp3B*/) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJB(t, x, xB, xBdot, JB);
    return model->check_finite(gsl::make_span(JB), ModelQuantity::JB, t);
}

/**
 * @brief J in sparse form (for sparse solvers from the SuiteSparse Package)
 * @param t timepoint
 * @param x Vector with the states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJSparse(
    realtype t, N_Vector x, N_Vector /*xdot*/, SUNMatrix J, void* user_data,
    N_Vector /*tmp1*/, N_Vector /*tmp2*/, N_Vector /*tmp3*/
) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJSparse(t, x, J);
    return model->check_finite(J, ModelQuantity::J, t);
}

/**
 * @brief JB in sparse form (for sparse solvers from the SuiteSparse Package)
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJSparseB(
    realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector /*tmp1B*/, N_Vector /*tmp2B*/, N_Vector /*tmp3B*/
) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJSparseB(t, x, xB, xBdot, JB);
    return model->check_finite(gsl::make_span(JB), ModelQuantity::JB, t);
}

/**
 * @brief J in banded form (for banded solvers)
 * @param t timepoint
 * @param x Vector with the states
 * @param xdot Vector with the right hand side
 * @param J Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJBand(
    realtype t, N_Vector x, N_Vector xdot, SUNMatrix J, void* user_data,
    N_Vector tmp1, N_Vector tmp2, N_Vector tmp3
) {
    return fJ(t, x, xdot, J, user_data, tmp1, tmp2, tmp3);
}

/**
 * @brief JB in banded form (for banded solvers)
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJBandB(
    realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, SUNMatrix JB,
    void* user_data, N_Vector tmp1B, N_Vector tmp2B, N_Vector tmp3B
) {
    return fJB(t, x, xB, xBdot, JB, user_data, tmp1B, tmp2B, tmp3B);
}

/**
 * @brief Matrix vector product of J with a vector v (for iterative solvers)
 * @param t timepoint
 * @param x Vector with the states
 * @param xdot Vector with the right hand side
 * @param v Vector with which the Jacobian is multiplied
 * @param Jv Vector to which the Jacobian vector product will be
 *written
 * @param user_data object with user input
 * @param tmp temporary storage vector
 * @return status flag indicating successful execution
 **/
static int
fJv(N_Vector v, N_Vector Jv, realtype t, N_Vector x, N_Vector /*xdot*/,
    void* user_data, N_Vector /*tmp*/) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJv(v, Jv, t, x);
    return model->check_finite(gsl::make_span(Jv), ModelQuantity::Jv, t);
}

/**
 * @brief Matrix vector product of JB with a vector v (for iterative solvers)
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param vB Vector with which the Jacobian is multiplied
 * @param JvB Vector to which the Jacobian vector product will be
 *written
 * @param user_data object with user input
 * @param tmpB temporary storage vector
 * @return status flag indicating successful execution
 **/
static int fJvB(
    N_Vector vB, N_Vector JvB, realtype t, N_Vector x, N_Vector xB,
    N_Vector /*xBdot*/, void* user_data, N_Vector /*tmpB*/
) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fJvB(vB, JvB, t, x, xB);
    return model->check_finite(gsl::make_span(JvB), ModelQuantity::JvB, t);
}

/**
 * @brief Event trigger function for events
 * @param t timepoint
 * @param x Vector with the states
 * @param root array with root function values
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
static int froot(realtype t, N_Vector x, realtype* root, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    if (model->ne != model->ne_solver) {
        // temporary buffer to store all root function values, not only the ones
        // tracked by the solver
        thread_local static std::vector<realtype> root_buffer(model->ne, 0.0);
        root_buffer.resize(model->ne);
        model->froot(t, x, root_buffer);
        std::copy_n(root_buffer.begin(), model->ne_solver, root);
    } else {
        model->froot(t, x, gsl::make_span<realtype>(root, model->ne_solver));
    }
    return model->check_finite(
        gsl::make_span<realtype>(root, model->ne_solver), ModelQuantity::root, t
    );
}

/**
 * @brief residual function of the ODE
 * @param t timepoint
 * @param x Vector with the states
 * @param xdot Vector with the right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
static int fxdot(realtype t, N_Vector x, N_Vector xdot, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);
    auto solver = dynamic_cast<CVodeSolver const*>(typed_udata->second);
    Expects(model);

    if (solver->time_exceeded(500)) {
        return AMICI_MAX_TIME_EXCEEDED;
    }

    model->fxdot(t, x, xdot);
    return model->check_finite(gsl::make_span(xdot), ModelQuantity::xdot, t);
}

/**
 * @brief Right hand side of differential equation for adjoint state xB
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
static int
fxBdot(realtype t, N_Vector x, N_Vector xB, N_Vector xBdot, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);
    auto solver = dynamic_cast<CVodeSolver const*>(typed_udata->second);
    Expects(model);

    if (solver->time_exceeded(500)) {
        return AMICI_MAX_TIME_EXCEEDED;
    }

    model->fxBdot(t, x, xB, xBdot);
    return model->check_finite(gsl::make_span(xBdot), ModelQuantity::xBdot, t);
}

/**
 * @brief Right hand side of integral equation for quadrature states qB
 * @param t timepoint
 * @param x Vector with the states
 * @param xB Vector with the adjoint states
 * @param qBdot Vector with the adjoint quadrature right hand side
 * @param user_data pointer to temp data object
 * @return status flag indicating successful execution
 */
static int
fqBdot(realtype t, N_Vector x, N_Vector xB, N_Vector qBdot, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fqBdot(t, x, xB, qBdot);
    return model->check_finite(gsl::make_span(qBdot), ModelQuantity::qBdot, t);
}

/**
 * @brief Right hand side of differential equation for adjoint state xB
 * when simulating in steadystate mode
 * @param t timepoint
 * @param xB Vector with the adjoint states
 * @param xBdot Vector with the adjoint right hand side
 * @param user_data object with user input
 * @return status flag indicating successful execution
 */
static int fxBdot_ss(realtype t, N_Vector xB, N_Vector xBdot, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fxBdot_ss(t, xB, xBdot);
    return model->check_finite(
        gsl::make_span(xBdot), ModelQuantity::xBdot_ss, t
    );
}

/**
 * @brief Right hand side of integral equation for quadrature states qB
 * when simulating in steadystate mode
 * @param t timepoint
 * @param xB Vector with the adjoint states
 * @param qBdot Vector with the adjoint quadrature right hand side
 * @param user_data pointer to temp data object
 * @return status flag indicating successful execution
 */
static int fqBdot_ss(realtype t, N_Vector xB, N_Vector qBdot, void* user_data) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);

    model->fqBdot_ss(t, xB, qBdot);
    return model->check_finite(
        gsl::make_span(qBdot), ModelQuantity::qBdot_ss, t
    );
}

/**
 * @brief JB in sparse form for steady state case
 * @param t timepoint
 * @param x Vector with the states
 * @param xBdot Vector with the adjoint right hand side
 * @param JB Matrix to which the Jacobian will be written
 * @param user_data object with user input
 * @param tmp1B temporary storage vector
 * @param tmp2B temporary storage vector
 * @param tmp3B temporary storage vector
 * @return status flag indicating successful execution
 */
static int fJSparseB_ss(
    realtype t, N_Vector /*x*/, N_Vector xBdot, SUNMatrix JB, void* user_data,
    N_Vector /*tmp1*/, N_Vector /*tmp2*/, N_Vector /*tmp3*/
) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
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
 * @param xdot Vector with the right hand side
 * @param ip index of the sensitivity among the integrated sensitivities
 * @param sx Vector with the state sensitivities
 * @param sxdot Vector with the sensitivity right hand side
 * @param user_data object with user input
 * @param tmp1 temporary storage vector
 * @param tmp2 temporary storage vector
 * @param tmp3 temporary storage vector
 * @return status flag indicating successful execution
 */
static int fsxdot(
    int /*Ns*/, realtype t, N_Vector x, N_Vector /*xdot*/, int ip, N_Vector sx,
    N_Vector sxdot, void* user_data, N_Vector /*tmp1*/, N_Vector /*tmp2*/
) {
    auto typed_udata = static_cast<CVodeSolver::user_data_type*>(user_data);
    Expects(typed_udata);
    auto model = dynamic_cast<Model_ODE*>(typed_udata->first);
    Expects(model);
    auto solver = dynamic_cast<CVodeSolver const*>(typed_udata->second);
    Expects(solver);

    // the integrated sensitivities are processed in ascending order
    model->fsxdot(
        t, x, solver->get_integrated_sensitivity_indices().at(ip), sx, sxdot,
        ip == 0
    );
    return model->check_finite(gsl::make_span(sxdot), ModelQuantity::sxdot, t);
}

bool operator==(CVodeSolver const& a, CVodeSolver const& b) {
    return static_cast<Solver const&>(a) == static_cast<Solver const&>(b);
}

} // namespace amici
