#include "amici/solver.h"

#include "amici/amici.h"
#include "amici/exception.h"
#include "amici/model.h"

#include <gsl/gsl-lite.hpp>
#include <sundials/sundials_context.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iterator>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace amici {
using std::isnan;

namespace {
/**
 * @brief Check a tolerance (or tolerance factor) passed to a setter.
 *
 * @param value Value to check.
 * @param name Name of the setting for the error message.
 * @param allow_nan Whether NaN ("not set") is accepted.
 * @param allow_inf Whether infinity is accepted.
 * @throws AmiException if `value` is not a non-negative number or not
 * accepted otherwise.
 */
void check_tolerance(
    double const value, char const* name, bool const allow_nan,
    bool const allow_inf = false
) {
    if (isnan(value) ? allow_nan
                     : value >= 0 && (allow_inf || std::isfinite(value)))
        return;

    throw AmiException(
        "%s must be a %snon-negative number%s, got %g.", name,
        allow_inf ? "" : "finite ", allow_nan ? " or NaN (not set)" : "", value
    );
}

/** Equality comparison treating NaN ("not set") as equal to NaN. */
bool equal_or_both_nan(realtype const a, realtype const b) {
    return a == b || (isnan(a) && isnan(b));
}

// The `is_valid` functions intentionally have no `default` case, so that
// -Wswitch flags enumerators that are not handled.

constexpr bool is_valid(Constraint const value) {
    switch (value) {
    case Constraint::none:
    case Constraint::non_negative:
    case Constraint::non_positive:
    case Constraint::positive:
    case Constraint::negative:
        return true;
    }
    return false;
}

constexpr bool is_valid(SensitivityOrder const value) {
    switch (value) {
    case SensitivityOrder::none:
    case SensitivityOrder::first:
    case SensitivityOrder::second:
        return true;
    }
    return false;
}

constexpr bool is_valid(SensitivityMethod const value) {
    switch (value) {
    case SensitivityMethod::none:
    case SensitivityMethod::forward:
    case SensitivityMethod::adjoint:
        return true;
    }
    return false;
}

constexpr bool is_valid(InternalSensitivityMethod const value) {
    switch (value) {
    case InternalSensitivityMethod::simultaneous:
    case InternalSensitivityMethod::staggered:
    case InternalSensitivityMethod::staggered1:
        return true;
    }
    return false;
}

constexpr bool is_valid(NewtonDampingFactorMode const value) {
    switch (value) {
    case NewtonDampingFactorMode::off:
    case NewtonDampingFactorMode::on:
        return true;
    }
    return false;
}

constexpr bool is_valid(LinearMultistepMethod const value) {
    switch (value) {
    case LinearMultistepMethod::adams:
    case LinearMultistepMethod::BDF:
        return true;
    }
    return false;
}

constexpr bool is_valid(NonlinearSolverIteration const value) {
    switch (value) {
    case NonlinearSolverIteration::fixedpoint:
    case NonlinearSolverIteration::newton:
        return true;
    }
    return false;
}

constexpr bool is_valid(LinearSolver const value) {
    switch (value) {
    case LinearSolver::dense:
    case LinearSolver::band:
    case LinearSolver::LAPACKDense:
    case LinearSolver::LAPACKBand:
    case LinearSolver::diag:
    case LinearSolver::SPGMR:
    case LinearSolver::SPBCG:
    case LinearSolver::SPTFQMR:
    case LinearSolver::KLU:
    case LinearSolver::SuperLUMT:
        return true;
    }
    return false;
}

constexpr bool is_valid(InterpolationType const value) {
    switch (value) {
    case InterpolationType::hermite:
    case InterpolationType::polynomial:
        return true;
    }
    return false;
}

constexpr bool is_valid(RDataReporting const value) {
    switch (value) {
    case RDataReporting::full:
    case RDataReporting::residuals:
    case RDataReporting::likelihood:
    case RDataReporting::observables_likelihood:
        return true;
    }
    return false;
}

/** Throw if `value` is not a valid enumerator. */
template <typename E> void check_enum(E const value, char const* name) {
    if (!is_valid(value))
        throw AmiException(
            "Invalid value %d for %s", static_cast<int>(value), name
        );
}

/** Check that all constraint values are valid for SUNDIALS. */
void check_constraints(std::vector<realtype> const& constraints) {
    for (auto const c : constraints) {
        // The range check avoids undefined behavior in the cast to int.
        if (!(std::abs(c) <= 1000 && c == std::trunc(c)
              && is_valid(static_cast<Constraint>(static_cast<int>(c)))))
            throw AmiException(
                "Invalid constraint value %g, must be one of 0, 1, -1, 2, -2.",
                c
            );
    }
}

} // namespace

/* Error handler passed to SUNDIALS. */
void wrapErrHandlerFn(
    [[maybe_unused]] int const line, char const* func, char const* file,
    char const* msg, SUNErrCode const err_code, void* err_user_data,
    [[maybe_unused]] SUNContext sunctx
) {
    constexpr int BUF_SIZE = 250;

    char msg_buffer[BUF_SIZE];
    char id_buffer[BUF_SIZE];
    static_assert(std::is_same_v<SUNErrCode, int>, "Must update format string");
    // for debug builds, include full file path and line numbers
#ifndef NDEBUG
    snprintf(msg_buffer, BUF_SIZE, "%s:%d: %s (%d)", file, line, msg, err_code);
#else
    snprintf(msg_buffer, BUF_SIZE, "%s", msg);
#endif
    // we need a matlab-compatible message ID
    // i.e. colon separated and only  [A-Za-z0-9_]
    // see https://mathworks.com/help/matlab/ref/mexception.html
    std::filesystem::path const path(file);
    auto file_stem = path.stem().string();

    // Error code to string. Remove 'AMICI_' prefix.
    auto err_code_str = simulation_status_to_str(err_code);
    constexpr std::string_view err_code_prefix = "AMICI_";
    if (err_code_str.substr(0, err_code_prefix.size()) == err_code_prefix)
        err_code_str = err_code_str.substr(err_code_prefix.size());

    snprintf(
        id_buffer, BUF_SIZE, "%s:%s:%s", file_stem.c_str(), func,
        err_code_str.c_str()
    );

    if (!err_user_data) {
        throw std::runtime_error("eh_data unset");
    }

    auto solver = static_cast<Solver const*>(err_user_data);
    solver->record_sundials_error(err_code, id_buffer, msg ? msg : "");
    if (solver->get_logger())
        solver->get_logger()->log(LogSeverity::debug, id_buffer, msg_buffer);
}

Solver::Solver(Solver const& other)
    : ism_(other.ism_)
    , lmm_(other.lmm_)
    , iter_(other.iter_)
    , interp_type_(other.interp_type_)
    , maxsteps_(other.maxsteps_)
    , maxtime_(other.maxtime_)
    , simulation_timer_(other.simulation_timer_)
    , constraints_(other.constraints_)
    , sensi_meth_(other.sensi_meth_)
    , sensi_meth_preeq_(other.sensi_meth_preeq_)
    , stldet_(other.stldet_)
    , ordering_(other.ordering_)
    , newton_maxsteps_(other.newton_maxsteps_)
    , newton_damping_factor_mode_(other.newton_damping_factor_mode_)
    , newton_damping_factor_lower_bound_(
          other.newton_damping_factor_lower_bound_
      )
    , linsol_(other.linsol_)
    , atol_(other.atol_)
    , rtol_(other.rtol_)
    , atol_fsa_(other.atol_fsa_)
    , rtol_fsa_(other.rtol_fsa_)
    , atolB_(other.atolB_)
    , rtolB_(other.rtolB_)
    , quad_atol_(other.quad_atol_)
    , quad_rtol_(other.quad_rtol_)
    , ss_tol_factor_(other.ss_tol_factor_)
    , ss_atol_(other.ss_atol_)
    , ss_rtol_(other.ss_rtol_)
    , ss_tol_sensi_factor_(other.ss_tol_sensi_factor_)
    , ss_atol_sensi_(other.ss_atol_sensi_)
    , ss_rtol_sensi_(other.ss_rtol_sensi_)
    , rdata_mode_(other.rdata_mode_)
    , newton_step_steadystate_conv_(other.newton_step_steadystate_conv_)
    , check_sensi_steadystate_conv_(other.check_sensi_steadystate_conv_)
    , max_nonlin_iters_(other.max_nonlin_iters_)
    , max_conv_fails_(other.max_conv_fails_)
    , max_step_size_(other.max_step_size_)
    , maxstepsB_(other.maxstepsB_)
    , sensi_(other.sensi_) {
    // update to our own context
    constraints_.set_ctx(sunctx_);
}

SUNContext Solver::get_sun_context() const { return sunctx_; }

void Solver::apply_max_num_steps() const {
    // set remaining steps, setMaxNumSteps only applies to a single call of
    // solve
    long int cursteps;
    get_num_steps(solver_memory_.get(), &cursteps);
    if (maxsteps_ <= cursteps)
        throw AmiException(
            "Reached maximum number of steps %ld before reaching "
            "tout at t=%g.",
            maxsteps_, t_
        );
    set_max_num_steps(maxsteps_ - cursteps);
}

void Solver::apply_max_num_steps_B() const {
    // set remaining steps, setMaxNumSteps only applies to a single call of
    // solve
    long int curstepsB;
    auto maxstepsB = (maxstepsB_ == 0) ? maxsteps_ * 100 : maxstepsB_;
    for (int i_mem_b = 0; i_mem_b < (int)solver_memory_B_.size(); ++i_mem_b) {
        if (solver_memory_B_.at(i_mem_b)) {
            get_num_steps(solver_memory_B_.at(i_mem_b).get(), &curstepsB);
            if (maxstepsB <= curstepsB)
                throw AmiException(
                    "Reached maximum number of steps %ld before "
                    "reaching tout at t=%g in backward "
                    "problem %i.",
                    maxstepsB, t_, i_mem_b
                );
            set_max_num_steps_b(i_mem_b, maxstepsB - curstepsB);
        }
    }
}

int Solver::run(realtype const tout) const {
    gsl_ExpectsDebug(std::isfinite(tout));

    set_stop_time(tout);
    CpuTimer const cpu_timer;
    int status = AMICI_SUCCESS;

    apply_max_num_steps();
    apply_root_directions();
    if (nx() > 0) {
        if (get_adj_init_done()) {
            status = solve_f(tout, AMICI_NORMAL, &ncheckPtr_);
        } else {
            status = solve(tout, AMICI_NORMAL);
        }
    } else {
        t_ = tout;
    }
    cpu_time_ += cpu_timer.elapsed_milliseconds();
    return status;
}

int Solver::step(realtype const tout) const {
    gsl_ExpectsDebug(std::isfinite(tout));

    int status = AMICI_SUCCESS;

    apply_max_num_steps();
    apply_root_directions();
    if (nx() > 0) {
        if (get_adj_init_done()) {
            status = solve_f(tout, AMICI_ONE_STEP, &ncheckPtr_);
        } else {
            status = solve(tout, AMICI_ONE_STEP);
        }
    } else {
        t_ = tout;
    }
    return status;
}

void Solver::apply_root_directions() const {
    auto const* model = user_data_.first;
    if (root_directions_.empty() || !model)
        return;
    auto const& h = model->get_model_state().h;
    for (int ie = 0; ie < gsl::narrow<int>(root_directions_.size()); ++ie)
        root_directions_[ie] = h.at(ie) > 0.0 ? -1 : 1;
    set_root_direction(root_directions_);
}

void Solver::run_b(realtype const tout) const {
    gsl_ExpectsDebug(std::isfinite(tout));

    CpuTimer cpu_timer;

    apply_max_num_steps_B();
    if (nx() > 0) {
        solve_b(tout, AMICI_NORMAL);
    }
    cpu_time_b_ += cpu_timer.elapsed_milliseconds();
    t_ = tout;
}

void Solver::setup(
    realtype const t0, Model* model, AmiVector const& x0, AmiVector const& dx0,
    AmiVectorArray const& sx0, AmiVectorArray const& sdx0
) const {
    if (nx() != model->nx_solver || nplist() != model->nplist()
        || nquad() != model->nJ * model->nplist()) {
        reset_mutable_memory(
            model->nx_solver, model->nplist(), model->nJ * model->nplist()
        );
    }
    /* Create solver memory object if necessary */
    allocate_solver();
    if (!solver_memory_)
        throw AmiException("Failed to allocated solver memory!");

    /* Clear diagnosis storage */
    reset_diagnosis();
    // any previous backward run is invalid after a new forward setup
    solver_was_called_B_ = false;

    /* Initialize CVodes/IDAs solver*/
    init(t0, x0, dx0);

    /* Apply stored tolerances to sundials solver */
    apply_tolerances();

    /* Set optional inputs */
    set_err_handler_fn();
    /* Attaches userdata */
    user_data_ = std::make_pair(model, this);
    set_user_data();
    /* activates stability limit detection */
    set_stab_lim_det(stldet_);

    root_init(model->ne_solver);
    // set from the Heaviside variables before integrating
    root_directions_.assign(model->ne_solver, 0);

    if (nx() == 0)
        return;

    initialize_linear_solver(model);
    initialize_non_linear_solver();

    if (sensi_ >= SensitivityOrder::first
        && sensi_meth_ > SensitivityMethod::none && model->nx_solver > 0) {
        auto const plist = model->get_parameter_list();
        if (sensi_meth_ == SensitivityMethod::forward)
            select_integrated_sensitivities(*model, sx0, sdx0);
        sens_init_1(sx0, sdx0);
        if (sensi_meth_ == SensitivityMethod::forward && !plist.empty()) {
            if (!integrated_sens_idxs_.empty()) {
                /* Set sensitivity analysis optional inputs */
                auto const par = model->get_unscaled_parameters();
                std::vector<int> plist_integrated;
                plist_integrated.reserve(integrated_sens_idxs_.size());
                for (auto const ip : integrated_sens_idxs_)
                    plist_integrated.push_back(plist.at(ip));

                /* Activate sensitivity calculations  and apply tolerances */
                initialize_non_linear_solver_sens();
                set_sens_params(par.data(), nullptr, plist_integrated.data());
                apply_tolerances_fsa();
            }
        } else {
            /* Allocate space for the adjoint computation */
            adj_init();
            // No forward solution is stored yet
            adj_discontinuities_.clear();
        }
    }

    set_id(model);
    set_suppress_alg(true);
    /* calculate consistent DAE initial conditions (no effect for ODE).
     * The first output time after t0 only sets the direction and scale of
     * the initial step for the computation; without one, use t0 + 1. */
    auto const& ts = model->get_timepoints();
    auto const tout1 = std::ranges::find_if(ts, [t0](realtype const t) {
        return std::isfinite(t) && t > t0;
    });
    calc_ic(tout1 != ts.end() ? *tout1 : t0 + 1.0);

    apply_max_nonlin_iters();
    apply_max_conv_fails();
    apply_max_step_size();

    apply_constraints();
}

void Solver::setup_b(
    int* which, realtype const tf, Model* model, AmiVector const& xB0,
    AmiVector const& dxB0, AmiVector const& xQB0
) const {
    if (!solver_memory_)
        throw AmiException(
            "Solver for the forward problem must be setup first"
        );

    /* allocate memory for the backward problem */
    allocate_solver_b(which);

    /* initialise states */
    b_init(*which, tf, xB0, dxB0);

    /* Attach user data */
    set_user_data_b(*which);

    if (nx() == 0)
        return;

    initialize_linear_solver_b(model, *which);
    initialize_non_linear_solver_b(*which);

    /* Initialise quadrature calculation */
    qb_init(*which, xQB0);

    apply_tolerances_asa(*which);
    apply_quad_tolerances_asa(*which);

    set_stab_lim_det_b(*which, stldet_);

    set_id_b(*which, model);
}

void Solver::setup_steady_state(
    realtype const t0, Model* model, AmiVector const& x0, AmiVector const& dx0,
    AmiVector const& xB0, AmiVector const& dxB0, AmiVector const& xQ0
) const {
    /* Initialize CVodes/IDAs solver with steadystate RHS function */
    init_steady_state(t0, x0, dx0);

    /* Allocate space for forward quadratures */
    quad_init(xQ0);

    /* Apply tolerances */
    apply_quad_tolerances();

    /* Check linear solver (works only with KLU atm) */
    if (linsol_ != LinearSolver::KLU)
        throw AmiException(
            "Backward steady state computation via integration "
            "is currently only implemented for KLU linear solver"
        );
    /* Set Jacobian function and initialize values */
    set_sparse_jac_fn_ss();
    model->write_steady_state_JB(t0, 0, x0, dx0, xB0, dxB0, xB0);
}

void Solver::update_and_reinit_states_and_sensitivities(Model* model) const {
    model->reinitialize(
        t_, x_, sx_, get_sensitivity_order() >= SensitivityOrder::first
    );

    reinit(t_, x_, dx_);
    if (get_sensitivity_order() >= SensitivityOrder::first
        && get_sensitivity_method() == SensitivityMethod::forward) {
        sens_reinit(sx_, sdx_);
    }
}

void Solver::reset_diagnosis() const {
    ns_.clear();
    nrhs_.clear();
    netf_.clear();
    nnlscf_.clear();
    order_.clear();

    nsB_.clear();
    nrhsB_.clear();
    netfB_.clear();
    nnlscfB_.clear();

    cpu_time_ = 0.0;
    cpu_time_b_ = 0.0;
    t_ = NAN;
}

void Solver::store_diagnosis() const {
    if (!solver_was_called_F_ || !solver_memory_) {
        ns_.push_back(0);
        nrhs_.push_back(0);
        netf_.push_back(0);
        nnlscf_.push_back(0);
        order_.push_back(0);
        return;
    }

    long int lnumber;
    get_num_steps(solver_memory_.get(), &lnumber);
    ns_.push_back(gsl::narrow<int>(lnumber));

    get_num_rhs_evals(solver_memory_.get(), &lnumber);
    nrhs_.push_back(gsl::narrow<int>(lnumber));

    get_num_err_test_fails(solver_memory_.get(), &lnumber);
    netf_.push_back(gsl::narrow<int>(lnumber));

    get_num_non_lin_solv_conv_fails(solver_memory_.get(), &lnumber);
    nnlscf_.push_back(gsl::narrow<int>(lnumber));

    int number;
    get_last_order(solver_memory_.get(), &number);
    order_.push_back(number);
}

void Solver::store_diagnosis_b(int const which) const {
    if (!solver_was_called_B_ || !solver_memory_B_.at(which)) {
        nsB_.push_back(0);
        nrhsB_.push_back(0);
        netfB_.push_back(0);
        nnlscfB_.push_back(0);
        return;
    }

    long int number;
    get_num_steps(solver_memory_B_.at(which).get(), &number);
    nsB_.push_back(gsl::narrow<int>(number));

    get_num_rhs_evals(solver_memory_B_.at(which).get(), &number);
    nrhsB_.push_back(gsl::narrow<int>(number));

    get_num_err_test_fails(solver_memory_B_.at(which).get(), &number);
    netfB_.push_back(gsl::narrow<int>(number));

    get_num_non_lin_solv_conv_fails(solver_memory_B_.at(which).get(), &number);
    nnlscfB_.push_back(gsl::narrow<int>(number));
}

void Solver::initialize_linear_solver(Model const* model) const {
    switch (linsol_) {

        /* DIRECT SOLVERS */

    case LinearSolver::dense:
        linear_solver_ = std::make_unique<SUNLinSolDense>(x_);
        set_linear_solver();
        set_dense_jac_fn();
        break;

    case LinearSolver::band:
        linear_solver_
            = std::make_unique<SUNLinSolBand>(x_, model->ubw, model->lbw);
        set_linear_solver();
        set_band_jac_fn();
        break;

    case LinearSolver::LAPACKDense:
    case LinearSolver::LAPACKBand:
        throw AmiException("Solver currently not supported!");

    case LinearSolver::diag:
        diag();
        set_dense_jac_fn();
        break;

        /* ITERATIVE SOLVERS */

    case LinearSolver::SPGMR:
        linear_solver_ = std::make_unique<SUNLinSolSPGMR>(x_);
        set_linear_solver();
        set_jac_times_vec_fn();
        break;

    case LinearSolver::SPBCG:
        linear_solver_ = std::make_unique<SUNLinSolSPBCGS>(x_);
        set_linear_solver();
        set_jac_times_vec_fn();
        break;

    case LinearSolver::SPTFQMR:
        linear_solver_ = std::make_unique<SUNLinSolSPTFQMR>(x_);
        set_linear_solver();
        set_jac_times_vec_fn();
        break;

        /* SPARSE SOLVERS */

    case LinearSolver::KLU:
        linear_solver_ = std::make_unique<SUNLinSolKLU>(
            x_, model->nnz, CSC_MAT,
            static_cast<SUNLinSolKLU::StateOrdering>(get_state_ordering())
        );
        set_linear_solver();
        set_sparse_jac_fn();
        break;

#ifdef SUNDIALS_SUPERLUMT
    case LinearSolver::SuperLUMT:
        // TODO state ordering
        linearSolver = std::make_unique<SUNLinSolSuperLUMT>(
            *x, model->nnz, CSC_MAT,
            static_cast<SUNLinSolSuperLUMT::StateOrdering>(getStateOrdering())
        );

        setLinearSolver();
        setSparseJacFn();
        break;
#endif
    default:
        throw AmiException(
            "Invalid choice of solver: %d", static_cast<int>(linsol_)
        );
    }
}

void Solver::initialize_non_linear_solver() const {
    switch (iter_) {
    case NonlinearSolverIteration::newton:
        non_linear_solver_
            = std::make_unique<SUNNonLinSolNewton>(x_.get_nvector());
        break;
    case NonlinearSolverIteration::fixedpoint:
        non_linear_solver_
            = std::make_unique<SUNNonLinSolFixedPoint>(x_.get_nvector());
        break;
    default:
        throw AmiException(
            "Invalid non-linear solver specified (%d).", static_cast<int>(iter_)
        );
    }

    set_non_linear_solver();
}

void Solver::initialize_linear_solver_b(
    Model const* model, int const which
) const {
    switch (linsol_) {
    /* DIRECT SOLVERS */
    case LinearSolver::dense:
        linear_solver_B_ = std::make_unique<SUNLinSolDense>(xB_);
        set_linear_solver_b(which);
        set_dense_jac_fn_b(which);
        break;

    case LinearSolver::band:
        linear_solver_B_
            = std::make_unique<SUNLinSolBand>(xB_, model->ubw, model->lbw);
        set_linear_solver_b(which);
        set_band_jac_fn_b(which);
        break;

    case LinearSolver::LAPACKDense:
    case LinearSolver::LAPACKBand:
        throw AmiException("Solver currently not supported!");

    case LinearSolver::diag:
        diag_b(which);
        set_dense_jac_fn_b(which);
        break;

        /* ITERATIVE SOLVERS */

    case LinearSolver::SPGMR:
        linear_solver_B_ = std::make_unique<SUNLinSolSPGMR>(xB_);
        set_linear_solver_b(which);
        set_jac_times_vec_fn_b(which);
        break;

    case LinearSolver::SPBCG:
        linear_solver_B_ = std::make_unique<SUNLinSolSPBCGS>(xB_);
        set_linear_solver_b(which);
        set_jac_times_vec_fn_b(which);
        break;

    case LinearSolver::SPTFQMR:
        linear_solver_B_ = std::make_unique<SUNLinSolSPTFQMR>(xB_);
        set_linear_solver_b(which);
        set_jac_times_vec_fn_b(which);
        break;

        /* SPARSE SOLVERS */

    case LinearSolver::KLU:
        linear_solver_B_ = std::make_unique<SUNLinSolKLU>(
            xB_, model->nnz, CSC_MAT,
            static_cast<SUNLinSolKLU::StateOrdering>(get_state_ordering())
        );
        set_linear_solver_b(which);
        set_sparse_jac_fn_b(which);
        break;
#ifdef SUNDIALS_SUPERLUMT
    case LinearSolver::SuperLUMT:
        linearSolverB = std::make_unique<SUNLinSolSuperLUMT>(
            *xB, model->nnz, CSC_MAT,
            static_cast<SUNLinSolSuperLUMT::StateOrdering>(getStateOrdering())
        );
        setLinearSolverB(which);
        setSparseJacFnB(which);
        break;
#endif
    default:
        throw AmiException(
            "Invalid choice of solver: %d", static_cast<int>(linsol_)
        );
    }
}

void Solver::initialize_non_linear_solver_b(int const which) const {
    switch (iter_) {
    case NonlinearSolverIteration::newton:
        non_linear_solver_B_
            = std::make_unique<SUNNonLinSolNewton>(xB_.get_nvector());
        break;
    case NonlinearSolverIteration::fixedpoint:
        non_linear_solver_B_
            = std::make_unique<SUNNonLinSolFixedPoint>(xB_.get_nvector());
        break;
    default:
        throw AmiException(
            "Invalid non-linear solver specified (%d).", static_cast<int>(iter_)
        );
    }

    set_non_linear_solver_b(which);
}

bool operator==(Solver const& a, Solver const& b) {
    if (typeid(a) != typeid(b))
        return false;

    return (a.interp_type_ == b.interp_type_) && (a.lmm_ == b.lmm_)
           && (a.iter_ == b.iter_) && (a.stldet_ == b.stldet_)
           && (a.ordering_ == b.ordering_)
           && (a.newton_maxsteps_ == b.newton_maxsteps_)
           && (a.newton_damping_factor_mode_ == b.newton_damping_factor_mode_)
           && (a.newton_damping_factor_lower_bound_
               == b.newton_damping_factor_lower_bound_)
           && (a.ism_ == b.ism_) && (a.linsol_ == b.linsol_)
           && (a.atol_ == b.atol_) && (a.rtol_ == b.rtol_)
           && (a.maxsteps_ == b.maxsteps_) && (a.maxstepsB_ == b.maxstepsB_)
           && (a.quad_atol_ == b.quad_atol_) && (a.quad_rtol_ == b.quad_rtol_)
           && (a.maxtime_ == b.maxtime_)
           && (a.ss_tol_factor_ == b.ss_tol_factor_)
           && equal_or_both_nan(a.ss_atol_, b.ss_atol_)
           && equal_or_both_nan(a.ss_rtol_, b.ss_rtol_)
           && (a.ss_tol_sensi_factor_ == b.ss_tol_sensi_factor_)
           && equal_or_both_nan(a.ss_atol_sensi_, b.ss_atol_sensi_)
           && equal_or_both_nan(a.ss_rtol_sensi_, b.ss_rtol_sensi_)
           && equal_or_both_nan(a.rtol_fsa_, b.rtol_fsa_)
           && equal_or_both_nan(a.atol_fsa_, b.atol_fsa_)
           && equal_or_both_nan(a.rtolB_, b.rtolB_)
           && equal_or_both_nan(a.atolB_, b.atolB_) && (a.sensi_ == b.sensi_)
           && (a.sensi_meth_ == b.sensi_meth_)
           && (a.sensi_meth_preeq_ == b.sensi_meth_preeq_)
           && (a.newton_step_steadystate_conv_
               == b.newton_step_steadystate_conv_)
           && (a.check_sensi_steadystate_conv_
               == b.check_sensi_steadystate_conv_)
           && (a.rdata_mode_ == b.rdata_mode_)
           && (a.max_conv_fails_ == b.max_conv_fails_)
           && (a.max_nonlin_iters_ == b.max_nonlin_iters_)
           && (a.max_step_size_ == b.max_step_size_)
           && (a.constraints_.get_vector() == b.constraints_.get_vector());
}

void Solver::apply_tolerances() const {
    if (!get_init_done())
        throw AmiException(
            "Solver instance was not yet set up, the "
            "tolerances cannot be applied yet!"
        );

    set_ss_tolerances(rtol_, atol_);
}

void Solver::apply_tolerances_fsa() const {
    if (!get_init_done())
        throw AmiException(
            "Solver instance was not yet set up, the "
            "tolerances cannot be applied yet!"
        );

    if (sensi_ < SensitivityOrder::first)
        return;

    if (nplist()) {
        std::vector<realtype> atols(nplist(), get_absolute_tolerance_fsa());
        set_sens_ss_tolerances(get_relative_tolerance_fsa(), atols.data());
        set_sens_err_con(true);
    }
}

void Solver::apply_tolerances_asa(int const which) const {
    if (!get_adj_init_done())
        throw AmiException(
            "Adjoint solver instance was not yet set up, the "
            "tolerances cannot be applied yet!"
        );

    if (sensi_ < SensitivityOrder::first)
        return;

    /* specify integration tolerances for backward problem */
    set_ss_tolerances_b(
        which, get_relative_tolerance_b(), get_absolute_tolerance_b()
    );
}

void Solver::apply_quad_tolerances_asa(int const which) const {
    if (!get_adj_init_done())
        throw AmiException(
            "Adjoint solver instance was not yet set up, the "
            "tolerances cannot be applied yet!"
        );

    if (sensi_ < SensitivityOrder::first)
        return;

    /* Enable Quadrature Error Control */
    set_quad_err_con_b(
        which, !std::isinf(quad_atol_) && !std::isinf(quad_rtol_)
    );

    quad_ss_tolerances_b(which, quad_rtol_, quad_atol_);
}

void Solver::apply_quad_tolerances() const {
    if (!get_quad_init_done())
        throw AmiException(
            "Quadratures were not initialized, the "
            "tolerances cannot be applied yet!"
        );

    if (sensi_ < SensitivityOrder::first)
        return;

    /* Enable Quadrature Error Control */
    set_quad_err_con(!std::isinf(quad_atol_) && !std::isinf(quad_rtol_));

    quad_ss_tolerances(quad_rtol_, quad_atol_);
}

void Solver::apply_sensitivity_tolerances() const {
    if (sensi_ < SensitivityOrder::first)
        return;

    if (sensi_meth_ == SensitivityMethod::forward && get_sens_init_done())
        apply_tolerances_fsa();
    else if (sensi_meth_ == SensitivityMethod::adjoint && get_adj_init_done()) {
        for (int iMem = 0; iMem < (int)solver_memory_B_.size(); ++iMem)
            apply_tolerances_asa(iMem);
    }
}

void Solver::apply_constraints() const {
    if (constraints_.size() != 0
        && gsl::narrow<int>(constraints_.size()) != nx()) {
        throw std::invalid_argument(
            "Constraints must have the same size as the state vector."
        );
    }
}

SensitivityMethod Solver::get_sensitivity_method() const { return sensi_meth_; }

SensitivityMethod Solver::get_sensitivity_method_pre_equilibration() const {
    return sensi_meth_preeq_;
}

void Solver::set_sensitivity_method(SensitivityMethod const sensi_meth) {
    check_enum(sensi_meth, "sensitivity_method");
    check_sensitivity_method(sensi_meth, false);
    this->sensi_meth_ = sensi_meth;
}

void Solver::set_sensitivity_method_pre_equilibration(
    SensitivityMethod const sensi_meth_preeq
) {
    check_enum(sensi_meth_preeq, "sensitivity_method_pre_equilibration");
    check_sensitivity_method(sensi_meth_preeq, true);
    sensi_meth_preeq_ = sensi_meth_preeq;
}

void Solver::check_sensitivity_method(
    SensitivityMethod const sensi_meth, bool const preequilibration
) const {
    if (rdata_mode_ == RDataReporting::residuals
        && sensi_meth == SensitivityMethod::adjoint)
        throw AmiException(
            "Adjoint Sensitivity Analysis is not compatible with"
            " only reporting residuals!"
        );
    if (!preequilibration && sensi_meth != sensi_meth_)
        reset_mutable_memory(nx(), nplist(), nquad());
}

void Solver::set_max_nonlin_iters(int const max_nonlin_iters) {
    if (max_nonlin_iters < 0)
        throw AmiException("max_nonlin_iters must be a non-negative number");

    max_nonlin_iters_ = max_nonlin_iters;
}

int Solver::get_max_nonlin_iters() const { return max_nonlin_iters_; }

void Solver::set_max_conv_fails(int const max_conv_fails) {
    if (max_conv_fails < 0)
        throw AmiException("max_conv_fails must be a non-negative number");

    max_conv_fails_ = max_conv_fails;
}

int Solver::get_max_conv_fails() const { return max_conv_fails_; }

void Solver::set_constraints(std::vector<realtype> const& constraints) {
    check_constraints(constraints);
    auto any_constraint
        = std::ranges::any_of(constraints, [](realtype x) { return x != 0.0; });

    if (!any_constraint) {
        // all-0 must be converted to empty, otherwise sundials will fail
        constraints_ = AmiVector(0, sunctx_);
        return;
    }

    constraints_ = AmiVector(constraints, sunctx_);
}

void Solver::set_max_step_size(realtype max_step_size) {
    if (!(max_step_size >= 0))
        throw AmiException(
            "max_step_size must be non-negative, got %g.", max_step_size
        );
    max_step_size_ = max_step_size;
}

realtype Solver::get_max_step_size() const { return max_step_size_; }

int Solver::get_newton_max_steps() const { return newton_maxsteps_; }

void Solver::set_newton_max_steps(int const newton_maxsteps) {
    if (newton_maxsteps < 0)
        throw AmiException("newton_maxsteps must be a non-negative number");
    newton_maxsteps_ = newton_maxsteps;
}

NewtonDampingFactorMode Solver::get_newton_damping_factor_mode() const {
    return newton_damping_factor_mode_;
}

void Solver::set_newton_damping_factor_mode(
    NewtonDampingFactorMode dampingFactorMode
) {
    check_enum(dampingFactorMode, "newton_damping_factor_mode");
    newton_damping_factor_mode_ = dampingFactorMode;
}

double Solver::get_newton_damping_factor_lower_bound() const {
    return newton_damping_factor_lower_bound_;
}

void Solver::set_newton_damping_factor_lower_bound(
    double const dampingFactorLowerBound
) {
    if (isnan(dampingFactorLowerBound))
        throw AmiException(
            "newton_damping_factor_lower_bound must not be NaN."
        );
    newton_damping_factor_lower_bound_ = dampingFactorLowerBound;
}

SensitivityOrder Solver::get_sensitivity_order() const { return sensi_; }

void Solver::set_sensitivity_order(SensitivityOrder const sensi) {
    check_enum(sensi, "sensitivity_order");
    if (sensi_ != sensi)
        reset_mutable_memory(nx(), nplist(), nquad());
    sensi_ = sensi;

    if (get_init_done())
        apply_sensitivity_tolerances();
}

double Solver::get_relative_tolerance() const {
    return static_cast<double>(rtol_);
}

void Solver::set_relative_tolerance(double const rtol) {
    check_tolerance(rtol, "rtol", false);

    rtol_ = static_cast<realtype>(rtol);

    if (get_init_done()) {
        apply_tolerances();
        apply_sensitivity_tolerances();
    }
}

double Solver::get_absolute_tolerance() const {
    return static_cast<double>(atol_);
}

void Solver::set_absolute_tolerance(double const atol) {
    check_tolerance(atol, "atol", false);

    atol_ = static_cast<realtype>(atol);

    if (get_init_done()) {
        apply_tolerances();
        apply_sensitivity_tolerances();
    }
}

double Solver::get_relative_tolerance_fsa() const {
    return static_cast<double>(isnan(rtol_fsa_) ? rtol_ : rtol_fsa_);
}

double Solver::get_relative_tolerance_fsa_raw() const {
    return static_cast<double>(rtol_fsa_);
}

void Solver::set_relative_tolerance_fsa(double const rtol) {
    check_tolerance(rtol, "rtol_fsa", true);

    rtol_fsa_ = static_cast<realtype>(rtol);

    if (get_init_done()) {
        apply_sensitivity_tolerances();
    }
}

double Solver::get_absolute_tolerance_fsa() const {
    return static_cast<double>(isnan(atol_fsa_) ? atol_ : atol_fsa_);
}

double Solver::get_absolute_tolerance_fsa_raw() const {
    return static_cast<double>(atol_fsa_);
}

void Solver::set_absolute_tolerance_fsa(double const atol) {
    check_tolerance(atol, "atol_fsa", true);

    atol_fsa_ = static_cast<realtype>(atol);

    if (get_init_done()) {
        apply_sensitivity_tolerances();
    }
}

double Solver::get_relative_tolerance_b() const {
    return static_cast<double>(isnan(rtolB_) ? rtol_ : rtolB_);
}

double Solver::get_relative_tolerance_b_raw() const {
    return static_cast<double>(rtolB_);
}

void Solver::set_relative_tolerance_b(double const rtol) {
    check_tolerance(rtol, "rtol_b", true);

    rtolB_ = static_cast<realtype>(rtol);

    if (get_init_done()) {
        apply_sensitivity_tolerances();
    }
}

double Solver::get_absolute_tolerance_b() const {
    return static_cast<double>(isnan(atolB_) ? atol_ : atolB_);
}

double Solver::get_absolute_tolerance_b_raw() const {
    return static_cast<double>(atolB_);
}

void Solver::set_absolute_tolerance_b(double const atol) {
    check_tolerance(atol, "atol_b", true);

    atolB_ = static_cast<realtype>(atol);

    if (get_init_done()) {
        apply_sensitivity_tolerances();
    }
}

double Solver::get_relative_tolerance_quadratures() const {
    return static_cast<double>(quad_rtol_);
}

void Solver::set_relative_tolerance_quadratures(double const rtol) {
    check_tolerance(rtol, "rtol_quad", false, true);

    quad_rtol_ = static_cast<realtype>(rtol);

    if (sensi_meth_ != SensitivityMethod::adjoint)
        return;

    for (int iMem = 0; iMem < (int)solver_memory_B_.size(); ++iMem)
        if (solver_memory_B_.at(iMem))
            apply_quad_tolerances_asa(iMem);
}

double Solver::get_absolute_tolerance_quadratures() const {
    return static_cast<double>(quad_atol_);
}

void Solver::set_absolute_tolerance_quadratures(double const atol) {
    check_tolerance(atol, "atol_quad", false, true);

    quad_atol_ = static_cast<realtype>(atol);

    if (sensi_meth_ != SensitivityMethod::adjoint)
        return;

    for (int iMem = 0; iMem < (int)solver_memory_B_.size(); ++iMem)
        if (solver_memory_B_.at(iMem))
            apply_quad_tolerances_asa(iMem);
}

double Solver::get_steady_state_tolerance_factor() const {
    return static_cast<double>(ss_tol_factor_);
}

void Solver::set_steady_state_tolerance_factor(double const factor) {
    check_tolerance(factor, "ss_tol_factor", false);

    ss_tol_factor_ = static_cast<realtype>(factor);
}

double Solver::get_relative_tolerance_steady_state() const {
    return static_cast<double>(
        isnan(ss_rtol_) ? rtol_ * ss_tol_factor_ : ss_rtol_
    );
}

double Solver::get_relative_tolerance_steady_state_raw() const {
    return static_cast<double>(ss_rtol_);
}

void Solver::set_relative_tolerance_steady_state(double const rtol) {
    check_tolerance(rtol, "rtol_ss", true);

    ss_rtol_ = static_cast<realtype>(rtol);
}

double Solver::get_absolute_tolerance_steady_state() const {
    return static_cast<double>(
        isnan(ss_atol_) ? atol_ * ss_tol_factor_ : ss_atol_
    );
}

double Solver::get_absolute_tolerance_steady_state_raw() const {
    return static_cast<double>(ss_atol_);
}

void Solver::set_absolute_tolerance_steady_state(double const atol) {
    check_tolerance(atol, "atol_ss", true);

    ss_atol_ = static_cast<realtype>(atol);
}

double Solver::get_steady_state_sensi_tolerance_factor() const {
    return static_cast<double>(ss_tol_sensi_factor_);
}

void Solver::set_steady_state_sensi_tolerance_factor(
    double const ss_tol_sensi_factor
) {
    check_tolerance(ss_tol_sensi_factor, "ss_tol_sensi_factor", false);

    ss_tol_sensi_factor_ = static_cast<realtype>(ss_tol_sensi_factor);
}

double Solver::get_relative_tolerance_steady_state_sensi() const {
    return static_cast<double>(
        isnan(ss_rtol_sensi_) ? rtol_ * ss_tol_sensi_factor_ : ss_rtol_sensi_
    );
}

double Solver::get_relative_tolerance_steady_state_sensi_raw() const {
    return static_cast<double>(ss_rtol_sensi_);
}

void Solver::set_relative_tolerance_steady_state_sensi(double const rtol) {
    check_tolerance(rtol, "rtol_ss_sensi", true);

    ss_rtol_sensi_ = static_cast<realtype>(rtol);
}

double Solver::get_absolute_tolerance_steady_state_sensi() const {
    return static_cast<double>(
        isnan(ss_atol_sensi_) ? atol_ * ss_tol_sensi_factor_ : ss_atol_sensi_
    );
}

double Solver::get_absolute_tolerance_steady_state_sensi_raw() const {
    return static_cast<double>(ss_atol_sensi_);
}

void Solver::set_absolute_tolerance_steady_state_sensi(double const atol) {
    check_tolerance(atol, "atol_ss_sensi", true);

    ss_atol_sensi_ = static_cast<realtype>(atol);
}

long int Solver::get_max_steps() const { return maxsteps_; }

double Solver::get_max_time() const { return maxtime_.count(); }

void Solver::set_max_time(double const maxtime) {
    if (!(maxtime >= 0))
        throw AmiException("max_time must be non-negative, got %g.", maxtime);
    maxtime_ = std::chrono::duration<double>(maxtime);
}

void Solver::start_timer() const { simulation_timer_.reset(); }

bool Solver::time_exceeded(int const interval) const {
    thread_local int eval_counter = 0;

    // 0 means infinite time
    if (maxtime_.count() == 0)
        return false;

    if (++eval_counter % interval)
        return false;

    eval_counter = 0;
    auto elapsed_s = simulation_timer_.elapsed_seconds();
    return std::chrono::duration<double>(elapsed_s) > maxtime_;
}

void Solver::set_max_steps(long int const maxsteps) {
    if (maxsteps <= 0)
        throw AmiException("maxsteps must be a positive number");

    maxsteps_ = maxsteps;
    if (get_adj_init_done())
        reset_mutable_memory(nx(), nplist(), nquad());
}

long int Solver::get_max_steps_backward_problem() const { return maxstepsB_; }

void Solver::set_max_steps_backward_problem(long int const maxsteps) {
    if (maxsteps < 0)
        throw AmiException("maxsteps must be a non-negative number");

    maxstepsB_ = maxsteps;
}

LinearMultistepMethod Solver::get_linear_multistep_method() const {
    return lmm_;
}

void Solver::set_linear_multistep_method(LinearMultistepMethod const lmm) {
    check_enum(lmm, "linear_multistep_method");
    if (solver_memory_)
        reset_mutable_memory(nx(), nplist(), nquad());
    lmm_ = lmm;
}

NonlinearSolverIteration Solver::get_non_linear_solver_iteration() const {
    return iter_;
}

void Solver::set_non_linear_solver_iteration(
    NonlinearSolverIteration const iter
) {
    check_enum(iter, "non_linear_solver_iteration");
    if (solver_memory_)
        reset_mutable_memory(nx(), nplist(), nquad());
    iter_ = iter;
}

InterpolationType Solver::get_interpolation_type() const {
    return interp_type_;
}

void Solver::set_interpolation_type(InterpolationType const interpType) {
    check_enum(interpType, "interpolation_type");
    if (!solver_memory_B_.empty())
        reset_mutable_memory(nx(), nplist(), nquad());
    interp_type_ = interpType;
}

int Solver::get_state_ordering() const { return ordering_; }

void Solver::set_state_ordering(int ordering) {
    ordering_ = ordering;
    if (solver_memory_ && linsol_ == LinearSolver::KLU) {
        auto klu = dynamic_cast<SUNLinSolKLU*>(linear_solver_.get());
        klu->set_ordering(static_cast<SUNLinSolKLU::StateOrdering>(ordering));
        klu = dynamic_cast<SUNLinSolKLU*>(linear_solver_B_.get());
        klu->set_ordering(static_cast<SUNLinSolKLU::StateOrdering>(ordering));
    }
#ifdef SUNDIALS_SUPERLUMT
    if (solverMemory && linsol == LinearSolver::SuperLUMT) {
        auto klu = dynamic_cast<SUNLinSolSuperLUMT*>(linearSolver.get());
        klu->setOrdering(
            static_cast<SUNLinSolSuperLUMT::StateOrdering>(ordering)
        );
        klu = dynamic_cast<SUNLinSolSuperLUMT*>(linearSolverB.get());
        klu->setOrdering(
            static_cast<SUNLinSolSuperLUMT::StateOrdering>(ordering)
        );
    }
#endif
}

bool Solver::get_stability_limit_flag() const { return stldet_; }

void Solver::set_stability_limit_flag(bool const stldet) {
    stldet_ = stldet;
    if (solver_memory_) {
        set_stab_lim_det(stldet);
        for (int iMem = 0; iMem < (int)solver_memory_B_.size(); ++iMem)
            if (solver_memory_B_.at(iMem))
                set_stab_lim_det_b(iMem, stldet);
    }
}

LinearSolver Solver::get_linear_solver() const { return linsol_; }

void Solver::set_linear_solver(LinearSolver const linsol) {
    check_enum(linsol, "linear_solver");
    if (solver_memory_)
        reset_mutable_memory(nx(), nplist(), nquad());
    linsol_ = linsol;
}

InternalSensitivityMethod Solver::get_internal_sensitivity_method() const {
    return ism_;
}

void Solver::set_internal_sensitivity_method(
    InternalSensitivityMethod const ism
) {
    check_enum(ism, "internal_sensitivity_method");
    if (solver_memory_)
        reset_mutable_memory(nx(), nplist(), nquad());
    ism_ = ism;
}

RDataReporting Solver::get_return_data_reporting_mode() const {
    return rdata_mode_;
}

void Solver::set_return_data_reporting_mode(RDataReporting const rdrm) {
    check_enum(rdrm, "return_data_reporting_mode");
    if (rdrm == RDataReporting::residuals
        && (sensi_meth_ == SensitivityMethod::adjoint
            || sensi_meth_preeq_ == SensitivityMethod::adjoint))
        throw AmiException(
            "Adjoint Sensitivity Analysis cannot report "
            "residuals!"
        );
    rdata_mode_ = rdrm;
}

void Solver::select_integrated_sensitivities(
    Model const& model, AmiVectorArray const& sx0, AmiVectorArray const& sdx0
) const {
    auto const& plist = model.get_parameter_list();
    auto const& stotal_cl = model.get_model_state().stotal_cl;
    auto const ncl = model.ncl();
    if (stotal_cl.size()
        != static_cast<std::size_t>(ncl) * static_cast<std::size_t>(model.np()))
        throw AmiException(
            "Sensitivities of the conservation law totals are not "
            "available. The model was not initialized for sensitivity "
            "analysis."
        );
    auto const is_nonzero = [](realtype const value) { return value != 0.0; };

    std::vector<int> idxs;
    for (int ip = 0; ip < gsl::narrow<int>(plist.size()); ++ip) {
        // sensitivities of the totals of the conservation laws w.r.t. the
        // model parameter
        auto const stcl_begin = stotal_cl.begin() + plist[ip] * ncl;
        if (!model.is_output_parameter(plist[ip])
            || std::ranges::any_of(sx0[ip].get_vector(), is_nonzero)
            || std::ranges::any_of(sdx0[ip].get_vector(), is_nonzero)
            || std::any_of(stcl_begin, stcl_begin + ncl, is_nonzero)) {
            idxs.push_back(ip);
        }
    }

    // The number of sensitivities can only be changed by re-allocating the
    // sensitivity-related solver memory.
    if (sens_initialized_ && idxs.size() != integrated_sens_idxs_.size())
        sens_toggle_off();

    integrated_sens_idxs_ = std::move(idxs);
}

std::vector<N_Vector>
Solver::get_integrated_sensitivities(AmiVectorArray& sx) const {
    std::vector<N_Vector> integrated;
    integrated.reserve(integrated_sens_idxs_.size());
    for (auto const ip : integrated_sens_idxs_)
        integrated.push_back(sx.get_nvector(ip));
    return integrated;
}

void Solver::check_non_integrated_sensitivities(
    AmiVectorArray const& sx
) const {
    auto next_integrated = integrated_sens_idxs_.begin();
    for (int ip = 0; ip < sx.size(); ++ip) {
        if (next_integrated != integrated_sens_idxs_.end()
            && *next_integrated == ip) {
            ++next_integrated;
            continue;
        }
        if (std::ranges::any_of(sx[ip].get_vector(), [](realtype const value) {
                return value != 0.0;
            })) {
            throw AmiException(
                "The state sensitivities with respect to the parameter at "
                "index %d of the parameter list are non-zero, but are not "
                "integrated, because the model state was determined to be "
                "independent of this parameter. This is a bug in AMICI, "
                "please report it.",
                ip
            );
        }
    }
}

std::vector<int> const& Solver::get_integrated_sensitivity_indices() const {
    return integrated_sens_idxs_;
}

void Solver::initialize_non_linear_solver_sens() const {
    auto const nsens = gsl::narrow<int>(integrated_sens_idxs_.size());
    switch (iter_) {
    case NonlinearSolverIteration::newton:
        switch (ism_) {
        case InternalSensitivityMethod::staggered:
            // sensitivities only
            non_linear_solver_sens_
                = std::make_unique<SUNNonLinSolNewton>(nsens, x_.get_nvector());
            break;
        case InternalSensitivityMethod::simultaneous:
            // states and sensitivities
            non_linear_solver_sens_ = std::make_unique<SUNNonLinSolNewton>(
                1 + nsens, x_.get_nvector()
            );
            break;
        case InternalSensitivityMethod::staggered1:
            non_linear_solver_sens_
                = std::make_unique<SUNNonLinSolNewton>(x_.get_nvector());
            break;
        default:
            throw AmiException(
                "Unsupported internal sensitivity method selected: %d", ism_
            );
        }
        break;
    case NonlinearSolverIteration::fixedpoint:
        switch (ism_) {
        case InternalSensitivityMethod::staggered:
            // sensitivities only
            non_linear_solver_sens_ = std::make_unique<SUNNonLinSolFixedPoint>(
                nsens, x_.get_nvector()
            );
            break;
        case InternalSensitivityMethod::simultaneous:
            // states and sensitivities
            non_linear_solver_sens_ = std::make_unique<SUNNonLinSolFixedPoint>(
                1 + nsens, x_.get_nvector()
            );
            break;
        case InternalSensitivityMethod::staggered1:
            non_linear_solver_sens_
                = std::make_unique<SUNNonLinSolFixedPoint>(x_.get_nvector());
            break;
        default:
            throw AmiException(
                "Unsupported internal sensitivity method selected: %d", ism_
            );
        }
        break;
    default:
        throw AmiException(
            "Invalid non-linear solver specified (%d).", static_cast<int>(iter_)
        );
    }

    set_non_linear_solver_sens();
}

void Solver::record_sundials_error(
    int const code, char const* identifier, char const* message
) const {
    // Warnings have positive codes. Limit the number of stored errors, in
    // case some SUNDIALS function reports errors repeatedly.
    if (code >= 0 || sundials_errors_.size() >= 10)
        return;
    // Called from SUNDIALS' C code: don't let exceptions propagate.
    try {
        sundials_errors_.emplace_back(
            code, std::string("[") + identifier + "] " + message
        );
    } catch (...) {
    }
}

void Solver::clear_sundials_errors() const { sundials_errors_.clear(); }

std::string Solver::get_sundials_error_message(int const code) const {
    for (auto const& [error_code, message] : sundials_errors_) {
        if (error_code == code)
            return message;
    }
    // Some failures are reported with a different code than the one
    // returned, e.g., `CV_FWD_FAIL` from `CVodeB` after a failure of the
    // forward re-integration. All recorded errors stem from the failed call.
    if (!sundials_errors_.empty())
        return sundials_errors_.front().second;
    return {};
}

void Solver::set_err_handler_fn() const {
    SUNContext_ClearErrHandlers(sunctx_);
    auto sunerr = SUNContext_PushErrHandler(
        sunctx_, wrapErrHandlerFn,
        reinterpret_cast<void*>(const_cast<Solver*>(this))
    );
    if (sunerr)
        throw AmiException(
            "Error setting error handler function: %s", SUNGetErrMsg(sunerr)
        );
}

int Solver::nplist() const { return sx_.size(); }

int Solver::nx() const { return x_.size(); }

int Solver::nquad() const { return xQB_.size(); }

bool Solver::get_init_done() const { return initialized_; }

bool Solver::get_sens_init_done() const { return sens_initialized_; }

bool Solver::get_adj_init_done() const { return adj_initialized_; }

void Solver::add_adj_discontinuity(realtype const t) const {
    // Reinitializing the forward problem more than once at the same time
    // adds a single discontinuity
    if (adj_discontinuities_.empty() || adj_discontinuities_.back() < t)
        adj_discontinuities_.push_back(t);
}

realtype Solver::select_adj_solution_sides(
    realtype const tB, realtype const tBout
) const {
    auto const& discs = adj_discontinuities_;
    auto const next = std::ranges::upper_bound(discs, tBout);
    adj_solution_before_
        = std::ranges::binary_search(discs, tB) ? tB : std::nan("");
    adj_solution_after_ = next != discs.begin() && *std::prev(next) < tB
                              ? *std::prev(next)
                              : std::nan("");
    return adj_solution_after_;
}

void Solver::reset_adj_solution_sides() const {
    adj_solution_before_ = std::nan("");
    adj_solution_after_ = std::nan("");
}

realtype Solver::get_adj_interpolation_time(realtype const t) const {
    constexpr auto inf = std::numeric_limits<realtype>::infinity();
    if (t == adj_solution_before_)
        return std::nextafter(t, -inf);
    if (t == adj_solution_after_)
        return std::nextafter(t, inf);
    return std::nan("");
}

bool Solver::get_init_done_b(int const which) const {
    return static_cast<int>(initializedB_.size()) > which
           && initializedB_.at(which);
}

bool Solver::get_quad_init_done_b(int const which) const {
    return static_cast<int>(initializedQB_.size()) > which
           && initializedQB_.at(which);
}

bool Solver::get_quad_init_done() const { return quad_initialized_; }

void Solver::set_init_done() const { initialized_ = true; }

void Solver::set_sens_init_done() const { sens_initialized_ = true; }

void Solver::set_adj_init_done() const { adj_initialized_ = true; }

void Solver::set_init_done_b(int const which) const {
    if (which >= static_cast<int>(initializedB_.size()))
        initializedB_.resize(which + 1, false);
    initializedB_.at(which) = true;
}

void Solver::set_quad_init_done_b(int const which) const {
    if (which >= static_cast<int>(initializedQB_.size()))
        initializedQB_.resize(which + 1, false);
    initializedQB_.at(which) = true;
}

void Solver::set_quad_init_done() const { quad_initialized_ = true; }

void Solver::switch_forward_sensis_off() const { sens_toggle_off(); }

realtype Solver::get_cpu_time() const { return cpu_time_; }

realtype Solver::get_cpu_time_b() const { return cpu_time_b_; }

void Solver::reset_mutable_memory(
    int const nx, int const nplist, int const nquad
) const {
    solver_memory_ = nullptr;
    initialized_ = false;
    adj_initialized_ = false;
    sens_initialized_ = false;
    integrated_sens_idxs_.clear();
    quad_initialized_ = false;
    solver_was_called_F_ = false;
    solver_was_called_B_ = false;

    x_ = AmiVector(nx, sunctx_);
    dx_ = AmiVector(nx, sunctx_);
    sx_ = AmiVectorArray(nx, nplist, sunctx_);
    sdx_ = AmiVectorArray(nx, nplist, sunctx_);

    dky_ = AmiVector(nx, sunctx_);

    xB_ = AmiVector(nx, sunctx_);
    dxB_ = AmiVector(nx, sunctx_);
    xQB_ = AmiVector(nquad, sunctx_);
    xQ_ = AmiVector(nx, sunctx_);

    solver_memory_B_.clear();
    initializedB_.clear();
    initializedQB_.clear();
}

void Solver::write_solution(
    realtype& t, AmiVector& x, AmiVector& dx, AmiVectorArray& sx, AmiVector& xQ
) const {
    t = get_t();
    if (quad_initialized_)
        xQ.copy(get_quadrature(t));
    if (sens_initialized_)
        sx.copy(get_state_sensitivity(t));
    x.copy(get_state(t));
    dx.copy(get_derivative_state(t));
}

void Solver::write_solution(
    realtype& t, AmiVector& x, AmiVector& dx, AmiVectorArray& sx
) const {
    t = get_t();
    if (sens_initialized_)
        sx.copy(get_state_sensitivity(t));
    x.copy(get_state(t));
    dx.copy(get_derivative_state(t));
}

void Solver::write_solution(SolutionState& sol) const {
    sol.t = get_t();
    if (sens_initialized_)
        sol.sx.copy(get_state_sensitivity(sol.t));
    sol.x.copy(get_state(sol.t));
    sol.dx.copy(get_derivative_state(sol.t));
}

void Solver::write_solution(realtype const t, SolutionState& sol) const {
    sol.t = t;
    if (sens_initialized_)
        sol.sx.copy(get_state_sensitivity(sol.t));
    sol.x.copy(get_state(sol.t));
    sol.dx.copy(get_derivative_state(sol.t));
}

void Solver::write_solution_b(
    realtype& t, AmiVector& xB, AmiVector& dxB, AmiVector& xQB, int const which
) const {
    t = get_t();
    xB.copy(get_adjoint_state(which, t));
    dxB.copy(get_adjoint_derivative_state(which, t));
    xQB.copy(get_adjoint_quadrature(which, t));
}

AmiVector const& Solver::get_state(realtype const t) const {
    if (t == t_)
        return x_;

    if (solver_was_called_F_)
        get_dky(t, 0);

    return dky_;
}

AmiVector const& Solver::get_derivative_state(realtype const t) const {
    if (t == t_)
        return dx_;

    if (solver_was_called_F_)
        get_dky(t, 1);

    return dky_;
}

AmiVectorArray const& Solver::get_state_sensitivity(realtype const t) const {
    if (sens_initialized_ && solver_was_called_F_) {
        if (t == t_) {
            get_sens();
        } else {
            get_sens_dky(t, 0);
        }
    }
    return sx_;
}

AmiVector const&
Solver::get_adjoint_state(int const which, realtype const t) const {
    if (adj_initialized_) {
        if (solver_was_called_B_) {
            if (t == t_) {
                get_b(which);
                return xB_;
            }
            get_dky_b(t, 0, which);
        }
    } else {
        dky_.zero();
    }
    return dky_;
}

AmiVector const&
Solver::get_adjoint_derivative_state(int const which, realtype const t) const {
    if (adj_initialized_) {
        if (solver_was_called_B_) {
            if (t == t_) {
                get_b(which);
                return dxB_;
            }
            get_dky_b(t, 1, which);
        }
    } else {
        dky_.zero();
    }
    return dky_;
}

AmiVector const&
Solver::get_adjoint_quadrature(int const which, realtype const t) const {
    if (adj_initialized_) {
        if (solver_was_called_B_) {
            if (t == t_) {
                get_quad_b(which);
                return xQB_;
            }
            get_quad_dky_b(t, 0, which);
        }
    } else {
        xQB_.zero();
    }
    return xQB_;
}

AmiVector const& Solver::get_quadrature(realtype t) const {
    if (quad_initialized_) {
        if (solver_was_called_F_) {
            if (t == t_) {
                get_quad(t);
                return xQ_;
            }
            get_quad_dky(t, 0);
        }
    } else {
        xQ_.zero();
    }
    return xQ_;
}

realtype Solver::get_t() const { return t_; }
} // namespace amici
