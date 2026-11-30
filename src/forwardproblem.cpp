#include "amici/forwardproblem.h"

#include "amici/edata.h"
#include "amici/exception.h"
#include "amici/misc.h"
#include "amici/model.h"
#include "amici/rdata.h"
#include "amici/solver.h"
#include "amici/steadystateproblem.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <span>

namespace amici {

namespace {

/**
 * @brief Time derivative of the states of a DAE, including the algebraic
 * states.
 *
 * The derivatives of the algebraic states in `dx` are not necessarily
 * consistent, e.g., after event assignments. They are computed from the
 * time derivative of the algebraic equations, `0 = df_a/dt + df_a/dx_d dx_d
 * + df_a/dx_a dx_a`, with finite differences. This requires an index-1 DAE;
 * if `df_a/dx_a` is singular or not finite, `xdot` is left unchanged.
 *
 * @param model Model
 * @param t timepoint
 * @param x consistent state
 * @param xdot time derivative of the states, with consistent derivatives of
 * the differential states, whose entries for the algebraic states are
 * replaced if the algebraic equations can be solved for them
 * @param rtol relative tolerance
 * @param atol absolute tolerance
 */
void set_algebraic_state_derivatives(
    Model& model, realtype const t, AmiVector const& x, AmiVector& xdot,
    realtype const rtol, realtype const atol
) {
    auto const& id_list = model.get_id_list();
    std::vector<int> ia;
    for (int ix = 0; ix < x.size(); ++ix) {
        if (id_list.at(ix) == 0.0)
            ia.push_back(ix);
    }
    auto const na = gsl::narrow<int>(ia.size());
    if (na == 0)
        return;

    constexpr auto eps = std::numeric_limits<realtype>::epsilon();
    // The algebraic equations do not depend on `dx`.
    AmiVector const dx_none(x.size(), x.get_ctx());
    AmiVector xp(x);
    AmiVector res_fwd(x.size(), x.get_ctx());
    AmiVector res_bwd(x.size(), x.get_ctx());

    // b = df_a/dt + df_a/dx_d dx_d, with a step that is small compared to
    // the time scales of the differential states
    std::vector<realtype> b(na);
    realtype x_max = 0.0;
    for (int ix = 0; ix < x.size(); ++ix)
        x_max = std::max(x_max, std::abs(x[ix]));
    auto dt = std::cbrt(eps) * std::max(std::abs(t), 1.0);
    for (int ix = 0; ix < x.size(); ++ix) {
        auto const x_scale = std::abs(x[ix]) + rtol * x_max + atol;
        if (id_list.at(ix) != 0.0
            && dt * std::abs(xdot[ix]) > std::cbrt(eps) * x_scale)
            dt = std::cbrt(eps) * x_scale / std::abs(xdot[ix]);
    }
    // resolvable in `t`
    dt = std::max(dt, 64 * eps * std::max(std::abs(t), 1.0));
    for (int ix = 0; ix < x.size(); ++ix)
        xp[ix] = x[ix] + (id_list.at(ix) == 0.0 ? 0.0 : dt * xdot[ix]);
    model.fxdot(t + dt, xp, dx_none, res_fwd);
    for (int ix = 0; ix < x.size(); ++ix)
        xp[ix] = x[ix] - (id_list.at(ix) == 0.0 ? 0.0 : dt * xdot[ix]);
    model.fxdot(t - dt, xp, dx_none, res_bwd);
    for (int i = 0; i < na; ++i)
        b[i] = (res_fwd[ia[i]] - res_bwd[ia[i]]) / (2 * dt);

    // A = df_a/dx_a, column-wise
    std::vector<realtype> A(na * na);
    xp.copy(x);
    for (int j = 0; j < na; ++j) {
        auto const x_ref
            = std::abs(x[ia[j]]) + (rtol > 0.0 ? atol / rtol : atol);
        auto const dxa = std::cbrt(eps) * (x_ref > 0.0 ? x_ref : 1.0);
        xp[ia[j]] = x[ia[j]] + dxa;
        model.fxdot(t, xp, dx_none, res_fwd);
        xp[ia[j]] = x[ia[j]] - dxa;
        model.fxdot(t, xp, dx_none, res_bwd);
        xp[ia[j]] = x[ia[j]];
        for (int i = 0; i < na; ++i)
            A[i * na + j] = (res_fwd[ia[i]] - res_bwd[ia[i]]) / (2 * dxa);
    }

    // solve A dx_a = -b by Gaussian elimination with partial pivoting
    for (int k = 0; k < na; ++k) {
        int piv = k;
        for (int i = k + 1; i < na; ++i) {
            if (std::abs(A[i * na + k]) > std::abs(A[piv * na + k]))
                piv = i;
        }
        if (!(std::abs(A[piv * na + k]) > 0.0))
            return; // not solvable for the algebraic states
        if (piv != k) {
            for (int j = 0; j < na; ++j)
                std::swap(A[k * na + j], A[piv * na + j]);
            std::swap(b[k], b[piv]);
        }
        for (int i = k + 1; i < na; ++i) {
            auto const f = A[i * na + k] / A[k * na + k];
            for (int j = k; j < na; ++j)
                A[i * na + j] -= f * A[k * na + j];
            b[i] -= f * b[k];
        }
    }
    std::vector<realtype> dxa(na);
    for (int i = na - 1; i >= 0; --i) {
        auto sum = -b[i];
        for (int j = i + 1; j < na; ++j)
            sum -= A[i * na + j] * dxa[j];
        dxa[i] = sum / A[i * na + i];
    }
    for (int i = 0; i < na; ++i)
        xdot[ia[i]] = dxa[i];
}

/**
 * @brief Time tolerance of the root-finding, at least the resolution of `t`.
 * @param solver Solver
 * @param t Current time.
 * @return Time tolerance.
 */
realtype root_time_tolerance(Solver const& solver, realtype const t) {
    return std::max(
        solver.get_root_time_tolerance(),
        100 * std::numeric_limits<realtype>::epsilon()
            * std::max(std::abs(t), 1.0)
    );
}

} // namespace

constexpr realtype conv_thresh = 1.0;

/**
 * @brief Check if the next timepoint is too close to the current timepoint.
 *
 * Based on CVODES' `cvHin`.
 * @param cur_t Current time.
 * @param t_next Next stop time.
 * @return True if too close, false otherwise.
 */
bool is_next_t_too_close(realtype cur_t, realtype t_next) {
    auto tdiff = t_next - cur_t;
    if (tdiff == 0.0)
        return true;

    auto tdist = std::fabs(tdiff);
    auto tround = std::numeric_limits<realtype>::epsilon()
                  * std::max(std::fabs(cur_t), std::fabs(t_next));
    if (tdist < 2.0 * tround)
        return true;

    return false;
}

/**
 * @brief First output time after `t`.
 * @param model Model
 * @param t Current time.
 * @return Output time, or infinity if there is none.
 */
realtype next_output_timepoint(Model const& model, realtype t) {
    for (auto const tp : model.get_timepoints()) {
        if (tp > t)
            return tp;
    }
    return std::numeric_limits<realtype>::infinity();
}

ForwardProblem::ForwardProblem(
    ExpData const* edata, gsl::not_null<Model*> model,
    gsl::not_null<Solver*> solver
)
    : model(model)
    , solver(solver)
    , edata(edata)
    , dJzdx_(
          // only needed for adjoint sensitivities of event outputs
          edata && model->nz > 0
                  && solver->get_sensitivity_order() >= SensitivityOrder::first
                  && solver->get_sensitivity_method()
                         == SensitivityMethod::adjoint
              ? model->nJ * model->nx_solver * model->n_max_event() * model->ne
              : 0,
          0.0
      )
    , uses_presimulation_(edata && edata->t_presim > 0)
    , ws_(model, solver)
    , main_simulator_(model, solver, &ws_, &dJzdx_)
    // presimulation has no event outputs
    , pre_simulator_(model, solver, &ws_, nullptr) {}

void EventHandlingSimulator::run(
    realtype const t0, ExpData const* edata,
    std::vector<realtype> const& timepoints, bool const is_main_simulation
) {
    std::ranges::fill(ws_->nroots, 0);

    t0_ = t0;
    is_main_simulation_ = is_main_simulation;
    ws_->sol.t = t0;
    ws_->tlastroot = t0;
    std::ranges::fill(
        ws_->t_root_crossed, -std::numeric_limits<realtype>::infinity()
    );
    t_dropped_roots_ = NAN;
    n_dropped_roots_repeats_ = 0;

    handle_initial_events(edata);

    // Events triggering after the last output timepoint are not handled
    // here, but, e.g., during post-equilibration.
    auto t_end = t0;
    for (auto const t : timepoints) {
        if (std::isfinite(t))
            t_end = std::max(t_end, t);
    }

    // As for initial events, the initial state includes the updates of
    // events triggering within roundoff of the initial time.
    handle_close_trigger_timepoints(t_end, edata);

    // store initial state and sensitivity
    result.initial_state_ = get_simulation_state();

    // loop over timepoints
    for (it_ = 0; it_ < gsl::narrow<int>(timepoints.size()); it_++) {
        // next output time-point
        auto next_t_out = timepoints[it_];

        if (std::isinf(next_t_out)) {
            // post-equilibration is handled elsewhere
            break;
        }

        // Solve for next output timepoint
        while (true) {
            // Before recording a datapoint, so that, as for events
            // triggering exactly at an output timepoint, the output includes
            // the updates of events triggering within roundoff of it.
            handle_close_trigger_timepoints(t_end, edata);

            if (ws_->sol.t >= next_t_out
                || is_next_t_too_close(ws_->sol.t, next_t_out)) {
                // We reached the next output timepoint, or it is too close
                // to the current timepoint, in which case we use the state of
                // the current timepoint.
                break;
            }

            // next stop time is next output timepoint or next
            // time-triggered event
            auto const next_t_event = get_next_trigger_timepoint();
            auto const next_t_stop = std::min(next_t_out, next_t_event);

            int const status = solver_->run(next_t_stop);
            // sx will be copied from solver on demand if sensitivities
            // are computed
            solver_->write_solution(ws_->sol);

            if (status == AMICI_ILL_INPUT) {
                // clustering of roots => turn off root-finding
                solver_->turn_off_root_finding();
            } else if (
                status == AMICI_ROOT_RETURN || ws_->sol.t == next_t_event
            ) {
                // solver-tracked or time-triggered event
                if (collect_roots(next_t_event))
                    handle_events(false, edata);
            }
        }
        handle_datapoint(next_t_out);
        if (is_main_simulation) {
            // store diagnosis information for debugging
            solver_->store_diagnosis();
        }
    }

    // Fill in the outputs of events that did not occur. This is only done at
    // the last output timepoint of the main simulation, not at the end of a
    // presimulation or before post-equilibration.
    if (model_->nz > 0 && at_last_output_timepoint()) {
        record_filled_event_outputs(model_->nt() - 1);
    }

    result.final_state_ = {.sol = ws_->sol, .mod = model_->get_model_state()};
}

void EventHandlingSimulator::run_steady_state(
    std::function<bool(bool)> check_convergence,
    int convergence_check_frequency, int& sim_steps
) {
    // NOTE: initial events are assumed to be handled elsewhere
    // so we do not reinitialize this->result or t_last_trigger_ here
    ws_->tlastroot = ws_->sol.t;
    t_dropped_roots_ = NAN;
    n_dropped_roots_repeats_ = 0;

    while (true) {
        handle_close_trigger_timepoints(
            std::numeric_limits<realtype>::infinity(), nullptr
        );

        // next trigger timepoint of fixed-time triggered events
        auto const next_t_event = get_next_trigger_timepoint();

        if (sim_steps % convergence_check_frequency == 0) {
            // Check for convergence (already before simulation, since we might
            // start in steady state)
            if (check_convergence(sim_steps > 0))
                break;
        }

        // check for maxsteps
        if (sim_steps >= solver_->get_max_steps()) {
            throw IntegrationFailure(AMICI_TOO_MUCH_WORK, ws_->sol.t);
        }

        // increase counter
        sim_steps++;

        // One step of ODE integration
        // Reason for tout specification:
        // * max with 1 ensures the correct direction
        //  (any positive value would do)
        // * multiplication with 10 ensures nonzero difference and should
        //   ensure stable computation.
        // The value is not important for AMICI_ONE_STEP mode, only the
        // direction w.r.t. current t.
        auto tout = std::isfinite(next_t_event)
                        ? next_t_event
                        : std::max(ws_->sol.t, 1.0) * 10;

        if (!std::isfinite(tout)) {
            // tout overflowed
            throw IntegrationFailure(AMICI_T_OVERFLOW, tout);
        }

        auto status = solver_->step(tout);
        solver_->write_solution(ws_->sol);

        if (status < 0) {
            throw IntegrationFailure(status, ws_->sol.t);
        } else if (status == AMICI_ROOT_RETURN || ws_->sol.t >= next_t_event) {
            if (ws_->sol.t >= next_t_event) {
                // Solver::step will over-step next_t_event
                solver_->write_solution(next_t_event, ws_->sol);
            }

            // solver-tracked or time-triggered event
            if (collect_roots(next_t_event))
                handle_events(false, nullptr);
        }
    }

    result.final_state_ = {.sol = ws_->sol, .mod = model_->get_model_state()};
}

void ForwardProblem::run() {
    handle_preequilibration();

    try {
        handle_presimulation();
        handle_main_simulation();
    } catch (...) {
        // Best-effort state capture for diagnostics; swallow secondary
        // failures here so they don't mask the original exception.
        try {
            store_final_state();
        } catch (std::exception const&) {
        }
        throw;
    }
    store_final_state();

    handle_postequilibration();
}

void ForwardProblem::store_final_state() {
    main_simulator_.result.final_state_
        = main_simulator_.get_simulation_state();

    // backfill timepoint_states_ if the final time coincides with an output
    // timepoint not yet recorded there (e.g. error right at a timepoint)
    auto const final_time = get_final_time();
    auto const timepoints = model->get_timepoints();
    if (!main_simulator_.result.timepoint_states_.contains(final_time)
        && std::ranges::find(timepoints, final_time) != timepoints.cend()) {
        main_simulator_.result.timepoint_states_[final_time]
            = main_simulator_.result.final_state_;
    }
}

void ForwardProblem::handle_preequilibration() {
    if (!edata || edata->fixed_parameters_pre_equilibration.empty()) {
        return;
    }

    // Adjoint pre-equilibration requires the adjoint of the reinitialization
    // at the start of the main simulation. Check before simulating, while
    // the reinitialization settings of the main simulation are applied.
    if (solver->computing_asa()
        && solver->get_sensitivity_method_pre_equilibration()
               == SensitivityMethod::adjoint)
        model->check_reinitialize_b_supported();

    if (std::isnan(edata->t_start_preeq) && !std::isnan(model->t0_preeq())
        && model->get_logger()) {
        model->get_logger()->log(
            LogSeverity::warning, "DEPRECATION",
            "Pre-equilibration starts at Model.t0_preeq() since "
            "ExpData.t_start_preeq is not set. Model.t0_preeq is deprecated "
            "and will no longer be used in a future release. Set "
            "ExpData.t_start_preeq instead."
        );
    }

    ConditionContext cc2(model, edata, FixedParameterContext::preequilibration);

    preeq_problem_.emplace(&ws_, *solver, *model, true);
    auto t0 = std::isnan(model->t0_preeq()) ? model->t0() : model->t0_preeq();

    // The solver was not run before, set up everything.
    model->initialize(
        t0, ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx,
        solver->get_sensitivity_order() >= SensitivityOrder::first,
        ws_.roots_found
    );
    if (solver->get_sensitivity_order() >= SensitivityOrder::first
        and solver->get_sensitivity_method() != SensitivityMethod::none) {
        model->initialize_state_sensitivities(t0, ws_.sol.sx, ws_.sol.x);
    }
    solver->setup(t0, model, ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx);

    preeq_problem_->run(*solver, -1, t0);

    ws_.sol.x = preeq_problem_->get_state();
    ws_.sol.sx = preeq_problem_->get_state_sensitivity();
    preequilibrated_ = true;
}

void ForwardProblem::handle_presimulation() {
    if (!uses_presimulation_)
        return;

    // Reinitialization settings for the main simulation are only applied to
    // the model in the simulation context, so check before switching.
    bool const reinit_sim
        = model->get_reinitialize_fixed_parameter_initial_states();

    // Are there dedicated condition presimulation parameters provided?
    ConditionContext cond(model, edata, FixedParameterContext::presimulation);

    // Reinitialization of non-constant states is not yet supported for
    // adjoint presimulation (gh-1156).
    if (solver->computing_asa()
        && (reinit_sim
            || model->get_reinitialize_fixed_parameter_initial_states())
        && model->nx_reinit() > 0)
        throw AmiException(
            "Adjoint presimulation with reinitialization of "
            "non-constant states is not yet implemented. Stopping."
        );

    // compute initial time and setup solver for (pre-)simulation
    ws_.sol.t = model->t0() - edata->t_presim;

    // if preequilibration was done, model was already initialized
    if (!preequilibrated_) {
        model->initialize(
            ws_.sol.t, ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx,
            solver->get_sensitivity_order() >= SensitivityOrder::first,
            ws_.roots_found
        );
    }
    solver->setup(ws_.sol.t, model, ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx);
    // Heaviside variables at the end of pre-equilibration (copy, since the
    // model state is updated in reinit_events)
    auto const h_old = model->get_model_state().h;
    // Without pre-equilibration, the model was just initialized with the
    // fixed parameters of the presimulation, and reinitializing would
    // overwrite a custom initial state.
    if (preequilibrated_)
        solver->update_and_reinit_states_and_sensitivities(model);
    if (preequilibrated_ && model->ne) {
        // The consistent algebraic states depend on the Heaviside
        // variables, so update those first.
        ws_.sol.x = solver->get_state(ws_.sol.t);
        model->reinit_events(
            ws_.sol.t, ws_.sol.x, ws_.sol.dx, h_old, ws_.roots_found
        );
    }
    // For DAEs, the algebraic states (and their sensitivities) have to be
    // made consistent with the re-initialized differential states and the
    // fixed parameters of the presimulation.
    solver->calc_ic(model->t0());
    solver->write_solution(ws_.sol.t, ws_.sol);

    if (preequilibrated_ && model->ne) {
        // Re-evaluate the event triggers based on the state after applying
        // the re-initialization of the presimulation condition and making
        // the algebraic states consistent.
        model->reinit_events(
            ws_.sol.t, ws_.sol.x, ws_.sol.dx, h_old, ws_.roots_found
        );
    }

    std::vector<realtype> const timepoints{model->t0()};
    pre_simulator_.run(ws_.sol.t, edata, timepoints, false);
    solver->write_solution(ws_.sol);
}

void ForwardProblem::handle_main_simulation() {
    // When computing adjoint sensitivity analysis with presimulation,
    // we need to store sx after the reinitialization after preequilibration
    // but before reinitialization after presimulation. As presimulation with
    // ASA will not update sx, we can simply extract the values here.
    if (solver->computing_asa() && uses_presimulation_)
        ws_.sol.sx = solver->get_state_sensitivity(model->t0());

    if (!preequilibrated_ && !uses_presimulation_) {
        // if preequilibration or presimulation was done, the model was already
        // initialized
        model->initialize(
            model->t0(), ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx,
            solver->get_sensitivity_order() >= SensitivityOrder::first,
            ws_.roots_found
        );
    }

    ws_.sol.t = model->t0();

    // in case of presimulation, the solver was set up already
    if (!uses_presimulation_) {
        solver->setup(
            ws_.sol.t, model, ws_.sol.x, ws_.sol.dx, ws_.sol.sx, ws_.sdx
        );
    }

    bool const continued = preequilibrated_ || uses_presimulation_;
    // Heaviside variables at the end of the previous period (copy, since the
    // model state is updated in reinit_events)
    auto const h_old = model->get_model_state().h;
    if (continued) {
        // Reset the time and re-initialize events for the main simulation
        solver->update_and_reinit_states_and_sensitivities(model);
        if (model->ne) {
            // The consistent algebraic states depend on the Heaviside
            // variables, so update those first.
            ws_.sol.x = solver->get_state(model->t0());
            model->reinit_events(
                ws_.sol.t, ws_.sol.x, ws_.sol.dx, h_old, ws_.roots_found
            );
        }
        // For DAEs, the algebraic states (and their sensitivities) have to be
        // made consistent with the re-initialized differential states and the
        // fixed parameters of the main simulation before the initial output
        // is stored.
        solver->calc_ic(next_output_timepoint(*model, ws_.sol.t));
    }

    // update x0 after computing consistence IC/reinitialization
    ws_.sol.x = solver->get_state(model->t0());
    ws_.sol.dx = solver->get_derivative_state(model->t0());

    if (continued && model->ne) {
        // Re-evaluate the event triggers based on the state after applying
        // the re-initialization of the main simulation condition and making
        // the algebraic states consistent.
        model->reinit_events(
            ws_.sol.t, ws_.sol.x, ws_.sol.dx, h_old, ws_.roots_found
        );
    }
    // When computing forward sensitivities, we generally want to update sx
    // after presimulation/preequilibration, and if we didn't do either this
    // also won't harm. when computing ASA, we only want to update here if we
    // didn't update before presimulation (if applicable).
    if (solver->computing_fsa()
        || (solver->computing_asa() && !uses_presimulation_))
        ws_.sol.sx = solver->get_state_sensitivity(model->t0());

    main_simulator_.run(ws_.sol.t, edata, model->get_timepoints(), true);
    it_ = main_simulator_.it_;
}

void ForwardProblem::handle_postequilibration() {
    if (get_current_time_iteration() < model->nt()) {
        posteq_problem_.emplace(&ws_, *solver, *model, false);
        auto it = get_current_time_iteration();
        auto t0 = it < 1 ? model->t0() : model->get_timepoint(it - 1);

        // The solver was run before, extract current state from solver.
        solver->write_solution(ws_.sol);
        Expects(t0 == ws_.sol.t);
        // The Heaviside variables continue from the main simulation.
        model->set_h_old(model->get_model_state().h);
        posteq_problem_->run(*solver, it, t0);
    }
}

void EventHandlingSimulator::handle_events(
    bool const initial_event, ExpData const* edata
) {
    // Some event triggered. This may be due to some discontinuity, a bolus to
    // be applied, or an event observable to process.

    if (!initial_event && ws_->sol.t == ws_->tlastroot) {
        // We may legitimately get here repeatedly for genuinely distinct,
        // (near-)simultaneous events that are discovered one at a time
        // immediately after a reinitialization.
        // There can be at most `ne` distinct roots to discover this way,
        // so allow that many before concluding that we are stuck in a
        // genuine infinite loop.
        if (++ws_->same_time_event_count > model_->ne) {
            throw AmiException(
                "AMICI is stuck in an event at time %g, as the initial "
                "step-size after the event is too small. "
                "To fix this, increase absolute and relative "
                "tolerances!",
                ws_->sol.t
            );
        }
    } else {
        ws_->same_time_event_count = 0;
    }
    ws_->tlastroot = ws_->sol.t;

    for (int ie = 0; ie < model_->ne; ++ie) {
        if (ws_->roots_found.at(ie) != 0)
            ws_->t_root_crossed.at(ie) = ws_->sol.t;
    }
    std::ranges::fill(ws_->n_slope_flips, 0);

    // Root function that defines the event time of the secondary
    // discontinuities, i.e., the one of the event whose assignments were
    // applied last. This is ambiguous if secondary discontinuities occur
    // before any event is applied, e.g., due to Heaviside updates, or if a
    // root function was moved to its threshold by an earlier event and only
    // switches after a later one.
    int cur_tau_root = -1;

    // start a new discontinuity record whenever a new event is triggered
    auto record_new_discontinuity
        = [this, initial_event, edata, &cur_tau_root](bool const seflag) {
              // store Heaviside information at event occurrence
              model_->froot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->rootvals);

              // store timepoint at which the event occurred, the root function
              // values, and the direction of any zero crossings of the root
              // function
              result.discs.emplace_back(ws_->sol.t, ws_->roots_found);
              ws_->rval_tmp = ws_->rootvals;
              auto& disc = result.discs.back();
              disc.initial_event = initial_event;
              disc.secondary_event = seflag;
              disc.tau_root = seflag ? cur_tau_root : -1;
              if (solver_->computing_asa()) {
                  disc.x_at_trigger = ws_->sol.x;
                  disc.dx_at_trigger = ws_->sol.dx;
              }

              if (model_->nz > 0)
                  store_event(edata);

              store_state_at_trigger(seflag, initial_event);
          };

    record_new_discontinuity(false);
    if (!initial_event)
        cur_tau_root = event_time_root(ws_->roots_found);

    // If roots with different event times crossed zero (compared, rather
    // than counted, since every `piecewise` switch has two roots), the jumps
    // in the right-hand side due to the Heaviside updates are applied to the
    // sensitivities separately with their own event-time sensitivity, before
    // the events, also in secondary discontinuities. Otherwise, they are part
    // of the update of the next event. This is not done for DAEs, as it would
    // require consistent algebraic states after each Heaviside update.
    bool const multiple_event_times
        = !initial_event
          && (solver_->computing_fsa() || solver_->computing_asa())
          && crossed_roots_have_different_event_times();
    bool const separate_xdot_jumps
        = multiple_event_times && !model_->has_algebraic_states();

    // Updates the Heaviside variables without splitting the jumps. For DAEs,
    // the sensitivities may be inaccurate if that changes the equations.
    bool const check_dae_equations
        = multiple_event_times && model_->has_algebraic_states();
    bool dae_warned = false;
    auto const update_heaviside = [this, check_dae_equations, &dae_warned]() {
        if (!check_dae_equations || dae_warned) {
            model_->update_heaviside(ws_->roots_found);
            return;
        }
        AmiVector residual_pre(ws_->xdot);
        model_->fxdot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, residual_pre);
        model_->update_heaviside(ws_->roots_found);
        AmiVector residual_post(ws_->xdot);
        model_->fxdot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, residual_post);
        if (residual_post.get_vector() != residual_pre.get_vector()) {
            warn_simultaneous_dae_roots();
            dae_warned = true;
        }
    };

    if (separate_xdot_jumps) {
        update_heaviside_per_root();
    } else if (!initial_event) {
        update_heaviside();
    }

    // Collect all triggered events waiting for execution
    queue_triggered_events();

    // Whether no event has been applied since the last discontinuity record,
    // i.e., the Heaviside variables were just updated.
    bool first_since_discontinuity = true;
    // Time derivative of the state right before the current event, only
    // computed for sensitivities
    AmiVector xdot_pre(ws_->xdot_at_trigger);

    auto const handle_secondary_events = [&]() {
        record_new_discontinuity(true);
        update_heaviside();
        first_since_discontinuity = true;
        if (separate_xdot_jumps) {
            // Applied before queueing, so that events using values from the
            // trigger time see the sensitivities after the jump (see
            // `update_heaviside_per_root`).
            apply_xdot_jump_sensitivity_update();
            ws_->xdot_at_trigger.copy(ws_->xdot);
        }
        queue_triggered_events();

        if (ws_->pending_events.empty() && !separate_xdot_jumps) {
            // If another event is pending, its sensitivity update includes
            // the jump in the right-hand side, and the algebraic states are
            // made consistent after its application. If there is none, e.g.,
            // if roots were only crossed in the negative direction, do that
            // here.
            solver_->calc_consistent_state(
                ws_->sol.t, ws_->sol.x, ws_->sol.dx,
                next_output_timepoint(*model_, ws_->sol.t)
            );
            apply_xdot_jump_sensitivity_update();
        }
    };
    // Once all events are applied, check the roots once more: Those moved to
    // their threshold by the last event assignment are now checked for the
    // direction in which they move.
    auto const detect_final_crossings = [&]() {
        while (detect_secondary_events()) {
            handle_secondary_events();
            if (!ws_->pending_events.empty())
                return true;
        }
        return false;
    };

    // number of applications of each event in this discontinuity
    std::vector<int> n_applied(model_->ne, 0);
    while (!ws_->pending_events.empty() || detect_final_crossings()) {
        // get the next event to be handled
        auto const& pending_event = ws_->pending_events.pop();
        auto const ie = pending_event.idx;
        // secondary discontinuities due to this event share its event time
        cur_tau_root = pending_event.tau_root;
        // e.g., `E1: at x >= 0: r = -1` and `E2: at x < 0: r = 1` at `x = 0`
        // for `x' = r`
        if (++n_applied.at(ie) > model_->ne) {
            throw AmiException(
                "AMICI is stuck in a discontinuity at time %.17g, as event "
                "%s triggered more often than there are events.",
                ws_->sol.t, pending_event.event.get_id().c_str()
            );
        }
        auto const& state_at_trigger = pending_event.state_at_trigger;

        gsl_Assert(
            // storing the state at the trigger is not always necessary,
            // (e.g., if there is only 1 single event and there are no delays)
            // but for now, that's the assumption
            state_at_trigger.has_value()
            || !pending_event.event.uses_values_from_trigger_time()
        );

        // TODO: if this is not the first event, check the "persistent"
        // attribute of the event trigger, re-evaluate the trigger if necessary
        // and process or just remove the event from the queue

        // State at which this event's assignments are evaluated: for
        // `useValuesFromTriggerTime="true"`, the state at which the
        // discontinuity in which this event triggered was reached; otherwise,
        // the current state, which includes the updates of the events applied
        // before in this loop. Captured before `add_state_event_update`
        // overwrites `ws_->sol.x`.
        AmiVector const x_eval = state_at_trigger.has_value()
                                     ? state_at_trigger->sol.x
                                     : ws_->sol.x;

        if (solver_->computing_fsa() || solver_->computing_asa()) {
            if (first_since_discontinuity && !separate_xdot_jumps) {
                // `update_heaviside` already flipped `h`, but the jump in
                // the right-hand side due to the Heaviside update is part of
                // this event's sensitivity update, so use the pre-flip
                // right-hand side from `store_state_at_trigger`.
                xdot_pre.copy(ws_->xdot_at_trigger);
            } else {
                // for simultaneous events, the right-hand side after the
                // previous event, computed below, or after the Heaviside
                // update whose jump was applied separately
                xdot_pre.copy(ws_->xdot);
            }
        }
        bool const at_discontinuity = first_since_discontinuity;
        first_since_discontinuity = false;
        // `xdot_at_trigger` is only set if sensitivities are computed
        gsl_AssertDebug(
            pending_event.xdot_at_trigger.has_value()
            || !state_at_trigger.has_value()
            || !(solver_->computing_fsa() || solver_->computing_asa())
        );
        AmiVector const& xdot_eval = pending_event.xdot_at_trigger.has_value()
                                         ? *pending_event.xdot_at_trigger
                                         : xdot_pre;
        // Heaviside variables with which the event assignments are evaluated
        auto const h_assign = state_at_trigger.has_value()
                                  ? state_at_trigger->mod.h
                                  : model_->get_model_state().h;

        // For adjoint sensitivities, `deltaxB`/`deltaqB` need the states
        // around this event's application.
        std::optional<EventApplication> event_application;
        if (solver_->computing_asa()) {
            event_application.emplace();
            event_application->ie = ie;
            event_application->tau_root = pending_event.tau_root;
            event_application->x_eval = x_eval;
            event_application->xdot_eval = xdot_eval;
            event_application->h_assign = h_assign;
            event_application->xdot_pre = xdot_pre;
            if (state_at_trigger.has_value()) {
                event_application->trigger_disc_offset = gsl::narrow<int>(
                    result.discs.size() - 1 - pending_event.trigger_disc_idx
                );
            }
            // The algebraic states at the state at which a discontinuity
            // was reached were determined with the Heaviside variables
            // before that discontinuity, otherwise with the current ones.
            if (state_at_trigger.has_value()) {
                event_application->h_eval
                    = result.discs.at(pending_event.trigger_disc_idx)
                          .h_at_trigger;
            } else if (at_discontinuity) {
                event_application->h_eval = result.discs.back().h_at_trigger;
            } else {
                event_application->h_eval = model_->get_model_state().h;
            }
        }

        // Execute the event
        // Apply bolus to the state and the sensitivities
        AmiVector const x_pre_assignment(ws_->sol.x);
        model_->add_state_event_update(
            ws_->sol.x, ie, ws_->sol.t, ws_->xdot, ws_->xdot_at_trigger, x_eval,
            state_at_trigger.has_value() ? state_at_trigger->mod
                                         : model_->get_model_state()
        );
        bool const state_changed
            = ws_->sol.x.get_vector() != x_pre_assignment.get_vector();
        // For DAEs, the algebraic states and the state derivatives have to be
        // made consistent with the post-event differential states before
        // they are stored or used for sensitivity updates.
        solver_->calc_consistent_state(
            ws_->sol.t, ws_->sol.x, ws_->sol.dx,
            next_output_timepoint(*model_, ws_->sol.t)
        );
        if (solver_->computing_fsa()) {
            // compute the new xdot
            model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
            // The event assignments are evaluated at `x_eval`, which,
            // for `useValuesFromTriggerTime=true`, may differ from the state
            // right before this event if other events were applied before.
            model_->add_state_sensitivity_event_update(
                ws_->sol.sx, ie, ws_->sol.t, ws_->sol.x, x_eval, ws_->xdot,
                xdot_eval, xdot_pre,
                state_at_trigger.has_value() ? state_at_trigger->sol.sx
                                             : ws_->sol.sx,
                stau_of(pending_event.tau_root), h_assign
            );
        }
        if (model_->has_algebraic_states()
            && (solver_->computing_fsa() || solver_->computing_asa())) {
            // `IDACalcIC` doesn't update the derivatives and sensitivities of
            // the algebraic states, which subsequent events may depend on.
            // Their stale values in `xdot` above only enter the algebraic
            // components of `sx`, which are recomputed here.
            model_->make_algebraic_derivatives_consistent(
                ws_->sol.t, ws_->sol.x, ws_->sol.dx,
                solver_->computing_fsa() ? &ws_->sol.sx : nullptr
            );
            model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
        } else if (solver_->computing_asa() && !solver_->computing_fsa()) {
            // for the next event and `xdot_post`; already computed for FSA
            model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
        }
        // store post-event state
        if (event_application) {
            event_application->x_post = ws_->sol.x;
            event_application->dx_post = ws_->sol.dx;
            event_application->xdot_post = ws_->xdot;
            result.discs.back().event_applications.push_back(
                *std::move(event_application)
            );
        }

        // Only Heaviside updates without state changes in between count as
        // switching back and forth.
        if (state_changed)
            std::ranges::fill(ws_->n_slope_flips, 0);

        // check if the event assignment triggered another event
        // and add it to the list of pending events if necessary
        if (detect_secondary_events())
            handle_secondary_events();
    }

    // The explicit trigger timepoints may depend on states that were changed
    // by the event assignments
    if (model_->ne > model_->ne_solver) {
        model_->reinit_explicit_roots(ws_->sol.x);
    }

    // Reinitialize the solver after all events have been processed. The
    // solver only reports root crossings that change the Heaviside variables,
    // so the roots just crossed are not reported again.
    solver_->reinit(ws_->sol.t, ws_->sol.x, ws_->sol.dx);
    t_dropped_roots_ = NAN;
    n_dropped_roots_repeats_ = 0;

    if (solver_->computing_fsa()) {
        solver_->sens_reinit(ws_->sol.sx, ws_->sdx);
    }
}

void EventHandlingSimulator::handle_initial_events(ExpData const* edata) {
    t_last_trigger_.assign(
        model_->ne, -std::numeric_limits<realtype>::infinity()
    );
    if (!model_->ne)
        return;

    std::ranges::fill(
        ws_->t_root_crossed, -std::numeric_limits<realtype>::infinity()
    );

    // The Heaviside variables were set by the sign of the root functions.
    // A root function at zero that decreases does not cross zero for the
    // solver, so it would keep its Heaviside variable of 1, and its next
    // increasing crossing would not be an event.
    model_->froot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->rootvals);
    std::vector<realtype> root_noise;
    std::vector<realtype> root_slope;
    // once per simulation period, so not restricted to the roots that need it
    estimate_root_noise_and_slope(
        root_noise, root_slope, std::vector<bool>(model_->ne, true)
    );
    auto const& h = model_->get_model_state().h;
    std::vector<int> h_update(model_->ne, 0);
    std::vector<bool> by_slope(model_->ne, false);
    for (int ie = 0; ie < model_->ne_solver; ie++) {
        if (ws_->roots_found.at(ie) == 0 && h.at(ie) > 0.0
            && std::abs(ws_->rootvals.at(ie)) <= root_noise[ie]
            && root_slope[ie] < 0.0) {
            h_update.at(ie) = -1;
            by_slope.at(ie) = true;
        }
    }
    // The same for trigger timepoints within the root-finding tolerance of the
    // initial time, which are marked as handled. Unlike for the solver roots,
    // also if the event triggers at the initial time, as the subsequent
    // checks do not decide the direction of crossed explicit roots.
    auto const t_tol = root_time_tolerance(*solver_, ws_->sol.t);
    auto const& explicit_roots = model_->get_explicit_roots();
    for (auto it = explicit_roots.lower_bound(ws_->sol.t - t_tol);
         it != explicit_roots.end() && it->first <= ws_->sol.t + t_tol; ++it) {
        auto const& [t_trigger, events] = *it;
        for (auto const ie : events) {
            if (std::abs(ws_->rootvals.at(ie)) > root_noise[ie]
                || root_slope[ie] == 0.0)
                continue;
            if ((h.at(ie) > 0.0) == (root_slope[ie] > 0.0)) {
                // already on its final side
                t_last_trigger_.at(ie) = t_trigger;
            } else if (h.at(ie) > 0.0) {
                t_last_trigger_.at(ie) = t_trigger;
                h_update.at(ie) = -1;
                by_slope.at(ie) = true;
            } else if (t_trigger <= ws_->sol.t) {
                // An increasing root function that is negative due to
                // roundoff, but whose trigger timepoint is not after the
                // initial time, so it will not be processed. Handle it as if
                // the root function were zero at the initial time.
                t_last_trigger_.at(ie) = t_trigger;
                h_update.at(ie) = 1;
                by_slope.at(ie) = true;
                if (model_->get_h_old().at(ie) <= 0.0)
                    ws_->roots_found.at(ie) = 1;
            }
        }
    }
    if (std::ranges::any_of(by_slope, [](bool const b) { return b; })) {
        model_->update_heaviside(h_update);
        update_heaviside_after_initial_flips(by_slope);
    }

    if (std::ranges::any_of(ws_->roots_found, [](int const rf) {
            return rf == 1;
        })) {
        handle_events(true, edata);
    }
}

void EventHandlingSimulator::update_heaviside_after_initial_flips(
    std::vector<bool> const& flipped
) {
    auto const& h = model_->get_model_state().h;
    std::vector<int> h_update(model_->ne, 0);
    // Root functions may depend on the updated Heaviside variables (see
    // Model::reinit_events)
    for (int iter = 0; iter < model_->ne; ++iter) {
        model_->froot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->rootvals);
        std::ranges::fill(h_update, 0);
        bool h_changed = false;
        for (int ie = 0; ie < model_->ne; ie++) {
            if (flipped.at(ie))
                continue;
            realtype const h_new = ws_->rootvals.at(ie) < 0.0 ? 0.0 : 1.0;
            if (h_new == h.at(ie))
                continue;
            h_changed = true;
            h_update.at(ie) = h_new > 0.0 ? 1 : -1;
            if (h_new == 0.0)
                ws_->roots_found.at(ie) = 0;
            else if (model_->get_h_old().at(ie) <= 0.0)
                ws_->roots_found.at(ie) = 1;
        }
        if (!h_changed)
            break;
        model_->update_heaviside(h_update);
    }

    // For DAEs, the algebraic states may depend on the Heaviside variables.
    if (model_->has_algebraic_states()) {
        solver_->calc_consistent_state(
            ws_->sol.t, ws_->sol.x, ws_->sol.dx,
            next_output_timepoint(*model_, ws_->sol.t)
        );
        solver_->reinit(ws_->sol.t, ws_->sol.x, ws_->sol.dx);
        if (solver_->computing_fsa())
            solver_->sens_reinit(ws_->sol.sx, ws_->sdx);
    }
}

void EventHandlingSimulator::store_event(ExpData const* edata) {
    if (get_root_counter() < get_event_counter()) {
        // update stored state (sensi)
        result.event_states_.at(get_root_counter()) = get_simulation_state();
    } else {
        // add stored state (sensi)
        result.event_states_.push_back(get_simulation_state());
    }

    // EVENT OUTPUT
    for (int ie = 0; ie < model_->ne; ie++) {
        // only look for roots of the root function, not discontinuities
        if (ws_->nroots.at(ie) >= model_->n_max_event())
            continue;

        // only consider transitions false -> true
        if (ws_->roots_found.at(ie) != 1) {
            continue;
        }

        auto& disc = result.discs.back();
        if (auto const tau_root = disc.tau_root_of(ie);
            edata && dJzdx_ && solver_->computing_asa() && tau_root >= 0) {
            // The event outputs depend on the event time (see
            // `handle_event_b`). The time of events at the initial time does
            // not depend on the parameters.
            auto& disc_dJzdt = disc.dJzdt.get_or_add(tau_root, model_->nJ);
            std::vector<realtype> dJzdt(model_->nJ, 0.0);
            model_->get_adjoint_state_event_update(
                slice(
                    *dJzdx_, ie * model_->n_max_event() + ws_->nroots.at(ie),
                    model_->nx_solver * model_->nJ
                ),
                dJzdt, ie, ws_->nroots.at(ie), ws_->sol.t, ws_->sol.x,
                ws_->sol.dx, *edata
            );
            for (int iJ = 0; iJ < model_->nJ; ++iJ)
                disc_dJzdt[iJ] += dJzdt[iJ];
        }
        ws_->nroots.at(ie)++;
    }
}

void EventHandlingSimulator::record_filled_event_outputs(int const it) {
    auto const nmax = model_->n_max_event();
    if (std::ranges::none_of(ws_->nroots, [nmax](int const nroots) {
            return nroots < nmax;
        }))
        return;

    result.filled_event_outputs = FilledEventOutputs{
        .it = it, .first_slot = ws_->nroots, .state = get_simulation_state()
    };
}

void EventHandlingSimulator::store_state_at_trigger(
    bool seflag, bool const initial_event
) {
    // `xdot` is needed to compute the jumps in the sensitivities
    if (solver_->get_sensitivity_order() >= SensitivityOrder::first) {
        model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
        ws_->xdot_at_trigger.copy(ws_->xdot);
    }
    if (solver_->computing_fsa()) {
        // Event-time sensitivities are only computed for primary
        // discontinuities, where each root that crossed zero defines its own
        // event time. Secondary discontinuities share the one of the event
        // whose assignments triggered them. The time of events at the initial
        // time does not depend on the parameters.
        if (!seflag) {
            ws_->stau_by_root.clear();
            for (int ie = 0; !initial_event && ie < model_->ne; ++ie) {
                if (ws_->roots_found.at(ie) == 0)
                    continue;
                model_->get_event_time_sensitivity(
                    ws_->stau_by_root.get_or_add(ie, model_->nplist()),
                    ws_->sol.t, ie, ws_->sol.x, ws_->sol.sx, ws_->sol.dx
                );
            }
        }
        // for the event outputs
        auto& disc = result.discs.back();
        for (int ie = 0; ie < model_->ne; ++ie) {
            if (ws_->roots_found.at(ie) == 1)
                disc.stau.get_or_add(ie, 0) = stau_of(disc.tau_root_of(ie));
        }
    } else if (solver_->computing_asa()) {
        result.discs.back().h_at_trigger = model_->get_model_state().h;
        result.discs.back().total_cl_at_trigger
            = model_->get_model_state().total_cl;
    }
}

void EventHandlingSimulator::queue_triggered_events() {
    for (int ie = 0; ie < model_->ne; ie++) {
        // only consider transitions false -> true
        if (ws_->roots_found.at(ie) == 1) {
            auto const& event = model_->get_event(ie);
            auto const uses_trigger_values
                = event.uses_values_from_trigger_time();
            ws_->pending_events.push(
                {.event = event,
                 .idx = ie,
                 .state_at_trigger
                 = (uses_trigger_values
                        ? std::optional<SimulationState>(get_simulation_state())
                        : std::nullopt),
                 // computed before the Heaviside variables were updated,
                 // or after the separately applied jumps (see
                 // `update_heaviside_per_root`)
                 .xdot_at_trigger
                 = (uses_trigger_values
                            && (solver_->computing_fsa()
                                || solver_->computing_asa())
                        ? std::optional<AmiVector>(ws_->xdot_at_trigger)
                        : std::nullopt),
                 .trigger_disc_idx = result.discs.size() - 1,
                 .tau_root = result.discs.back().tau_root_of(ie)}
            );
        }
    }
}

void EventHandlingSimulator::apply_xdot_jump_sensitivity_update() {
    if (!solver_->computing_fsa() && !solver_->computing_asa())
        return;

    // `xdot` with the updated Heaviside variables
    model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
    AmiVector xdot_jump(ws_->xdot);
    for (int ix = 0; ix < model_->nx_solver; ++ix)
        xdot_jump[ix] -= ws_->xdot_at_trigger[ix];

    auto const& disc = result.discs.back();
    Expects(disc.secondary_event);
    add_xdot_jump_sensitivity_update(disc.tau_root, xdot_jump);
}

void EventHandlingSimulator::add_xdot_jump_sensitivity_update(
    int const tau_root, AmiVector const& xdot_jump
) {
    // The time of events at the initial time does not depend on the
    // parameters.
    if (tau_root < 0)
        return;

    if (solver_->computing_fsa()) {
        auto const& stau = stau_of(tau_root);
        for (int ip = 0; ip < model_->nplist(); ++ip)
            for (int ix = 0; ix < model_->nx_solver; ++ix)
                ws_->sol.sx.at(ix, ip) += xdot_jump[ix] * stau.at(ip);
    }
    if (solver_->computing_asa()) {
        result.discs.back().xdot_jumps.emplace_back(tau_root, xdot_jump);
    }
}

std::vector<realtype> const&
EventHandlingSimulator::stau_of(int const tau_root) const {
    if (tau_root < 0)
        return ws_->stau_zero;
    auto const* stau = ws_->stau_by_root.find(tau_root);
    if (!stau) {
        throw AmiException(
            "The event-time sensitivity of root function %d was not computed.",
            tau_root
        );
    }
    return *stau;
}

void EventHandlingSimulator::update_heaviside_per_root() {
    std::vector<int> h_update(model_->ne, 0);
    AmiVector xdot_prev(ws_->xdot_at_trigger);
    AmiVector xdot_jump(ws_->xdot_at_trigger);
    ws_->xdot.copy(ws_->xdot_at_trigger);
    for (int ie = 0; ie < model_->ne; ++ie) {
        if (ws_->roots_found.at(ie) == 0)
            continue;
        h_update.at(ie) = ws_->roots_found.at(ie);
        model_->update_heaviside(h_update);
        h_update.at(ie) = 0;

        model_->fdxdt(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->xdot);
        bool is_zero = true;
        for (int ix = 0; ix < model_->nx_solver; ++ix) {
            xdot_jump[ix] = ws_->xdot[ix] - xdot_prev[ix];
            is_zero = is_zero && xdot_jump[ix] == 0.0;
        }
        xdot_prev.copy(ws_->xdot);
        // Skipped if there is no jump, as the event-time sensitivity is not
        // needed then, and may not be finite, e.g., for tangential crossings.
        if (!is_zero)
            add_xdot_jump_sensitivity_update(ie, xdot_jump);
    }
    // The events are evaluated after the Heaviside updates
    ws_->xdot_at_trigger.copy(ws_->xdot);
}

bool EventHandlingSimulator::crossed_roots_have_different_event_times() {
    if (std::ranges::count_if(ws_->roots_found, [](int const rf) {
            return rf != 0;
        }) < 2)
        return false;

    // Up to roundoff, e.g., for differently ordered terms of the same root
    // function. NaN where the event time is not defined, e.g., for
    // tangential crossings.
    auto const same = [](std::vector<realtype> const& a,
                         std::vector<realtype> const& b) {
        return std::ranges::equal(a, b, [](realtype const u, realtype const v) {
            return std::abs(u - v)
                       <= 1e-10 * std::max(std::abs(u), std::abs(v))
                   || (std::isnan(u) && std::isnan(v));
        });
    };
    bool have_first = false;
    std::vector<realtype> dtaudx_first;
    std::vector<realtype> dtaudp_first;
    std::vector<realtype> dtaudx;
    std::vector<realtype> dtaudp;
    for (int ie = 0; ie < model_->ne; ++ie) {
        if (ws_->roots_found.at(ie) == 0)
            continue;
        if (solver_->computing_fsa()) {
            // already computed in `store_state_at_trigger`
            dtaudx.clear();
            dtaudp = stau_of(ie);
        } else {
            model_->get_event_time_derivatives(
                dtaudx, dtaudp, ie, ws_->sol.t, ws_->sol.x, ws_->sol.dx
            );
        }
        if (!have_first) {
            have_first = true;
            dtaudx_first = dtaudx;
            dtaudp_first = dtaudp;
        } else if (!same(dtaudx, dtaudx_first)
                   || !same(dtaudp, dtaudp_first)) {
            return true;
        }
    }
    return false;
}

void EventHandlingSimulator::warn_simultaneous_dae_roots() const {
    if (!solver_->get_logger())
        return;
    solver_->get_logger()->log(
        LogSeverity::warning, "SIMULTANEOUS_EVENTS",
        "Root functions with different event times crossed zero "
        "simultaneously at t = %g. For DAE models, the sensitivities of the "
        "resulting jumps in the right-hand side are computed with a single "
        "event-time sensitivity and may be inaccurate.",
        ws_->sol.t
    );
}

int EventHandlingSimulator::detect_secondary_events() {
    int secondevent = 0;

    // check whether we need to fire a secondary event
    model_->froot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, ws_->rootvals);
    auto const& h = model_->get_model_state().h;

    // uncertainty and time derivative of the root functions, only computed
    // if needed
    std::vector<realtype> root_noise;
    std::vector<realtype> root_slope;

    for (int ie = 0; ie < model_->ne; ie++) {
        ws_->roots_found.at(ie) = 0;
        auto const rootval = ws_->rootvals.at(ie);
        bool const crossed = ws_->t_root_crossed.at(ie) == ws_->sol.t;
        bool const changed = rootval != ws_->rval_tmp.at(ie);
        if (std::isnan(rootval)
            || (!crossed && !changed && ie >= model_->ne_solver))
            continue;
        if (root_noise.empty()) {
            // The uncertainty is only used for roots that crossed zero or
            // were moved across zero, see `near_zero` below. The loop only
            // modifies the workspace entries of roots already processed.
            std::vector<bool> noise_needed(model_->ne, false);
            for (int je = ie; je < model_->ne; je++) {
                auto const rv = ws_->rootvals.at(je);
                noise_needed[je] = !std::isnan(rv)
                                   && (ws_->t_root_crossed.at(je) == ws_->sol.t
                                       || (rv != ws_->rval_tmp.at(je)
                                           && (rv >= 0.0) != (h.at(je) > 0.0)));
            }
            estimate_root_noise_and_slope(root_noise, root_slope, noise_needed);
        }
        // Root functions keep their Heaviside value, unless they crossed zero
        // at this time, an event assignment moved them to the other side of
        // zero, or they are exactly zero, where the event may have changed
        // their direction. Otherwise, the solver finds their crossings, at
        // their own time, also if an event assignment changed them slightly.
        bool const moved_across
            = changed && (rootval >= 0.0) != (h.at(ie) > 0.0);
        // requested in `noise_needed` above
        assert(!(crossed || moved_across) || !std::isnan(root_noise[ie]));
        bool const near_zero = (crossed || moved_across)
                                   ? std::abs(rootval) <= root_noise[ie]
                                   : rootval == 0.0;
        if (!crossed && !changed && !near_zero)
            continue;
        bool above = rootval >= 0.0;
        bool by_slope = false;
        if (near_zero) {
            if (ie >= model_->ne_solver) {
                // Crossings of explicit trigger times are handled when these
                // times are reached.
                if (crossed)
                    continue;
            } else if ((crossed || !changed)
                       && (root_slope[ie] > 0.0 || root_slope[ie] < 0.0)) {
                by_slope = true;
                // The sign of a root function close to zero may be due to
                // roundoff or, for DAEs, the recomputation of the algebraic
                // states. The direction in which it moves decides.
                above = root_slope[ie] > 0.0;
            } else if (!changed) {
                // no direction, e.g., a constant root function
                continue;
            } else {
                // Moved to its threshold by an event assignment, or changed by
                // it without a direction. The sign decides whether the event
                // triggers, the next check decides by the direction in which
                // it moves.
                ws_->t_root_crossed.at(ie) = ws_->sol.t;
            }
        }
        if (by_slope && changed && above && rootval < 0.0 && h.at(ie) > 0.0
            && solver_->get_logger()) {
            solver_->get_logger()->log(
                LogSeverity::warning, "TRIGGER_WITHIN_TOLERANCE",
                "At t = %.17g, the trigger of event %s is below zero by less "
                "than its uncertainty after the discontinuity, while it is "
                "increasing. This may be due to event assignments or, for "
                "DAEs, the recomputation of the algebraic states. The "
                "trigger is considered to remain true, so an event that is "
                "expected to trigger again faster than the tolerances can "
                "resolve does not trigger again.",
                ws_->sol.t, model_->get_event(ie).get_id().c_str()
            );
        }
        // Compare to the Heaviside variable, not to the previous root value,
        // to also detect roots that are crossed back
        realtype const h_new = above ? 1.0 : 0.0;
        if (h_new != h.at(ie)) {
            // e.g., `x' = piecewise(-1, x > 0, 1)` at `x = 0`
            if (by_slope && ++ws_->n_slope_flips.at(ie) > 2) {
                throw AmiException(
                    "AMICI is stuck in a discontinuity at time %g, as a "
                    "Heaviside function switches back and forth.",
                    ws_->sol.t
                );
            }
            ws_->roots_found.at(ie) = h_new > h.at(ie) ? 1 : -1;
            ws_->t_root_crossed.at(ie) = ws_->sol.t;
            secondevent++;
        }
    }
    // the next event assignment is compared to the current values
    ws_->rval_tmp = ws_->rootvals;

    // fire the secondary event?
    if (secondevent > 0) {
        // Known limitations of sensitivities at secondary events.
        if ((solver_->computing_fsa() || solver_->computing_asa())
            && model_->has_algebraic_states() && solver_->get_logger())
            solver_->get_logger()->log(
                LogSeverity::warning, "SECONDARY_EVENT",
                "Secondary event was triggered. Sensitivities can be "
                "incorrect for models with algebraic states."
            );
    }

    return secondevent;
}

void EventHandlingSimulator::estimate_root_noise_and_slope(
    std::vector<realtype>& noise, std::vector<realtype>& slope,
    std::vector<bool> const& noise_needed
) {
    constexpr auto eps = std::numeric_limits<realtype>::epsilon();
    auto const t = ws_->sol.t;
    auto const rtol = solver_->get_relative_tolerance();
    auto const atol = solver_->get_absolute_tolerance();
    auto const& x = ws_->sol.x;
    auto const ne = model_->ne;
    Expects(noise_needed.size() == gsl::narrow<std::size_t>(ne));

    // Time derivative of the states. For DAEs, the derivatives of the
    // algebraic states in `sol.dx` are not necessarily consistent.
    AmiVector xdot(x);
    model_->fdxdt(t, x, ws_->sol.dx, xdot);
    AmiVector dx(ws_->sol.dx);
    if (model_->has_algebraic_states()) {
        set_algebraic_state_derivatives(*model_, t, x, xdot, rtol, atol);
        dx.copy(xdot);
    }

    model_->fdrootdt_total_or_nan(t, x, dx, slope);

    // Uncertainty of the states, including roundoff
    std::vector<realtype> x_error(x.size());
    for (int ix = 0; ix < x.size(); ++ix)
        x_error[ix] = atol + (rtol + 16 * eps) * std::abs(x[ix]);

    // The change of each root function for a perturbation of the states by
    // their uncertainty, in the direction of the gradient of that root
    // function, so that contributions of different states do not cancel
    // out. To first order, this is `sum_j |d root / d x_j| * x_error_j`, but
    // also valid if the root function is strongly nonlinear within the
    // uncertainty of the states, e.g., `sqrt(x)` at `x = 0`. States the root
    // function does not depend on are not perturbed, as they may still enter
    // exactly evaluated conditions, e.g., `x == 0` for a state `x` that only
    // changes at events.
    std::vector<realtype> rootvals(ne);
    model_->froot(t, x, ws_->sol.dx, rootvals);
    std::vector<realtype> slope_scale(ne, 0.0);
    std::vector<realtype> drootdx_all;
    model_->fdrootdx(t, x, dx, drootdx_all);
    std::vector<realtype> root_perturbed(ne);
    AmiVector x_perturbed(x);
    noise.assign(ne, 0.0);
    for (int ie = 0; ie < ne; ++ie) {
        auto const drootdx = std::span<realtype const>(drootdx_all)
                                 .subspan(ie * x.size(), x.size());
        realtype first_order = 0.0;
        for (int ix = 0; ix < x.size(); ++ix) {
            first_order += std::abs(drootdx[ix]) * x_error[ix];
            slope_scale[ie] += std::abs(drootdx[ix]) * std::abs(xdot[ix]);
        }
        if (!noise_needed[ie]) {
            noise[ie] = std::numeric_limits<realtype>::quiet_NaN();
            continue;
        }
        auto change = std::numeric_limits<realtype>::quiet_NaN();
        for (int const sign : {1, -1}) {
            for (int ix = 0; ix < x.size(); ++ix) {
                x_perturbed[ix] = x[ix];
                if (drootdx[ix] != 0.0)
                    x_perturbed[ix]
                        += (drootdx[ix] < 0 ? -sign : sign) * x_error[ix];
            }
            model_->froot(t, x_perturbed, ws_->sol.dx, root_perturbed);
            auto const change_ie = std::abs(root_perturbed[ie] - rootvals[ie]);
            if (std::isfinite(change_ie)
                && (std::isnan(change) || change_ie > change))
                change = change_ie;
        }
        if (std::isfinite(change))
            noise[ie] = change;
        else if (std::isfinite(first_order))
            noise[ie] = first_order;
    }

    // Unavailable analytically for root functions depending on the time
    // derivative of splines, or not finite (e.g., `inf * 0` for `sqrt(x)` at
    // `x = 0` with `dx/dt = 0`): central difference along the right-hand
    // side, with a step that is small compared to the time scales of the
    // states
    if (std::ranges::any_of(slope, [](realtype const s) {
            return std::isnan(s);
        })) {
        realtype x_max = 0.0;
        for (int ix = 0; ix < x.size(); ++ix)
            x_max = std::max(x_max, std::abs(x[ix]));
        auto dt = std::cbrt(eps) * std::max(std::abs(t), 1.0);
        for (int ix = 0; ix < x.size(); ++ix) {
            auto const x_scale = std::abs(x[ix]) + rtol * x_max + atol;
            if (dt * std::abs(xdot[ix]) > std::cbrt(eps) * x_scale)
                dt = std::cbrt(eps) * x_scale / std::abs(xdot[ix]);
        }
        // resolvable in `t`
        dt = std::max(dt, 64 * eps * std::max(std::abs(t), 1.0));
        std::vector<realtype> root_backward(ne);
        for (int ix = 0; ix < x.size(); ++ix)
            x_perturbed[ix] = x[ix] - dt * xdot[ix];
        model_->froot(t - dt, x_perturbed, ws_->sol.dx, root_backward);
        for (int ix = 0; ix < x.size(); ++ix)
            x_perturbed[ix] = x[ix] + dt * xdot[ix];
        model_->froot(t + dt, x_perturbed, ws_->sol.dx, root_perturbed);
        for (int ie = 0; ie < ne; ++ie) {
            if (std::isnan(slope[ie]))
                slope[ie] = (root_perturbed[ie] - root_backward[ie])
                            / ((t + dt) - (t - dt));
        }
    }

    // Time tolerance of the root-finding. The change within it is bounded by
    // the actual change, as above.
    auto const t_tol = root_time_tolerance(*solver_, t);
    for (int ix = 0; ix < x.size(); ++ix)
        x_perturbed[ix] = x[ix] + t_tol * xdot[ix];
    model_->froot(t + t_tol, x_perturbed, ws_->sol.dx, root_perturbed);
    for (int ie = 0; ie < ne; ++ie) {
        // a slope at roundoff level has no direction
        if (std::isfinite(slope_scale[ie])
            && std::abs(slope[ie]) <= 16 * eps * slope_scale[ie])
            slope[ie] = 0.0;
        auto const change = std::abs(root_perturbed[ie] - rootvals[ie]);
        if (std::isfinite(slope[ie]))
            noise[ie] += std::min(std::abs(slope[ie]) * t_tol, change);
    }

    // restore the model's derived state at the current state
    model_->froot(t, x, ws_->sol.dx, rootvals);
}

bool EventHandlingSimulator::collect_roots(realtype const t_trigger) {
    // roots of the root functions tracked by the solver
    solver_->get_root_info(ws_->roots_found.data());

    // The root directions set in the solver only allow crossings that change
    // the Heaviside variables. If a root function was exactly zero at the
    // last root, the solver may still report root functions that are exactly
    // zero slightly after the last return point, regardless of their
    // direction (`cvRcheck2`/`IDARcheck2`).
    // Also, a root function that was crossed at the last root is zero there.
    // After reinitialization, the solver determines its sign slightly after
    // the root. If the first step is shorter, the root function may still be
    // exactly zero at its end, which the solver reports as a root in the
    // opposite direction.
    auto const& h = model_->get_model_state().h;
    auto const t_tol = root_time_tolerance(*solver_, ws_->sol.t);
    bool const after_last_root
        = std::abs(ws_->sol.t - ws_->tlastroot) <= t_tol;
    std::vector<realtype> rootvals;
    int first_dropped = -1;
    for (int ie = 0; ie < model_->ne_solver; ++ie) {
        auto& root_found = ws_->roots_found.at(ie);
        if (root_found == 0)
            continue;
        if ((root_found > 0) == (h.at(ie) == 0.0)) {
            // changes the Heaviside variable, unless re-reported
            if (!after_last_root
                || ws_->t_root_crossed.at(ie) != ws_->tlastroot)
                continue;
            if (rootvals.empty()) {
                rootvals.resize(model_->ne);
                model_->froot(ws_->sol.t, ws_->sol.x, ws_->sol.dx, rootvals);
            }
            if (rootvals.at(ie) != 0.0)
                continue;
        }
        if (first_dropped < 0)
            first_dropped = ie;
        if (solver_->get_logger()) {
            solver_->get_logger()->log(
                LogSeverity::debug, "ROOT_IGNORED",
                "Ignored root of root function %d at t = %g, as it does not "
                "change the Heaviside variable.",
                ie, ws_->sol.t
            );
        }
        root_found = 0;
    }

    // Roots of the events with explicit trigger times. Reset first, as
    // these entries may still hold values from the previous discontinuity.
    std::fill(
        ws_->roots_found.begin() + model_->ne_solver, ws_->roots_found.end(), 0
    );
    if (ws_->sol.t == t_trigger) {
        set_explicit_roots_found(t_trigger);
    }
    if (first_dropped < 0
        || std::ranges::any_of(
            ws_->roots_found, [](int const rf) { return rf != 0; }
        ))
        return true;

    // If only dropped roots were found, the simulation just continues.
    // The solver reports such exact zeros without taking a step. It may do so
    // a few times at the same time, e.g., if a root function of algebraic
    // states remains exactly zero, but not indefinitely.
    if (ws_->sol.t != t_dropped_roots_) {
        t_dropped_roots_ = ws_->sol.t;
        n_dropped_roots_repeats_ = 0;
    } else if (constexpr int max_repeats = 10;
               ++n_dropped_roots_repeats_ > max_repeats) {
        throw AmiException(
            "AMICI is stuck at time %.17g, as the solver repeatedly reports "
            "the trigger of event %s at zero, which does not change its "
            "value.",
            ws_->sol.t, model_->get_event(first_dropped).get_id().c_str()
        );
    }
    return false;
}

void EventHandlingSimulator::set_explicit_roots_found(
    realtype const t_trigger
) {
    auto const& h = model_->get_model_state().h;
    for (auto const ie : model_->get_explicit_roots().at(t_trigger)) {
        if (t_last_trigger_.at(ie) >= t_trigger) {
            // already handled at this trigger timepoint
            continue;
        }
        // The direction of the root crossing follows from the Heaviside
        // variable. The root function value at the current time may already
        // be zero if the trigger timepoint is within roundoff of it.
        ws_->roots_found[ie] = h.at(ie) > 0.0 ? -1 : 1;
        t_last_trigger_.at(ie) = t_trigger;
    }
}

void EventHandlingSimulator::handle_close_trigger_timepoints(
    realtype const t_end, ExpData const* edata
) {
    for (auto t_trigger = get_next_trigger_timepoint();
         t_trigger <= t_end && is_next_t_too_close(ws_->sol.t, t_trigger);
         t_trigger = get_next_trigger_timepoint()) {
        // no roots of the root functions tracked by the solver
        std::ranges::fill(ws_->roots_found, 0);
        set_explicit_roots_found(t_trigger);
        handle_events(false, edata);
    }
}

realtype EventHandlingSimulator::get_next_trigger_timepoint() const {
    auto const& explicit_roots = model_->get_explicit_roots();
    for (auto it = explicit_roots.upper_bound(ws_->sol.t);
         it != explicit_roots.end(); ++it) {
        // Events at trigger timepoints within roundoff after the current time
        // are handled before these timepoints are reached. Skip those, unless
        // an event assignment moved another event's trigger timepoint there.
        auto const t_trigger = it->first;
        if (std::ranges::any_of(it->second, [this, t_trigger](int const ie) {
                return t_last_trigger_.at(ie) < t_trigger;
            })) {
            return t_trigger;
        }
    }
    return std::numeric_limits<realtype>::infinity();
}

void EventHandlingSimulator::handle_datapoint(realtype t) {
    // We only store the simulation state if it's not the initial state, as the
    // initial state is stored anyway, and we want to avoid storing it twice
    if (t != t0_ && !result.timepoint_states_.contains(t))
        result.timepoint_states_[t] = get_simulation_state();
}

std::vector<realtype>
ForwardProblem::get_adjoint_updates(Model& model, ExpData const& edata) {
    std::vector<realtype> dJydx(model.nJ * model.nx_solver * model.nt(), 0.0);

    {
        // The model state (e.g., Heaviside variables) at each output time may
        // differ from the final one, which is restored afterwards.
        ModelContext const mc(&model);
        for (int it = 0; it < model.nt(); it++) {
            if (std::isinf(model.get_timepoint(it)))
                break;
            auto const& state = get_simulation_state_timepoint(it);
            model.set_model_state(state.mod);
            model.get_adjoint_state_observable_update(
                slice(dJydx, it, model.nx_solver * model.nJ), it, state.sol.x,
                edata
            );
        }

        // The filled-in event outputs enter at the same output timepoint
        if (auto const& filled = get_filled_event_outputs()) {
            model.set_model_state(filled->state.mod);
            auto const dJydx_it
                = slice(dJydx, filled->it, model.nx_solver * model.nJ);
            for (auto const [ie, iroot] :
                 filled_event_slots(filled->first_slot, model.n_max_event())) {
                model.add_adjoint_state_event_regularization_update(
                    dJydx_it, ie, iroot, filled->state.sol.t,
                    filled->state.sol.x, edata
                );
            }
        }
    }

    if (posteq_problem_.has_value()) {
        // Complement dJydx from postequilibration. This shouldn't overwrite
        // anything but only fill in previously 0 values, as only non-inf
        // timepoints were filled above.
        auto const& x = posteq_problem_->get_state();
        for (int it = 0; it < model.nt(); it++) {
            if (std::isinf(model.get_timepoint(it))) {
                model.get_adjoint_state_observable_update(
                    slice(dJydx, it, model.nx_solver * model.nJ), it, x, edata
                );
            }
        }
    }
    return dJydx;
}

SimulationState EventHandlingSimulator::get_simulation_state() {
    return {.sol = ws_->sol, .mod = model_->get_model_state()};
}

std::vector<int>
compute_nroots(std::vector<Discontinuity> const& discs, int ne) {
    auto size = gsl::narrow<std::vector<int>::size_type>(ne);
    std::vector<int> nroots(size, 0);
    for (auto const& disc : discs) {
        for (std::vector<int>::size_type i = 0; i < size; ++i) {
            if (disc.root_info[i] == 1) {
                nroots[i]++;
            }
        }
    }
    return nroots;
}

std::vector<std::pair<int, int>>
filled_event_slots(std::vector<int> const& first_slot, int const n_max_event) {
    std::vector<std::pair<int, int>> slots;
    for (int level = 0; level < n_max_event; ++level) {
        for (int ie = 0; ie < gsl::narrow<int>(first_slot.size()); ++ie) {
            if (first_slot[ie] + level < n_max_event)
                slots.emplace_back(ie, first_slot[ie] + level);
        }
    }
    return slots;
}

/**
 * @brief Assemble the error message to be thrown according to steady state
 * computation status.
 * @param errorString The error string to append to.
 * @param status Status of the steady state computation.
 */
static void
writeErrorString(std::string& errorString, SteadyStateStatus status) {
    switch (status) {
    case SteadyStateStatus::failed_too_long_simulation:
        errorString.append(": System could not be equilibrated.");
        break;
    case SteadyStateStatus::failed_damping:
        errorString.append(": Damping factor reached lower bound.");
        break;
    case SteadyStateStatus::failed_factorization:
        errorString.append(": RHS could not be factorized.");
        break;
    case SteadyStateStatus::failed_convergence:
        errorString.append(": No convergence was achieved.");
        break;
    default:
        errorString.append(".");
        break;
    }
}

SteadyStateProblem::SteadyStateProblem(
    FwdSimWorkspace* ws, Solver const& solver, Model& model, bool const is_preeq
)
    : is_preeq_(is_preeq)
    , ws_(ws)
    , wrms_computer_x_(
          model.nx_solver, solver.get_sun_context(),
          solver.get_absolute_tolerance_steady_state(),
          solver.get_relative_tolerance_steady_state(),
          AmiVector(model.get_steadystate_mask(), solver.get_sun_context())
      )
    , newton_solver_(NewtonSolver(
          model, solver.get_linear_solver(), solver.get_sun_context()
      ))
    , newtons_method_(
          &model, solver.get_sun_context(), &newton_solver_,
          solver.get_newton_damping_factor_mode(),
          solver.get_newton_damping_factor_lower_bound(),
          solver.get_newton_max_steps(),
          solver.get_newton_step_steady_state_check()
      )
    , newton_step_conv_(solver.get_newton_step_steady_state_check())
    , dx_zero_(model.nx_solver, solver.get_sun_context())
    , solver_(&solver)
    , model_(&model) {
    // Check for compatibility of options
    if (solver.get_sensitivity_method() == SensitivityMethod::forward
        && solver.get_sensitivity_method_pre_equilibration()
               == SensitivityMethod::adjoint
        && solver.get_sensitivity_order() > SensitivityOrder::none)
        throw AmiException(
            "Preequilibration using adjoint sensitivities "
            "is not compatible with using forward "
            "sensitivities during simulation"
        );
    if (solver.get_sensitivity_method() == SensitivityMethod::forward
        && model.get_steady_state_computation_mode()
               == SteadyStateComputationMode::newtonOnly
        && model.get_steady_state_sensitivity_mode()
               == SteadyStateSensitivityMode::integrationOnly
        && solver.get_sensitivity_order() > SensitivityOrder::none)
        throw AmiException(
            "For forward sensitivity analysis steady-state "
            "computation mode 'newtonOnly' and steady-state "
            "sensitivity mode 'integrationOnly' are not "
            "compatible as numerical integration of the model "
            "ODEs and corresponding forward sensitivities ODEs "
            "is coupled"
        );
}

void SteadyStateProblem::run(Solver& solver, int it, realtype t0) {
    // Compute steady state, track computation time
    CpuTimer cpu_timer;
    ws_->sol.t = t0;

    // store final results at exit, independent of success or failure
    auto const _ = gsl::finally([&]() {
        cpu_time_ = cpu_timer.elapsed_milliseconds();
        period_result_.final_state_.mod = model_->get_model_state();
        period_result_.final_state_.sol = ws_->sol;
    });

    flag_updated_state();
    newton_solver_.reinitialize();
    find_steady_state(it, t0);

    // Check whether state sensitivities still need to be computed.
    // Did we already compute forward sensitivities?
    bool const forwardSensisAlreadyComputed
        = solver.get_sensitivity_order() >= SensitivityOrder::first
          && steady_state_status_[1] == SteadyStateStatus::success
          && (model_->get_steady_state_sensitivity_mode()
                  == SteadyStateSensitivityMode::integrationOnly
              || model_->get_steady_state_sensitivity_mode()
                     == SteadyStateSensitivityMode::integrateIfNewtonFails);
    bool const simulationStartedInSteadystate
        = steady_state_status_[0] == SteadyStateStatus::success
          && numsteps_[0] == 0;
    // Do we need forward sensis for postequilibration?
    // Do we need forward sensitivities for pre- or post-equilibration?
    bool const needForwardSensisPosteq
        = !is_preeq_ && !forwardSensisAlreadyComputed
          && solver.get_sensitivity_order() >= SensitivityOrder::first
          && solver.get_sensitivity_method() == SensitivityMethod::forward;
    bool const needForwardSensisPreeq
        = is_preeq_ && !forwardSensisAlreadyComputed
          && solver.get_sensitivity_method_pre_equilibration()
                 == SensitivityMethod::forward
          && solver.get_sensitivity_order() >= SensitivityOrder::first;

    // Do we need to do the linear system solve to get forward sensitivities?
    if ((needForwardSensisPreeq || needForwardSensisPosteq)
        && !simulationStartedInSteadystate) {
        try {
            // This might still fail, if the Jacobian is singular and
            // simulation did not find a steady state.
            newton_solver_.compute_newton_sensis(
                ws_->sol.sx, *model_, {ws_->sol}
            );
        } catch (NewtonFailure const&) {
            throw AmiException(
                "Steady state sensitivity computation failed due "
                "to unsuccessful factorization of RHS Jacobian"
            );
        }
    }
}

SteadyStateStatus SteadyStateProblem::find_steady_state_by_simulation(
    int const /*it*/, realtype const t0
) {
    if (simulator_.has_value()) {
        // There was already a (failed) Newton attempt
        // reset the workspace to its initial state, including the pending
        // initial events, and restart with a fresh simulator. (Depending on
        // the combination of methods, the old one might not have stored all
        // required information for sensitivity computation.)
        auto const& init_sim_state = simulator_->result.initial_state_;
        model_->set_model_state(init_sim_state.mod);
        ws_->sol = init_sim_state.sol;
        ws_->roots_found = initial_roots_found_;
    }

    try {
        // Preequilibration -> Create a new solver instance for simulation
        // Postequilibration -> Solver was already created, use that one
        if (is_preeq_) {
            // TODO(performance): We should be able to avoid this clone
            //   if we aren't using ASA in combination with events.
            auto main_solver = solver_;
            auto new_solver = std::unique_ptr<Solver>(main_solver->clone());
            new_solver->set_logger(main_solver->get_logger());

            // do we need sensitivities?
            if (new_solver->get_sensitivity_order() >= SensitivityOrder::first
                && (model_->get_steady_state_sensitivity_mode()
                        == SteadyStateSensitivityMode::integrationOnly
                    || model_->get_steady_state_sensitivity_mode()
                           == SteadyStateSensitivityMode::
                               integrateIfNewtonFails)) {
                // need FSA to compute sx0 for the pre/main simulation,
                // or enable ASA for backward integration of pre-equibration
                new_solver->set_sensitivity_method(
                    new_solver->get_sensitivity_method_pre_equilibration()
                );
            } else {
                new_solver->set_sensitivity_method(SensitivityMethod::none);
                new_solver->set_sensitivity_order(SensitivityOrder::none);
            }
            new_solver->setup(
                t0, model_, ws_->sol.x, ws_->sol.dx, ws_->sol.sx, ws_->sdx
            );
            preeq_solver_unique_ptr_ = std::move(new_solver);
            solver_ = preeq_solver_unique_ptr_.get();
        }

        run_steadystate_simulation_fwd();

        return SteadyStateStatus::success;
    } catch (IntegrationFailure const& ex) {
        switch (ex.error_code) {
        case AMICI_TOO_MUCH_WORK:
            if (model_->get_logger())
                model_->get_logger()->log(
                    LogSeverity::debug, "EQUILIBRATION_FAILURE",
                    "AMICI equilibration exceeded maximum number of"
                    " integration steps at t=%g.",
                    ex.time
                );
            return SteadyStateStatus::failed_convergence;
        case amici::AMICI_T_OVERFLOW:
            if (model_->get_logger())
                model_->get_logger()->log(
                    LogSeverity::debug, "EQUILIBRATION_FAILURE",
                    "AMICI equilibration was stopped after exceedingly"
                    " long simulation time at t=%g.",
                    ex.time
                );
            return SteadyStateStatus::failed_too_long_simulation;
        default:
            if (model_->get_logger())
                model_->get_logger()->log(
                    LogSeverity::debug, "OTHER",
                    "AMICI equilibration failed at t=%g.", ex.time
                );
            return SteadyStateStatus::failed;
        }
    } catch (AmiException const& ex) {
        if (model_->get_logger())
            model_->get_logger()->log(
                LogSeverity::debug, "OTHER", "AMICI equilibration failed: %s",
                ex.what()
            );
        return SteadyStateStatus::failed;
    }
}

[[noreturn]] void SteadyStateProblem::handle_steady_state_failure(
    bool tried_newton_1, bool tried_simulation, bool tried_newton_2
) const {
    // Throw error message according to error codes
    std::string errorString = "Steady state computation failed.";
    if (tried_newton_1) {
        errorString.append(" First run of Newton solver failed");
        writeErrorString(errorString, steady_state_status_[0]);
    }
    if (tried_simulation) {
        errorString.append(" Simulation to steady state failed");
        writeErrorString(errorString, steady_state_status_[1]);
    }
    if (tried_newton_2) {
        errorString.append(" Second run of Newton solver failed");
        writeErrorString(errorString, steady_state_status_[2]);
    }
    throw AmiException(errorString.c_str());
}

realtype SteadyStateProblem::get_wrms_fsa(WRMSComputer& wrms_computer_sx) {
    // Forward sensitivities: Compute weighted error norm for their RHS
    realtype wrms = 0.0;

    // we don't need to call prepareLinearSystem in this function, since it was
    // already computed in the preceding getWrms call and both equations have
    // the same Jacobian.

    xdot_updated_ = false;
    for (int ip = 0; ip < model_->nplist(); ++ip) {
        model_->fsxdot(
            ws_->sol.t, ws_->sol.x, dx_zero_, ip, ws_->sol.sx[ip], dx_zero_,
            ws_->xdot
        );
        if (newton_step_conv_) {
            newton_solver_.solve_linear_system(ws_->xdot);
        }
        wrms = wrms_computer_sx.wrms(ws_->xdot, ws_->sol.sx[ip]);
        // ideally this function would report the maximum of all wrms over
        // all ip, but for practical purposes we can just report the wrms for
        // the first ip where we know that the convergence threshold is not
        // satisfied.
        if (wrms > conv_thresh)
            break;
    }
    // Just report the parameter for the last `ip`. The value doesn't matter -
    // it's only important that all of them satisfy the convergence threshold.
    return wrms;
}

bool SteadyStateProblem::check_steady_state_success() const {
    // Did one of the attempts yield a steady state?
    return std::ranges::any_of(
        steady_state_status_, [](SteadyStateStatus status) {
            return status == SteadyStateStatus::success;
        }
    );
}

void SteadyStateProblem::run_steadystate_simulation_fwd() {
    if (model_->nx_solver == 0) {
        wrms_ = 0.0;
        return;
    }

    // Do we also have to check for convergence of sensitivities?
    auto sensitivity_method = SensitivityMethod::none;
    if (solver_->get_sensitivity_order() > SensitivityOrder::none
        && solver_->get_sensitivity_method() == SensitivityMethod::forward) {
        sensitivity_method = SensitivityMethod::forward;
    }
    // If forward sensitivity computation by simulation is disabled,
    // disable forward sensitivity integration in the solver.
    // Sensitivities will be computed by newtonsolver.computeNewtonSensis then.
    if (model_->get_steady_state_sensitivity_mode()
        == SteadyStateSensitivityMode::newtonOnly) {
        solver_->switch_forward_sensis_off();
        sensitivity_method = SensitivityMethod::none;
    }

    // function for sensitivity convergence check or dummy
    std::function<bool()> sensi_converged;
    if (solver_->get_sensi_steady_state_check()
        && sensitivity_method == SensitivityMethod::forward) {
        sensi_converged =
            [&,
             wrms_computer_sx = WRMSComputer(
                 model_->nx_solver, solver_->get_sun_context(),
                 solver_->get_absolute_tolerance_steady_state_sensi(),
                 solver_->get_relative_tolerance_steady_state_sensi(),
                 AmiVector(
                     model_->get_steadystate_mask(), solver_->get_sun_context()
                 )
             )]() mutable -> bool {
            update_sensi_simulation();
            // getWrms needs to be called before getWrmsFSA
            // such that the linear system is prepared for newton-type
            // convergence check
            return get_wrms_fsa(wrms_computer_sx) < conv_thresh;
        };
    } else {
        sensi_converged = []() { return true; };
    }

    // Returns the WRMS for the current state
    auto get_wrms_state = [&]() {
        if (newton_step_conv_) {
            newtons_method_.compute_step(ws_->xdot, {ws_->sol});
            return wrms_computer_x_.wrms(
                newtons_method_.get_delta(), ws_->sol.x
            );
        }

        return wrms_computer_x_.wrms(ws_->xdot, ws_->sol.x);
    };

    // Checks for convergence of the steady state solution.
    // Checks state and delta/xdot depending on the options.
    auto check_convergence = [&](bool state_changed) {
        if (state_changed) {
            // update current solution
            flag_updated_state();
            update_rhs();
        }
        wrms_ = get_wrms_state();
        if (wrms_ < conv_thresh && sensi_converged()) {
            return true;
        }
        return false;
    };

    // Create a new simulator that uses the (potentially changed) solver
    // with the right sensitivity settings.
    simulator_.emplace(model_, solver_, ws_, nullptr);
    simulator_->result.initial_state_.mod = model_->get_model_state();
    simulator_->result.initial_state_.sol = ws_->sol;

    // store results on (any) exit
    auto _ = gsl::finally([&]() { period_result_ = simulator_->result; });

    simulator_->handle_initial_events(nullptr);

    update_rhs();

    int const convergence_check_frequency = newton_step_conv_ ? 25 : 1;

    simulator_->run_steady_state(
        check_convergence, convergence_check_frequency, numsteps_.at(1)
    );

    if (numsteps_.at(1)) {
        flag_updated_state();
    }

    // if check_sensi_conv_ is deactivated, we still have to update sensis
    if (sensitivity_method == SensitivityMethod::forward)
        update_sensi_simulation();
}

void SteadyStateProblem::find_steady_state(int it, realtype t0) {
    steady_state_status_.resize(3, SteadyStateStatus::not_run);
    // Turn off Newton's method if 'integrationOnly' approach is chosen for
    // steady-state computation or newton_maxsteps is set to 0 or
    // if 'integrationOnly' approach is chosen for sensitivity computation
    // in combination with forward sensitivities approach. The latter is
    // necessary as numerical integration of the model ODEs and corresponding
    // forward sensitivities ODEs is coupled. If 'integrationOnly' approach is
    // chosen for sensitivity computation it is enforced that steady state is
    // computed only by numerical integration as well.
    bool const turnOffNewton
        = model_->get_steady_state_computation_mode()
              == SteadyStateComputationMode::integrationOnly
          || solver_->get_newton_max_steps() == 0
          || (solver_->get_sensitivity_order() >= SensitivityOrder::first
              && model_->get_steady_state_sensitivity_mode()
                     == SteadyStateSensitivityMode::integrationOnly
              && ((is_preeq_
                   && solver_->get_sensitivity_method_pre_equilibration()
                          == SensitivityMethod::forward)
                  || solver_->get_sensitivity_method()
                         == SensitivityMethod::forward));

    bool const turnOffSimulation = model_->get_steady_state_computation_mode()
                                   == SteadyStateComputationMode::newtonOnly;

    // First, try to run the Newton solver.
    if (!turnOffNewton)
        find_steady_state_by_newtons_method(false);

    // Newton solver didn't work, so try to simulate to steady state.
    if (!turnOffSimulation && !check_steady_state_success())
        steady_state_status_[1] = find_steady_state_by_simulation(it, t0);

    /* Simulation didn't work, retry the Newton solver from last sim state. */
    if (!turnOffNewton && !turnOffSimulation && !check_steady_state_success())
        find_steady_state_by_newtons_method(true);

    // Nothing worked, throw an as informative error as possible.
    if (!check_steady_state_success())
        handle_steady_state_failure(
            !turnOffNewton, !turnOffSimulation,
            !turnOffNewton && !turnOffSimulation
        );
}

void SteadyStateProblem::find_steady_state_by_newtons_method(
    bool newton_retry
) {
    // store initial state and handle initial events, unless that was already
    // done during a previous (failed) simulation
    if (!newton_retry) {
        simulator_.emplace(model_, solver_, ws_, nullptr);
        // store initial state
        simulator_->result.initial_state_.mod = model_->get_model_state();
        simulator_->result.initial_state_.sol = ws_->sol;
        initial_roots_found_ = ws_->roots_found;

        simulator_->handle_initial_events(nullptr);
        period_result_ = simulator_->result;
        // set time to infinity after processing initial events,
        //  so we'll get warnings in case of explicit time dependencies
        //  which are incompatible with Newton's method
        ws_->sol.t = INFINITY;
    }

    // At steady state, `dx = 0`. Store a consistent state for the subsequent
    // simulation.
    ws_->sol.dx.zero();

    int const stage = newton_retry ? 2 : 0;
    try {
        update_rhs();
        newtons_method_.run(ws_->xdot, {ws_->sol}, wrms_computer_x_);
        steady_state_status_[stage] = SteadyStateStatus::success;
        // store final state
        period_result_.final_state_.mod = model_->get_model_state();
        period_result_.final_state_.sol = ws_->sol;
    } catch (NewtonFailure const& ex) {
        switch (ex.error_code) {
        case AMICI_TOO_MUCH_WORK:
            steady_state_status_[stage] = SteadyStateStatus::failed_convergence;
            break;
        case AMICI_NO_STEADY_STATE:
            steady_state_status_[stage]
                = SteadyStateStatus::failed_too_long_simulation;
            break;
        case AMICI_SINGULAR_JACOBIAN:
            steady_state_status_[stage]
                = SteadyStateStatus::failed_factorization;
            break;
        case AMICI_DAMPING_FACTOR_ERROR:
            steady_state_status_[stage] = SteadyStateStatus::failed_damping;
            break;
        default:
            steady_state_status_[stage] = SteadyStateStatus::failed;
            break;
        }
    }
    numsteps_.at(stage) = newtons_method_.get_num_steps();
    wrms_ = newtons_method_.get_wrms();
    flag_updated_state();
}

void SteadyStateProblem::flag_updated_state() {
    xdot_updated_ = false;
    sensis_updated_ = false;
}

void SteadyStateProblem::update_sensi_simulation() {
    if (sensis_updated_)
        return;
    ws_->sol.sx = solver_->get_state_sensitivity(ws_->sol.t);
    sensis_updated_ = true;
}

void SteadyStateProblem::update_rhs() {
    if (xdot_updated_)
        return;
    model_->fxdot(ws_->sol.t, ws_->sol.x, dx_zero_, ws_->xdot);
    xdot_updated_ = true;
}

} // namespace amici
