#ifndef AMICI_FORWARDPROBLEM_H
#define AMICI_FORWARDPROBLEM_H

#include "amici/defines.h"
#include "amici/edata.h"
#include "amici/misc.h"
#include "amici/model.h"
#include "amici/solver.h"
#include "amici/steadystateproblem.h"
#include "amici/vector.h"

#include <optional>
#include <utility>
#include <vector>
namespace amici {
class ExpData;
class Solver;
class SteadyStateProblem;

/**
 * @brief States around the application of a single event within a
 * `Discontinuity`.
 *
 * A `Discontinuity` can represent several events that trigger
 * simultaneously (a single time point may satisfy more than one event's
 * trigger condition). Each such event is applied in turn (e.g., in order
 * of priority), and -- for adjoint sensitivities -- `deltaxB`/`deltaqB`
 * need the states around *this* event's application, not those of the
 * whole simultaneous-event group.
 */
struct EventApplication {
    /** Index of the applied event. */
    int ie{0};

    /**
     * State at which this event's assignments were evaluated: for events
     * using values from the trigger time, the state at which the
     * discontinuity in which the event triggered was reached, otherwise the
     * state right before this event was applied.
     */
    AmiVector x_eval;

    /**
     * `xdot` evaluated at `x_eval`. For events using values from the trigger
     * time, this is evaluated with the Heaviside variables before the
     * discontinuity; otherwise, it equals `xdot_pre`.
     */
    AmiVector xdot_eval;

    /**
     * Heaviside variables with which this event's assignments were
     * evaluated (see `x_eval`).
     */
    std::vector<realtype> h_assign;

    /**
     * `xdot` right before this event's own bolus was applied. For the first
     * event of a discontinuity, this is evaluated with the Heaviside
     * variables before the discontinuity.
     */
    AmiVector xdot_pre;

    /** State immediately after this event's own bolus was applied. */
    AmiVector x_post;

    /** `xdot` evaluated at `x_post`. */
    AmiVector xdot_post;

    /** State derivative after this event's own bolus (DAE only). */
    AmiVector dx_post;

    /**
     * How many discontinuities before the one this event belongs to is the
     * one that was reached at `x_eval`. Non-zero for events using values
     * from the trigger time that are executed after secondary events were
     * triggered.
     */
    int trigger_disc_offset{0};

    /**
     * Heaviside variables with which the algebraic states of `x_eval` were
     * determined (DAE only).
     */
    std::vector<realtype> h_eval;
};

/**
 * @brief What caused a discontinuity.
 */
enum class DiscontinuityKind {
    /** Roots found by the solver or explicit trigger timepoints */
    primary,
    /**
     * Triggers that became true at the initial time, relative to their
     * initial values
     */
    initial,
    /**
     * Roots changed by the event assignments of the preceding discontinuity
     * at the same time, or decided by the direction in which they move after
     * it. Shares the event time sensitivity of the preceding discontinuity.
     */
    secondary,
};

/**
 * @brief Data structure to store some state of a simulation at a discontinuity.
 *
 * Naming of the states around a discontinuity:
 * - `*_at_trigger`: the state at which the discontinuity was reached, i.e.,
 *   when its events triggered, before the Heaviside variables were updated
 *   and before any event was applied. For events triggered by the
 *   assignments of other events, this is the state right after those
 *   assignments.
 * - `*_pre`/`*_post`: the state right before/after the assignments of a
 *   single event were applied (see `EventApplication`).
 * - `*_eval`: the state at which the assignments of an event are evaluated:
 *   `*_at_trigger` for events using values from the trigger time, otherwise
 *   `*_pre`.
 */
struct Discontinuity {
    /** Time of discontinuity. */
    realtype time{NAN};

    /**
     * @brief Change of the trigger of each event at this discontinuity.
     *
     * 1 if the trigger became true, -1 if it became false, 0 otherwise
     * (dimension: `ne`). For `DiscontinuityKind::initial`, relative to the
     * initial values of the triggers (see `Event::get_initial_value`), and
     * only 1 or 0.
     */
    std::vector<int> trigger_changes{};

    /**
     * Heaviside variables at which the discontinuity was reached, i.e.,
     * before they were updated (dimension: `ne`)
     */
    std::vector<realtype> h_at_trigger{};

    /** Total abundances for conservation laws at which the discontinuity was
     reached (dimension: `nx_rdata - nx_solver`) */
    std::vector<realtype> total_cl_at_trigger{};

    /**
     * @brief Per-event pre-/post-bolus state snapshots, one entry per
     * event in the exact order in which they were applied (as opposed to
     * `trigger_changes`, which only records *which* events fired, but
     * neither order nor intermediate state.)
     * Only populated when adjoint sensitivities are being computed.
     */
    std::vector<EventApplication> event_applications{};

    /**
     * State at the time the discontinuity was recorded, before any of its
     * events were applied. Only populated for adjoint sensitivities.
     */
    AmiVector x_at_trigger{};

    /** State derivative corresponding to `x_at_trigger` (DAE only). */
    AmiVector dx_at_trigger{};

    /**
     * Jump in `xdot` due to the Heaviside update of a secondary
     * discontinuity that is not followed by any event application, e.g.,
     * if event assignments crossed root functions only in the negative
     * direction. Empty otherwise. Only populated for adjoint sensitivities.
     */
    AmiVector xdot_jump{};

    /**
     * Event-time sensitivity (shape `nplist`, see `Model::fstau`). For
     * secondary discontinuities, the one of the discontinuity that triggered
     * them. Only populated for forward sensitivities (see
     * `Solver::computing_fsa`).
     */
    std::vector<realtype> stau{};

    /**
     * Total time derivative of the event likelihood along the trajectory at
     * this discontinuity, summed over the triggered events (shape `nJ`, see
     * `Model::fdJzdt`). Only populated for adjoint sensitivities.
     */
    std::vector<realtype> dJzdt{};

    /** What caused this discontinuity. */
    DiscontinuityKind kind{DiscontinuityKind::primary};
};

/**
 * @brief Event outputs that are filled in for the occurrences of events that
 * did not happen until the end of the main simulation.
 *
 * For these, the event observables are evaluated at the state at the last
 * output timepoint, and only the root function values enter the likelihood
 * (`Jrz`).
 */
struct FilledEventOutputs {
    /** Index of the output timepoint at which the outputs are filled in. */
    int it{-1};

    /**
     * The first filled-in occurrence for each event, i.e., the number of
     * its occurrences until then (dimension: `ne`). Occurrences from there
     * up to `n_max_event` are filled in.
     */
    std::vector<int> first_slot;

    /** The simulation state at which the outputs are filled in. */
    SimulationState state;
};

/**
 * @brief Compute the number of roots for each root function from a vector of
 * discontinuities.
 *
 * @param discontinuities Encountered discontinuities.
 * @param ne Number of root functions (ne).
 * @return The number of roots for each root function, including those
 * exceeding the maximum number of events.
 */
std::vector<int>
compute_nroots(std::vector<Discontinuity> const& discontinuities, int ne);

/**
 * @brief The filled-in event occurrences, in the order in which their
 * outputs are processed.
 *
 * @param first_slot The first filled-in occurrence for each event, see
 * `FilledEventOutputs::first_slot`.
 * @param n_max_event Maximum number of occurrences per event.
 * @return Pairs of event index and occurrence index, ordered by the number
 * of preceding filled-in occurrences of the same event, then by event index.
 */
std::vector<std::pair<int, int>>
filled_event_slots(std::vector<int> const& first_slot, int n_max_event);

/**
 * @brief State of the handling of the events at one time, from the primary
 * or initial discontinuity until no events are pending.
 */
struct EventCascade {
    /** Number of applications of each event (dimension: `ne`) */
    std::vector<int> n_applied;

    /**
     * Number of times each Heaviside variable was changed according to the
     * direction in which its root function moves, since the last change of
     * the state (dimension: `ne`)
     */
    std::vector<int> n_slope_flips;

    /**
     * `xdot` right before the event that is currently applied. Only set if
     * sensitivities are computed.
     */
    AmiVector xdot_pre;

    /**
     * Whether no event was applied since the last discontinuity was
     * recorded.
     */
    bool first_since_discontinuity{true};
};

/**
 * @brief The FwdSimWorkspace class is used to store temporary simulation
 * state during forward simulations.
 */
struct FwdSimWorkspace {
    /**
     * @brief Constructor
     *
     * @param model The model for which to set up the workspace.
     * @param solver The solver for which to set up this workspace.
     */
    FwdSimWorkspace(
        gsl::not_null<Model*> const& model, gsl::not_null<Solver*> solver
    )
        : sol(NAN, model->nx_solver, nplist_sensi(*model, *solver),
              solver->get_sun_context())
        , xdot(model->nx_solver, solver->get_sun_context())
        , xdot_at_trigger(model->nx_solver, solver->get_sun_context())
        , sdx(model->nx_solver, nplist_sensi(*model, *solver),
              solver->get_sun_context())
        , stau(nplist_sensi(*model, *solver))
        , h_changes(model->ne, 0)
        , trigger_changes(model->ne, 0)
        , root_values_at_last_check(
              gsl::narrow<decltype(root_values_at_last_check)::size_type>(
                  model->ne
              ),
              0.0
          )
        , n_event_outputs(
              gsl::narrow<decltype(n_event_outputs)::size_type>(model->ne), 0
          )
        , root_values(
              gsl::narrow<decltype(root_values)::size_type>(model->ne), 0.0
          )
        , t_root_crossed(
              model->ne, -std::numeric_limits<realtype>::infinity()
          )
        , cascade{
              .n_applied = std::vector<int>(model->ne, 0),
              .n_slope_flips = std::vector<int>(model->ne, 0),
              .xdot_pre = AmiVector(model->nx_solver, solver->get_sun_context()),
          }

    {}

    /**
     * @brief Number of sensitivity parameters of the workspace sensitivity
     * arrays.
     *
     * Without sensitivities, the sensitivity arrays are left empty to avoid
     * copying them for every stored state.
     *
     * @param model Model instance
     * @param solver Solver instance
     * @return `model.nplist()` if sensitivities are computed, 0 otherwise
     */
    static int nplist_sensi(Model const& model, Solver const& solver) {
        return solver.get_sensitivity_order() >= SensitivityOrder::first
                   ? model.nplist()
                   : 0;
    }

    /** Current solution state (`sx`: nx_solver x nplist_sensi) */
    SolutionState sol;

    /** time derivative state vector (dimension: nx_solver) */
    AmiVector xdot;

    /** time derivative at which the latest discontinuity was reached,
     * before the Heaviside variables were updated (dimension: nx_solver) */
    AmiVector xdot_at_trigger;

    /** differential sensitivity state vector array
     * (dimension: nx_solver x nplist_sensi, row-major) */
    AmiVectorArray sdx;

    /** sensitivity of the event timepoint (dimension: nplist_sensi) */
    std::vector<realtype> stau;

    /**
     * @brief Changes of the Heaviside variables at the current discontinuity.
     *
     * 1 (0 -> 1), -1 (1 -> 0), or 0 per event (dimension: `ne`), from the
     * solver's root information, explicit trigger times, or
     * `detect_secondary_events`. Zero for `DiscontinuityKind::initial`, where
     * the Heaviside variables are set directly.
     */
    std::vector<int> h_changes;

    /**
     * @brief Changes of the event triggers at the current discontinuity.
     *
     * 1 (false -> true), -1 (true -> false), or 0 per event (dimension: `ne`).
     * For `DiscontinuityKind::initial`, relative to the initial values of the
     * triggers, and only 1 or 0. Otherwise, the triggers are the Heaviside
     * variables, and this is copied from `h_changes` (see
     * `start_event_cascade` and `detect_secondary_events`).
     * Events are queued when their triggers become true.
     */
    std::vector<int> trigger_changes;

    /** Time of the last discontinuity, or the start of the simulation */
    realtype t_last_discontinuity{0.0};

    /**
     * Number of consecutive times handle_events() was called at exactly
     * `t_last_discontinuity` (as opposed to after genuine forward progress in
     * time). Used to distinguish genuinely distinct (near-)simultaneous events,
     * discovered one at a time immediately after a reinitialization, from
     * a true infinite loop.
     */
    int n_discontinuities_at_same_t{0};

    /** Events that are waiting to be handled at the current timepoint. */
    EventQueue pending_events;

    /** root function values before the latest event assignment, to check
     * which root functions it changed (dimension: ne) */
    std::vector<realtype> root_values_at_last_check;

    /** Number of event outputs stored so far for each event
     * (dimension: ne) */
    std::vector<int> n_event_outputs;

    /** array of values of the root function (dimension: ne) */
    std::vector<realtype> root_values;

    /** Time at which each root function last crossed zero, or was set to
     * zero by an event assignment (dimension: ne) */
    std::vector<realtype> t_root_crossed;

    /** State of the current event cascade */
    EventCascade cascade;
};

/**
 * @brief The PeriodResult class stores the result of a simulation period.
 */
struct PeriodResult {

    /** Discontinuities encountered so far (dimension: dynamic) */
    std::vector<Discontinuity> discontinuities;

    /** simulation states history at timepoints */
    std::map<realtype, SimulationState> timepoint_states_;

    /** simulation state history at events */
    std::vector<SimulationState> event_states_;

    /** simulation state after initialization*/
    SimulationState initial_state_;

    /** simulation state after simulation */
    SimulationState final_state_;

    /**
     * Event outputs to be filled in for event occurrences that did not happen.
     * Only set for the main simulation if it reached the last (finite) output
     * timepoint and there are such occurrences.
     */
    std::optional<FilledEventOutputs> filled_event_outputs;
};

/**
 * @brief The EventHandlingSimulator class runs a forward simulation
 * and processes events, measurements or output timepoints in general.
 */
class EventHandlingSimulator {
  public:
    /**
     * @brief EventHandlingSimulator
     *
     * @param model The model to simulate.
     * @param solver The solver to use for the simulation.
     * @param ws The workspace to use for the simulation.
     * @param dJzdx State-derivative of event likelihood
     * (dimension nJ x nx_solver x n_max_event x ne, column-major), or
     * `nullptr` for periods without event outputs (all but the main
     * simulation).
     */
    EventHandlingSimulator(
        gsl::not_null<Model*> model, gsl::not_null<Solver const*> solver,
        gsl::not_null<FwdSimWorkspace*> ws, std::vector<realtype>* dJzdx
    )
        : model_(model)
        , solver_(solver)
        , ws_(ws)
        , dJzdx_(dJzdx) {}

    /**
     * @brief run Run the simulation.
     *
     * It will run the simulation from the initial time of this period
     * to the final timepoint of this period, handling events
     * and data points as they occur.
     *
     * Expects the model and the solver to be set up, and `ws` to be initialized
     * for this period.
     *
     * @param t The initial time of this period.
     * @param edata Any experimental data associated with this simulation.
     * `nullptr` if no experimental data is associated with this
     * period.
     * @param timepoints The output timepoints or measurement timepoints of
     * this period. This must contain at least the final timepoint of this
     * period.
     * @param is_main_simulation Whether this is the main simulation. If so,
     * diagnosis is stored in the solver at each timepoint in `timepoints`,
     * and the outputs of events that did not occur are filled in at the last
     * output timepoint.
     */
    void
    run(realtype t, ExpData const* edata,
        std::vector<realtype> const& timepoints, bool is_main_simulation);

    /**
     * @brief Simulate until steady state and handle events along the way.
     *
     * This will run the simulation until the steady state is reached.
     * Events will be handled as they occur.
     * No data points will be handled during this simulation
     * (not for event-resolved nor for time-resolved observables).
     *
     * @param check_convergence Function to check convergence based on the
     * current values in `ws_`.
     * Input: whether `xdot` has to be recomputed. Output: whether convergence
     * has been reached.
     * @param convergence_check_frequency Frequency of convergence checks.
     * @param sim_steps Number of simulation steps taken until convergence or
     * error.
     */
    void run_steady_state(
        std::function<bool(bool)> check_convergence,
        int convergence_check_frequency, int& sim_steps
    );

    /**
     * @brief Returns the index of the last discontinuity for which the state
     * for the event outputs was stored.
     *
     * @return index, -1 if there is none
     */
    [[nodiscard]] int get_event_counter() const {
        return gsl::narrow<int>(result.event_states_.size()) - 1;
    }

    /**
     * @brief Creates a carbon copy of the current simulation state variables
     *
     * @return state
     */
    SimulationState get_simulation_state();

    /** Results for the current simulation period. */
    PeriodResult result;

    /** Time index in the current list of timepoints */
    int it_ = -1;

    /**
     * @brief Execute everything necessary for the handling of events.
     *
     * Called if root functions crossed zero, at explicit trigger timepoints,
     * or if triggers became true at the initial time, relative to their
     * initial values.
     *
     * @param kind `DiscontinuityKind::primary` or
     * `DiscontinuityKind::initial`
     * @param edata experimental data
     */
    void handle_events(DiscontinuityKind kind, ExpData const* edata);

    /**
     * @brief Handle initial events.
     *
     * Check if there are any initial events that need to be handled
     * and execute the necessary steps.
     *
     * @param edata experimental data
     */
    void handle_initial_events(ExpData const* edata);

  private:
    /**
     * @brief Update the Heaviside variables after some were set by the
     * direction of their root functions at the initial time.
     *
     * The other Heaviside variables are set by the sign of their root
     * functions, which may depend on the updated ones, and their triggers
     * are updated accordingly. For DAEs, the algebraic states are made
     * consistent.
     *
     * @param flipped whether the respective Heaviside variable was set by
     * the direction of its root function (dimension: ne)
     */
    void update_heaviside_after_initial_flips(std::vector<bool> const& flipped);

    /**
     * @brief Store the state at which the latest discontinuity was reached.
     *
     * For forward sensitivities, this also computes the event time
     * sensitivity.
     *
     * @param kind What caused the discontinuity
     */
    void store_state_at_trigger(DiscontinuityKind kind);

    /**
     * @brief Throw if `handle_events` is called too often at the same time.
     *
     * Sets `t_last_discontinuity` to the current time.
     *
     * @param kind What caused the discontinuity
     */
    void check_not_stuck_at_same_time(DiscontinuityKind kind);

    /**
     * @brief Reset the state of the event cascade for a new primary or
     * initial discontinuity.
     *
     * For primary discontinuities, sets the trigger changes from the
     * Heaviside changes. Marks the roots that changed at the current time
     * in `t_root_crossed`.
     *
     * @param kind What caused the discontinuity
     */
    void start_event_cascade(DiscontinuityKind kind);

    /**
     * @brief Record a discontinuity at the current state, before the
     * Heaviside variables are updated.
     *
     * Stores the event outputs and the state at which the discontinuity was
     * reached, and marks that no event was applied since.
     *
     * @param kind What caused the discontinuity
     * @param edata experimental data
     */
    void record_discontinuity(DiscontinuityKind kind, ExpData const* edata);

    /**
     * @brief Handle the Heaviside changes detected after an event assignment.
     *
     * Records a secondary discontinuity, updates the Heaviside variables and
     * queues the events that triggered. If none triggered, makes the
     * algebraic states consistent and applies the sensitivity update for the
     * jump in the right-hand side.
     *
     * @param edata experimental data
     */
    void handle_secondary_discontinuity(ExpData const* edata);

    /**
     * @brief Check the roots once more after all events were applied.
     *
     * Roots moved to their threshold by the last event assignment are only
     * decided by the direction in which they move in this second check.
     *
     * @param edata experimental data
     * @return Whether events are pending.
     */
    bool detect_final_crossings(ExpData const* edata);

    /**
     * @brief Apply the next pending event.
     */
    void apply_next_event();

    /**
     * @brief Reinitialize the solver after all events at the current time
     * were applied.
     */
    void reinit_solver_after_events();

    /**
     * @brief Check for secondary events.
     *
     * Updates `h_changes` and `trigger_changes` for the roots crossed due to
     * the preceding event assignment, in either direction, including roots that
     * were crossed earlier in the same discontinuity.
     *
     * @return whether any Heaviside variable changes
     */
    bool detect_secondary_events();

    /**
     * @brief Estimate the uncertainty and the time derivative of the root
     * functions at the current state.
     *
     * The uncertainty is estimated as the change of `g` for a perturbation
     * of the states by `d_j = atol + rtol * |x_j|` plus the roundoff error of
     * `x_j` in the direction of the gradient of `g`, i.e., to first order
     * `sum_j |dg/dx_j| * d_j`, plus the change of `g` within the
     * root-finding time tolerance. The time derivative is the
     * total derivative along the current right-hand side, for DAEs with
     * consistent derivatives of the algebraic states, or a finite difference
     * where that is not available. It is zero if it is at roundoff level.
     * Evaluates the model expressions at the current state.
     *
     * The uncertainty takes two evaluations of all root functions per root
     * function, so it is only computed for the requested ones.
     *
     * @param[out] noise estimated uncertainty of each root function, NaN
     * where `noise_needed` is false
     * @param[out] slope time derivative of each root function
     * @param noise_needed whether the uncertainty of each root function is
     * needed
     */
    void estimate_root_noise_and_slope(
        std::vector<realtype>& noise, std::vector<realtype>& slope,
        std::vector<bool> const& noise_needed
    );

    /**
     * @brief Add the events that triggered in the latest discontinuity to the
     * queue of pending events.
     *
     * Must be called after the Heaviside variables have been updated for
     * this discontinuity, since the stored trigger-time state is used for
     * evaluating the event assignments.
     */
    void queue_triggered_events();

    /**
     * @brief Account for the jump in the right-hand side due to the latest
     * Heaviside update in the sensitivities.
     *
     * The jump is `xdot` at the current state minus `xdot_at_trigger`.
     * For forward sensitivities, `sx` is updated by the jump times the
     * event time sensitivity. For adjoint sensitivities, the jump is stored
     * in the latest discontinuity and applied in
     * `EventHandlingBwdSimulator::handle_event_b`.
     */
    void apply_xdot_jump_sensitivity_update();

    /**
     * @brief Get the next trigger timepoint of the events with explicit
     * trigger times after the current time, at which not all events have
     * been handled yet.
     *
     * The trigger timepoints may change after events, since they may depend
     * on state variables that are only changed by event assignments.
     *
     * @return The next trigger timepoint, or infinity if there is none.
     */
    [[nodiscard]] realtype get_next_trigger_timepoint() const;

    /**
     * @brief Set the Heaviside changes of the events with explicit trigger
     * times that trigger at the given trigger timepoint and have not been
     * handled there yet, and mark them as handled.
     *
     * @param t_trigger The trigger timepoint.
     */
    void set_explicit_h_changes(realtype t_trigger);

    /**
     * @brief Handle the events of the trigger timepoints within roundoff
     * after the current time.
     *
     * The solver cannot step to those trigger timepoints, so their events are
     * handled at the current time, one trigger timepoint at a time.
     *
     * @param t_end Trigger timepoints after this time are not handled.
     * @param edata experimental data
     * @return Whether any events were handled.
     */
    bool handle_close_trigger_timepoints(realtype t_end, ExpData const* edata);

    /**
     * @brief Collect the roots found at the current time in
     * `ws_->h_changes`.
     *
     * Sets the roots reported by the solver, and, if the current time is
     * the given trigger timepoint, the roots of the events with explicit
     * trigger times at that timepoint.
     *
     * Roots reported by the solver that do not change the Heaviside
     * variables are dropped.
     *
     * @param t_trigger The current trigger timepoint of the events with
     * explicit trigger times.
     * @return Whether there are events to handle: false if the solver only
     * reported dropped roots.
     */
    bool collect_roots(realtype t_trigger);

    /**
     * @brief Extract output information for events
     *
     * @param edata experimental data
     */
    void store_event(ExpData const* edata);

    /**
     * @brief Execute everything necessary for the handling of data points
     *
     * @param t measurement timepoint
     */
    void handle_datapoint(realtype t);

    /**
     * @brief Whether the main simulation is at the last output timepoint.
     *
     * Only then are the outputs of events that did not occur filled in.
     * This is never the case if the last output timepoint is infinite
     * (post-equilibration), nor during pre-equilibration, presimulation or
     * post-equilibration.
     *
     * The current time may be slightly below that timepoint if it was too
     * close to integrate to (see `is_next_t_too_close`).
     *
     * @return `true` if at the last output timepoint of the main simulation.
     */
    [[nodiscard]] bool at_last_output_timepoint() const {
        // all output timepoints were handled, and none is infinite
        return is_main_simulation_ && model_->nt() > 0 && it_ == model_->nt();
    }

    /**
     * @brief Record the event outputs to be filled in for the event
     * occurrences that did not happen until now, if any.
     *
     * See `PeriodResult::filled_event_outputs`.
     *
     * @param it Index of the current output timepoint
     */
    void record_filled_event_outputs(int it);

    /** Initial time of the current period. */
    realtype t0_{NAN};

    /** Whether this simulator runs the main simulation, see `run`. */
    bool is_main_simulation_{false};

    /**
     * The last trigger timepoint at which each event with an explicit
     * trigger time was handled (dimension: ne). This may be after the
     * current time if the trigger timepoint was within roundoff of the
     * current time.
     */
    std::vector<realtype> t_last_trigger_;

    /** Time of the last solver return with only dropped roots */
    realtype t_dropped_roots_{NAN};

    /** Number of repeated solver returns with only dropped roots at
     * `t_dropped_roots_` */
    int n_dropped_roots_repeats_{0};

    /** The model to simulate. */
    Model* model_{nullptr};

    /** The solver to use for the simulation. */
    Solver const* solver_{nullptr};

    /** The workspace to use for the simulation. */
    gsl::not_null<FwdSimWorkspace*> ws_;

    /** state derivative of event likelihood
     * (dimension nJ x nx_solver x n_max_event x ne, column-major) */
    std::vector<realtype>* dJzdx_ = nullptr;
};

/**
 * @brief The SteadyStateProblem class solves a steady-state problem using
 * Newton's method and falls back to integration on failure.
 */
class SteadyStateProblem {
  public:
    /**
     * @brief Constructor
     *
     * @param ws Workspace for forward simulation
     * @param solver Solver instance
     * @param model Model instance
     * @param is_preeq Whether this is a pre-equilibration (`true`) or
     * post-equilibration problem (`false`).
     */
    explicit SteadyStateProblem(
        FwdSimWorkspace* ws, Solver const& solver, Model& model, bool is_preeq
    );

    /**
     * @brief Compute the steady state in the forward case.
     *
     * Tries to determine the steady state of the ODE system and computes
     * steady state sensitivities if requested.
     * Expects that solver, model, and ws_ are already initialized.
     *
     * @param solver The solver instance
     * @param it Index of the current output time point.
     * @param t0 Initial time for the steady state simulation.
     */
    void run(Solver& solver, int it, realtype t0);

    /**
     * @brief Return the stored SimulationState.
     * @return stored SimulationState
     */
    [[nodiscard]] SimulationState const& get_final_simulation_state() const {
        return period_result_.final_state_;
    }

    /**
     * @brief Return state at steady state
     *
     * @return x
     */
    [[nodiscard]] AmiVector const& get_state() const {
        return period_result_.final_state_.sol.x;
    }

    /**
     * @brief Return state sensitivity at steady state
     *
     * @return sx
     */
    [[nodiscard]] AmiVectorArray const& get_state_sensitivity() const {
        return period_result_.final_state_.sol.sx;
    }

    /**
     * @brief Get the CPU time taken to solve the forward problem.
     *
     * @return The CPU time in milliseconds.
     */
    [[nodiscard]] double get_cpu_time() const { return cpu_time_; }

    /**
     * @brief Get the steady state computation status.
     *
     * @return Execution status of the different approaches
     * [newton, simulation, newton].
     */
    [[nodiscard]] std::vector<SteadyStateStatus> const&
    get_steady_state_status() const {
        return steady_state_status_;
    }

    /**
     * @brief Get model time at which steady state was found through simulation.
     *
     * @return Time at which steady state was found (model time units).
     */
    [[nodiscard]] realtype get_steady_state_time() const {
        return period_result_.final_state_.sol.t;
    }

    /**
     * @brief Get the weighted root mean square of the residuals.
     *
     * @return The weighted root-mean-square of the residuals.
     */
    [[nodiscard]] realtype get_residual_norm() const { return wrms_; }

    /**
     * @brief Get the number of steps taken to find the steady state.
     *
     * @return Number of steps taken to find the steady state as
     * [newton, simulation, newton].
     */
    [[nodiscard]] std::vector<int> const& get_num_steps() const {
        return numsteps_;
    }

    /**
     * @brief Check, whether any approach to find the steady state was
     * successful.
     *
     * @return Whether any approach to find the steady state was successful.
     */
    [[nodiscard]] bool check_steady_state_success() const;

    /**
     * @brief Get the pre-equilibration solver.
     *
     * @return The preequilibration solver.
     */
    [[nodiscard]] Solver const* get_solver() const { return solver_; }

    /**
     * @brief Get the pre-equilibration result.
     *
     * @return
     */
    [[nodiscard]] PeriodResult const& get_result() const {
        return period_result_;
    }

  private:
    /**
     * @brief Handle the computation of the steady state.
     *
     * Throws an AmiException if no steady state was found.
     *
     * @param it Index of the current output time point.
     * @param t0 Initial time for the steady state simulation.
     */
    void find_steady_state(int it, realtype t0);

    /**
     * @brief Try to determine the steady state by using Newton's method.
     *
     * @param newton_retry Flag indicating whether Newton's method is being
     * relaunched.
     */
    void find_steady_state_by_newtons_method(bool newton_retry);

    /**
     * @brief Try to determine the steady state by using forward simulation.
     *
     * @param it Index of the current output time point.
     * @param t0 Initial time for the steady state simulation.
     * @return SteadyStateStatus indicating whether the steady state was found
     * successfully, or if it failed.
     */
    SteadyStateStatus find_steady_state_by_simulation(int it, realtype t0);

    /**
     * @brief Store state and throw an exception if equilibration failed.
     *
     * @param tried_newton_1 Whether any Newton step was attempted before
     * simulation
     * @param tried_simulation Whether simulation was attempted
     * @param tried_newton_2 Whether any Newton step was attempted after
     * simulation
     */
    [[noreturn]] void handle_steady_state_failure(
        bool tried_newton_1, bool tried_simulation, bool tried_newton_2
    ) const;

    /**
     * @brief Checks convergence for state sensitivities.
     *
     * @param wrms_computer_sx WRMSComputer instance for state sensitivities
     * @return weighted root mean squared residuals of the RHS
     */
    realtype get_wrms_fsa(WRMSComputer& wrms_computer_sx);

    /**
     * @brief Launch simulation if Newton solver or linear system solve
     * fail or are disabled.
     */
    void run_steadystate_simulation_fwd();

    /**
     * @brief Update member variables to indicate that state_.x has been
     * updated and xdot_, delta_, etc. need to be recomputed.
     */
    void flag_updated_state();

    /**
     * @brief Retrieve simulation sensitivities from the provided solver and
     * set the corresponding flag to indicate they are up to date
     */
    void update_sensi_simulation();

    /**
     * @brief Compute the right-hand side for the current state_.x and set the
     * corresponding flag to indicate xdot_ is up to date.
     */
    void update_rhs();

    /** Whether this is a pre- or post-equilibration problem */
    bool is_preeq_;

    /** Workspace for forward simulation */
    FwdSimWorkspace* ws_;

    /** WRMS computer for x */
    WRMSComputer wrms_computer_x_;

    /** weighted root-mean-square error */
    realtype wrms_{NAN};

    /** Results for this period. */
    PeriodResult period_result_;

    /** stores diagnostic information about employed number of steps */
    std::vector<int> numsteps_{std::vector<int>(3, 0)};

    /** CPU time for solving the forward problem (milliseconds) */
    double cpu_time_{0.0};

    /**
     * Execution status of the different approaches
     * [newton, simulation, newton] (length = 3)
     */
    std::vector<SteadyStateStatus> steady_state_status_;

    /** Newton solver */
    NewtonSolver newton_solver_;

    /** Newton's method for finding steady states */
    NewtonsMethod newtons_method_;

    /**
     * Whether the Newton step should be used instead of xdot for convergence
     * checks during simulation and Newton's method.
     */
    bool newton_step_conv_{false};

    /**
     * Zero state derivative. For DAEs, the right-hand side for the
     * convergence checks has to be evaluated at `dx = 0`, otherwise it is the
     * residual, which vanishes along any consistent trajectory.
     */
    AmiVector dx_zero_;

    /** flag indicating whether xdot_ has been computed for the current state */
    bool xdot_updated_{false};
    /**
     * flag indicating whether simulation sensitivities have been retrieved for
     * the current state
     */
    bool sensis_updated_{false};

    /**
     * A dedicated solver for pre-equilibration is required if we need to
     * perform a backward simulation for adjoint sensitivities for models with
     * events.
     *
     * This unique_ptr is used to manage the lifetime of that solver and may
     * be null. Always use the `solver_` pointer to access the solver,
     * which will point to a dedicated pre-equilibration solver if it exists,
     * or to the main solver otherwise.
     */
    std::unique_ptr<Solver> preeq_solver_unique_ptr_;

    /** Pointer to the pre-equilibration solver */
    Solver const* solver_{nullptr};

    /** The model to equilibrate */
    Model* model_{nullptr};

    /** Simulator for event handling */
    std::optional<EventHandlingSimulator> simulator_;

    /**
     * Initial events pending before the first attempt
     * (`ws_->trigger_changes`),
     * to handle them again if the simulation is restarted from the initial
     * state.
     */
    std::vector<int> initial_trigger_changes_;
};

/**
 * @brief The ForwardProblem class groups all functions for solving the
 * forward problem.
 */
class ForwardProblem {
  public:
    /**
     * @brief Constructor
     *
     * @param edata pointer to ExpData instance
     * @param model pointer to Model instance
     * @param solver pointer to Solver instance
     * problem, pass nullptr for no initialization
     */
    ForwardProblem(
        ExpData const* edata, gsl::not_null<Model*> model,
        gsl::not_null<Solver*> solver
    );

    ~ForwardProblem() = default;

    /**
     * @brief Solve the forward problem.
     *
     * If forward sensitivities are enabled this will also compute
     * sensitivities.
     */
    void run();

    /**
     * @brief Computes adjoint updates dJydx according to the provided model
     * and ExpData.
     *
     * @param model Model instance
     * @param edata experimental data
     * @return dJydx
     */
    std::vector<realtype>
    get_adjoint_updates(Model& model, ExpData const& edata);

    /**
     * @brief Accessor for sx
     *
     * @return sx
     */
    [[nodiscard]] AmiVectorArray const& get_state_sensitivity() const {
        return ws_.sol.sx;
    }

    /**
     * @brief Get the event outputs to be filled in for event occurrences that
     * did not happen during the main simulation.
     *
     * @return The filled-in event outputs, if any.
     */
    [[nodiscard]] std::optional<FilledEventOutputs> const&
    get_filled_event_outputs() const {
        return main_simulator_.result.filled_event_outputs;
    }

    /**
     * @brief Get information on the discontinuities encountered so far.
     *
     * @return The vector of discontinuities.
     */
    [[nodiscard]] std::vector<Discontinuity> const&
    get_discontinuities() const {
        return main_simulator_.result.discontinuities;
    }

    /**
     * @brief Accessor for dJzdx
     *
     * @return dJzdx
     */
    [[nodiscard]] std::vector<realtype> const& get_dJzdx() const {
        return dJzdx_;
    }

    /**
     * @brief Accessor for it
     *
     * @return it
     */
    [[nodiscard]] int get_current_time_iteration() const { return it_; }

    /**
     * @brief Returns final time point for which simulations are available
     *
     * @return time point
     */
    [[nodiscard]] realtype get_final_time() const {
        return main_simulator_.result.final_state_.sol.t;
    }

    /**
     * @brief Returns the index of the last discontinuity for which the state
     * for the event outputs was stored.
     *
     * @return index, -1 if there is none
     */
    [[nodiscard]] int get_event_counter() const {
        return main_simulator_.get_event_counter();
    }

    /**
     * @brief Retrieves the carbon copy of the simulation state variables at
     * the specified timepoint index
     *
     * @param it timepoint index
     * @return state
     */
    [[nodiscard]] SimulationState const&
    get_simulation_state_timepoint(int const it) const {
        if (model->get_timepoint(it)
            == main_simulator_.result.initial_state_.sol.t)
            return get_initial_simulation_state();
        auto const map_iter = main_simulator_.result.timepoint_states_.find(
            model->get_timepoint(it)
        );
        Ensures(map_iter != main_simulator_.result.timepoint_states_.end());
        return map_iter->second;
    }

    /**
     * @brief Whether the main simulation recorded the state at the specified
     * output timepoint.
     *
     * This is the case if the simulation reached it, or stopped too close
     * before it to integrate to it (see `is_next_t_too_close`).
     * The initial state is not included.
     *
     * @param it timepoint index
     * @return `true` if recorded.
     */
    [[nodiscard]] bool has_simulation_state_timepoint(int const it) const {
        return main_simulator_.result.timepoint_states_.contains(
            model->get_timepoint(it)
        );
    }

    /**
     * @brief Retrieves the carbon copy of the simulation state variables at
     * the specified event index
     *
     * @param iroot event index
     * @return SimulationState
     */
    [[nodiscard]] SimulationState const&
    get_simulation_state_event(int const iroot) const {
        return main_simulator_.result.event_states_.at(iroot);
    }

    /**
     * @brief Retrieves the carbon copy of the simulation state variables at the
     * initial timepoint
     *
     * @return SimulationState
     */
    [[nodiscard]] SimulationState const& get_initial_simulation_state() const {
        return main_simulator_.result.initial_state_;
    }

    /**
     * @brief Retrieves the carbon copy of the simulation state variables at the
     * final timepoint (or when the simulation failed)
     *
     * @return SimulationState
     */
    [[nodiscard]] SimulationState const& get_final_simulation_state() const {
        return main_simulator_.result.final_state_;
    }

    /**
     * @brief Return the preequilibration SteadyStateProblem.
     *
     * @return The preequilibration SteadyStateProblem, if any.
     */
    [[nodiscard]] SteadyStateProblem* get_preeq_problem() {
        if (preeq_problem_.has_value())
            return &*preeq_problem_;
        return nullptr;
    }

    /**
     * @brief Return the preequilibration SteadyStateProblem.
     *
     * @return The preequilibration SteadyStateProblem, if any.
     */
    [[nodiscard]] SteadyStateProblem const* get_preeq_problem() const {
        if (preeq_problem_.has_value())
            return &*preeq_problem_;
        return nullptr;
    }

    /**
     * @brief Return the postequilibration SteadyStateProblem.
     *
     * @return The postequilibration SteadyStateProblem, if any.
     */
    [[nodiscard]] SteadyStateProblem* get_posteq_problem() {
        if (posteq_problem_.has_value())
            return &*posteq_problem_;
        return nullptr;
    }

    /**
     * @brief Return the postequilibration SteadyStateProblem.
     *
     * @return The postequilibration SteadyStateProblem, if any.
     */
    [[nodiscard]] SteadyStateProblem const* get_posteq_problem() const {
        if (posteq_problem_.has_value())
            return &*posteq_problem_;
        return nullptr;
    }

    /**
     * @brief Get the presimulation results.
     *
     * @return Presimulation results.
     */
    PeriodResult const& get_presimulation_result() const {
        return pre_simulator_.result;
    }

    /**
     * @brief Whether pre-equilibration was performed successfully.
     *
     * @return
     */
    bool was_preequilibrated() const { return preequilibrated_; }

    /** pointer to model instance */
    Model* model;

    /** pointer to solver instance */
    Solver* solver;

    /** pointer to experimental data instance */
    ExpData const* edata;

  private:
    /**
     * @brief Handle pre-equilibration if necessary.
     *
     * Preequilibration starts at `Model::t0()`.
     *
     * So far, no event handling takes place during preequilibration.
     */
    void handle_preequilibration();

    /**
     * @brief Handle pre-simulation if required.
     *
     * Pre-simulation starts at `Model::t0() - ExpData::t_presim`.
     *
     * So far, no event handling takes place during presimulation.
     */
    void handle_presimulation();

    /**
     * @brief Handle the main simulation.
     *
     * Simulation starts at `Model::t0()`.
     * During this period, events are processed and data points are
     * handled.
     */
    void handle_main_simulation();

    /**
     * @brief Handle postequilibration if necessary.
     *
     * Postequilibration starts after the last finite output timepoint
     * or the last event timepoint that is known a priori, whichever is later.
     *
     * So far, no event handling takes place during postequilibration.
     * This also includes the processing of event observables.
     */
    void handle_postequilibration();

    /**
     * @brief Store the current simulation state as the main simulation's
     * final state, backfilling the timepoint state at the final time if
     * missing.
     *
     * May throw in `CVodeSolver::getSens` due to
     * https://github.com/LLNL/sundials/issues/82.
     */
    void store_final_state();

    /** state derivative of event likelihood
     * (dimension nJ x nx_solver x n_max_event x ne, column-major) */
    std::vector<realtype> dJzdx_;

    /** flag to indicate whether solver was pre-initialized via
     * pre-equilibration
     */
    bool preequilibrated_{false};

    /** current iteration number for time index */
    int it_ = 0;

    /** Whether the current model/data requires presimulation. */
    bool uses_presimulation_{false};

    /** The preequilibration steady-state problem, if any. */
    std::optional<SteadyStateProblem> preeq_problem_;

    /** The postequilibration steady-state problem, if any. */
    std::optional<SteadyStateProblem> posteq_problem_;

    FwdSimWorkspace ws_;
    EventHandlingSimulator main_simulator_;
    EventHandlingSimulator pre_simulator_;
};

} // namespace amici

#endif // AMICI_FORWARDPROBLEM_H
