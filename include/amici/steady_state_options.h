#ifndef AMICI_STEADY_STATE_OPTIONS_H
#define AMICI_STEADY_STATE_OPTIONS_H

#include "amici/defines.h"

#include <optional>

namespace amici {

/**
 * @brief Options for the steady-state computation.
 *
 * Steady state is considered reached ("converged") when the weighted
 * root-mean-square norm of the time derivative of the state, or of the
 * Newton step (see `newton_step_check`), is below 1, with weights
 * 1 / (atol + rtol * abs(x_i)) for state x_i. If `sensi_check` is set and
 * forward sensitivities are integrated during the steady-state simulation,
 * the same must hold for each state sensitivity, using `atol_sensi` and
 * `rtol_sensi`. These tolerances only affect this convergence check, not
 * the integration, and are not used for the backward steady-state
 * computation in adjoint sensitivity analysis.
 *
 * Unset tolerances are derived from the integration tolerances, scaled by
 * `tol_factor` or `tol_sensi_factor`. Set tolerances must not be NaN.
 */
struct SteadyStateOptions {
    /** Maximum number of Newton steps */
    int newton_max_steps{0};

    /** Damping factor mode of Newton's method */
    NewtonDampingFactorMode newton_damping_factor_mode{
        NewtonDampingFactorMode::on
    };

    /** Lower bound of the damping factor of Newton's method */
    realtype newton_damping_factor_lower_bound{1e-8};

    /**
     * Unset `atol` (`rtol`) is the absolute (relative) integration tolerance
     * times this factor
     */
    realtype tol_factor{1e2};

    /** Absolute tolerance for the convergence check, see `get_atol` */
    std::optional<realtype> atol;

    /** Relative tolerance for the convergence check, see `get_rtol` */
    std::optional<realtype> rtol;

    /**
     * Unset `atol_sensi` (`rtol_sensi`) is the absolute (relative)
     * integration tolerance for the states, not for the sensitivities, times
     * this factor
     */
    realtype tol_sensi_factor{1e2};

    /**
     * Absolute tolerance for the convergence check of the state
     * sensitivities, see `get_atol_sensi`
     */
    std::optional<realtype> atol_sensi;

    /**
     * Relative tolerance for the convergence check of the state
     * sensitivities, see `get_rtol_sensi`
     */
    std::optional<realtype> rtol_sensi;

    /**
     * Whether the convergence check uses the Newton step, i.e., the estimated
     * distance to the steady state (true), or the time derivative of the
     * state (false). See Solver::set_newton_step_steady_state_check.
     */
    bool newton_step_check{false};

    /** Whether the convergence check includes the state sensitivities */
    bool sensi_check{true};

    /**
     * @brief Absolute tolerance for the convergence check.
     * @param integration_atol Absolute integration tolerance
     * @return `atol`, or `integration_atol * tol_factor` if unset
     */
    [[nodiscard]] realtype get_atol(realtype const integration_atol) const {
        return atol.value_or(integration_atol * tol_factor);
    }

    /**
     * @brief Relative tolerance for the convergence check.
     * @param integration_rtol Relative integration tolerance
     * @return `rtol`, or `integration_rtol * tol_factor` if unset
     */
    [[nodiscard]] realtype get_rtol(realtype const integration_rtol) const {
        return rtol.value_or(integration_rtol * tol_factor);
    }

    /**
     * @brief Absolute tolerance for the convergence check of the state
     * sensitivities.
     * @param integration_atol Absolute integration tolerance
     * @return `atol_sensi`, or `integration_atol * tol_sensi_factor` if unset
     */
    [[nodiscard]] realtype
    get_atol_sensi(realtype const integration_atol) const {
        return atol_sensi.value_or(integration_atol * tol_sensi_factor);
    }

    /**
     * @brief Relative tolerance for the convergence check of the state
     * sensitivities.
     * @param integration_rtol Relative integration tolerance
     * @return `rtol_sensi`, or `integration_rtol * tol_sensi_factor` if unset
     */
    [[nodiscard]] realtype
    get_rtol_sensi(realtype const integration_rtol) const {
        return rtol_sensi.value_or(integration_rtol * tol_sensi_factor);
    }

    /**
     * @brief Equality operator.
     * @param other Object to compare with
     * @return Whether all options are equal
     */
    bool operator==(SteadyStateOptions const& other) const = default;
};

} // namespace amici

#endif // AMICI_STEADY_STATE_OPTIONS_H
