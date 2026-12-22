"""Tests for SBML events, including piecewise expressions."""

import itertools
from copy import deepcopy
from pathlib import Path

import libsbml
import numpy as np
import pytest
import sympy as sp
from amici import import_model_module
from amici.adapters.fiddy import run_simulation_to_function_and_derivative
from amici.importers.antimony import antimony2amici, antimony2sbml
from amici.importers.sbml import SbmlImporter
from amici.importers.sbml.splines import CubicHermiteSpline
from amici.importers.utils import MeasurementChannel as MC
from amici.importers.utils import amici_time_symbol
from amici.sim.sundials import (
    AMICI_SUCCESS,
    ExpData,
    InterpolationType,
    SensitivityMethod,
    SensitivityOrder,
    SteadyStateComputationMode,
    SteadyStateSensitivityMode,
    run_simulation,
)
from amici.sim.sundials.gradient_check import check_derivatives
from amici.testing import skip_on_valgrind
from amici.testing.models import create_amici_model, create_sbml_model
from fiddy import check_gradient
from numpy.testing import assert_allclose
from scipy.optimize import brentq
from util import (
    check_solver_reuse_across_sensitivity_settings,
    check_trajectories_with_adjoint_sensitivities,
    check_trajectories_with_forward_sensitivities,
    check_trajectories_without_sensitivities,
)


@pytest.fixture(
    params=[
        pytest.param("events_plus_heavisides", marks=skip_on_valgrind),
        pytest.param(
            "piecewise_plus_event_simple_case", marks=skip_on_valgrind
        ),
        pytest.param(
            "piecewise_plus_event_semi_complicated", marks=skip_on_valgrind
        ),
        pytest.param(
            "piecewise_plus_event_trigger_depends_on_state",
            marks=skip_on_valgrind,
        ),
        pytest.param("nested_events", marks=skip_on_valgrind),
        pytest.param("event_state_dep_ddeltax_dtpx", marks=skip_on_valgrind),
    ]
)
def model(request):
    """Returns the requested AMICI model and analytical expressions."""
    (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    ) = get_model_definition(request.param)

    # SBML model
    sbml_document, sbml_model = create_sbml_model(
        initial_assignments=initial_assignments,
        parameters=parameters,
        rate_rules=rate_rules,
        species=species,
        events=events,
        # uncomment `to_file` to save SBML model to file for inspection
        # to_file=sbml_test_models / (model_name + '.sbml'),
    )

    # AMICI model
    amici_model = create_amici_model(
        sbml_model=sbml_model,
        model_name=request.param,
    )
    amici_model.set_timepoints(timepoints)

    return amici_model, parameters, timepoints, x_expected, sx_expected


def get_model_definition(model_name):
    if model_name == "piecewise_plus_event_simple_case":
        return model_definition_piecewise_plus_event_simple_case()
    if model_name == "piecewise_plus_event_semi_complicated":
        return model_definition_piecewise_plus_event_semi_complicated()
    if model_name == "piecewise_plus_event_trigger_depends_on_state":
        return model_definition_piecewise_plus_event_trigger_depends_on_state()
    if model_name == "events_plus_heavisides":
        return model_definition_events_plus_heavisides()
    if model_name == "nested_events":
        return model_definition_nested_events()
    if model_name == "event_state_dep_ddeltax_dtpx":
        return model_definition_event_state_dep_ddeltax_dtpx()

    raise NotImplementedError(
        f"Model with name {model_name} is not implemented."
    )


def model_definition_events_plus_heavisides():
    """Test model for state- and parameter-dependent Heavisides.

    ODEs
    ----
    d/dt x_1:
        - {            0,    t <  delta
        - { -alpha * x_1,    t >= delta
    d/dt x_2:
        - beta * x_1 - gamma * x_2
    d/dt x_3:
        - {     -eta * x_3,    t <  zeta
        - { -eta * x_3 + 1,    t >= zeta

    Events:
    -------
    event_1:
        trigger: k1 - x_3
        bolus: [[ -x_3 / 2],
                [        0],
                [        0]]
    event_2:
        trigger: t - zeta
        bolus: [[        0],
                [        0],
                [ zeta / 3]]
    """
    # Model components
    species = ["x_1", "x_2", "x_3"]
    initial_assignments = {
        "x_1": "k1",
        "x_2": "k2",
        "x_3": "k3",
    }
    rate_rules = {
        "x_1": "piecewise( -alpha * x_1, time >= delta, 0)",
        "x_2": "beta * x_1 - gamma * x_2",
        "x_3": "-eta * x_3 + piecewise( 1, time >= zeta, 0)",
    }
    parameters = {
        "k1": 2,
        "k2": 0.01,
        "k3": 5,
        "alpha": 2,
        "beta": 3,
        "gamma": 2,
        "delta": 3,
        "eta": 1,
        "zeta": 5,
    }
    events = {
        "event_1": {
            "trigger": "x_3 < k1",
            "target": "x_1",
            "assignment": "x_1 - x_3 / 2",
        },
        "event_2": {
            "trigger": "time >= zeta",
            "target": "x_3",
            "assignment": "x_3 + zeta / 3",
        },
    }
    timepoints = np.linspace(0, 8, 400)

    # Analytical solution
    def x_expected(t, k1, k2, k3, alpha, beta, gamma, delta, eta, zeta):
        # The system reads dx/dt = Ax + b
        # x0 = (k1, k2, k3)
        x0 = np.array([[k1], [k2], [k3]])

        # gather event time points
        event_1_time = (np.log(k3) - np.log(k1)) / eta  # k1 > x3
        event_2_time = delta
        event_3_time = zeta

        def get_early_x(t):
            # compute dynamics
            if t < event_1_time:
                # Define A
                A = np.array([[0, 0, 0], [beta, -gamma, 0], [0, 0, -eta]])
                tmp_x = expm(t * A)
                return np.matmul(tmp_x, x0)

            elif t <= event_2_time:
                # "simulate" until first event
                A = np.array([[0, 0, 0], [beta, -gamma, 0], [0, 0, -eta]])
                tmp_x = expm(event_1_time * A)
                x1 = np.matmul(tmp_x, x0)
                # apply bolus
                delta_x = np.array([[float(-x1[2, 0] / 2)], [0], [0]])
                x1 += delta_x
                # "simulate" on
                tmp_x = expm((t - event_1_time) * A)
                return np.matmul(tmp_x, x1)

        if t < event_2_time:
            x = get_early_x(t).flatten()
        elif t < event_3_time:
            x2 = get_early_x(event_2_time)

            A = np.array([[-alpha, 0, 0], [beta, -gamma, 0], [0, 0, -eta]])
            tmp_x = expm((t - event_2_time) * A)
            x = np.matmul(tmp_x, x2).flatten()
        else:
            x2 = get_early_x(event_2_time)

            A = np.array([[-alpha, 0, 0], [beta, -gamma, 0], [0, 0, -eta]])
            tmp_x = expm((event_3_time - event_2_time) * A)
            x3 = np.matmul(tmp_x, x2)
            # apply bolus
            x3 += np.array([[0], [0], [zeta / 3]])

            hom_x = np.matmul(expm((t - event_3_time) * A), x3)
            inhom_x = [
                [0],
                [0],
                [-np.exp(-eta * (t - event_3_time)) / eta + 1 / eta],
            ]

            x = (hom_x + inhom_x).flatten()

        return np.array(x)

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = x_expected(t, **perturbed_params)
            perturbed_params[ip] -= 2 * eps
            sx_m = x_expected(t, **perturbed_params)
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def model_definition_nested_events():
    """Test model for state- and parameter-dependent heavisides.

    ODEs
    ----
    d/dt x_1:
        inflow_1 - decay_1 * x1
    d/dt x_2:
        - decay_2 * x_2

    Events:
    -------
    event_1:
        trigger: x_1 > inflow_1 / decay_2
        bolus: [[          0],
                [ -1 / time]]
    event_2:
        trigger: x_2 > 0.5
        bolus: [[ bolus],
                [ bolus]]
    """
    # Model components
    species = ["x_1", "x_2"]
    initial_assignments = {
        "x_1": "k1",
        "x_2": "k2",
    }
    rate_rules = {
        "x_1": "inflow_1 - decay_1 * x_1",
        "x_2": "- decay_2 * x_2",
    }
    parameters = {
        "k1": 0,
        "k2": 0,
        "inflow_1": 4,
        "decay_1": 2,
        "decay_2": 5,
        # `llh` is discontinuous in `bolus` at 0: for `bolus < 0`, `event_1`
        #  triggers again right after its first occurrence.
        "bolus": 0.1,
    }
    events = {
        "event_1": {
            "trigger": "x_1 > inflow_1 / decay_2",
            "target": "x_2",
            "assignment": "x_2 - 1 / time",
        },
        "event_2": {
            "trigger": "x_2 < - 0.5",
            "target": ["x_1", "x_2"],
            "assignment": ["x_1 + bolus", "x_2 + bolus"],
        },
    }
    timepoints = np.linspace(0, 1, 101)

    # Analytical solution
    def x_expected(t, k1, k2, inflow_1, decay_1, decay_2, bolus):
        # gather temporary variables
        # event_time = x_1 > inflow_1 / decay_2
        equil = inflow_1 / decay_1
        tmp1 = inflow_1 / decay_2 - inflow_1 / decay_1
        tmp2 = k1 - inflow_1 / decay_1
        event_time = (-1 / decay_1) * np.log(tmp1 / tmp2)

        def get_early_x(t):
            # compute dynamics before event
            x_1 = equil * (1 - np.exp(-decay_1 * t)) + k1 * np.exp(
                -decay_1 * t
            )
            x_2 = k2 * np.exp(-decay_2 * t)
            return np.array([[x_1], [x_2]])

        if t < event_time:
            x = get_early_x(t).flatten()
        else:
            # compute state after event
            x_tau = get_early_x(event_time)
            tau_x1 = x_tau[0] + bolus
            tau_x2 = x_tau[1] - 1 / event_time + bolus

            # compute dynamics after event
            inhom = np.exp(decay_1 * event_time) * tau_x1
            x_1 = equil * (
                1 - np.exp(decay_1 * (event_time - t))
            ) + inhom * np.exp(-decay_1 * t)
            x_2 = tau_x2 * np.exp(decay_2 * event_time) * np.exp(-decay_2 * t)

            x = np.array([[x_1], [x_2]])

        return x.flatten()

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = x_expected(t, **perturbed_params)
            perturbed_params[ip] -= 2 * eps
            sx_m = x_expected(t, **perturbed_params)
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def model_definition_piecewise_plus_event_simple_case():
    """Test model for boolean operations in a piecewise condition.

    ODEs
    ----
    d/dt x_1:
        - { 1,    (alpha <= t and t < beta)
        - { 0,    otherwise
    """
    # Model components
    species = ["x_1"]
    initial_assignments = {"x_1": "x_1_0"}
    rate_rules = {"x_1": "piecewise(1, (alpha < time && time < beta), 0)"}
    parameters = {
        "alpha": 2,
        "beta": 3,
        "gamma": 4.5,
        "x_1_0": 1,
    }
    timepoints = np.linspace(0.0, 5.0, 100)  # np.array((0.0, 4.0,))
    events = {
        "event_1": {
            "trigger": "time > alpha",
            "target": "x_1",
            "assignment": "gamma",
        },
        "event_2": {
            "trigger": "time > beta",
            "target": "x_1",
            "assignment": "x_1 + 2.5",
        },
    }

    # Analytical solution
    def x_expected(t, x_1_0, alpha, beta, gamma):
        t_event_1 = alpha
        t_event_2 = beta

        if t < t_event_1:
            x = x_1_0
        elif t < t_event_2:
            x = gamma + t - t_event_1
        else:
            x = gamma + t_event_2 - t_event_1 + 2.5

        return np.array((x,))

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = np.array(x_expected(t, **perturbed_params))
            perturbed_params[ip] -= 2 * eps
            sx_m = np.array(x_expected(t, **perturbed_params))
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def model_definition_event_state_dep_ddeltax_dtpx():
    """Test model with state-dependent partial derivatives of update functions wrt parameters, time, and states."""
    # Model components
    species = ["x_1"]
    initial_assignments = {"x_1": "x_1_0"}
    rate_rules = {"x_1": "1"}
    parameters = {
        "alpha": 1.5,
        "beta": 2.5,
        "gamma": 3.5,
        "delta": 5.5,
        "x_1_0": 1,
    }
    timepoints = np.linspace(0.0, 5.0, 100)
    events = {
        # state-dependent ddeltaxdt
        "event_1": {
            "trigger": "time > alpha",
            "target": "x_1",
            "assignment": "x_1 * time",
        },
        # state-dependent ddeltaxdp
        "event_2": {
            "trigger": "time > beta",
            "target": "x_1",
            "assignment": "x_1 * delta",
        },
        # state-dependent ddeltaxdx
        "event_3": {
            "trigger": "time > gamma",
            "target": "x_1",
            "assignment": "2 * x_1 * x_1",
        },
    }

    # Analytical solution
    def x_expected(t, x_1_0, alpha, beta, gamma, delta):
        if t < alpha:
            # before first event triggered
            x = x_1_0 + t
        elif t < beta:
            # after first event triggered
            x = (x_1_0 + alpha) * alpha + (t - alpha)
        elif t < gamma:
            # after second event triggered
            x = ((x_1_0 + alpha) * alpha + (beta - alpha)) * delta + (t - beta)
        else:
            # after third event triggered
            x = (
                ((x_1_0 + alpha) * alpha + (beta - alpha)) * delta
                + (gamma - beta)
            ) ** 2 * 2 + (t - gamma)

        return np.array((x,))

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = np.array(x_expected(t, **perturbed_params))
            perturbed_params[ip] -= 2 * eps
            sx_m = np.array(x_expected(t, **perturbed_params))
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def model_definition_piecewise_plus_event_semi_complicated():
    """Test model for boolean operations in a piecewise condition, discrete
    events and a non-vanishing quadrature for the adjoint state.
    """
    # Model components
    species = ["x_1", "x_2"]
    initial_assignments = {"x_1": "x_1_0", "x_2": "x_2_0"}
    rate_rules = {
        "x_1": "piecewise(delta * x_1, (alpha < time && time < beta), - x_1)",
        "x_2": "- eta * x_2",
    }
    parameters = {
        "alpha": 2,
        "beta": 3,
        "gamma": 4.5,
        "x_1_0": 1,
        "x_2_0": 5,
        "delta": 2.5,
        "eta": 1.4,
    }
    timepoints = np.linspace(0.0, 5.0, 100)
    events = {
        "event_1": {
            "trigger": "time > alpha / 2",
            "target": "x_1",
            "assignment": "gamma",
        },
        "event_2": {
            "trigger": "time > beta",
            "target": "x_1",
            "assignment": "x_1 + x_2",
        },
    }

    # Analytical solution
    def x_expected(t, x_1_0, x_2_0, alpha, beta, gamma, delta, eta):
        t_event_1 = alpha / 2
        t_event_2 = beta
        heaviside_1 = alpha

        x_2 = x_2_0 * np.exp(-eta * t)

        if t < t_event_1:
            x_1 = x_1_0 * np.exp(-t)
        elif t < heaviside_1:
            x_1 = gamma * np.exp(-(t - t_event_1))
        elif t < t_event_2:
            x_1_heaviside_1 = gamma * np.exp(-(heaviside_1 - t_event_1))
            x_1 = x_1_heaviside_1 * np.exp(delta * (t - heaviside_1))
        else:
            x_1_heaviside_1 = gamma * np.exp(-(heaviside_1 - t_event_1))
            x_1_at_event_2 = x_1_heaviside_1 * np.exp(
                delta * (t_event_2 - heaviside_1)
            )
            x_2_at_event_2 = x_2_0 * np.exp(-eta * t_event_2)
            x1_after_event_2 = x_1_at_event_2 + x_2_at_event_2
            x_1 = x1_after_event_2 * np.exp(-(t - t_event_2))

        return np.array((x_1, x_2))

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = np.array(x_expected(t, **perturbed_params))
            perturbed_params[ip] -= 2 * eps
            sx_m = np.array(x_expected(t, **perturbed_params))
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def model_definition_piecewise_plus_event_trigger_depends_on_state():
    """Test model for boolean operations in a piecewise condition.

    ODEs
    ----
    d/dt x_1:
        - { 1,    (alpha <= t and t < beta)
        - { 0,    otherwise
    """
    # Model components
    species = ["x_1", "x_2"]
    initial_assignments = {"x_1": "x_1_0", "x_2": "x_2_0"}
    rate_rules = {
        "x_1": "piecewise(1, (alpha < time && time < beta), 0)",
        "x_2": "- x_2",
    }
    parameters = {
        "alpha": 2,
        "beta": 3,
        "gamma": 4.5,
        "x_1_0": 1,
        "x_2_0": 5,
    }
    timepoints = np.linspace(0.0, 5.0, 100)
    events = {
        "event_1": {
            "trigger": "x_1 > 1.4",
            "target": "x_1",
            "assignment": "x_1 + gamma",
        },
        "event_2": {
            "trigger": "time > beta",
            "target": "x_1",
            "assignment": "x_1 + x_2",
        },
    }

    # Analytical solution
    def x_expected(t, x_1_0, x_2_0, alpha, beta, gamma):
        heaviside_1 = alpha
        t_event_1 = alpha + 1.4 - x_1_0
        t_event_2 = beta
        # This should hold in order that the analytical solution is correct
        assert heaviside_1 < t_event_1

        # x_2 never gets perturbed
        x_2 = x_2_0 * np.exp(-t)

        if t < heaviside_1:
            x_1 = x_1_0
        elif t < t_event_1:
            x_1 = (t - heaviside_1) + x_1_0
        elif t < t_event_2:
            x_1 = gamma + (t - heaviside_1) + x_1_0
        else:
            x_2_at_event_2 = x_2_0 * np.exp(-t_event_2)
            x_1_at_event_2 = gamma + (t_event_2 - heaviside_1) + x_1_0
            x_1 = x_1_at_event_2 + x_2_at_event_2

        return np.array((x_1, x_2))

    def sx_expected(t, parameters):
        """get sx, w.r.t. parameters, via finite differences"""
        sx = []
        eps = 1e-6

        for ip in parameters:
            perturbed_params = deepcopy(parameters)
            perturbed_params[ip] += eps
            sx_p = np.array(x_expected(t, **perturbed_params))
            perturbed_params[ip] -= 2 * eps
            sx_m = np.array(x_expected(t, **perturbed_params))
            sx.append((sx_p - sx_m) / (2 * eps))

        return np.array(sx)

    return (
        initial_assignments,
        parameters,
        rate_rules,
        species,
        events,
        timepoints,
        x_expected,
        sx_expected,
    )


def test_models(model):
    amici_model, parameters, timepoints, x_expected, sx_expected = model

    result_expected_x = np.array(
        [x_expected(t, **parameters) for t in timepoints]
    )
    result_expected_sx = np.array(
        [sx_expected(t, parameters) for t in timepoints]
    )

    # assert correctness of trajectories
    check_trajectories_without_sensitivities(amici_model, result_expected_x)
    check_trajectories_with_forward_sensitivities(
        amici_model, result_expected_x, result_expected_sx
    )

    check_trajectories_with_adjoint_sensitivities(amici_model)


def expm(x):
    """``expm`` wrapper

    Uses ``expm`` from ``mpmath``. *Something* changed in scipy's ``expm`` in
    version 1.9.0 breaking these tests"""
    from mpmath import expm

    return np.array(expm(x).tolist()).astype(float)


def test_handling_of_fixed_time_point_event_triggers(tempdir):
    """Test handling of events without solver-tracked root functions."""
    ant_model = """
    model test_events_time_based
        one = 1
        two = 2
        three = 3
        four = 4
        five = 5
        event_target = 0
        bolus = 1
        at (time > one): event_target = one
        at (time > two): event_target = event_target + bolus
        at (time > three): event_target = three
        at (time > four): event_target = four
        at (time > five): event_target = five
    end
    """
    module_name = "test_events_time_based"
    antimony2amici(
        ant_model,
        # test with constant parameters and non-constant parameters!
        fixed_parameters=["four"],
        model_name=module_name,
        output_dir=tempdir,
    )
    model_module = import_model_module(
        module_name=module_name, module_path=tempdir
    )
    amici_model = model_module.get_model()
    assert amici_model.ne == 5
    assert amici_model.ne_solver == 0

    amici_model.set_timepoints(np.linspace(0, 10, 20))
    amici_solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, amici_solver)
    assert rdata.status == AMICI_SUCCESS
    assert (rdata.x[rdata.ts < 1] == 0).all()
    assert (rdata.x[(rdata.ts >= 1) & (rdata.ts < 2)] == 1).all()
    assert (rdata.x[(rdata.ts >= 2) & (rdata.ts < 3)] == 2).all()
    assert (rdata.x[(rdata.ts >= 3) & (rdata.ts < 4)] == 3).all()
    assert (rdata.x[(rdata.ts >= 4) & (rdata.ts < 5)] == 4).all()
    assert (rdata.x[(rdata.ts >= 5)] == 5).all()
    assert rdata.x[-1, :] == 5

    edata = ExpData(rdata, 1, 0, 0)

    for sens_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        amici_solver.set_sensitivity_method(sens_meth)
        amici_solver.set_sensitivity_order(SensitivityOrder.first)
        check_derivatives(amici_model, solver=amici_solver, edata=edata)


@skip_on_valgrind
def test_multiple_event_assignment_with_compartment(tempdir):
    """see https://github.com/AMICI-dev/AMICI/issues/2426"""
    ant_model = """
    model test_events_multiple_assignments
        compartment event_target = 1
        event_target' = 0
        species species_in_event_target in event_target = 1
        unrelated = 2

        # use different order of event assignments for the two events
        at (time > 5): unrelated = 4, event_target = 10
        at (time > 10): event_target = 1, unrelated = 2
    end
    """
    module_name = "test_multiple_event_assignment_with_compartment"
    antimony2amici(
        ant_model,
        model_name=module_name,
        output_dir=tempdir,
    )
    model_module = import_model_module(
        module_name=module_name, module_path=tempdir
    )
    amici_model = model_module.get_model()
    assert amici_model.ne == 2
    assert amici_model.ne_solver == 0
    assert amici_model.nx_rdata == 3
    amici_model.set_timepoints(np.linspace(0, 15, 16))
    amici_solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, amici_solver)
    assert rdata.status == AMICI_SUCCESS
    idx_event_target = amici_model.get_state_ids().index("event_target")
    idx_unrelated = amici_model.get_state_ids().index("unrelated")
    idx_species_in_event_target = amici_model.get_state_ids().index(
        "species_in_event_target"
    )

    assert_allclose(
        rdata.x[(rdata.ts < 5) & (rdata.ts > 10), idx_event_target],
        1,
        rtol=0,
        atol=1e-15,
    )
    assert_allclose(
        rdata.x[(5 < rdata.ts) & (rdata.ts < 10), idx_event_target],
        10,
        rtol=0,
        atol=1e-15,
    )
    assert_allclose(
        rdata.x[(rdata.ts < 5) & (rdata.ts > 10), idx_unrelated],
        2,
        rtol=0,
        atol=1e-15,
    )
    assert_allclose(
        rdata.x[(5 < rdata.ts) & (rdata.ts < 10), idx_unrelated],
        4,
        rtol=0,
        atol=1e-15,
    )
    assert_allclose(
        rdata.x[(rdata.ts < 5) & (rdata.ts > 10), idx_species_in_event_target],
        1,
        rtol=0,
        atol=1e-15,
    )
    assert_allclose(
        rdata.x[(5 < rdata.ts) & (rdata.ts < 10), idx_species_in_event_target],
        0.1,
        rtol=0,
        atol=1e-15,
    )


@skip_on_valgrind
def test_event_assignment_with_expressions(tempdir):
    """Event assignments using (chains of) assignment rule variables."""
    model_name = "test_event_assignment_with_expressions"
    antimony2amici(
        """
        k = 0.5; p = 3
        x = 1; v = 0
        y := p * x
        z := y + 1
        x' = -k * x
        v' = 0
        E1: at time > 1: v = v + z
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_v", formula="v"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0.5, 4.5, 9))

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    k, p = model.get_free_parameters()
    v_expected = np.where(rdata.ts >= 1, p * np.exp(-k) + 1, 0)
    assert_allclose(rdata.by_id("v"), v_expected, rtol=1e-8)

    edata = ExpData(rdata, 1.0, 0.0)
    # fixed offset, so that the gradient is non-zero
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert np.all(np.abs(rdata.sllh) > 0.1), sensi_meth
        check_gradient(function, point, rdata.sllh).assert_success(
            always_print=True
        )


@skip_on_valgrind
def test_event_outputs_llh(tempdir):
    """Test the likelihood for multiple event outputs.

    Two outputs of an event that fires, and one output of an event that
    does not fire until the last output time, which contributes only via
    its root function value at that time.
    """
    model_name = "test_event_outputs_llh"
    antimony2amici(
        """
        k = 0.5; q = 0.1
        x = 1
        x' = -k * x + q
        E1: at (time > 1.3): x = x + 1
        E2: at (x > 2): x = 0
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
            MC("z2", formula="2 * x", event_id="E1"),
            MC("z3", formula="x", event_id="E2"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0.5, 4.5, 9))
    edata = ExpData(model)
    mz = np.full(model.n_max_event() * model.nztrue, np.nan)
    mz[:3] = [0.3, 0.6, 0.2]
    edata.set_event_measurements(mz)
    edata.set_event_noise_scales(np.ones_like(mz))
    rdata = run_simulation(model, model.create_solver(), edata)
    assert rdata.status == AMICI_SUCCESS

    z, rz = rdata.z[0], rdata.rz[0]
    assert np.all(np.abs(z - mz[:3]) > 0.1)
    assert np.abs(rz[2]) > 0.1
    res = np.append(z[:2] - mz[:2], rz[2])
    expected_llh = -np.sum(0.5 * np.log(2 * np.pi) + 0.5 * res**2)
    assert np.isclose(rdata.llh, expected_llh, rtol=1e-12)

    # residuals and chi2 don't cover event data, so any event data
    #  disables them
    assert not rdata.quadratic_llh
    assert rdata.res is None
    assert np.isnan(rdata.chi2)

    edata.set_event_measurements(np.full_like(mz, np.nan))
    edata.set_measurements(np.ones(model.nt() * model.nytrue))
    rdata = run_simulation(model, model.create_solver(), edata)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.quadratic_llh
    expected_res = ((1.0 - rdata.y) / rdata.sigmay).flatten()
    assert np.all(np.isfinite(expected_res)) and np.any(expected_res)
    assert_allclose(rdata.res, expected_res, rtol=1e-12)
    assert np.isclose(rdata.chi2, np.sum(expected_res**2), rtol=1e-12)


@skip_on_valgrind
def test_event_outputs_at_last_timepoint(tempdir):
    """Events occurring exactly at the last output timepoint.

    Their outputs enter the likelihood like those of any other event
    occurrence. The outputs of the remaining occurrences are filled in at
    that time, with only the root function values entering the likelihood.
    """
    from amici.sim.sundials import ParameterScaling

    model_name = "test_event_outputs_at_last_timepoint"
    antimony2amici(
        """
        k = 1; p = 2; q = 3; thr = 6; t1 = 5
        x = 0; y = 0
        x' = k
        y' = k
        # explicit trigger time
        E1: at time >= t1: y = p, x = x / 2
        # state-dependent trigger
        E2: at x >= thr: x = q
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_y", formula="y"),
            MC("z1", formula="p * y", event_id="E1"),
            MC("z2", formula="q * x", event_id="E2"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    assert model.get_free_parameter_ids() == ("k", "p", "q", "thr", "t1")
    T = 5.0
    model.set_timepoints([1.0, 2.0, T])
    edata = ExpData(model)
    edata.set_measurements(np.ones(model.nt() * model.nytrue))
    edata.set_noise_scales(np.ones(model.nt() * model.nytrue))
    n_max = model.n_max_event()
    # Some unmeasured occurrences and occurrence-specific noise scales, to
    # distinguish the occurrences in llh and sllh
    mz = np.ones((n_max, model.nztrue))
    mz[1, 1] = np.nan
    mz[2, 0] = np.nan
    sigma_z = 1.0 + 0.1 * np.arange(mz.size).reshape(mz.shape)
    edata.set_event_measurements(mz.flatten())
    edata.set_event_noise_scales(sigma_z.flatten())
    k, p, q = 1.0, 2.0, 3.0

    def expected(thr, t1):
        """Expected x(t), y(t), z, rz, llh, sllh (w.r.t. k, p, q, thr, t1).

        Each event occurs at most once, at or before T.
        """
        e1, e2 = t1 <= T, thr < k * T
        # states at T and their derivatives
        if e1:
            y_T, dy_T = p + k * (T - t1), [T - t1, 1, 0, 0, -k]
        else:
            y_T, dy_T = k * T, [T, 0, 0, 0, 0]
        assert not (e1 and e2)
        if e2:
            x_T, dx_T = q + k * T - thr, [T, 0, 1, -1, 0]
        elif e1:
            # the filled-in outputs of E2 depend on the update of x by E1
            x_T, dx_T = k * (T - t1 / 2), [T - t1 / 2, 0, 0, 0, -k / 2]
        else:
            x_T, dx_T = k * T, [T, 0, 0, 0, 0]
        # x and y at 1, 2, T (sigma = 1), events after 2
        res = [k - 1, 2 * k - 1, x_T - 1, k - 1, 2 * k - 1, y_T - 1]
        dres = [[1, 0, 0, 0, 0], [2, 0, 0, 0, 0], dx_T]
        dres += [[1, 0, 0, 0, 0], [2, 0, 0, 0, 0], dy_T]
        res, dres = np.array(res), np.array(dres, dtype=float)
        llh = -np.sum(0.5 * np.log(2 * np.pi) + 0.5 * res**2)
        sllh = -res @ dres
        # event outputs at the trigger: z1 = p * y, z2 = q * x
        # (occurrence, iz, residual, derivative of the residual)
        ev = []
        z1, z2 = [], []
        if e1:
            z1.append(p * k * t1)
            ev.append((0, 0, z1[-1] - mz[0, 0], [p * t1, k * t1, 0, 0, p * k]))
        if e2:
            z2.append(q * thr)
            ev.append((0, 1, z2[-1] - mz[0, 1], [0, 0, thr, q, 0]))
        # Filled-in occurrences: outputs at T, root function values enter
        # the likelihood
        rz = np.zeros((n_max, 2))
        for i in range(len(z1), n_max):
            rz[i, 0] = T - t1
            ev.append((i, 0, T - t1, [0, 0, 0, 0, -1]))
        for i in range(len(z2), n_max):
            rz[i, 1] = x_T - thr
            ev.append((i, 1, x_T - thr, np.subtract(dx_T, [0, 0, 0, 1, 0])))
        z1 += [p * y_T] * (n_max - len(z1))
        z2 += [q * x_T] * (n_max - len(z2))
        for i, iz, r, d in ev:
            if np.isnan(mz[i, iz]):
                continue
            s = sigma_z[i, iz]
            llh -= 0.5 * np.log(2 * np.pi) + np.log(s) + 0.5 * (r / s) ** 2
            sllh -= r / s**2 * np.asarray(d, dtype=float)
        return (
            [k, 2 * k, x_T],
            [k, 2 * k, y_T],
            np.array([z1, z2]).T,
            rz,
            llh,
            sllh,
        )

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    all_sensi_meths = (
        SensitivityMethod.none,
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    )
    for thr, t1, sensi_meths in [
        # E1 occurs at T
        (6.0, T, all_sensi_meths),
        # E1 occurs within roundoff before T, too close to integrate to T
        # afterwards. The state at the trigger time is used for T.
        (6.0, np.nextafter(T, 0), all_sensi_meths),
        # E2 occurs once before T (x is reset to q >= thr), E1 doesn't occur
        (2.5, 6.0, all_sensi_meths),
        # E2 is located within roundoff before T. The root-finding of the
        # solver doesn't resolve it from T, so the root is returned at T.
        # (Not with adjoint sensitivities: then, the solver only reports the
        # root after returning at T, i.e., after the end of the simulation.)
        # If such events are mishandled, this case may not terminate, so keep
        # it last.
        (T - 1e-14, 6.0, all_sensi_meths[:2]),
    ]:
        model.set_free_parameter_by_id("thr", thr)
        model.set_free_parameter_by_id("t1", t1)
        x, y, z, rz, llh, sllh = expected(thr, t1)
        # p and q only matter if E1 or E2 occur, respectively
        assert np.sum(np.abs(sllh) > 0.1) >= 4
        for sensi_meth in sensi_meths:
            solver.set_sensitivity_method(sensi_meth)
            rdata = run_simulation(model, solver, edata)
            msg = f"thr={thr}, t1={t1}, {sensi_meth.name}"
            assert rdata.status == AMICI_SUCCESS, msg
            assert_allclose(rdata.by_id("x"), x, rtol=1e-8, err_msg=msg)
            assert_allclose(rdata.by_id("y"), y, rtol=1e-8, err_msg=msg)
            assert_allclose(rdata.z, z, rtol=1e-8, err_msg=msg)
            assert_allclose(rdata.rz, rz, rtol=1e-8, atol=1e-12, err_msg=msg)
            assert_allclose(rdata.llh, llh, rtol=1e-8, err_msg=msg)
            if sensi_meth != SensitivityMethod.none:
                assert_allclose(
                    rdata.sllh, sllh, rtol=1e-6, atol=1e-10, err_msg=msg
                )

    # E1 occurs within roundoff before an earlier output timepoint: same
    # results as for E1 occurring at that timepoint
    model.set_free_parameter_by_id("thr", 6.0)
    ref_sllh = []
    for sensi_meth in all_sensi_meths[1:]:
        solver.set_sensitivity_method(sensi_meth)
        rdatas = []
        for t1 in (2.0, np.nextafter(2.0, 0)):
            model.set_free_parameter_by_id("t1", t1)
            rdatas.append(run_simulation(model, solver, edata))
            assert rdatas[-1].status == AMICI_SUCCESS, (t1, sensi_meth.name)
        ref, rdata = rdatas
        msg = sensi_meth.name
        # E1 updates x and y at 2
        assert_allclose(ref.by_id("y"), [k, p, p + k * (T - 2)], err_msg=msg)
        assert_allclose(rdata.x, ref.x, rtol=1e-14, err_msg=msg)
        assert_allclose(rdata.z, ref.z, rtol=1e-14, err_msg=msg)
        assert_allclose(rdata.rz, ref.rz, rtol=1e-14, atol=1e-14, err_msg=msg)
        assert_allclose(rdata.llh, ref.llh, rtol=1e-14, err_msg=msg)
        assert np.sum(np.abs(ref.sllh) > 0.1) >= 3
        assert_allclose(rdata.sllh, ref.sllh, rtol=1e-8, err_msg=msg)
        ref_sllh.append(ref.sllh)
    assert_allclose(*ref_sllh, rtol=1e-6)

    # E2 is located within the root-finding tolerance before an earlier
    # output timepoint. Depending on the step sizes, the solver may report the
    # root at that timepoint only after its output was recorded. The output
    # includes the event updates nevertheless.
    # Reference: E2 clearly before 2, i.e., located before recording the
    # output at 2. Outputs and sensitivities are continuous in thr there.
    model.set_free_parameter_by_id("t1", 6.0)
    model.set_free_parameter_by_id("thr", 2.0 - 1e-6)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    ref = run_simulation(model, solver, edata)
    assert ref.status == AMICI_SUCCESS
    assert np.sum(np.abs(ref.sllh) > 0.1) >= 3
    for j in (4, 8, 40):
        thr = 2.0 - j * np.spacing(2.0)
        model.set_free_parameter_by_id("thr", thr)
        for sensi_meth in all_sensi_meths:
            solver.set_sensitivity_method(sensi_meth)
            rdata = run_simulation(model, solver, edata)
            msg = f"thr=2-{j}ulp, {sensi_meth.name}"
            assert rdata.status == AMICI_SUCCESS, msg
            # E2 resets x to q at thr
            assert_allclose(
                rdata.by_id("x"),
                [k, q, q + k * T - thr],
                rtol=1e-8,
                err_msg=msg,
            )
            assert_allclose(rdata.by_id("y"), [k, 2 * k, k * T], err_msg=msg)
            assert_allclose(rdata.llh, ref.llh, rtol=1e-5, err_msg=msg)
            if sensi_meth != SensitivityMethod.none:
                assert_allclose(
                    rdata.sllh, ref.sllh, rtol=1e-5, atol=1e-5, err_msg=msg
                )


@skip_on_valgrind
def test_event_priorities(tempdir):
    """Test SBML event priorities."""

    model_name = "test_event_priorities"
    antimony2amici(
        r"""
        target1 = 1
        target2 = 2
        target3 = 3
        target3_rate = 0
        target3' = target3_rate
        trigger_time = 1

        # test time- and state-dependent triggers
        some_time = time
        some_time' = 1

        two = 2

        # three events with different priorities, where priorities
        #  don't match alphabetical order of IDs or anything the like
        E_two: \
            at some_time >= trigger_time, priority=22, fromTrigger=false:
            target2 = two * target1 + target2 - two;
        E_one: \
            at some_time >= trigger_time, priority=111, fromTrigger=false:
            target1 = 10 + time;
        E_three: \
            at some_time >= trigger_time, priority=3, fromTrigger=false:
            target3 = target1 + target2, target3_rate = 1;
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()

    # check just after the trigger time,
    # the event does not fire at *exactly* 1
    model.set_timepoints([0, 1 + 1e-6, 2])

    solver = model.create_solver()
    solver.set_tolerances(atol=1e-16, rtol=1e-14)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    rdata = run_simulation(model, solver)

    assert np.all(rdata.by_id("target1") == [1, 11, 11])
    assert np.all(rdata.by_id("target2") == [2, 22, 22])
    assert_allclose(rdata.by_id("target3"), [3, 33 + 1e-6, 33 + 1])

    # generate synthetic measurements
    edata = ExpData(rdata, 1, 0)

    # check forward sensitivities against finite differences
    check_derivatives(
        model,
        solver=solver,
        edata=edata,
        atol=1e-6,
        rtol=1e-6,
        # smaller than the offset from the trigger time
        epsilon=1e-8,
    )

    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    check_derivatives(
        model,
        solver=solver,
        edata=edata,
        atol=1e-6,
        rtol=1e-6,
        # smaller than the offset from the trigger time
        epsilon=1e-8,
    )


@skip_on_valgrind
def test_switches_triggered_by_event_assignments(tempdir):
    """Sensitivities of switches that are only triggered by events.

    The `piecewise` conditions only depend on event-assigned variables,
    i.e., they don't change between events. They are only triggered by `E1`
    and share its event time sensitivity. The same holds for `E2`, whose
    trigger is either constant between events, depends on a state but is
    crossed only due to `E1`, or depends on time only via a switch.
    `v` doesn't depend on `k`, so `E2`'s own event time sensitivity
    w.r.t. `k` would be 0.
    """
    triggers = {
        "constant": "s1 >= 1",
        "state": "s1 + v >= 1.5",
        "switched_time": "w >= 0.5",
    }
    for trigger_id, trigger in triggers.items():
        model_name = (
            f"test_switches_triggered_by_event_assignments_{trigger_id}"
        )
        antimony2amici(
            f"""
            k = 1.5
            x = 0; x' = k
            v = 0; v' = 1
            s1 = 0; s2 = 0
            acc = 0
            w := piecewise(time, s1 >= 1, 0)
            z_on = 0; z_on' = piecewise(1, s2 >= 1, 0)
            z_off = 0; z_off' = piecewise(1, s2 < 1, 0)
            E1: at x >= 1: s1 = 1
            E2: at {trigger}: s2 = 1, acc = acc + time
            """,
            model_name=model_name,
            output_dir=Path(tempdir, trigger_id),
            observation_model=[
                MC("obs_z_on", formula="z_on"),
                MC("obs_z_off", formula="z_off"),
                MC("obs_acc", formula="acc"),
            ],
        )
        model = import_model_module(
            model_name, Path(tempdir, trigger_id)
        ).get_model()
        t_end = 3.0
        model.set_timepoints([t_end])
        ik = model.get_free_parameter_ids().index("k")
        k = model.get_free_parameters()[ik]

        # Both events fire at t1 = 1 / k
        t1 = 1 / k
        y = np.array([t_end - t1, t1, t1])
        dy_dk = np.array([1, -1, -1]) / k**2
        measurements = np.array([0.0, 1.0, 2.0])
        expected_sllh = -np.sum((y - measurements) * dy_dk)
        assert abs(expected_sllh) > 1

        edata = ExpData(model)
        edata.set_measurements(measurements)
        edata.set_noise_scales(np.ones_like(measurements))
        for sens_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sens_method)
            solver.set_tolerances(rtol=1e-12, atol=1e-12)
            rdata = run_simulation(model, solver, edata=edata)
            err_msg = f"{trigger_id}, {sens_method}"
            assert rdata.status == AMICI_SUCCESS, err_msg
            assert_allclose(rdata.y[-1], y, rtol=1e-8, err_msg=err_msg)
            if sens_method == SensitivityMethod.forward:
                assert_allclose(
                    rdata.sy[-1, ik], dy_dk, rtol=1e-6, err_msg=err_msg
                )
            assert_allclose(
                rdata.sllh[ik], expected_sllh, rtol=1e-6, err_msg=err_msg
            )

    # Simultaneous events that each flip a switch
    model_name = "test_switches_simultaneous"
    antimony2amici(
        """
        k = 1.5
        x = 0; x' = k
        s = 0; u = 0
        z = 0; z' = piecewise(1, s >= 1, 0) + piecewise(3, u >= 1, 0)
        Ea: at x >= 1, priority=2: s = 1
        Eb: at x >= 1, priority=1: u = 1
        """,
        model_name=model_name,
        output_dir=Path(tempdir, "simultaneous"),
        observation_model=[MC("obs_z", formula="z")],
    )
    model = import_model_module(
        model_name, Path(tempdir, "simultaneous")
    ).get_model()
    model.set_timepoints([t_end])
    y = np.array([4 * (t_end - t1)])
    dy_dk = np.array([4 / k**2])
    measurements = np.array([0.0])
    expected_sllh = -np.sum((y - measurements) * dy_dk)
    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones_like(measurements))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.y[-1], y, rtol=1e-8)
        if sens_method == SensitivityMethod.forward:
            assert_allclose(rdata.sy[-1, 0], dy_dk, rtol=1e-6)
        assert_allclose(
            rdata.sllh[0], expected_sllh, rtol=1e-6, err_msg=str(sens_method)
        )

    # Only fixed-time events, i.e., the event time sensitivities are zero
    model_name = "test_switches_triggered_by_event_assignments_fixed"
    antimony2amici(
        """
        k = 1.5
        s = 0
        z = 0; z' = k * piecewise(1, s >= 1, 0)
        E1: at time >= 1: s = 1
        """,
        model_name=model_name,
        output_dir=Path(tempdir, "fixed"),
        observation_model=[MC("obs_z", formula="z")],
    )
    model = import_model_module(model_name, Path(tempdir, "fixed")).get_model()
    model.set_timepoints([t_end])
    y = np.array([k * (t_end - 1)])
    dy_dk = np.array([t_end - 1])
    measurements = np.array([0.0])
    expected_sllh = -np.sum((y - measurements) * dy_dk)
    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones_like(measurements))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.y[-1], y, rtol=1e-8)
        if sens_method == SensitivityMethod.forward:
            assert_allclose(rdata.sy[-1, 0], dy_dk, rtol=1e-6)
        assert_allclose(
            rdata.sllh[0], expected_sllh, rtol=1e-6, err_msg=str(sens_method)
        )


@skip_on_valgrind
@pytest.mark.parametrize("from_trigger", [True, False])
def test_event_assignment_switch_flipped_before_execution(
    tempdir, from_trigger
):
    """Sensitivities of event assignments depending on a switch that is
    flipped by a simultaneous event executed before.

    For `fromTrigger=true`, the assignment of `E2` uses the switch value from
    the trigger time, otherwise the one after `E1`.
    """
    ft = str(from_trigger).lower()
    model_name = f"test_switch_flipped_before_execution_{ft}"
    antimony2amici(
        f"""
        k = 1.5
        x = 0; x' = k
        s = 0; v = 0
        r := piecewise(2, s >= 1, 1)
        E1: at x >= 1, priority=2: s = 1
        E2: at x >= 1, priority=1, fromTrigger={ft}: v = v + r * time
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_v", formula="v")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([2.0])
    k = model.get_free_parameters()[0]

    # both events fire at t1 = 1 / k
    r = 1 if from_trigger else 2
    v = r / k
    dv_dk = -r / k**2
    expected_sllh = -v * dv_dk

    edata = ExpData(model)
    edata.set_measurements([0.0])
    edata.set_noise_scales([1.0])
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.y[-1], [v], rtol=1e-8)
        if sens_method == SensitivityMethod.forward:
            assert_allclose(rdata.sy[-1, 0], [dv_dk], rtol=1e-6)
        assert_allclose(
            rdata.sllh[0], expected_sllh, rtol=1e-6, err_msg=str(sens_method)
        )


@skip_on_valgrind
@pytest.mark.parametrize("dae", [False, True], ids=["ode", "dae"])
def test_switch_crossed_back_by_event_assignment(tempdir, dae):
    """Sensitivities of a switch turned off by an event assignment.

    The assignment to `s` crosses the `piecewise` condition in the negative
    direction, which doesn't trigger any further event. The jump in the
    right-hand side still contributes to the sensitivities via the event
    time.

    The ODE model covers `>=` and `<` conditions (`z_geq`, `z_lt`), and an
    assignment by a secondary event at a later time (`z_sec`). The DAE model
    switches the equation of an algebraic state.
    """
    if dae:
        equations = """
            a = 0.8
            z = 0; z' = a
            0 = a - piecewise(c, s >= 1, 0)
            E1: at x >= 1: s = 0
        """
        # observable -> number of time units 1 / k until the switch flips
        n_switch = {"z": 1}
    else:
        equations = """
            s2 = 1; s2' = 0
            v = 0
            z_geq = 0; z_geq' = piecewise(c, s >= 1, 0)
            z_lt = 0; z_lt' = piecewise(0, s < 1, c)
            z_sec = 0; z_sec' = piecewise(c, s2 >= 1, 0)
            E1: at x >= 1: s = 0
            E2: at x >= 2, priority=2: v = 1
            E3: at v > 0.5, priority=1: s2 = 0
        """
        n_switch = {"z_geq": 1, "z_lt": 1, "z_sec": 2}
    model_name = f"test_switch_crossed_back_{'dae' if dae else 'ode'}"
    antimony2amici(
        f"""
        const k = 1.5, c = 0.8
        x = 0; x' = k
        s = 1; s' = 0
        {equations}
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC(f"obs_{id_}", formula=id_) for id_ in n_switch],
    )
    model = import_model_module(model_name, tempdir).get_model()
    t_end = 3.0
    model.set_timepoints([t_end])
    assert model.get_free_parameter_ids() == ("k", "c")
    k, c = model.get_free_parameters()

    # z' = c until the switch flips at t = n / k, then z' = 0
    n = np.array(list(n_switch.values()))
    y = n * c / k
    dy_dp = np.array([-n * c / k**2, n / k])
    measurements = np.zeros_like(y)
    expected_sllh = -np.sum((y - measurements) * dy_dp, axis=1)
    assert np.all(np.abs(expected_sllh) > 0.1)

    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones_like(measurements))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS, sens_method
        assert_allclose(rdata.y[-1], y, rtol=1e-8)
        if sens_method == SensitivityMethod.forward:
            assert_allclose(rdata.sy[-1], dy_dp, rtol=1e-6)
        assert_allclose(
            rdata.sllh, expected_sllh, rtol=1e-6, err_msg=str(sens_method)
        )


@skip_on_valgrind
def test_event_output_sensitivities(tempdir):
    """Test the sensitivities of event outputs and of the root function value
    of an event that does not trigger.

    Covers the explicit parameter dependence of event outputs, the
    dependence on the event time for parameter-dependent time triggers,
    state-dependent triggers, and secondary events, event outputs and
    triggers that refer to expressions (assignment rules), and a model
    without (non-event) observables.
    """
    from amici.sim.sundials import ParameterScaling

    model_name = "test_event_output_sensitivities"
    model = antimony2amici(
        """
        k = 0.5; p = 0.1; c = 0.6; q = 1.3
        x = 1; w = 0
        x' = -k * x
        w' = 0
        # expressions
        pt := p * time
        kx := k * x
        xe := x
        E1: at time > q: w = w + 2
        # does not trigger
        E2: at xe < p: x = x + 1
        # c only enters via the trigger
        E3: at x < c: w = w + 1
        # secondary event, triggered by E3
        E4: at w > 0.5: w = w + 2
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("z1_px", formula="p * x", event_id="E1"),
            MC("z1_pt", formula="p * time", event_id="E1"),
            MC("z2", formula="time", event_id="E2"),
            MC("z3_t", formula="time", event_id="E3"),
            MC("z3_kx", formula="k * x", event_id="E3"),
            MC("z4", formula="time + x", event_id="E4"),
            MC("z1_pt_expr", formula="pt", event_id="E1"),
            MC("z3_kx_expr", formula="kx", event_id="E3"),
        ],
    )
    model.set_parameter_scale(ParameterScaling.none)
    t = np.linspace(0.5, 2, 4)
    model.set_timepoints(t)
    assert model.get_free_parameter_ids() == ("k", "p", "c", "q")
    assert model.ny == 0

    # E1 triggers at q, E3 and E4 at t3, E2 does not trigger until the last
    # output time T
    k, p, c, q = model.get_free_parameters()
    T = t[-1]
    x1, xT = np.exp(-k * q), np.exp(-k * T)
    t3 = np.log(1 / c) / k
    dt3 = np.array([-t3 / k, 0, -1 / (k * c), 0])
    assert t3 < q
    z_expected = [p * x1, p * q, T, t3, k * c, t3 + c, p * q, k * c]
    sz_expected = np.array(
        [
            [-p * q * x1, x1, 0, -k * p * x1],
            [0, q, 0, p],
            [0, 0, 0, 0],
            dt3,
            [c, 0, k, 0],
            dt3 + [0, 0, 1, 0],
            [0, q, 0, p],
            [c, 0, k, 0],
        ]
    ).T
    rz2 = p - xT
    drz2 = np.array([T * xT, 1.0, 0, 0])

    edata = ExpData(model)
    mz = np.full((model.n_max_event(), model.nztrue), np.nan)
    mz[0] = [1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 1.0, 2.0]
    edata.set_event_measurements(mz.flatten())
    edata.set_event_noise_scales(np.ones(mz.size))
    # Jz(z2) does not depend on the parameters (z2 = T), only Jrz(rz2)
    is_z = np.arange(model.nztrue) != 2
    sllh_expected = -(
        (np.array(z_expected) - mz[0])[is_z] @ sz_expected[:, is_z].T
        + rz2 * drz2
    )
    assert np.all(np.abs(sllh_expected) > 0.1)

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert_allclose(rdata.z[0], z_expected, rtol=1e-8)
        assert_allclose(rdata.rz[0][2], rz2, rtol=1e-8)
        if sensi_meth == SensitivityMethod.forward:
            assert_allclose(rdata.sz[0], sz_expected, rtol=1e-6, atol=1e-8)
            assert_allclose(rdata.srz[0][:, 2], drz2, rtol=1e-6)
        assert_allclose(rdata.sllh, sllh_expected, rtol=1e-6)


@pytest.mark.parametrize(
    "spline_in", ["event_observable", "trigger", "other_trigger"]
)
def test_event_outputs_splines(spline_in):
    """Event observables, and triggers of events with event observables,
    that depend on splines raise an informative error during import.
    Spline-dependent triggers of other events are supported."""
    trigger = "x < 0.5" if spline_in == "event_observable" else "spl > 4.5"
    sbml_doc = libsbml.SBMLReader().readSBMLFromString(
        antimony2sbml(
            "p = 3; x = 1; x' = -x; spl = 0; "
            f"E1: at {trigger}: x = 1; E2: at x < 0.2: x = 1"
        )
    )
    sbml_model = sbml_doc.getModel()
    CubicHermiteSpline(
        sbml_id="spl",
        nodes=[0, 1, 2],
        values_at_nodes=[sp.Symbol("p"), 4, 5],
    ).add_to_sbml_model(sbml_model)
    sbml_model.getElementBySId("spl").setConstant(False)
    de_model = SbmlImporter(sbml_model, from_file=False)._build_ode_model(
        observation_model=[
            MC(
                "z1",
                formula="spl" if spline_in == "event_observable" else "x",
                event_id="E2" if spline_in == "other_trigger" else "E1",
            )
        ],
    )
    if spline_in == "other_trigger":
        de_model.eq("z")
        de_model.eq("rz")
        return
    with pytest.raises(NotImplementedError, match="depend.* on splines"):
        de_model.eq("rz" if spline_in == "trigger" else "z")


@skip_on_valgrind
def test_random_event_ordering(tempdir):
    """For simultaneously executed events, the order of execution
    must be random."""

    model_name = "test_event_prio_rnd"
    antimony2amici(
        r"""
        target_rnd = 0
        target_first = 0
        target_last = 0
        # test time- and state-dependent triggers
        some_time = time
        some_time' = 1
        trigger_time = 1

        # {E1, E2, E3} must be executed in random order after E_first,
        # but before E_last
        E1: at some_time >= trigger_time, priority=1, fromTrigger=false:
            target_rnd = 1;
        E2: at some_time >= trigger_time, priority=1, fromTrigger=false:
            target_rnd = 2;
        E3: at some_time >= trigger_time, priority=1, fromTrigger=false:
            target_rnd = 3;
        E_first: \
            at some_time >= trigger_time, priority=10, fromTrigger=false:
            target_first = target_rnd + 2;
        E_last: \
            at some_time >= trigger_time, priority=-1, fromTrigger=false:
            target_last = target_rnd >= 1;
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()
    model.set_timepoints([0, 2, 3])
    solver = model.create_solver()

    # the outcomes of the random assignment
    outcomes = []
    N = 1000
    for i in range(N):
        rdata = run_simulation(model, solver)
        assert np.all(rdata.by_id("target_first") == [0, 2, 2])
        assert np.all(rdata.by_id("target_last") == [0, 1, 1])
        traj = rdata.by_id("target_rnd")
        assert traj[0] == 0
        assert traj[1] == traj[2]
        # collect the random outputs
        outcomes.append(traj[2])

    assert set(outcomes) == {1, 2, 3}

    # check that the outcomes are about equally distributed
    # between 1, 2, and 3
    assert np.allclose(
        [outcomes.count(1), outcomes.count(2), outcomes.count(3)],
        [N / 3, N / 3, N / 3],
        rtol=0.25,
    )


@skip_on_valgrind
def test_event_uses_values_from_trigger_time(tempdir):
    """For simultaneously executed events, check that values from trigger
    times are used to compute the state update."""

    model_name = "test_event_vals_trig_time"
    antimony2amici(
        r"""
        some_time = time
        some_time' = 1
        trigger_time = 0.5
        target1 = 2
        target2 = 0
        one = 1
        three = 3

        E1: at some_time >= trigger_time, priority=10, fromTrigger=false:
            target1 = 10,
            target2 = target1 + one;

        E2: at some_time >= trigger_time, priority=-10, fromTrigger=true:
            # this must reset `target1` to its initial value!!
            target1 = target1,
            target2 = target2 + three
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()
    model.set_timepoints([0, 1.1, 2])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    rdata = run_simulation(model, solver)
    assert np.all(rdata.by_id("target1") == [2, 2, 2])
    assert np.all(rdata.by_id("target2") == [0, 3, 3])

    # generate synthetic measurements
    edata = ExpData(rdata, 1, 0)

    # check sensitivities against finite differences

    for sens_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sens_method)
        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-6,
            rtol=1e-6,
            # smaller than the offset from the trigger time
            epsilon=1e-8,
        )


@pytest.fixture(scope="module", params=[False, True], ids=["ode", "dae"])
def state_dependent_event_model_module(request, tmp_path_factory):
    """A model with a state-dependent event.

    The DAE variant has an additional algebraic state `y = x`.
    """
    dae = request.param
    model_name = f"state_dependent_event_asa{'_dae' if dae else ''}"
    rhs = "y = 1; x' = -k * y + q; 0 = y - x" if dae else "x' = -k * x + q"
    outdir = tmp_path_factory.mktemp(model_name)
    antimony2amici(
        f"""
        k = 0.5; q = 0.1
        x = 1
        {rhs}
        E1: at (x < 0.5): x = x + 1
        """,
        model_name=model_name,
        output_dir=outdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    return import_model_module(model_name, outdir)


@skip_on_valgrind
@pytest.mark.parametrize(
    "interpolation_type",
    [InterpolationType.hermite, InterpolationType.polynomial],
)
@pytest.mark.parametrize("t_end", [4.5, 5.0])
def test_adjoint_sensitivities_state_dependent_event(
    state_dependent_event_model_module, t_end, interpolation_type
):
    """Test adjoint sensitivities for a parameter whose right-hand side
    derivative jumps at a state-dependent event.

    For `t_end = 5`, the event fires twice.
    """
    model = state_dependent_event_model_module.get_model()
    t = np.linspace(0.5, t_end, 10)
    model.set_timepoints(t)
    edata = ExpData(model)
    edata.set_measurements(np.full(len(t), 0.5))
    edata.set_noise_scales(np.ones(len(t)))

    sllh = {}
    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sensi_meth)
        solver.set_interpolation_type(interpolation_type)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        sllh[sensi_meth] = rdata.sllh
    assert np.all(np.abs(sllh[SensitivityMethod.forward]) > 0.1)
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


@skip_on_valgrind
def test_solver_reuse_across_sensitivity_settings(
    state_dependent_event_model_module,
):
    """Changing sensitivity settings between simulations with the same
    solver gives the same results as a new solver."""
    model = state_dependent_event_model_module.get_model()
    t = np.linspace(0.5, 5.0, 10)
    model.set_timepoints(t)
    edata = ExpData(model)
    edata.set_measurements(np.full(len(t), 0.5))
    edata.set_noise_scales(np.ones(len(t)))
    # the event fires twice
    assert run_simulation(model, model.create_solver()).by_id("x")[-1] > 1.0

    check_solver_reuse_across_sensitivity_settings(
        model,
        model.create_solver(),
        edatas={
            SensitivityMethod.forward: edata,
            SensitivityMethod.adjoint: edata,
        },
        plists=([0, 1], [1], [1, 0]),
        fields=("x", "llh", "sllh", "sx", "sy", "sx0"),
        nonzero_fsa_fields=("sx",),
    )


@skip_on_valgrind
def test_posteq_events_are_handled(tempdir):
    """Test that events are handled during post-equilibration."""

    model_name = "test_posteq_events_are_handled"
    antimony2amici(
        r"""
        some_time = 0
        some_time' = piecewise(1, (time < 10), 0)

        bolus = 1
        target_initial = 0
        target = target_initial
        E1: at time > 1: target = target + bolus
        E2: at some_time >= 2: target = target + bolus
        """,
        observation_model=[MC("obs_target", formula="target")],
        model_name=model_name,
        output_dir=tempdir,
        verbose=True,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    solver = model.create_solver()

    # test without post-equilibration
    model.set_timepoints([10])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("target").squeeze() == 2.0
    assert rdata.by_id("obs_target").squeeze() == 2.0

    # test with post-equilibration
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    model.set_timepoints([np.inf])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("target").squeeze() == 2.0
    assert rdata.by_id("obs_target").squeeze() == 2.0
    assert rdata.posteq_t == 10.0

    # check sensitivities against finite differences
    edata = ExpData(rdata, 1, 0, 0)
    for sens_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)

        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-12,
            rtol=1e-7,
            epsilon=1e-8,
        )


@skip_on_valgrind
def test_posteq_event_outputs(tempdir):
    """Event outputs with post-equilibration.

    Event outputs are recorded until the last finite output timepoint. The
    outputs of events that did not occur until then are not filled in.
    """
    model_name = "test_posteq_event_outputs"
    antimony2amici(
        r"""
        k = 0.3
        x = 1
        x' = -k * x
        E1: at time > 1: x = x + 1
        """,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
        ],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    model.set_timepoints([0.5, 2.0, np.inf])
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # E1 occurs once, before the last finite timepoint
    assert_allclose(rdata.z[0, 0], np.exp(-0.3), rtol=1e-8)
    # the outputs of events that did not occur are not filled in
    assert np.all(rdata.z[1:, 0] == 0.0)
    assert np.all(rdata.rz == 0.0)

    edata = ExpData(rdata, 1.0, 1.0, 0)
    # only the first occurrence of E1 is measured
    z_meas = np.full(model.nztrue * model.n_max_event(), np.nan)
    z_meas[0] = 0.5
    edata.set_event_measurements(z_meas)
    edata.set_measurements(np.asarray(edata.get_measurements()) + 0.1)

    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_method
        assert np.all(np.abs(rdata.sllh) > 0.1), sensi_method
        check_gradient(function, point, rdata.sllh).assert_success(
            always_print=True
        )

    # An output timepoint within roundoff after E1, followed by
    # post-equilibration or another output timepoint: same results as for an
    # output at the trigger time
    rdatas = {}
    for t_last in (np.inf, 2.0):
        for t in (1.0, np.nextafter(1.0, 2.0)):
            model.set_timepoints([0.5, t, t_last])
            edata.set_timepoints([0.5, t, t_last])
            for sensi_method in (
                SensitivityMethod.forward,
                SensitivityMethod.adjoint,
            ):
                solver.set_sensitivity_method(sensi_method)
                rdata = run_simulation(model, solver, edata)
                msg = (t_last, t, sensi_method)
                assert rdata.status == AMICI_SUCCESS, msg
                rdatas[msg] = rdata
    for (t_last, _, sensi_method), rdata in rdatas.items():
        msg = str((t_last, sensi_method))
        # same method, output at the trigger time
        ref = rdatas[t_last, 1.0, sensi_method]
        assert_allclose(rdata.x, ref.x, rtol=1e-14, atol=1e-14, err_msg=msg)
        assert_allclose(rdata.z, ref.z, rtol=1e-14, err_msg=msg)
        assert_allclose(rdata.llh, ref.llh, rtol=1e-14, err_msg=msg)
        assert np.all(np.abs(ref.sllh) > 0.1), msg
        assert_allclose(rdata.sllh, ref.sllh, rtol=1e-8, err_msg=msg)
        ref = rdatas[t_last, 1.0, SensitivityMethod.forward]
        assert_allclose(rdata.sllh, ref.sllh, rtol=1e-6, err_msg=msg)


@skip_on_valgrind
def test_presim_event_outputs(tempdir):
    """Event outputs with presimulation.

    The outputs of events that did not occur are only filled in at the last
    output timepoint of the main simulation, not at the end of the
    presimulation, also if the last output timepoint is the initial time of
    the main simulation.
    """
    model_name = "test_presim_event_outputs"
    antimony2amici(
        r"""
        k = 0.3
        q = 0.5
        x = 1
        x' = -k * x + q
        # never occurs (x -> q / k < 3)
        E1: at x > 3: x = x + 1
        E2: at time > 1: x = x + 1
        """,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
            MC("z2", formula="x", event_id="E2"),
        ],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12, rtol_quad=1e-10)
    point = np.asarray(model.get_free_parameters())

    # E2 occurs during the main simulation, or not at all
    for timepoints in ([0.2, 2.2], [0.0]):
        model.set_timepoints(timepoints)
        solver.set_sensitivity_order(SensitivityOrder.none)
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS
        edata = ExpData(rdata, 1.0, 1.0, 0)
        edata.t_presim = 0.5
        # first occurrences of E1 and E2
        z_meas = np.full(model.nztrue * model.n_max_event(), np.nan)
        z_meas[:2] = [0.5, 2.0]
        edata.set_event_measurements(z_meas)

        function, _ = run_simulation_to_function_and_derivative(
            amici_model=model,
            amici_solver=solver,
            amici_edata=edata,
            derivative_variables=["llh"],
        )
        solver.set_sensitivity_order(SensitivityOrder.first)
        for sensi_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver.set_sensitivity_method(sensi_method)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS, (timepoints, sensi_method)
            assert np.all(np.abs(rdata.sllh) > 1e-3), (
                timepoints,
                sensi_method,
            )
            check_gradient(function, point, rdata.sllh).assert_success(
                always_print=True
            )


@skip_on_valgrind
def test_preeq_presim_preserve_heaviside_state(tempdir):
    """Test the state of event trigger functions is preserved after
    pre-equilibration and presimulation.

    I.e., the trigger.initialValue is only applied in the very beginning.
    """

    model_name = "test_preeq_presim_preserve_heaviside_state"
    antimony2amici(
        r"""
        some_time = 0
        some_time' = piecewise(1, (time <= 10), 0)

        target1 = 0
        target2 = 0

        # random parameter to be able to enable
        #  pre-equilibration and presimulation
        k1 = 42

        # this should only trigger at the beginning of the first period
        E1: at true, t0=false:
            target1 = target1 + 1;
        # this will only trigger at the beginning of the second period
        #  if the trigger is not re-initialized to `true`
        E2: at some_time >= 10 and time < 1, t0 = true:
            target2 = target2 + 1;
        """,
        fixed_parameters=["k1"],
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 2, 3))
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    solver = model.create_solver()

    # Only main simulation. E1 triggers, E2 does not.
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert list(rdata.by_id("target1")) == [1.0, 1.0, 1.0]
    assert list(rdata.by_id("target2")) == [0.0, 0.0, 0.0]

    # Pre-equilibration + main simulation. Both E1 and E2 trigger.
    edata = ExpData(rdata, 1, 0, 0)
    edata.fixed_parameters_pre_equilibration = [1]
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert list(rdata.by_id("target1")) == [1.0, 1.0, 1.0]
    assert list(rdata.by_id("target2")) == [1.0, 1.0, 1.0]

    # Pre-simulation + main simulation. Both E1 and E2 trigger.
    # E2 (which triggers shortly after t=0) has not fired yet at the first
    # main-simulation timepoint.
    edata = ExpData(rdata, 1, 0, 0)
    edata.fixed_parameters_presimulation = [1]
    edata.t_presim = 10
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert list(rdata.by_id("target1")) == [1.0, 1.0, 1.0]
    assert list(rdata.by_id("target2")) == [0.0, 1.0, 1.0]

    # Pre-equilibration + pre-simulation + main simulation.
    # Both E1 and E2 trigger.
    edata = ExpData(rdata, 1, 0, 0)
    edata.fixed_parameters_pre_equilibration = [1]
    edata.fixed_parameters_presimulation = [1]
    edata.t_presim = 10
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert list(rdata.by_id("target1")) == [1.0, 1.0, 1.0]
    assert list(rdata.by_id("target2")) == [1.0, 1.0, 1.0]


@skip_on_valgrind
def test_event_noise_parameter_derivative(tempdir):
    """Test the sensitivity of the likelihood with respect to a parameter of
    an event noise formula, with the noise scale from the model and from
    the measurements."""
    from amici.sim.sundials import ParameterScaling

    model_name = "test_event_noise_parameter_derivative"
    antimony2amici(
        """
        k = 0.5; sd = 0.3
        x = 1
        x' = -k * x
        E1: at time > 1: x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1", sigma="sd"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    t = np.linspace(0.5, 2, 4)
    model.set_timepoints(t)
    assert model.get_free_parameter_ids() == ("k", "sd")
    sd = 0.3

    for sigma_from_edata in (False, True):
        edata = ExpData(model)
        mz = np.full(model.n_max_event() * model.nztrue, np.nan)
        # E1 occurs once; the second occurrence is filled in at the last
        # timepoint, where only the root function value `time - 1` enters
        mz[:2] = 1.0
        edata.set_event_measurements(mz)
        sigma_z = np.full_like(mz, np.nan)
        if sigma_from_edata:
            sigma_z[:2] = sd
        edata.set_event_noise_scales(sigma_z)

        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        for sensi_meth in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver.set_sensitivity_method(sensi_meth)
            rdata = run_simulation(model, solver, edata)
            msg = f"{sigma_from_edata=}, {sensi_meth.name}"
            assert rdata.status == AMICI_SUCCESS, msg
            assert_allclose(rdata.rz[1, 0], t[-1] - 1, rtol=1e-8, err_msg=msg)

            if sigma_from_edata:
                expected = 0.0
            else:
                res = rdata.z[0, 0] - mz[0]
                rz = rdata.rz[1, 0]
                expected = (-1 / sd + res**2 / sd**3) + (
                    -1 / sd + rz**2 / sd**3
                )
                assert abs(-1 / sd + rz**2 / sd**3) > 1
            assert np.isclose(rdata.sllh[1], expected, atol=1e-6), msg
            if sensi_meth == SensitivityMethod.forward:
                # d sigma_z1 / d (k, sd)
                assert_allclose(
                    rdata.ssigmaz[:2, :, 0],
                    [[0, 0 if sigma_from_edata else 1]] * 2,
                    err_msg=msg,
                )


@skip_on_valgrind
def test_heaviside_reinit_after_preeq(tempdir):
    """Test that event triggers are re-evaluated from the re-initialized
    state after pre-equilibration / pre-simulation.

    A ``piecewise`` trigger reads a state that is re-initialized from a fixed
    parameter at the beginning of the main simulation. The trigger state must
    be computed from the re-initialized state, not from the
    pre-equilibration / pre-simulation state (gh-3316).
    """
    model_name = "test_heaviside_reinit_after_preeq"
    antimony2amici(
        r"""
        drug_level_0 = 0
        switch_time_0 = 0
        species drug_level = drug_level_0
        species switch_time = switch_time_0
        species readout_y = 0
        k_prod = 1
        k_deg = 1
        input := k_prod * drug_level * piecewise(0, time < switch_time, 1)
        readout_y' = input - k_deg * readout_y
        """,
        fixed_parameters=["drug_level_0", "switch_time_0"],
        model_name=model_name,
        output_dir=tempdir,
    )
    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    model.set_reinitialize_fixed_parameter_initial_states(True)
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    timepoints = np.array([0.0, 1.0, 2.0, 3.0, 5.0])
    model.set_timepoints(timepoints)
    solver = model.create_solver()
    solver.set_tolerances(atol=1e-14, rtol=1e-10)

    # pre-equilibration: no drug, switch at t=0
    # main simulation: drug on, switched on at t=2
    edata = ExpData(model)
    edata.fixed_parameters = [1.0, 2.0]
    edata.fixed_parameters_pre_equilibration = [0.0, 0.0]
    edata.reinitialize_fixed_parameter_initial_states = True

    y_expected = np.where(timepoints < 2, 0.0, 1 - np.exp(-(timepoints - 2)))

    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("readout_y"), y_expected, atol=1e-8)

    # pre-equilibration + pre-simulation + main simulation
    # pre-simulation on [-1, 0]: drug on, switched on at t=-2, i.e., the
    # input is on throughout the pre-simulation. With the pre-equilibration
    # state (switch at t=0), the trigger would evaluate to "off" at t=-1.
    # Similarly, at the start of the main simulation (switch at t=2), the
    # trigger is "off", while it would be "on" based on the pre-simulation
    # state (switch at t=-2).
    edata.t_presim = 1.0
    edata.fixed_parameters_presimulation = [1.0, -2.0]
    y_presim_end = 1 - np.exp(-1)
    y_expected_presim = y_presim_end * np.exp(-timepoints) + y_expected
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    # state at the end of the pre-simulation
    # (= initial state of the main simulation)
    assert_allclose(
        rdata.x0[model.get_state_ids().index("readout_y")],
        y_presim_end,
        atol=1e-8,
    )
    assert_allclose(rdata.by_id("readout_y"), y_expected_presim, atol=1e-8)

    # forward sensitivities
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    check_derivatives(model, solver=solver, edata=edata)

    edata.t_presim = 0.0
    edata.fixed_parameters_presimulation = []
    check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
def test_event_measurement_without_event(tempdir):
    """Test the likelihood and its sensitivities for a measurement of an
    event that does not occur until the last output time.

    Only the root function value at the last output time enters the
    likelihood, not the event output.
    """
    model_name = "event_measurement_without_event"
    antimony2amici(
        """
        k = 0.5; q = 0.1
        x = 1
        x' = -k * x + q
        E1: at (x < 0.1): x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="2 * x", event_id="E1"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0.5, 2, 4))
    edata = _event_output_problem(model, [0.3])

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())

    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        rz = rdata.rz[0, 0]
        assert abs(rz) > 0.1
        assert np.isclose(
            rdata.llh, -0.5 * np.log(2 * np.pi) - 0.5 * rz**2, rtol=1e-12
        )
        if sensi_meth == SensitivityMethod.forward:
            assert np.all(np.abs(rdata.sllh) > 0.01)
        check_gradient(function, point, rdata.sllh).assert_success(
            always_print=True
        )


@skip_on_valgrind
def test_gh2926(tempdir):
    """Two simultaneous events. Event `E1` changes the root function
    for the piecewise-switch from 0 to <0."""

    model_name = "test_gh2926"
    antimony2amici(
        r"""
        some_time = 0
        some_time' = 1

        threshold = 0

        x1 := piecewise(2, (some_time >= threshold), 1)
        E1: at some_time >= 0, t0 = false: threshold = 10
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    # check output just after t=10, otherwise the solver stops at `10 - eps`
    #  and the event triggers only after the output was recorded
    model.set_timepoints([0, 5, 10.1, 11])
    solver = model.create_solver()

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("x1").tolist() == [1.0, 1.0, 2.0, 2.0]


@skip_on_valgrind
def test_event_assignment_just_below_other_trigger(tempdir):
    """A root crossed back right after reinitialization triggers its event.

    ``EA`` fires periodically and its assignment sets ``y`` to just
    below ``EB``'s threshold, which is a down-crossing of ``EB``'s trigger.
    Within the post-reinitialization solver step, ``y`` increases,
    and ``EB`` immediately crosses back over the threshold,
    triggering ``EB``. If this crossing is missed, ``EB`` never fires, and
    ``y`` is never reset.
    """
    model_name = "test_event_assignment_just_below_other_trigger"
    eps = 1e-15
    antimony2amici(
        rf"""
        x = 0
        x' = 1
        y = 5
        y' = 1

        n_fired_A = 0
        n_fired_B = 0

        EA: at x >= 1:
            n_fired_A = n_fired_A + 1,
            x = 0,
            y = 1 - {eps};

        EB: at y >= 1:
            n_fired_B = n_fired_B + 1,
            y = 5;
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    n_periods = 5
    model.set_timepoints([n_periods + 0.5])
    solver = model.create_solver()

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("n_fired_A")[-1] == n_periods
    assert rdata.by_id("n_fired_B")[-1] == n_periods


@skip_on_valgrind
def test_root_after_reinit_ignores_just_fired_event(tempdir):
    """An event moving its own trigger back by less than the tolerances does
    not fire again.

    Read literally, the dynamics below cross the threshold, drop back below
    it, and cross again, i.e. two distinct trigger events occur. However,
    ``E1`` moves its trigger back by less than the integration tolerances,
    while the trigger keeps moving towards the threshold. This is not
    distinguishable from roundoff, so ``E1`` is considered still triggered.

    ``recovering`` is set by ``E1`` itself and never reset, so after the
    assignment, ``x`` reaches the threshold again within a time far below
    the resolution of the root-finding.

    ``E2`` is a second, independent event whose threshold ``y`` is moved
    to in the same way, from below. It fires at the same time as ``E1``.
    """
    model_name = "test_root_after_reinit_ignores_just_fired_event"
    margin_below_threshold = 1e-13
    antimony2amici(
        rf"""
        x = 0
        y = 0
        z = 0
        recovering = 0
        recovering' = 0
        k = 1
        x' = k + 1e10 * recovering
        y' = 1e10 * recovering
        z' = k - z

        n_fired_1 = 0
        n_fired_2 = 0
        threshold = 1

        E1: at x >= threshold:
            n_fired_1 = n_fired_1 + 1,
            recovering = 1,
            x = {1.0 - margin_below_threshold},
            y = {1.0 - margin_below_threshold},
            z = z + 1;

        E2: at y >= threshold:
            n_fired_2 = n_fired_2 + 1,
            z = z + 2;
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_z", formula="z")],
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    t_end = 1.5
    model.set_timepoints([t_end])
    solver = model.create_solver()

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # E1's own immediate repeat is (deliberately) suppressed.
    assert rdata.by_id("n_fired_1")[-1] == 1
    assert any(
        m.identifier == "TRIGGER_WITHIN_TOLERANCE" for m in rdata.messages
    )
    # E2's genuine, simultaneous first crossing is still correctly handled.
    assert rdata.by_id("n_fired_2")[-1] == 1

    # Analytical solution: `z` jumps by 3 at t1 = threshold / k (1 from E1,
    # 2 from E2), so z(T) = k + (3 - k exp(-t1)) exp(-(T - t1)).
    k, threshold = model.get_free_parameters()
    assert list(model.get_free_parameter_ids()) == ["k", "threshold"]
    t1 = threshold / k
    z_end = k + (3 - k * np.exp(-t1)) * np.exp(-(t_end - t1))
    dz_dt1 = 3 * np.exp(-(t_end - t1))
    dz_dp = np.array(
        [1 - np.exp(-t_end) - dz_dt1 * threshold / k**2, dz_dt1 / k]
    )
    assert_allclose(rdata.by_id("z")[-1], z_end, rtol=1e-6)

    # Forward and adjoint sensitivities must both include E2's event-time
    # sensitivity, i.e., match the analytical gradient.
    measurement = 3.0
    edata = ExpData(rdata, 1, 0, 0)
    edata.set_measurements([measurement])
    expected_sllh = (measurement - z_end) * dz_dp
    for sens_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-10, atol=1e-14)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(
            rdata.sllh, expected_sllh, rtol=1e-6, err_msg=str(sens_method)
        )


def test_root_after_reinit_ignores_all_simultaneous_events(tempdir):
    """Spurious re-detections are suppressed for every event of a
    simultaneous group, not only for the first one processed.

    ``E1`` and ``E2`` share the same trigger and fire together. ``E1``
    resets ``x`` to just below the threshold and switches on an enormous
    rate, so the solver re-reports *both* roots right after
    reinitialization. Both must be recognized as already handled.
    """
    model_name = "test_root_after_reinit_ignores_all_simultaneous_events"
    antimony2amici(
        """
        x = 0
        recovering = 0
        recovering' = 0
        x' = 1 + 1e10 * recovering

        n_fired_1 = 0
        n_fired_2 = 0

        E1: at x >= 1:
            n_fired_1 = n_fired_1 + 1,
            recovering = 1,
            x = 1 - 1e-13;

        E2: at x >= 1:
            n_fired_2 = n_fired_2 + 1;
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    model.set_timepoints([1.5])

    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("n_fired_1")[-1] == 1
    assert rdata.by_id("n_fired_2")[-1] == 1


@skip_on_valgrind
@pytest.mark.parametrize(
    "from_trigger",
    [(True, True), (False, False), (False, True), (True, False)],
    ids=["true", "false", "false_true", "true_false"],
)
@pytest.mark.parametrize("e1_first", [True, False])
def test_simultaneous_events_sensitivities(tempdir, from_trigger, e1_first):
    """Sensitivities for simultaneous events, where the earlier one changes a
    state used by the later one.

    `from_trigger` is the `fromTrigger` attribute of `E1` and `E2`.
    """
    ft1, ft2 = from_trigger
    ft1_str, ft2_str = str(ft1).lower(), str(ft2).lower()
    model_name = (
        f"test_simultaneous_events_{int(ft1)}{int(ft2)}{int(e1_first)}"
    )
    prio1, prio2 = (2, 1) if e1_first else (1, 2)
    antimony2amici(
        f"""
        k = 0.5; p = 3
        x = 1; v = 0
        x' = -k * p * x
        v' = 0
        E1: at p * x < 0.9, priority={prio1}, fromTrigger={ft1_str}: x = 0.8 * x
        E2: at p * x < 0.9, priority={prio2}, fromTrigger={ft2_str}: v = v + 2 * p * x
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_v", formula="v"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 4, 9))

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # E2 uses the value of x before E1, unless E1 is executed first and
    #  E2's assignment is evaluated at execution time
    x_e2 = 0.9 / 3 * (0.8 if e1_first and not ft2 else 1)
    assert_allclose(rdata.by_id("v")[-1], 2 * 3 * x_e2, rtol=1e-8)

    edata = ExpData(rdata, 1.0, 0.0)
    # fixed offset, so that the gradient is non-zero
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())
    solver.set_sensitivity_order(SensitivityOrder.first)
    sllh = {}
    for sensi_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert np.all(np.abs(rdata.sllh) > 0.1), sensi_meth
        sllh[sensi_meth] = rdata.sllh
        # Explicit tolerance: the auto-derived one is too loose here, as the
        #  largest finite-difference steps cross the event.
        check_gradient(function, point, rdata.sllh, atol=1e-4).assert_success(
            always_print=True
        )
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


@skip_on_valgrind
def test_simultaneous_events_heaviside_crossed_by_assignment(tempdir):
    """Adjoint sensitivities for simultaneous events, where the assignment of
    the first one crosses a `piecewise` switch before the second one is
    executed.

    The switch gets its own discontinuity, but shares the event time of the
    triggering events.
    """
    model_name = "test_simultaneous_events_heaviside_crossed"
    antimony2amici(
        """
        k = 0.5; p = 2.1
        x = 1; y = 0; z = 0
        x' = -k * x
        y' = piecewise(1, x > 2, 0)
        z' = 0
        E1: at time > p, priority=2: x = x + 2
        E2: at time > p, priority=1, fromTrigger=false: z = z + x
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_y", formula="y"),
            MC("obs_z", formula="z"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 6, 13))

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # the switch is on right after the events
    assert rdata.by_id("y")[-1] > 0

    edata = ExpData(rdata, 1.0, 0.0)
    # fixed offset, so that the gradient is non-zero
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    solver.set_sensitivity_order(SensitivityOrder.first)
    sllh = {}
    for sensi_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert np.all(np.abs(rdata.sllh) > 0.1), sensi_meth
        sllh[sensi_meth] = rdata.sllh
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


@skip_on_valgrind
@pytest.mark.parametrize("levels", [1, 2])
def test_trigger_time_values_after_secondary_event(tempdir, levels):
    """Sensitivities for an event using values from the trigger time, which
    is executed after secondary events were triggered.

    `E1` triggers `E3`, which, for two levels, triggers `E4` (otherwise,
    `E4` triggers later). `E2` is executed last and uses the value of `x`
    before `E1`, i.e., `v = 0.9 / p`.
    """
    model_name = f"test_trigger_time_values_after_secondary_event_{levels}"
    e3_x = ", x = x / 2" if levels == 2 else ""
    antimony2amici(
        f"""
        k = 0.5; p = 3
        x = 1; v = 0; w = 0; y = 0
        x' = -k * p * x
        v' = 0
        w' = 0
        y' = 0
        E1: at p * x < 0.9, priority=5, fromTrigger=false: x = x / 4
        E2: at p * x < 0.9, priority=1, fromTrigger=true: v = v + x
        E3: at x < 0.1, priority=4, fromTrigger=false: w = w + 1{e3_x}
        E4: at x < 0.05, priority=3, fromTrigger=false: y = y + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_v", formula="v"),
            MC("obs_w", formula="w"),
            MC("obs_y", formula="y"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 4, 9))

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("v")[-1], 0.9 / 3, rtol=1e-8)
    assert_allclose(rdata.by_id("w")[-1], 1.0)
    assert_allclose(rdata.by_id("y")[-1], 1.0)

    # dv/dk = 0, dv/dp = -0.9 / p^2
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert model.get_free_parameter_ids() == ("k", "p")
    ix_v = model.get_state_ids().index("v")
    assert_allclose(rdata.sx[-1, :, ix_v], [0.0, -0.1], rtol=1e-6, atol=1e-10)
    solver.set_sensitivity_order(SensitivityOrder.none)

    edata = ExpData(rdata, 1.0, 0.0)
    # fixed offset, so that the gradient is non-zero
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())
    solver.set_sensitivity_order(SensitivityOrder.first)
    sllh = {}
    for sensi_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert np.all(np.abs(rdata.sllh) > 0.05), sensi_meth
        check_gradient(function, point, rdata.sllh, atol=1e-4).assert_success(
            always_print=True
        )
        sllh[sensi_meth] = rdata.sllh
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


def _event_output_problem(model, event_measurements):
    """Experimental data with measurements only for the event outputs."""
    nt = model.nt()
    edata = ExpData(model)
    edata.set_measurements(np.full(nt * model.nytrue, np.nan))
    edata.set_noise_scales(np.ones(nt * model.nytrue))
    mz = np.full(model.n_max_event() * model.nztrue, np.nan)
    mz[: len(event_measurements)] = event_measurements
    edata.set_event_measurements(mz)
    edata.set_event_noise_scales(np.ones_like(mz))
    return edata


@skip_on_valgrind
def test_adjoint_sensitivities_event_outputs(tempdir):
    """Adjoint sensitivities for event outputs, with fewer events than
    `n_max_event` and with as many events as `n_max_event`."""
    model_name = "test_adjoint_sensitivities_event_outputs"
    antimony2amici(
        """
        k = 0.5; q = 0.1
        x = 1
        x' = -k * x + q
        E1: at (time > 1.3): x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0.5, 4.5, 9))
    assert model.n_max_event() > 1

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)

    # E1 occurs once
    for n_max_event in (model.n_max_event(), 1):
        model.set_n_max_event(n_max_event)
        edata = _event_output_problem(model, [0.3])
        function, _ = run_simulation_to_function_and_derivative(
            amici_model=model,
            amici_solver=solver,
            amici_edata=edata,
            derivative_variables=["llh"],
        )
        point = np.asarray(model.get_free_parameters())

        for sensi_meth in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver.set_sensitivity_method(sensi_meth)
            rdata = run_simulation(model, solver, edata)
            msg = f"{sensi_meth=}, {n_max_event=}"
            assert rdata.status == AMICI_SUCCESS, msg
            if sensi_meth == SensitivityMethod.forward:
                assert np.all(np.abs(rdata.sllh) > 0.1), msg
            check_gradient(function, point, rdata.sllh).assert_success(
                always_print=True
            )


@skip_on_valgrind
def test_explicit_trigger_time_changed_by_events(tempdir):
    """Trigger times that depend on parameters changed by events.

    ``level``, ``switch_time``, and ``other_switch_time`` are targets of
    event assignments and are thus converted to state variables with zero
    time derivative. The trigger times of the switches of ``u`` and ``v``
    therefore only change at events, and the switches are handled at their
    precomputed trigger times instead of by root-finding (gh-3365).

    The structure mimics a PEtab v2 problem with time-dependent stimuli:
    The condition changes are applied by ``E0`` at ``t = 0``, after
    pre-equilibration without the stimuli. ``v`` is switched on before
    ``u``, which must not affect ``u``. ``E1`` postpones the switch of
    ``u``, switching ``u`` off and on again.

    The fast state ``x`` makes the solver reduce the step size below the
    floating point resolution of ``t`` right after the switch of ``u``. For
    root functions that are exactly zero at that time, root-finding can
    report a spurious reverse crossing.
    """
    model_name = "test_explicit_trigger_time_changed_by_events"
    antimony2amici(
        r"""
        preeq_indicator = 0
        level = 0
        level_on = 3
        switch_time = 0
        other_switch_time = 0
        t_on = 60
        t_other = 30
        t_off = 70
        t_on2 = 100
        k = 1
        x = 0
        u := level * piecewise(0, time < switch_time, 1)
        v := piecewise(0, time < other_switch_time, 1)
        x' = k * (u - x)
        E0: at (preeq_indicator < 0.5 && time >= 0), t0 = false:
            level = level_on, switch_time = t_on,
            other_switch_time = t_other;
        E1: at time >= t_off: switch_time = t_on2;
        """,
        fixed_parameters=["preeq_indicator"],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E0, E1, and two root functions for each of the piecewise switches,
    #  none of which requires root-finding
    assert model.ne == 6
    assert model.ne_solver == 0

    def create_edatas():
        """Create ExpData objects without and with pre-equilibration."""
        edata = ExpData(model)
        edata.fixed_parameters = [0.0]
        edata_preeq = ExpData(edata)
        edata_preeq.fixed_parameters_pre_equilibration = [1.0]
        return edata, edata_preeq

    # fast `x`, and tight tolerances, as in gh-3365
    model.set_free_parameter_by_id("k", 1e8)
    timepoints = np.array(
        [0, 29.99, 30, 30.01, 59.99, 60, 60.01, 61, 69.99, 70, 70.01]
        + [99.99, 100, 100.01]
    )
    model.set_timepoints(timepoints)
    u_expected = np.where(
        ((60 <= timepoints) & (timepoints < 70)) | (timepoints >= 100), 3, 0
    )
    v_expected = np.where(timepoints < 30, 0, 1)
    solver = model.create_solver()
    solver.set_tolerances(atol=1e-16, rtol=1e-8)
    for edata in create_edatas():
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.by_id("u"), u_expected)
        assert_allclose(rdata.by_id("v"), v_expected)

    # analytical solution and sensitivities
    model.set_free_parameter_by_id("k", 1.0)
    timepoints = np.array([0, 45, 65, 69, 75, 99, 105, 120], dtype=float)
    model.set_timepoints(timepoints)
    x_70 = 3 * (1 - np.exp(-10))
    x_100 = x_70 * np.exp(-30)
    x_expected = np.select(
        [timepoints < 60, timepoints < 70, timepoints < 100],
        [
            0,
            3 * (1 - np.exp(-(timepoints - 60))),
            x_70 * np.exp(-(timepoints - 70)),
        ],
        3 + (x_100 - 3) * np.exp(-(timepoints - 100)),
    )
    solver = model.create_solver()
    solver.set_tolerances(atol=1e-14, rtol=1e-10)
    edata, edata_preeq = create_edatas()
    for cur_edata in (edata, edata_preeq):
        rdata = run_simulation(model, solver, cur_edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.by_id("x"), x_expected, rtol=1e-8, atol=1e-12)

    solver.set_sensitivity_order(SensitivityOrder.first)
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sens_method)
        check_derivatives(model, solver=solver, edata=edata)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    check_derivatives(model, solver=solver, edata=edata_preeq)


@skip_on_valgrind
def test_explicit_trigger_time_preequilibration(tempdir):
    """Explicit trigger times that depend on parameters changed by events,
    during pre-equilibration by simulation and the main simulation.

    During pre-equilibration, ``u`` is switched on at ``switch_time``.
    The direction of this crossing is determined from the root function
    values at the start of the pre-equilibration.

    The trigger time of ``E_late`` is ``1 / rate``, i.e., infinite, until
    ``E_rate`` sets ``rate`` at the start of the main simulation.
    """
    model_name = "test_explicit_trigger_time_preequilibration"
    antimony2amici(
        r"""
        preeq_indicator = 0
        switch_time = 5
        rate = 0
        rate_main = 0.05
        n_late = 0
        k = 1
        x = 2
        u := piecewise(0, time < switch_time, 1)
        x' = u - k * x
        E_rate: at (preeq_indicator < 0.5 && time >= 0), t0 = false:
            rate = rate_main;
        E_late: at time * rate >= 1: n_late = n_late + 1;
        """,
        fixed_parameters=["preeq_indicator"],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E_rate, E_late, and two root functions for the piecewise switch of
    #  `u`, none of which requires root-finding
    assert model.ne == 4
    assert model.ne_solver == 0
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    timepoints = np.array([0, 4, 6, 10, 19, 21, 30], dtype=float)
    model.set_timepoints(timepoints)
    edata = ExpData(model)
    edata.fixed_parameters = [0.0]
    edata.fixed_parameters_pre_equilibration = [1.0]

    solver = model.create_solver()
    solver.set_tolerances(atol=1e-14, rtol=1e-10)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS

    # pre-equilibration: `u` switched on at t=5 -> x = 1 / k
    # main simulation: x(0) = 1, `u` switched on at t=5 again
    x_5 = np.exp(-5)
    x_expected = np.where(
        timepoints < 5,
        np.exp(-timepoints),
        1 + (x_5 - 1) * np.exp(-(timepoints - 5)),
    )
    assert_allclose(rdata.by_id("x"), x_expected, rtol=1e-6, atol=1e-8)
    # E_late triggers at 1 / rate_main = 20
    assert_allclose(
        rdata.by_id("n_late"), np.where(timepoints < 20, 0, 1), atol=0
    )

    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
@pytest.mark.parametrize("order", ["first", "second", "tie"])
def test_explicit_trigger_time_and_or(tempdir, order):
    """Sensitivities of ``And``/``Or``-combined trigger times.

    The triggers are handled at their explicit trigger times
    ``max(T1, T2)``, ``min(T3, T4)``, and ``T5`` (gated by ``g``). For equal
    times, the root function's derivative gives the trigger time
    sensitivity ``1/2`` with respect to each of them.
    """
    model_name = "test_explicit_trigger_time_and_or"
    antimony2amici(
        r"""
        T1 = 2; T2 = 3; T3 = 4; T4 = 5; T5 = 1.5; g = 1; k = 0.5
        xa = 0; xo = 0; xg = 0
        xa' = -k * xa
        xo' = -k * xo
        xg' = -k * xg
        Ea: at (time >= T1 && time >= T2): xa = xa + 1;
        Eo: at (time >= T3 || time >= T4): xo = xo + 1;
        Eg: at (time >= T5 && g > 0.5): xg = xg + 1;
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_xa", formula="xa"),
            MC("obs_xo", formula="xo"),
            MC("obs_xg", formula="xg"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.ne_solver == 0

    T = {"first": (2, 3, 4, 5), "second": (3, 2, 5, 4), "tie": (2, 2, 4, 4)}[
        order
    ]
    for pid, val in zip(("T1", "T2", "T3", "T4"), T, strict=True):
        model.set_free_parameter_by_id(pid, val)
    k = model.get_free_parameter_by_id("k")
    T5 = model.get_free_parameter_by_id("T5")
    timepoints = np.array([1.0, 6.0, 10.0])
    model.set_timepoints(timepoints)

    # trigger times and their derivatives w.r.t. T1, ..., T5
    weights = {"first": (0, 1), "second": (1, 0), "tie": (0.5, 0.5)}[order]
    tau_a, dtau_a = max(T[:2]), [*weights, 0, 0, 0]
    tau_o, dtau_o = min(T[2:]), [0, 0, *weights[::-1], 0]
    tau_g, dtau_g = T5, [0, 0, 0, 0, 1]
    par_ids = list(model.get_free_parameter_ids())
    x_expected = []
    sx_expected = []
    trigger_times = {
        "xa": (tau_a, dtau_a),
        "xo": (tau_o, dtau_o),
        "xg": (tau_g, dtau_g),
    }
    for state_id in model.get_state_ids():
        tau, dtau = trigger_times[state_id]
        x = np.where(timepoints > tau, np.exp(-k * (timepoints - tau)), 0)
        sx = np.zeros((len(timepoints), len(par_ids)))
        for pid, d in zip(("T1", "T2", "T3", "T4", "T5"), dtau, strict=True):
            sx[:, par_ids.index(pid)] = d * k * x
        sx[:, par_ids.index("k")] = -(timepoints - tau) * x
        x_expected.append(x)
        sx_expected.append(sx)
    x_expected = np.stack(x_expected, axis=-1)
    sx_expected = np.stack(sx_expected, axis=-1)
    # the trigger time sensitivities of the active leaves are non-zero
    for pid, *d in zip(
        ("T1", "T2", "T3", "T4", "T5"), dtau_a, dtau_o, dtau_g, strict=True
    ):
        assert np.any(sx_expected[:, par_ids.index(pid), :] != 0) == any(d)

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.x, x_expected, rtol=1e-8, atol=1e-12)
    assert_allclose(rdata.sx, sx_expected, rtol=1e-6, atol=1e-10)

    # adjoint: offset measurements, sllh = 0.5 * sum(sy)
    edata = ExpData(rdata, 1.0, 0.0)
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    sllh_expected = 0.5 * sx_expected.sum(axis=(0, 2))
    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert_allclose(
            rdata.sllh,
            sllh_expected,
            rtol=1e-6,
            atol=1e-10,
            err_msg=sensi_meth,
        )


@skip_on_valgrind
def test_adjoint_sensitivities_outputs_of_multiple_events(tempdir):
    """Test adjoint sensitivities for measurements of the outputs of
    different events with the same occurrence index."""
    from amici.sim.sundials import ParameterScaling

    model_name = "test_adjoint_sensitivities_outputs_of_multiple_events"
    model = antimony2amici(
        """
        k = 0.5; x0 = 1
        x = x0; y = 0
        x' = -k * x
        y' = 0
        E1: at time > 1.3: y = y + 1
        E2: at x < 0.1: x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
            MC("z2", formula="time", event_id="E2"),
        ],
    )
    model.set_parameter_scale(ParameterScaling.none)
    t = np.linspace(0.5, 2, 4)
    model.set_timepoints(t)
    assert model.get_free_parameter_ids() == ("k", "x0")

    # E1 triggers at t1, E2 does not trigger until the last output time T
    k, x0, t1, T = 0.5, 1.0, 1.3, t[-1]
    x1, xT = x0 * np.exp(-k * t1), x0 * np.exp(-k * T)
    dx1 = np.array([-t1 * x1, x1 / x0])
    dxT = np.array([-T * xT, xT / x0])

    # measurements of z1 only, of rz2 only, and of both
    for mz_set in ([1.0, np.nan], [np.nan, 3.0], [1.0, 3.0]):
        edata = ExpData(model)
        edata.set_measurements(np.full(len(t), np.nan))
        edata.set_noise_scales(np.ones(len(t)))
        mz = np.full(model.n_max_event() * model.nztrue, np.nan)
        mz[:2] = mz_set
        edata.set_event_measurements(mz)
        edata.set_event_noise_scales(np.ones_like(mz))

        # Jz(z2) does not depend on the parameters (z2 = T),
        # the root function value of E2 is +-(x - 0.1)
        sllh_expected = np.zeros(2)
        if not np.isnan(mz_set[0]):
            sllh_expected -= (x1 - mz_set[0]) * dx1
        if not np.isnan(mz_set[1]):
            sllh_expected -= (xT - 0.1) * dxT
        assert np.all(np.abs(sllh_expected) > 0.05)

        for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
            solver = model.create_solver()
            solver.set_tolerances(rtol=1e-12, atol=1e-12)
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(method)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS
            assert_allclose(
                rdata.sllh,
                sllh_expected,
                rtol=1e-6,
                err_msg=f"{method.name}, {mz_set=}",
            )


@skip_on_valgrind
def test_adjoint_sensitivities_outputs_of_repeated_events(tempdir):
    """Test adjoint sensitivities for measurements of several outputs of
    several events that occur more often than `n_max_event`."""
    model_name = "test_adjoint_sensitivities_outputs_of_repeated_events"
    antimony2amici(
        """
        k = 0.1; q = 0.2
        x = 1; y = 0; c1 = 0; c2 = 0.5
        x' = -k * x
        y' = q * x
        c1' = 1
        c2' = 1
        E1: at c1 > 1: c1 = 0, x = x + 1
        E2: at c2 > 1: c2 = 0, y = y / 2
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1a", formula="y", event_id="E1"),
            MC("z1b", formula="x * y", event_id="E1"),
            MC("z2", formula="y", event_id="E2"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E1 occurs at t = 1, 2, 3, 4, E2 at t = 0.5, 1.5, 2.5, 3.5
    model.set_timepoints(np.linspace(0.2, 4.2, 10))
    model.set_n_max_event(3)
    edata = _event_output_problem(
        model, np.arange(model.n_max_event() * model.nztrue) / 10
    )

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)

    rdatas = {}
    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_meth)
        rdatas[sensi_meth] = run_simulation(model, solver, edata)
        assert rdatas[sensi_meth].status == AMICI_SUCCESS

    rdata = rdatas[SensitivityMethod.forward]
    assert np.all(np.abs(rdata.sllh) > 1)
    assert_allclose(
        rdatas[SensitivityMethod.adjoint].sllh, rdata.sllh, rtol=1e-6
    )


@skip_on_valgrind
def test_adjoint_sensitivities_event_outputs_presim_preeq(tempdir):
    """Adjoint sensitivities for event outputs with pre-simulation and
    pre-equilibration.

    Events also trigger during pre-simulation and pre-equilibration,
    which don't have event outputs.
    """
    model_name = "test_adjoint_sensitivities_event_outputs_presim_preeq"
    antimony2amici(
        """
        k = 0.3; q = 0.5; u = 0
        x = 1; y = 1; c = 0
        x' = -k * x + q * (1 + u)
        y' = 0.2 * (1 - y)
        c' = u
        E1: at c > 1: c = 0, x = x + 1
        E2: at x > 1.4: y = y + 0.1
        """,
        fixed_parameters=["u"],
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="x", event_id="E1"),
            MC("z2", formula="y", event_id="E2"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    model.set_timepoints([0.2, 2.2])
    model.set_n_max_event(2)
    # z1 for the first occurrence of E1, z2 for that of E2.
    # The z2 residual must be nonzero, since in the pre-equilibration case,
    # only the z2 terms were added twice.
    edata = _event_output_problem(model, [1.0, 2.0])
    edata.fixed_parameters = [1.0]

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)
    # tight enough for the steady-state convergence time not to affect the
    # finite differences
    solver.set_steady_state_tolerance_factor(1e-2)

    # pre-simulation: E2 triggers at t ~ -0.87 and E1 at t = -0.5.
    # main simulation: E1 triggers at t = 0.5 and 1.5, E2 doesn't trigger
    # (z2 is filled in at the last timepoint).
    edata_presim = ExpData(edata)
    edata_presim.t_presim = 1.5
    edata_presim.fixed_parameters_presimulation = [1.0]
    # pre-equilibration: E2 triggers, E1 doesn't (u = 0).
    # main simulation: E1 triggers at t = 1 and 2, E2 doesn't trigger.
    edata_preeq = ExpData(edata)
    edata_preeq.fixed_parameters_pre_equilibration = [0.0]

    point = np.asarray(model.get_free_parameters())
    for label, edata in (("presim", edata_presim), ("preeq", edata_preeq)):
        function, _ = run_simulation_to_function_and_derivative(
            amici_model=model,
            amici_solver=solver,
            amici_edata=edata,
            derivative_variables=["llh"],
        )
        for sensi_meth in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver.set_sensitivity_method(sensi_meth)
            solver.set_sensitivity_method_pre_equilibration(sensi_meth)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS, (label, sensi_meth)
            assert np.all(np.abs(rdata.sllh) > 0.1), (label, sensi_meth)
            check_gradient(function, point, rdata.sllh).assert_success(
                always_print=True
            )


@skip_on_valgrind
def test_event_with_w_dependent_trigger(tempdir):
    """Test sensitivities for events with trigger depending on
    cascading expressions in `w`."""

    model_name = "test_event_with_w_dependent_trigger"
    model = antimony2amici(
        r"""
        one = 1
        two = 2
        a := two^2 - 2 # 2
        b := a^2 - 1  # 3
        c := b * 2 + x / 10  # 6 + time / 10
        d := c + a + (a - 1) * time / 10 # -> d = 8 + time / 5

        x = 0
        x' = a / 2  # x' = 1
        target = 0

        E1: at x >= d:  # triggers at time = 8 + time / 5 <=> time = 10
            target = x + one;
        """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model.set_timepoints([0, 5, 9, 11])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_relative_tolerance(1e-14)

    # generate synthetic measurements
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # check that event triggered correctly
    assert np.isclose(rdata.by_id("target")[-1], 11.0)
    edata = ExpData(rdata, 1.0, 0.0, 42)

    # check sensitivities against finite differences

    for sens_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sens_method)
        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-6,
            rtol=1e-6,
            epsilon=1e-8,
        )


@skip_on_valgrind
def test_dae_event_reinitialization(tempdir):
    """Simulation of a DAE with an event assignment to a differential state.

    After the event, the algebraic state and the derivatives have to be
    consistent with the updated differential state.
    """
    ant_model = """
    model dae_event_reinit
        const k = 0.5, p = 2, q = 0.3
        x = 1; y = 2
        x' = -k * y + q
        0 = y - p * x
        at (time >= 2.2): x = x + q
    end
    """
    module_name = "dae_event_reinit"
    antimony2amici(ant_model, model_name=module_name, output_dir=tempdir)
    model = import_model_module(module_name, tempdir).get_model()

    # analytical solution: x' = -k * p * x + q
    k, p, q = 0.5, 2.0, 0.3
    a = k * p
    x_inf = q / a
    t_event = 2.2
    x_pre_event = x_inf + (1.0 - x_inf) * np.exp(-a * t_event)

    # including an output at the event time, or within roundoff after it
    for t_output in (t_event, np.nextafter(t_event, np.inf)):
        t = np.sort(np.append(np.linspace(0, 5, 11), t_output))
        model.set_timepoints(t)
        x_expected = np.where(
            t < t_event,
            x_inf + (1.0 - x_inf) * np.exp(-a * t),
            x_inf + (x_pre_event + q - x_inf) * np.exp(-a * (t - t_event)),
        )
        y_expected = p * x_expected

        for rtol in (1e-6, 1e-12):
            msg = f"{t_output=}, {rtol=}"
            solver = model.create_solver()
            solver.set_tolerances(rtol=rtol, atol=rtol / 100)
            rdata = run_simulation(model, solver)
            assert rdata.status == AMICI_SUCCESS, msg
            assert_allclose(
                rdata.x[:, 0], x_expected, rtol=100 * rtol, err_msg=msg
            )
            assert_allclose(
                rdata.x[:, 1], y_expected, rtol=100 * rtol, err_msg=msg
            )


@skip_on_valgrind
def test_dae_event_forward_sensitivities(tempdir):
    """Forward sensitivities of a DAE with a state-dependent event.

    The event changes a differential state that the algebraic state depends
    on, so the algebraic state and the time derivative of the differential
    state jump at the event.
    """
    ant_model = """
    model dae_event_fsa
        const k = 0.5, p = 2, q = 0.3
        x = 1; y = 2
        x' = -k * y + q
        0 = y - p * x
        at (x < 0.5): x = x + 1
    end
    """
    module_name = "dae_event_fsa"
    antimony2amici(ant_model, model_name=module_name, output_dir=tempdir)
    model = import_model_module(module_name, tempdir).get_model()
    # output times before the second event at t ~ 3.04
    t = np.linspace(0.1, 2.5, 25)
    model.set_timepoints(t)

    def analytical_solution(k, p, q):
        # x' = -k * p * x + q, x(t_event) = 0.5
        a = k * p
        x_inf = q / a
        t_event = np.log((1.0 - x_inf) / (0.5 - x_inf)) / a
        x = np.where(
            t < t_event,
            x_inf + (1.0 - x_inf) * np.exp(-a * t),
            x_inf + (1.5 - x_inf) * np.exp(-a * (t - t_event)),
        )
        return np.stack([x, p * x], axis=1)

    pars = np.array([0.5, 2.0, 0.3])
    assert model.get_free_parameter_ids() == ("k", "p", "q")
    h = 1e-6
    sx_expected = np.stack(
        [
            (
                analytical_solution(*(pars + h * e))
                - analytical_solution(*(pars - h * e))
            )
            / (2 * h)
            for e in np.eye(len(pars))
        ],
        axis=1,
    )

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_tolerances(
        rtol=1e-12, atol=1e-12, rtol_fsa=1e-10, atol_fsa=1e-10
    )
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.x, analytical_solution(*pars), rtol=1e-8)
    assert_allclose(rdata.sx, sx_expected, rtol=1e-6, atol=1e-8)


@skip_on_valgrind
def test_dae_algebraic_rule_piecewise(tempdir):
    """Forward sensitivities of a DAE with a state-dependent `piecewise` in
    an algebraic rule."""
    ant_model = """
    model dae_algebraic_rule_piecewise
        const k = 0.5, p = 3
        x = 1; y = 3
        x' = -k * y
        0 = y - piecewise(p * x, x > 0.3, x)
    end
    """
    module_name = "dae_algebraic_rule_piecewise"
    antimony2amici(ant_model, model_name=module_name, output_dir=tempdir)
    model = import_model_module(module_name, tempdir).get_model()
    # the switch is handled as an event
    assert model.ne > 0
    t = np.linspace(0, 4, 9)
    model.set_timepoints(t)
    assert model.get_free_parameter_ids() == ("k", "p")
    assert model.get_state_ids() == ("x", "y")

    # analytical solution: x' = -k * p * x until x = 0.3, then x' = -k * x
    k, p = 0.5, 3.0
    t_switch = np.log(1 / 0.3) / (k * p)
    assert t[0] < t_switch < t[-1]
    before = t < t_switch
    x = np.where(before, np.exp(-k * p * t), 0.3 * np.exp(-k * (t - t_switch)))
    dxdk = np.where(before, -p * t * x, -t * x)
    dxdp = np.where(before, -k * t * x, -k * t_switch * x / p)
    y = np.where(before, p * x, x)
    dydk = np.where(before, p * dxdk, dxdk)
    dydp = np.where(before, x + p * dxdp, dxdp)

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_tolerances(
        rtol=1e-12, atol=1e-12, rtol_fsa=1e-10, atol_fsa=1e-10
    )
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.x, np.stack([x, y], axis=1), rtol=1e-8)
    sx_expected = np.stack(
        [np.stack([dxdk, dydk], axis=1), np.stack([dxdp, dydp], axis=1)],
        axis=1,
    )
    assert_allclose(rdata.sx, sx_expected, rtol=1e-6, atol=1e-8)


@skip_on_valgrind
@pytest.mark.parametrize(
    "previous_period",
    ["preequilibration", "presim", "preequilibration_presim"],
)
def test_dae_algebraic_rule_piecewise_switch_at_period_start(
    tempdir, previous_period
):
    """The algebraic states at the start of the main simulation are
    consistent with the Heaviside variables of the main simulation.

    The previous period ends exactly at the switching point, so that both
    root functions of the `piecewise` condition are zero, and, for the main
    simulation, only one Heaviside variable flips from 1 to 0, without any
    root function triggering.
    """
    ant_model = """
    model dae_piecewise_period_start
        const k = 1, p = 1
        x = 1; y = 3
        x' = p - x
        0 = y - piecewise(1, x > k, 3)
    end
    """
    module_name = "dae_piecewise_period_start"
    antimony2amici(
        ant_model,
        model_name=module_name,
        output_dir=tempdir,
        fixed_parameters=["k"],
    )
    model = import_model_module(module_name, tempdir).get_model()
    model.set_timepoints([0.0, 1.0])
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    solver = model.create_solver()

    edata = ExpData(model)
    edata.fixed_parameters = [0.5]
    if previous_period.startswith("preequilibration"):
        edata.fixed_parameters_pre_equilibration = [1.0]
    if previous_period.endswith("presim"):
        edata.fixed_parameters_presimulation = (
            [0.5] if previous_period == "preequilibration_presim" else [1.0]
        )
        edata.t_presim = 1.0
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS
    # x = 1 > k = 0.5 -> y = 1
    assert_allclose(rdata.x0, [1.0, 1.0], rtol=1e-12)
    assert_allclose(rdata.x, [[1.0, 1.0], [1.0, 1.0]], rtol=1e-12)


@skip_on_valgrind
@pytest.mark.parametrize(
    "trigger_state",
    ["differential", "algebraic"],
)
def test_dae_algebraic_rule_piecewise_adjoint(tempdir, trigger_state):
    """Adjoint sensitivities of a DAE with a state-dependent `piecewise` in
    an algebraic rule, triggered by a differential or an algebraic state."""
    if trigger_state == "differential":
        equations = """
            x = 1; z = 3
            x' = -k * z
            0 = z - piecewise(p * x, x > 0.3, x)
        """
    else:
        equations = """
            x = 1; y = 3; z = 3
            x' = -k * z
            0 = y - p * x
            0 = z - piecewise(y, y > 0.9, x)
        """
    ant_model = f"""
    model dae_algebraic_rule_piecewise_asa
        const k = 0.5, p = 3
        {equations}
    end
    """
    module_name = f"dae_algebraic_rule_piecewise_asa_{trigger_state}"
    antimony2amici(
        ant_model,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(module_name, tempdir).get_model()
    assert model.ne > 0
    t = np.linspace(0, 4, 9)
    model.set_timepoints(t)
    assert model.get_free_parameter_ids() == ("k", "p")

    # analytical solution: x' = -k * p * x until x = x_switch,
    # then x' = -k * x
    k, p = 0.5, 3.0
    # x_switch and d log(x_switch) / dp
    x_switch, dlogx_switch_dp = (
        (0.3, 0.0) if trigger_state == "differential" else (0.9 / p, -1 / p)
    )
    t_switch = -np.log(x_switch) / (k * p)
    assert t[0] < t_switch < t[-1]
    before = t < t_switch
    x = np.where(
        before, np.exp(-k * p * t), x_switch * np.exp(-k * (t - t_switch))
    )
    dxdk = np.where(before, -p * t * x, -t * x)
    dxdp = np.where(
        before,
        -k * t * x,
        x * (dlogx_switch_dp * (1 - 1 / p) - k * t_switch / p),
    )

    measurements = np.full(len(t), 0.1)
    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones(len(t)))
    sllh_expected = -np.array(
        [np.sum((x - measurements) * dxdk), np.sum((x - measurements) * dxdp)]
    )
    assert np.all(np.abs(sllh_expected) > 0.05)

    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(
            rdata.sllh, sllh_expected, rtol=1e-6, err_msg=method.name
        )


def _has_simultaneous_events_warning(rdata):
    return any(m.identifier == "SIMULTANEOUS_EVENTS" for m in rdata.messages)


def _check_dae_sensitivities(model, t, fd=False, label=""):
    """Check adjoint against forward sensitivities and, optionally, both
    against finite differences.

    Uses measurements of 0.1 with unit noise for all observables at `t`.
    Returns the `ReturnData` for each sensitivity method. `label` is added
    to the assertion messages.
    """
    model.set_timepoints(t)
    edata = ExpData(model)
    edata.set_measurements(np.full(len(t) * model.ny, 0.1))
    edata.set_noise_scales(np.ones(len(t) * model.ny))

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdatas = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdatas[method] = run_simulation(model, solver, edata)
        assert rdatas[method].status == AMICI_SUCCESS, (label, method.name)
    assert_allclose(
        rdatas[SensitivityMethod.adjoint].sllh,
        rdatas[SensitivityMethod.forward].sllh,
        rtol=1e-6,
        err_msg=label,
    )

    if fd:
        function, _ = run_simulation_to_function_and_derivative(
            amici_model=model,
            amici_solver=solver,
            amici_edata=edata,
            derivative_variables=["llh"],
        )
        point = np.asarray(model.get_free_parameters())
        for method, rdata in rdatas.items():
            assert np.all(np.abs(rdata.sllh) > 5e-3), (label, method.name)
            result = check_gradient(function, point, rdata.sllh)
            result.assert_success(always_print=True)
            # inconclusive directions don't fail `assert_success`
            assert all(
                r.outcome == "passed" for r in result.direction_results
            ), (label, method.name)
    return rdatas


@skip_on_valgrind
@pytest.mark.parametrize("trigger_state", ["differential", "algebraic"])
def test_dae_event_assignment_algebraic_switch_adjoint(tempdir, trigger_state):
    """Adjoint sensitivities of a DAE with an event assignment reading an
    algebraic state whose equation switches at the event.

    The derivative of the algebraic state w.r.t. the differential state
    differs between the two branches of the `piecewise`.
    The model contains two independent copies of the system, with
    `fromTrigger=true` (suffix `_t`) and `fromTrigger=false` (suffix `_f`),
    separate parameters, and different event times.
    """
    if trigger_state == "differential":
        # z(tau) = 0.3 * p
        equations = """
            z{s} = 3
            x{s}' = -k{s} * z{s}
            0 = y{s} - p{s} * x{s}
            0 = z{s} - piecewise(y{s}, x{s} > 0.3, 2 * y{s} - 0.3 * p{s})
        """
        trigger = "x{s} < 0.3"
        w_expected, dw_expected = 0.3 * 3, [0.0, 0.3, 0.0]
    else:
        # z(tau) = 0.9 * q
        equations = """
            z{s} = 2.1
            x{s}' = -k{s} * z{s}
            0 = y{s} - p{s} * x{s}
            0 = z{s} - piecewise(q{s} * y{s}, y{s} > 0.9, 2 * q{s} * y{s} - 0.9 * q{s})
        """
        trigger = "y{s} < 0.9"
        w_expected, dw_expected = 0.9 * 0.7, [0.0, 0.0, 0.9]
    # suffix: (fromTrigger, k)
    copies = {"_t": ("true", 0.5), "_f": ("false", 0.4)}
    systems = "\n".join(
        f"""
            const k{s} = {k}, p{s} = 3, q{s} = 0.7
            x{s} = 1; y{s} = 3; w{s} = 0
            w{s}' = 0
            {equations.format(s=s)}
            E{s}: at {trigger.format(s=s)}, fromTrigger={from_trigger}:
                w{s} = w{s} + z{s}
        """
        for s, (from_trigger, k) in copies.items()
    )
    module_name = f"dae_event_assignment_algebraic_switch_{trigger_state}"
    antimony2amici(
        f"""
        model {module_name}
            {systems}
        end
        """,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[
            MC(f"obs_{x}{s}", formula=f"{x}{s}")
            for s in copies
            for x in ("x", "w")
        ],
    )
    model = import_model_module(module_name, tempdir).get_model()
    par_ids = [f"{p}{s}" for s in copies for p in ("k", "p", "q")]
    assert list(model.get_free_parameter_ids()) == par_ids
    rdatas = _check_dae_sensitivities(model, np.linspace(0, 4, 9))

    rdata = rdatas[SensitivityMethod.forward]
    sllh_asa = rdatas[SensitivityMethod.adjoint].sllh
    for i, s in enumerate(copies):
        ip = slice(3 * i, 3 * i + 3)
        # the adjoint-forward comparison is not trivial
        assert np.abs(sllh_asa[ip]).max() > 1e-2, s
        ix_w = model.get_state_ids().index(f"w{s}")
        assert_allclose(rdata.x[-1, ix_w], w_expected, rtol=1e-8, err_msg=s)
        expected = np.zeros(len(par_ids))
        expected[ip] = dw_expected
        assert_allclose(
            rdata.sx[-1, :, ix_w], expected, rtol=1e-6, atol=1e-8, err_msg=s
        )


@skip_on_valgrind
@pytest.mark.parametrize("from_trigger", [True, False])
def test_dae_simultaneous_events_adjoint(tempdir, from_trigger):
    """Adjoint sensitivities of a DAE with simultaneous events, triggered by
    an algebraic state, with assignments depending on an algebraic state
    whose equation switches at the same time."""
    module_name = f"dae_simultaneous_events_asa_{from_trigger}"
    antimony2amici(
        f"""
        model {module_name}
            const k = 0.5, p = 3
            x = 1; y = 3; z = 3; w = 0; v = 0
            x' = -k * z
            w' = 0
            v' = 0
            0 = y - p * x
            0 = z - piecewise(y, y > 0.9, 2 * y - 0.9)
            E1: at y < 0.9, priority=2, fromTrigger={str(from_trigger).lower()}:
                w = w + z
            E2: at y < 0.9, priority=1, fromTrigger={str(from_trigger).lower()}:
                v = v + 2 * z
        end
        """,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_w", formula="w"),
            MC("obs_v", formula="v"),
        ],
    )
    model = import_model_module(module_name, tempdir).get_model()
    rdatas = _check_dae_sensitivities(model, np.linspace(0, 4, 9))

    rdata = rdatas[SensitivityMethod.forward]
    # both events fire once
    assert rdata.by_id("w")[-1] == pytest.approx(0.9)
    assert rdata.by_id("v")[-1] == pytest.approx(1.8)
    assert np.all(np.abs(rdata.sllh) > 0.05)
    # the roots share the event time
    for rd in rdatas.values():
        assert not _has_simultaneous_events_warning(rd)


@skip_on_valgrind
def test_dae_simultaneous_events_different_event_times(tempdir):
    """Sensitivities for a DAE with simultaneous events whose event times
    depend on different parameters.

    `E1` and `E3` are independent events at `p1 = p3`, so the sensitivities
    are well-defined and computed correctly. If the `piecewise` switch at
    `p2` also triggers then, a warning is issued instead.
    """
    module_name = "dae_simultaneous_different_event_times"
    antimony2amici(
        f"""
        model {module_name}
            p1 = 1; p2 = 1.5; p3 = 1; a = 0.7
            x = 1; y = 1; w = 0; v = 0
            x' = -0.5 * x + piecewise(a, time >= p2, 0)
            w' = 0
            v' = 0
            0 = y - x
            E1: at time >= p1: w = w + y
            E3: at time >= p3: v = v + 2 * y
        end
        """,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_y", formula="y"),
            MC("obs_w", formula="w"),
            MC("obs_v", formula="v"),
        ],
    )
    model = import_model_module(module_name, tempdir).get_model()

    rdatas = _check_dae_sensitivities(model, np.array([2.0]), fd=True)
    assert not any(
        _has_simultaneous_events_warning(rdata) for rdata in rdatas.values()
    )

    model.set_free_parameter_by_id("p2", 1.0)
    edata = ExpData(model)
    edata.set_measurements(np.full(model.ny, 0.1))
    edata.set_noise_scales(np.ones(model.ny))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        assert _has_simultaneous_events_warning(rdata), method.name


@skip_on_valgrind
def test_dae_event_reads_algebraic_state_changed_by_event(tempdir):
    """Sensitivities for an event reading an algebraic state that a
    simultaneous event changed.

    `E1` changes `x`, which changes `z`. `E2` is applied after `E1` and
    reads the post-`E1` `z`, whose equation switches at the event time.
    Optionally, `E1` and the algebraic equation depend on time, such
    that the time derivative of the post-`E1` `z` matters. The algebraic
    equation depends on time directly or via an assignment rule.
    These variants are selected via fixed parameters.
    """
    module_name = "dae_event_reads_changed_alg"
    antimony2amici(
        f"""
        model {module_name}
            const k = 0.5, p = 3, q = 0.7
            const ca_explicit = 0, ca_assign = 0, ce = 0
            x = 1; y = 3; z = 3; w = 0
            x' = -k * z
            w' = 0
            0 = y - p * x
            0 = z - piecewise(y, y > 0.9, 2 * y - 0.9) + ca_explicit * time + s
            s := ca_assign * time
            E1: at y < 0.9, priority=2, fromTrigger=false:
                x = q * x + ce * time
            E2: at y < 0.9, priority=1, fromTrigger=false: w = w + z
        end
        """,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_w", formula="w"),
        ],
        fixed_parameters=["ca_explicit", "ca_assign", "ce"],
    )
    model = import_model_module(module_name, tempdir).get_model()
    assert model.get_free_parameter_ids() == ("k", "p", "q")
    # time dependence via `w`, not inlined
    assert "s" in model.get_expression_ids()

    # time coefficients: (ca_explicit, ca_assign, ce)
    variants = {
        "none": (0.0, 0.0, 0.0),
        "explicit": (0.3, 0.0, 0.05),
        "assignment": (0.0, 0.3, 0.05),
    }
    for variant, (ca_explicit, ca_assign, c_e) in variants.items():
        model.set_fixed_parameter_by_id("ca_explicit", ca_explicit)
        model.set_fixed_parameter_by_id("ca_assign", ca_assign)
        model.set_fixed_parameter_by_id("ce", c_e)
        rdatas = _check_dae_sensitivities(
            model, np.linspace(0, 4, 9), fd=True, label=variant
        )

        # Before the event, z = p * x - c_a * t, so
        # x(t) = C * exp(-k * p * t) + c_a / p * (t - 1 / (k * p)).
        # The trigger time tau solves p * x(tau) = 0.9. After `E1`,
        # z = 2 * p * x - 0.9 - c_a * t, with x = q * 0.9 / p + c_e * tau,
        # so w = 1.8 * q - 0.9 + (2 * p * c_e - c_a) * tau.
        # For p = 3, the coefficient of tau vanishes, but not its
        # contributions via the time derivatives of x and z.
        c_a = ca_explicit + ca_assign
        k, p = 0.5, 3.0
        a = k * p
        C = 1 + c_a / (p * a)

        def trigger(t_, c_a=c_a, C=C):
            return p * (C * np.exp(-a * t_) + c_a / p * (t_ - 1 / a)) - 0.9

        # first crossing; p * x(t) increases again later if c_a > 0
        tau = brentq(trigger, 0, 2)
        rdata = rdatas[SensitivityMethod.forward]
        assert rdata.by_id("w")[-1] == pytest.approx(1.8 * 0.7 - 0.9), variant
        assert_allclose(
            rdata.sx[-1, :, model.get_state_ids().index("w")],
            [0, 2 * c_e * tau, 1.8],
            rtol=1e-6,
            atol=1e-8,
            err_msg=variant,
        )


@skip_on_valgrind
def test_dae_trigger_time_algebraic_state_after_secondary_event(tempdir):
    """Sensitivities for an event using values from the trigger time, which
    reads an algebraic state and is executed after a secondary event.

    `E1` triggers `E3`. `E2` is executed last and reads `z` at the state
    before `E1`, whose algebraic states were determined with the Heaviside
    variables before `E1`, i.e., `v = q * 0.9`, independent of `c`.
    """
    module_name = "dae_trigger_time_alg_after_secondary"
    antimony2amici(
        f"""
        model {module_name}
            const k = 0.5, p = 3, q = 0.7, c = 2
            x = 1; y = 3; z = 2.1; v = 0; w = 0
            x' = -k * x
            v' = 0
            w' = 0
            0 = y - p * x
            0 = z - piecewise(q * y, y > 0.9, c * y)
            E1: at y < 0.9, priority=5, fromTrigger=false: x = x / 4
            E2: at y < 0.9, priority=1, fromTrigger=true: v = v + z
            E3: at x < 0.1, priority=4, fromTrigger=false: w = w + 1
        end
        """,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_z", formula="z"),
            MC("obs_v", formula="v"),
            MC("obs_w", formula="w"),
        ],
    )
    model = import_model_module(module_name, tempdir).get_model()
    assert model.get_free_parameter_ids() == ("k", "p", "q", "c")
    # No timepoint close to the trigger time (ln(10/3) / k = 2.41).
    # Otherwise, the finite differences for `k` and `p` would move the
    # trigger time across that timepoint and be inconclusive.
    t = [0, 0.5, 1, 1.5, 2, 3, 3.5, 4]
    rdatas = _check_dae_sensitivities(model, t, fd=True)

    rdata = rdatas[SensitivityMethod.forward]
    assert rdata.by_id("v")[-1] == pytest.approx(0.7 * 0.9)
    assert rdata.by_id("w")[-1] == pytest.approx(1.0)
    assert rdata.sx[-1, :, model.get_state_ids().index("v")] == (
        pytest.approx([0, 0, 0.9, 0], abs=1e-6)
    )


@skip_on_valgrind
def test_dae_event_adjoint_sensitivities(tempdir):
    """Adjoint sensitivities of a DAE with an event that changes a
    differential state the algebraic state depends on."""
    ant_model = """
    model dae_event_asa
        const k = 0.5, p = 2, q = 0.1
        x = 1; y = 2
        x' = -k * x + q
        0 = y - p * x
        at (time > 1.3): x = x + 1
    end
    """
    module_name = "dae_event_asa"
    antimony2amici(
        ant_model,
        model_name=module_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(module_name, tempdir).get_model()
    t = np.linspace(0.5, 4.5, 9)
    model.set_timepoints(t)
    edata = ExpData(model)
    edata.set_measurements(np.full(len(t), 1.0))
    edata.set_noise_scales(np.ones(len(t)))

    sllh = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        sllh[method] = rdata.sllh
    assert np.all(np.abs(sllh[SensitivityMethod.forward][[0, 2]]) > 0.1)
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
        atol=1e-8,
    )


@skip_on_valgrind
def test_explicit_trigger_times_within_roundoff(tempdir):
    """Explicit trigger times within roundoff of each other or of the time
    the solver stopped at (gh-3393).

    The solver cannot step to a stop time within roundoff of the current
    time, so such events are handled at the current time.
    """
    model_name = "test_explicit_trigger_times_within_roundoff"
    antimony2amici(
        r"""
        p1 = 0.1
        p2 = 0.2
        p3 = 0.3
        s = 0
        x = 1
        x' = s - x
        E1: at time >= p1 + p2: s = s + 1
        E2: at time >= p3: s = s + 10
        """,
        observation_model=[MC("obs_x", formula="x")],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E1 triggers 1 ulp after 0.3
    assert 0.1 + 0.2 == np.nextafter(0.3, 1)

    def expected(t, t_e2):
        """Analytical s(t), x(t) and dx(t)/dp, for E1 at 0.3 and E2 at
        t_e2 >= 0.3."""
        s, x, t_prev, dx_dp = 0.0, 1.0, 0.0, np.zeros(3)
        for t_e, ds, dt_e_dp in ((0.3, 1, [1, 1, 0]), (t_e2, 10, [0, 0, 1])):
            if t_e > t:
                break
            x = s + (x - s) * np.exp(-(t_e - t_prev))
            t_prev, s = t_e, s + ds
            # the jump in x' = s - x shifts x by -ds * dt_e
            dx_dp -= ds * np.exp(-(t - t_e)) * np.array(dt_e_dp)
        return s, s + (x - s) * np.exp(-(t - t_prev)), dx_dp

    def check(timepoints, t_e2):
        model.set_timepoints(timepoints)
        edata = ExpData(model)
        # measure only at the last timepoint, where x is differentiable
        # w.r.t. the trigger times
        measurements = np.full(len(timepoints), np.nan)
        measurements[-1] = 5.0
        edata.set_measurements(measurements)
        edata.set_noise_scales(np.ones(len(timepoints)))
        s_expected, x_expected, dx_dp = zip(
            *(expected(t, t_e2) for t in timepoints), strict=True
        )
        sllh_expected = -(x_expected[-1] - 5.0) * dx_dp[-1]

        for sensi_method in (
            SensitivityMethod.none,
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sensi_method)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS, sensi_method
            assert_allclose(rdata.by_id("s"), s_expected, rtol=0, atol=0)
            assert_allclose(rdata.by_id("x"), x_expected, rtol=1e-6)
            if sensi_method != SensitivityMethod.none:
                assert_allclose(
                    rdata.sllh, sllh_expected, rtol=1e-5, err_msg=sensi_method
                )

    # (a) two trigger times 1 ulp apart
    model.set_free_parameter_by_id("p3", 0.3)
    check([0.0, 1.0], t_e2=0.3)

    # (b) trigger time 1 ulp after an output timepoint: E1 is handled
    #  before the output at t=0.3 is recorded
    model.set_free_parameter_by_id("p3", 0.7)
    check([0.0, 0.3, 1.0], t_e2=0.7)

    # (c) trigger time 1 ulp after the initial time
    model.set_t0(0.3)
    model.set_timepoints([0.3, 1.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [1.0, 11.0], rtol=0, atol=0)
    model.set_t0(0.0)

    # (d) post-equilibration, two trigger times 1 ulp apart
    model.set_free_parameter_by_id("p3", 0.3)
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.integrationOnly
    )
    model.set_timepoints([0.0, np.inf])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [0.0, 11.0], rtol=0, atol=0)
    assert_allclose(rdata.by_id("x")[-1], 11.0, rtol=1e-4)

    # (e) post-equilibration after a trigger time 1 ulp after the last
    #  finite output timepoint: E1 is handled once, during
    #  post-equilibration
    model.set_free_parameter_by_id("p3", 0.7)
    model.set_timepoints([0.0, 0.3, np.inf])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [0.0, 0.0, 11.0], rtol=0, atol=0)
    assert_allclose(rdata.by_id("x")[-1], 11.0, rtol=1e-4)

    # (f) as (e), but with the trigger time 1 ulp after the initial time.
    #  After E1, x = s = 1 is a steady state, so post-equilibration ends
    #  before E2.
    model.set_t0(0.3)
    model.set_timepoints([0.3, np.inf])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [0.0, 1.0], rtol=0, atol=0)
    assert_allclose(rdata.by_id("x"), [1.0, 1.0], rtol=0, atol=0)


@skip_on_valgrind
def test_explicit_trigger_times_handled_before_reached(tempdir):
    """Events whose explicit trigger times are within roundoff after the
    current time are handled before these times are reached (gh-3393).

    They fire even if their root function is already zero at the current
    time, and also if an event assignment moves another event's trigger time
    to such a time.
    """
    model_name = "test_explicit_trigger_times_handled_before_reached"
    antimony2amici(
        r"""
        pa = 1
        k = 1
        c = 1
        tc = 100
        s = 0
        x = 0
        x' = 1
        Ea: at time >= pa: s = s + 1
        Eb: at time / k >= c: s = s + 10, tc = c * k
        Ec: at time >= tc: s = s + 100
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # Eb triggers at c * k, 1 ulp after Ea, and its root function
    # `time / k - c` is zero at the trigger time of Ea. Eb moves the trigger
    # time of Ec to its own trigger time. The parameter values are set here,
    # as they would be rounded in the SBML model.
    pa, k, c = 1.7099052299459676, 3.3554874394253624, 0.5095847505955183
    assert c * k == np.nextafter(pa, np.inf)
    assert pa / k - c == 0.0
    model.set_free_parameter_by_id("pa", pa)
    model.set_free_parameter_by_id("k", k)
    model.set_free_parameter_by_id("c", c)

    model.set_timepoints([0.0, 6.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [0.0, 111.0], rtol=0, atol=0)


@skip_on_valgrind
def test_secondary_event_heaviside_at_trigger(tempdir):
    """Assignments of events triggered by other events see the updated
    Heaviside variables (gh-3429)."""
    model_name = "test_secondary_event_heaviside_at_trigger"
    antimony2amici(
        r"""
        s = 0
        z1 = 0
        z2 = 0
        x = 1
        u = 0
        w := piecewise(1, s >= 1, 0)
        x' = -0.1 * x
        u' = w
        A: at time >= 1, priority=2: s = 1
        B1: at s >= 1, priority=1, fromTrigger=true: z1 = w
        B2: at s >= 1, priority=1, fromTrigger=false: z2 = w
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.0, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("s"), [0.0, 1.0], rtol=0, atol=0)
    assert_allclose(rdata.by_id("z1"), [0.0, 1.0], rtol=0, atol=0)
    assert_allclose(rdata.by_id("z2"), [0.0, 1.0], rtol=0, atol=0)


def test_dae_explicit_and_solver_tracked_events(tempdir):
    """Check DAE models with explicitly timed and solver-tracked events.

    Events with explicit trigger times are not tracked by the solver
    (gh-3449).
    """
    events = """
        E1: at time >= 1: x = x + 1
        E2: at time >= 2: x = x + 1
        E3: at time >= 3: x = x + 1
        E4: at x < 0.6: x = 1
    """
    k = 0.5
    t = np.linspace(0, 8, 17)
    # analytical solution: after E3, x decays to 0.6, then E4 resets it to 1
    x3 = ((np.exp(-k) + 1) * np.exp(-k) + 1) * np.exp(-k) + 1
    t4 = 3 + np.log(x3 / 0.6) / k
    period = np.log(1 / 0.6) / k
    x_expected = np.where(
        t < t4,
        x3 * np.exp(-k * (t - 3)),
        np.exp(-k * ((t - t4) % period)),
    )
    assert t4 < t[-1] - period

    rdatas = {}
    for dae in (False, True):
        model_name = f"test_dae_explicit_and_solver_tracked_events_{dae}"
        algebraic = "y = 0; 0 = y - 2 * x" if dae else "y := 2 * x"
        antimony2amici(
            f"""
            k = 0.5
            x = 1; x' = -k * x
            {algebraic}
            {events}
            """,
            model_name=model_name,
            output_dir=Path(tempdir, f"dae_{dae}"),
        )
        model = import_model_module(
            model_name, Path(tempdir, f"dae_{dae}")
        ).get_model()
        assert model.ne - model.ne_solver == 3
        model.set_timepoints(t)
        solver = model.create_solver()
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdatas[dae] = run_simulation(model, solver)
        assert rdatas[dae].status == AMICI_SUCCESS

    for dae in (False, True):
        assert_allclose(
            rdatas[dae].by_id("x")[t > 3], x_expected[t > 3], rtol=1e-6
        )
        assert_allclose(
            rdatas[dae].by_id("y"), 2 * rdatas[dae].by_id("x"), rtol=1e-8
        )


@skip_on_valgrind
def test_event_crosses_own_trigger_back(tempdir):
    """The Heaviside variables of roots that an event assignment crosses back
    in the same discontinuity are updated (gh-3425)."""
    model_name = "test_event_crosses_own_trigger_back"
    antimony2amici(
        r"""
        k1 = 0.7; k2 = 0.3; a = 1.5; thr = 0.5
        x = 1; y = 0.5
        x' = piecewise(-k1 * x, x > thr, -2 * k1 * x)
        y' = piecewise(-k2 * y, x > thr, -k2 * x * y)
        E1: at x < thr, fromTrigger=false: x = x * a
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_y", formula="y"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    k1, k2, a, thr = 0.7, 0.3, 1.5, 0.5
    t = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    model.set_timepoints(t)

    # `x` reaches `thr` at `t0`, `E1` moves it back above `thr`, from where it
    # decays to `thr` again within `period`. So, `x > thr` holds throughout,
    # and `x = a^m * exp(-k1 * t)` after `m` event occurrences.
    t0 = np.log(1 / thr) / k1
    period = np.log(a) / k1
    m = np.where(t < t0, 0, np.floor((t - t0) / period) + 1)
    assert np.sum(m >= 3) >= 2
    x = a**m * np.exp(-k1 * t)
    y = 0.5 * np.exp(-k2 * t)
    # The event times depend on `thr`, but the state jumps compensate the
    # shifted right-hand side discontinuities, so `dx/dthr = 0`.
    sx = {"k1": -t * x, "k2": 0 * t, "a": m * x / a, "thr": 0 * t}
    sy = {"k1": 0 * t, "k2": -t * y, "a": 0 * t, "thr": 0 * t}
    par_ids = list(model.get_free_parameter_ids())
    ix = model.get_state_ids().index("x")
    iy = model.get_state_ids().index("y")

    edata = ExpData(model)
    measurements = np.vstack([x, y]).T + 0.1
    edata.set_measurements(measurements.flatten())
    edata.set_noise_scales(np.ones_like(measurements).flatten())
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.by_id("x"), x, rtol=1e-8)
        assert_allclose(rdata.by_id("y"), y, rtol=1e-8)
        # the right-hand side at the final time point uses the `x > thr`
        # branch
        assert_allclose(rdata.xdot[ix], -k1 * x[-1], rtol=1e-8)

        expected_sllh = [
            np.sum(0.1 * (sx[par_id] + sy[par_id])) for par_id in par_ids
        ]
        assert_allclose(
            rdata.sllh,
            expected_sllh,
            rtol=1e-6,
            atol=1e-8,
            err_msg=str(sens_method),
        )
        if sens_method == SensitivityMethod.forward:
            for ip, par_id in enumerate(par_ids):
                assert_allclose(
                    rdata.sx[:, ip, ix], sx[par_id], rtol=1e-6, atol=1e-8
                )
                assert_allclose(
                    rdata.sx[:, ip, iy], sy[par_id], rtol=1e-6, atol=1e-8
                )


@skip_on_valgrind
def test_event_moves_own_trigger_time(tempdir):
    """An event that moves its own explicit trigger time fires again
    (gh-3425)."""
    model_name = "test_event_moves_own_trigger_time"
    antimony2amici(
        r"""
        s = 1; n = 0
        x = 1; x' = -x
        E: at time >= s: s = s + 1, n = n + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.ne_solver == 0
    model.set_timepoints([0.0, 1.5, 2.5, 3.5])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("n"), [0.0, 1.0, 2.0, 3.0], rtol=0, atol=0)


@skip_on_valgrind
@pytest.mark.parametrize("x_new", ["xmax", "0.3"])
def test_event_assignment_onto_threshold(tempdir, x_new):
    """An event assignment that sets a just-crossed root function to zero,
    exactly or up to rounding errors, does not cross it back.

    `xmax` is computed at runtime, `0.1 + 0.2 = 0.30000000000000004`, so
    `x = 0.3` is one rounding error below it.
    """
    model_name = f"test_event_assignment_onto_threshold_{x_new != 'xmax'}"
    antimony2amici(
        rf"""
        r = 1; a = 0.1; b = 0.2
        xmax := a + b
        x = 0; x' = piecewise(r, x < xmax, 0)
        E: at x > xmax: x = {x_new}
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.0, 1.0, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    x_expected = 0.1 + 0.2 if x_new == "xmax" else 0.3
    assert_allclose(rdata.by_id("x"), [0.0, x_expected, x_expected], rtol=1e-8)


@skip_on_valgrind
def test_bouncing_ball(tempdir):
    """An event assignment exactly onto the threshold that reverses the
    direction of the root function crosses it back.

    After each bounce, the trigger function is zero and decreasing, so the
    trigger is false again, and the next bounce triggers the event again.
    `t_contact` must not increase between bounces.
    """
    model_name = "test_bouncing_ball"
    antimony2amici(
        r"""
        g = 2; e = 0.5
        x = 1; v = 0; n = 0; t_contact = 0
        x' = v
        v' = -g
        t_contact' = piecewise(1, x <= 0, 0)
        E: at x <= 0: x = 0, v = -e * v, n = n + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    # bounces at t = 1, 2, 2.5
    t = np.array([0.5, 1.5, 2.25, 2.6])
    model.set_timepoints(t)
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("n"), [0, 1, 2, 3], rtol=0, atol=0)
    assert_allclose(
        rdata.by_id("x"), [0.75, 0.25, 0.0625, 0.015], rtol=1e-6, atol=1e-12
    )
    assert_allclose(rdata.by_id("t_contact"), 0, rtol=0, atol=1e-12)

    def x_analytical(g, e):
        x = []
        for ti in t:
            t_bounce, v = np.sqrt(2 / g), 0.0
            v_impact = g * t_bounce
            while t_bounce <= ti:
                v = e * v_impact
                v_impact = v
                t_bounce += 2 * v / g
            t_last = t_bounce - 2 * v / g if v else 0.0
            x0 = 0.0 if v else 1.0
            x.append(x0 + v * (ti - t_last) - g / 2 * (ti - t_last) ** 2)
        return np.array(x)

    assert list(model.get_free_parameter_ids()) == ["g", "e"]
    p = np.array([2.0, 0.5])
    assert_allclose(x_analytical(*p), rdata.by_id("x"), rtol=1e-6)
    eps = 1e-6
    dx_dp = np.array(
        [
            (x_analytical(*(p + eps * d)) - x_analytical(*(p - eps * d)))
            / (2 * eps)
            for d in np.eye(2)
        ]
    )
    assert np.all(np.abs(dx_dp).max(axis=1) > 0.01)

    edata = ExpData(rdata, 1, 0, 0)
    edata.set_measurements(rdata.by_id("obs_x") + 0.1)
    edata.set_noise_scales(np.ones_like(t))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(
            rdata.sllh,
            0.1 * dx_dp.sum(axis=1),
            rtol=1e-5,
            err_msg=str(sens_method),
        )


@skip_on_valgrind
def test_sawtooth_many_events(tempdir):
    """Many events whose assignments reverse the direction of their own root
    function.

    Each event triggers exactly once per period, and forward and adjoint
    sensitivities match the analytical ones.
    """
    model_name = "test_sawtooth_many_events"
    antimony2amici(
        r"""
        k = 1; r = 1; x = 0.5; n1 = 0; n2 = 0
        x' = k * r
        E1: at x > 1: r = -1, n1 = n1 + 1
        E2: at x < 0: r = 1, n2 = n2 + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    t = np.linspace(0, 1000, 101) + 0.25
    model.set_timepoints(t)

    def x_analytical(k):
        # distance travelled from x = 0, folded onto [0, 1]
        u = np.mod(k * t + 0.5, 2)
        return np.where(u <= 1, u, 2 - u)

    solver = model.create_solver()
    solver.set_max_steps(10**5)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    s = t + 0.5
    assert_allclose(rdata.by_id("n1"), np.floor((s + 1) / 2), rtol=0, atol=0)
    assert_allclose(rdata.by_id("n2"), np.floor(s / 2), rtol=0, atol=0)
    assert_allclose(rdata.by_id("x"), x_analytical(1.0), rtol=0, atol=1e-6)

    assert list(model.get_free_parameter_ids()) == ["k"]
    eps = 1e-6
    dx_dk = (x_analytical(1 + eps) - x_analytical(1 - eps)) / (2 * eps)
    assert np.abs(dx_dk).max() > 1

    edata = ExpData(rdata, 1, 0, 0)
    edata.set_measurements(rdata.by_id("obs_x") + 0.1)
    edata.set_noise_scales(np.ones_like(t))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_max_steps(10**5)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS, str(sens_method)
        assert_allclose(
            rdata.sllh,
            [0.1 * dx_dk.sum()],
            rtol=1e-6,
            err_msg=str(sens_method),
        )


@skip_on_valgrind
@pytest.mark.parametrize("with_event", [True, False])
def test_assignment_onto_other_threshold(tempdir, with_event):
    """An event assignment exactly onto the threshold of another root function
    that then moves away from it.

    At `t = 1`, `x >= 1` becomes true, which triggers `E2`, and false again
    right after. At `t = 2`, it becomes true again. `x` is constant until
    `t = 1`, so that the event assignment, which is applied as a change of
    `x`, sets it to `1` exactly.
    """
    model_name = f"test_assignment_onto_other_threshold_{with_event}"
    e2 = "E2: at x >= 1: n = n + 1" if with_event else ""
    antimony2amici(
        rf"""
        n = 0; y = 0; k = 0
        x = 0; x' = k
        y' = piecewise(1, x >= 1, 0)
        E1: at time >= 1: x = 1, k = -1
        E3: at time >= 2: x = 5
        {e2}
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.5, 1.5, 2.5, 5.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("x"), [0.0, 0.5, 4.5, 2.0], rtol=1e-8)
    assert_allclose(rdata.by_id("y"), [0, 0, 0.5, 3.0], rtol=1e-8, atol=1e-12)
    if with_event:
        assert_allclose(rdata.by_id("n"), [0, 1, 2, 2], rtol=0, atol=0)


@skip_on_valgrind
@pytest.mark.parametrize("at_t0", [False, True], ids=["assignment", "t0"])
def test_trigger_leaves_threshold(tempdir, at_t0):
    """A trigger function that is zero and then decreases does not hide the
    next crossing.

    `x >= 1` is true while `x` is at `1`, either after the assignment of
    `E1` or at the initial time, and false right after. When `x` reaches
    `1` again, `E2` triggers.
    """
    model_name = f"test_trigger_leaves_threshold_{at_t0}"
    if at_t0:
        x0, e1, t_trigger = 1, "", 4.0
    else:
        x0, e1, t_trigger = 2, "E1: at time >= 0.5: x = 1", 3.5
    antimony2amici(
        rf"""
        r = -1; c = 0
        x = {x0}; x' = r
        {e1}
        E3: at time >= 2: r = 1
        E2: at x >= 1: c = c + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    t = np.array([1.0, t_trigger - 0.1, t_trigger + 0.1, 6.0])
    model.set_timepoints(t)
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("c"), [0, 0, 1, 1], rtol=0, atol=0)


@skip_on_valgrind
def test_event_moves_own_trigger_back_within_tolerance(tempdir):
    """An event moving its own trigger back by less than the tolerances does
    not fire again, also if the threshold is a state."""
    model_name = "test_event_moves_own_trigger_back_within_tolerance"
    antimony2amici(
        r"""
        x = 0; threshold = 1; recovering = 0; n = 0
        x' = 1 + 1e10 * recovering
        threshold' = 0
        recovering' = 0
        E: at x >= threshold:
            n = n + 1, recovering = 1, x = threshold - 1e-13
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.5, 1.5])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("n"), [0, 1], rtol=0, atol=0)


@skip_on_valgrind
def test_chattering_switch_fails(tempdir):
    """A switch that flips back and forth at the same time fails instead of
    hanging."""
    model_name = "test_chattering_switch_fails"
    antimony2amici(
        r"""
        x = 0
        x' = piecewise(-1, x > 1, 1)
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.5, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status != AMICI_SUCCESS
    assert any("switches back and forth" in m.message for m in rdata.messages)
    assert_allclose(rdata.by_id("x")[0], 0.5, rtol=1e-8)


@skip_on_valgrind
def test_root_at_threshold_changes_direction(tempdir):
    """A root function at its threshold whose direction is changed by an
    event that does not change the root function itself.

    `x` stays at the threshold of `E2` until `E3` makes it decrease slowly,
    so `x >= 1` becomes false right after `t = 2`, and true again at `t = 8`.
    `y` is zero with a large derivative at `t = 2`: the direction of the root
    function must not depend on the time scales of unrelated states.
    """
    model_name = "test_root_at_threshold_changes_direction"
    antimony2amici(
        r"""
        x = 1; r = 0; c = 0; z = 0
        x' = r
        z' = piecewise(1, x >= 1, 0)
        y = -2000; y' = 1000
        E3: at time >= 2: r = -1e-4
        E4: at time >= 5: r = 1e-4
        E2: at x >= 1: c = c + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([1.0, 3.0, 6.0, 9.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(
        rdata.by_id("x"), [1, 1 - 1e-4, 1 - 2e-4, 1 + 1e-4], rtol=0, atol=1e-10
    )
    assert_allclose(rdata.by_id("y"), [-1000, 1000, 4000, 7000], rtol=1e-8)
    assert_allclose(rdata.by_id("c"), [0, 0, 0, 1], rtol=0, atol=0)
    assert_allclose(rdata.by_id("z"), [1, 2, 2, 3], rtol=0, atol=1e-6)


@skip_on_valgrind
def test_root_at_threshold_changes_direction_dae(tempdir):
    """As `test_root_at_threshold_changes_direction`, for a trigger depending
    on an algebraic state."""
    model_name = "test_root_at_threshold_changes_direction_dae"
    antimony2amici(
        r"""
        x = 1; y = 1; r = 0; c = 0; z = 0
        x' = r
        0 = y - x
        z' = piecewise(1, y >= 1, 0)
        E3: at time >= 2: r = -1
        E4: at time >= 5: r = 1
        E2: at y >= 1: c = c + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.has_algebraic_states()
    model.set_timepoints([1.0, 3.0, 6.0, 9.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("y"), [1, 0, -1, 2], rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("c"), [0, 0, 0, 1], rtol=0, atol=0)
    assert_allclose(rdata.by_id("z"), [1, 2, 2, 3], rtol=0, atol=1e-8)


@skip_on_valgrind
def test_nested_condition_at_threshold_at_t0(tempdir):
    """A `piecewise` condition at its threshold at the initial time that
    decreases, inside the condition of another `piecewise` expression.

    `x >= 1` is false right after `t = 0`, so `a >= 1` is false as well, and
    `y` stays at 0.
    """
    model_name = "test_nested_condition_at_threshold_at_t0"
    antimony2amici(
        r"""
        x = 1; x' = -1
        a := piecewise(2, x >= 1, 0)
        y = 0; y' = piecewise(1, a >= 1, 0)
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.ne_solver == 4
    model.set_timepoints([0.5, 1.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("x"), [0.5, 0.0], rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("y"), [0.0, 0.0], rtol=0, atol=1e-8)


@skip_on_valgrind
@pytest.mark.parametrize(
    "mode",
    [
        SteadyStateComputationMode.integrationOnly,
        SteadyStateComputationMode.newtonOnly,
    ],
)
def test_preeq_starts_at_threshold(tempdir, mode):
    """A `piecewise` condition at its threshold at the start of
    pre-equilibration that decreases.

    `x >= 1` is false right after the start, so the steady state is
    `x = z = 0`.
    """
    model_name = "test_preeq_starts_at_threshold"
    antimony2amici(
        r"""
        k = 1
        x = 1; x' = -k * x
        z = 0; z' = piecewise(1, x >= 1, 0) - z
        """,
        fixed_parameters=["k"],
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_steady_state_computation_mode(mode)
    model.set_timepoints([1.0])
    edata = ExpData(model)
    edata.fixed_parameters = [1.0]
    edata.fixed_parameters_pre_equilibration = [1.0]
    solver = model.create_solver()
    solver.set_newton_max_steps(100)
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.x_ss, [0.0, 0.0], rtol=0, atol=1e-6)
    assert_allclose(rdata.by_id("z"), [0.0], rtol=0, atol=1e-6)


@skip_on_valgrind
def test_falling_switch_changes_direction_of_root_at_threshold(tempdir):
    """A `piecewise` switch that is not an event trigger changes the direction
    of a root function at its threshold.

    At `t = 1 / k`, `x >= 1` becomes false, so `w` starts decreasing, which
    makes `w >= 1` false. Both conditions only change from true to false,
    so the time of the discontinuity is that of `x >= 1`.
    """
    model_name = "test_falling_switch_changes_direction_of_root_at_threshold"
    antimony2amici(
        r"""
        k = 1
        x = 2; x' = -k
        w = 1; w' = piecewise(0, x >= 1, -1)
        z = 0; z' = piecewise(1, w >= 1, 0)
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_w", formula="w"),
            MC("obs_z", formula="z"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert list(model.get_free_parameter_ids()) == ["k"]
    model.set_timepoints([0.5, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    # `x >= 1` becomes false at t = 1 / k = 1
    assert_allclose(rdata.by_id("w"), [1.0, 0.0], rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("z"), [0.5, 1.0], rtol=0, atol=1e-8)

    # at t = 2: w = 1 - (t - 1 / k) and z = 1 / k, so dw/dk = dz/dk = -1
    edata = ExpData(rdata, 1, 0, 0)
    edata.set_measurements(np.asarray(rdata.y).flatten() + 0.1)
    edata.set_noise_scales(np.ones(rdata.y.size))
    for sens_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(sens_method)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS, str(sens_method)
        assert_allclose(
            rdata.sllh, [0.1 * -2.0], rtol=1e-6, err_msg=str(sens_method)
        )


@skip_on_valgrind
def test_events_reverse_root_direction_repeatedly(tempdir):
    """Simultaneous events that each reverse the direction of a root function
    at its threshold.

    At `t = 2`, `Ea`, `Eb`, and `Ec` are applied in this order, so `x`
    decreases afterwards.
    """
    model_name = "test_events_reverse_root_direction_repeatedly"
    antimony2amici(
        r"""
        x = 1; r = 0; z = 0
        x' = r
        z' = piecewise(1, x >= 1, 0)
        Ea: at time >= 2, priority=3: r = -1
        Eb: at time >= 2, priority=2: r = 1
        Ec: at time >= 2, priority=1: r = -1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([1.0, 3.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("x"), [1.0, 0.0], rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("z"), [1.0, 2.0], rtol=0, atol=1e-8)


@skip_on_valgrind
def test_events_triggering_each_other_fail(tempdir):
    """Events that trigger each other again and again at the same time fail
    instead of hanging."""
    model_name = "test_events_triggering_each_other_fail"
    antimony2amici(
        r"""
        x = -1; r = 1
        x' = r
        E1: at x >= 0: r = -1
        E2: at x < 0: r = 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.5, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status != AMICI_SUCCESS
    assert any("stuck in a discontinuity" in m.message for m in rdata.messages)
    assert_allclose(rdata.by_id("x")[0], -0.5, rtol=1e-8)


@skip_on_valgrind
def test_root_at_threshold_changes_direction_dae_large_t(tempdir):
    """A trigger on an algebraic state at its threshold starts decreasing at
    an event at a large time.

    `y = exp(1 - x^2)` is at its threshold 1 until `x` starts increasing at
    `T`, after which `y >= 1` is false.
    """
    model_name = "test_root_at_threshold_changes_direction_dae_large_t"
    T = 2e6
    antimony2amici(
        rf"""
        x = 1; r = 0; z = 0; y = 1
        x' = r
        0 = y - exp(1 - x^2)
        z' = piecewise(1, y >= 1, 0)
        E3: at time >= {T}: r = 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.has_algebraic_states()
    model.set_timepoints([T - 1, T + 1, T + 2])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("z"), [T - 1, T, T], rtol=1e-10, atol=0)


@skip_on_valgrind
@pytest.mark.parametrize("dt", [5e-6, 1e-3])
@pytest.mark.parametrize("touched", [False, True])
def test_trigger_close_to_unrelated_event(tempdir, dt, touched):
    """A trigger close to, but not at, its threshold at an unrelated event
    triggers at its own time, with its own event-time sensitivity, also if
    the unrelated event assignment changes it slightly.

    `E1` triggers at `t1 = 1 / k`, shortly after `E2`. `q` is the time since
    `E1`, so `dq/dk = 1 / k^2`.
    """
    model_name = (
        f"test_trigger_close_to_unrelated_event_{dt:g}_{touched}".replace(
            "-", "_"
        ).replace(".", "_")
    )
    trigger = "x + 1e-15 * w" if touched else "x"
    antimony2amici(
        rf"""
        k = 1e-3; t2 = {1000 - dt}
        x = 0; x' = k
        y = 0; q = 0; w = 0
        q' = y
        E1: at {trigger} >= 1: y = 1
        E2: at time >= t2: w = 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_q", formula="q")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([1001.0])
    k = model.get_free_parameter_by_id("k")
    iq = list(model.get_state_ids()).index("q")
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.x[0, iq], 1001.0 - 1 / k, rtol=0, atol=1e-8)

    # llh = -0.5 (q + 1 - q)^2, so dllh/dk = dq/dk
    edata = ExpData(rdata, 1.0, 0.0)
    edata.set_measurements([rdata.x[0, iq] + 1.0])
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        assert_allclose(rdata.sllh[0], 1 / k**2, rtol=1e-4)
        if method == SensitivityMethod.forward:
            assert_allclose(rdata.sx[0, 0, iq], 1 / k**2, rtol=1e-4)


@skip_on_valgrind
@pytest.mark.parametrize(
    "condition, expected", [("x <= 1", [0, 0, 0]), ("x > 1", [0, 2, 4])]
)
def test_condition_at_threshold_at_t0(tempdir, condition, expected):
    """A `piecewise` condition at its threshold at the initial time changes
    right after it (#3515)."""
    model_name = "test_condition_at_threshold_at_t0_" + (
        "leq" if "<=" in condition else "gt"
    )
    antimony2amici(
        rf"""
        x = 1; x' = 1
        y = 0; y' = piecewise(2, {condition}, 0)
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.0, 1.0, 2.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("y"), expected, rtol=0, atol=1e-8)


@skip_on_valgrind
def test_time_condition_at_threshold_at_t0(tempdir):
    """A `piecewise` condition on time at its threshold at the initial time
    changes right after it (#3515)."""
    from amici.sim.sundials import ParameterScaling

    model_name = "test_time_condition_at_threshold_at_t0"
    antimony2amici(
        r"""
        t_sw = 0; k = 1; m = 0; c = 1
        y_leq = 0; y_leq' = piecewise(2, time <= t_sw, 0)
        y_gt = 0; y_gt' = piecewise(2, time > t_sw, 0)
        y_geq = 0; y_geq' = piecewise(2, time >= t_sw, 0)
        # trigger times 1 / k and c / (k + m), which may differ from where
        # the computed root functions change their sign
        y_k_geq = 0; y_k_geq' = piecewise(2, k * time >= 1, 0)
        y_k_leq = 0; y_k_leq' = piecewise(2, k * time <= 1, 0)
        y_km_geq = 0; y_km_geq' = piecewise(2, k * time + m * time >= c, 0)
        y_km_leq = 0; y_km_leq' = piecewise(2, k * time + m * time <= c, 0)
        n_f = 0; n_t = 0
        E_f: at k * time >= 1, t0=false: n_f = n_f + 1
        E_t: at k * time >= 1, t0=true: n_t = n_t + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # trigger times are explicit, not tracked by the solver
    assert model.ne_solver == 0
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    # switch at t0, within roundoff after t0, and later
    for t0, t_sw in (
        (0.0, 0.0),
        (1.0, 1.0),
        (1.0, np.nextafter(1.0, 2.0)),
        (0.0, 1.0),
    ):
        model.set_free_parameter_by_id("t_sw", t_sw)
        model.set_t0(t0)
        model.set_timepoints([t0, t0 + 1.0, t0 + 2.0])
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS
        # time spent before / after the switch
        t_leq = np.minimum(np.maximum(rdata.ts - t0, 0), t_sw - t0)
        t_gt = rdata.ts - t0 - t_leq
        assert_allclose(rdata.by_id("y_leq"), 2 * t_leq, rtol=0, atol=1e-8)
        assert_allclose(rdata.by_id("y_gt"), 2 * t_gt, rtol=0, atol=1e-8)
        assert_allclose(rdata.by_id("y_geq"), 2 * t_gt, rtol=0, atol=1e-8)

    # With t0 = 1 / k, `k * t0 - 1` evaluates to slightly below zero,
    # although the trigger time is not after t0.
    k = 49.0
    t0 = 1 / k
    assert k * t0 - 1 < 0
    model.set_free_parameter_by_id("k", k)
    model.set_t0(t0)
    model.set_timepoints([t0, t0 + 1.0, t0 + 2.0])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    t = rdata.ts - t0
    assert_allclose(rdata.by_id("y_k_geq"), 2 * t, rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("y_k_leq"), 0, rtol=0, atol=1e-8)
    # as for a trigger that is exactly true at t0
    assert_allclose(rdata.by_id("n_f"), 1, rtol=0, atol=0)
    assert_allclose(rdata.by_id("n_t"), 0, rtol=0, atol=0)
    # The same after a presimulation that already triggered the events at t0
    edata = ExpData(model)
    edata.t_start = t0
    edata.t_presim = 1.0
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("y_k_geq"), 2 * t, rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("n_f"), 1, rtol=0, atol=0)
    assert_allclose(rdata.by_id("n_t"), 1, rtol=0, atol=0)

    # Conversely, with t0 right before c / (k + m), the root function
    # `-c + k * t0 + m * t0` evaluates to slightly above zero (c = 1), so
    # the root function of `<=` is slightly below zero, although the trigger
    # time is after t0 (assuming the generated code evaluates the root
    # functions as Python does, e.g., without FMA contraction).
    k, m = 1.5, 3.6
    t0 = np.nextafter(1 / (k + m), 0)
    assert -1 + k * t0 + m * t0 > 0
    model.set_free_parameter_by_id("k", k)
    model.set_free_parameter_by_id("m", m)
    model.set_t0(t0)
    model.set_timepoints([t0, t0 + 1.0, t0 + 2.0])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    t = rdata.ts - t0
    assert_allclose(rdata.by_id("y_km_geq"), 2 * t, rtol=0, atol=1e-8)
    assert_allclose(rdata.by_id("y_km_leq"), 0, rtol=0, atol=1e-8)


@skip_on_valgrind
def test_root_zero_at_t0_with_reused_solver(tempdir):
    """A root function that was zero during a whole simulation is monitored
    from the start of the next simulation with the same solver (#3512)."""
    from amici.sim.sundials import ParameterScaling

    model_name = "test_root_zero_at_t0_with_reused_solver"
    antimony2amici(
        r"""
        k = 1; x0 = 0
        x = x0; x' = k
        n = 0
        E: at x >= 2: n = n + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.ne_solver == 1
    assert model.get_free_parameter_ids() == ("k", "x0")
    model.set_parameter_scale(ParameterScaling.none)
    model.set_timepoints([0.0, 1.0, 3.0])
    solver = model.create_solver()

    # the root function is zero throughout
    model.set_free_parameters([0.0, 2.0])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("x"), [2, 2, 2], rtol=0, atol=0)

    # the root is crossed during the first step
    model.set_free_parameters([1.0, 2.0 - 1e-6])
    expected = run_simulation(model, model.create_solver())
    assert expected.status == AMICI_SUCCESS
    assert_allclose(expected.by_id("n"), [0, 1, 1], rtol=0, atol=0)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("n"), [0, 1, 1], rtol=0, atol=0)


@skip_on_valgrind
def test_event_cascade_assigns_trigger_onto_threshold_twice(tempdir):
    """An event cascade that moves a trigger exactly onto its threshold
    twice at the same time, after it was reset in between.

    `E1` triggers twice at `t1 = 1 / k`, so `acc(T) = 2 / k`.
    """
    model_name = "test_event_cascade_assigns_trigger_onto_threshold_twice"
    antimony2amici(
        r"""
        k = 1.5
        x = 0; x' = k
        c1 = 0; c2 = 0; c3 = 0
        round = 0; acc = 0
        E0: at x >= 1: c1 = 1
        E1: at c1 >= 1: c1 = 0, c2 = 1, acc = acc + time
        E2: at c2 >= 1: c2 = 0, c3 = 1
        E3: at c3 >= 1: c3 = 0, c1 = piecewise(1, round < 1, 0),
            round = round + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_acc", formula="acc")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([2.0])
    k = model.get_free_parameter_by_id("k")
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("round"), [2], rtol=0, atol=0)
    assert_allclose(rdata.by_id("acc"), [2 / k], rtol=1e-8)

    # llh = -0.5 (acc + 1 - acc)^2, so dllh/dk = dacc/dk
    edata = ExpData(rdata, 1.0, 0.0)
    edata.set_measurements([rdata.by_id("acc")[0] + 1.0])
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata=edata)
        assert rdata.status == AMICI_SUCCESS
        ik = list(model.get_free_parameter_ids()).index("k")
        assert_allclose(rdata.sllh[ik], -2 / k**2, rtol=1e-6)


@skip_on_valgrind
@pytest.mark.parametrize("dae", [True, False], ids=["dae", "ode"])
def test_switch_after_root_at_stop_time(tempdir, dae):
    """Switches and events apply independently of the output timepoints.

    For some output timepoints, the solver stops exactly at the root, where
    the root function is zero. If the first step afterwards is too short to
    change the state, the root function is zero again at its end, which the
    solver reports as a root in the opposite direction (#3444).
    """
    from amici.sim.sundials import ParameterScaling
    from numpy.testing import assert_array_equal

    model_name = f"test_switch_after_root_at_stop_time_{dae}"
    # z = 2 * x as algebraic state or expression
    z_def = "z = 200; 0 = z - 2 * x" if dae else "z := 2 * x"
    antimony2amici(
        f"""
        thr = 204
        x = 100; v = 0; w = 0
        x' = 1
        {z_def}
        v' = piecewise(1, z > thr, 0)
        w' = 0
        E: at z < thr, t0 = true: w = w + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert ("z" in model.get_state_ids()) == dae
    assert model.get_free_parameter_ids() == ("thr",)
    model.set_parameter_scale(ParameterScaling.none)
    for timepoints in (
        [0, 3, 4],
        [0, 1, 4],
        [0, 0.5, 4],
        [0, 1, 3, 4],
        [0, 0.1, 4],
    ):
        timepoints = np.asarray(timepoints, dtype=float)
        model.set_timepoints(timepoints)
        # `z > thr` from t = thr / 2 - 100 = 2
        v_expected = np.maximum(0, timepoints - 2)
        sv_expected = np.where(timepoints > 2, -0.5, 0)
        edata = ExpData(model)
        edata.set_measurements(np.ones(len(timepoints) * model.ny))
        sllh = {}
        for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(method)
            rdata = run_simulation(model, solver, edata)
            msg = f"{timepoints}, {method.name}"
            assert rdata.status == AMICI_SUCCESS, msg
            assert_allclose(
                rdata.by_id("v"), v_expected, rtol=1e-6, atol=1e-8, err_msg=msg
            )
            assert_array_equal(rdata.by_id("w"), 0, err_msg=msg)
            if method == SensitivityMethod.forward:
                iv = model.get_state_ids().index("v")
                assert_allclose(
                    rdata.sx[:, 0, iv],
                    sv_expected,
                    rtol=1e-6,
                    atol=1e-8,
                    err_msg=msg,
                )
            sllh[method] = rdata.sllh
        assert sllh[SensitivityMethod.forward][0] != 0
        assert_allclose(
            sllh[SensitivityMethod.adjoint],
            sllh[SensitivityMethod.forward],
            rtol=1e-5,
            err_msg=str(timepoints),
        )


@skip_on_valgrind
def test_event_moves_own_trigger_back_large_other_state(tempdir):
    """An event moving its own trigger back by more than the tolerances
    retriggers, also if another state is large.

    The uncertainty of the root function must not depend on the magnitude of
    unrelated states.
    """
    model_name = "test_event_moves_own_trigger_back_large_other_state"
    antimony2amici(
        r"""
        cells = 1e9; cells' = 0
        c = 0; c' = 1e-3
        n = 0
        E: at c >= 2e-3: c = c - 1e-6, n = n + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E triggers at t = 2, and again every 1e-3 time units
    model.set_timepoints([1.0, 2.0055])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("n"), [0, 6], rtol=0, atol=0)
    assert_allclose(rdata.by_id("cells"), [1e9, 1e9], rtol=0, atol=0)


@skip_on_valgrind
def test_root_steep_at_unrelated_event(tempdir, subtests):
    """Root functions whose derivative w.r.t. the state is infinite or huge.

    * At `E1`, `xa` is zero and `xb` is tiny. `xa^0.5 >= 0.5` becomes true at
      `t = 1.25`, `xb^0.5 >= 0.5` at `t = 1.125`.
    * `-xa^0.5` is exactly zero until `t = 1`, where it starts decreasing
      with an infinite slope, so the condition `xa^0.5 <= 0` becomes false
      at `t = 1`.
    * `0.1 - xc^0.5` is `0.1` at `t = 0` and decreasing with a huge slope.
      Its uncertainty due to that of `xc` is about `1e-8`, but `5` to first
      order, and its change within the time tolerance is far below
      `slope * t_tol`. So the condition `xc^0.5 <= 0.1` must not become false
      at `t = 0`, but at `t = 0.01`.
    """
    model_name = "test_root_steep_at_unrelated_event"
    antimony2amici(
        r"""
        xa = 0; ca = 0; za = 0
        xb = 1e-34; cb = 0
        xc = 1e-34; zc = 0
        q = 0
        xa' = piecewise(0, time < 1, 1)
        xb' = piecewise(0, time < 1, 2)
        xc' = 1
        za' = piecewise(1, xa^0.5 <= 0, 0)
        zc' = piecewise(1, xc^0.5 <= 0.1, 0)
        E1: at time >= 1: q = 1
        Ea: at xa^0.5 >= 0.5: ca = ca + 1
        Eb: at xb^0.5 >= 0.5: cb = cb + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([1.1, 1.2, 1.3])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    for var, expected in {
        "ca": [0, 0, 1],
        "cb": [0, 1, 1],
        "za": [1, 1, 1],
        "zc": [0.01, 0.01, 0.01],
    }.items():
        with subtests.test(msg=var):
            assert_allclose(rdata.by_id(var), expected, rtol=1e-6, atol=0)


@skip_on_valgrind
def test_spline_trigger_at_threshold_changes_direction(tempdir):
    """As `test_root_at_threshold_changes_direction`, for a trigger that
    depends on a spline of time, which is zero here."""
    model_name = "test_spline_trigger_at_threshold_changes_direction"
    sbml_model = (
        libsbml.SBMLReader()
        .readSBMLFromString(
            antimony2sbml(
                r"""
                model m
                    x = 1; r = 0; c = 0; z = 0
                    x' = r
                    z' = piecewise(1, x + u >= 1, 0)
                    var u = 0; sp1 = 0; sp2 = 0
                    E3: at time >= 2: r = -1
                    E4: at time >= 5: r = 1
                    E2: at x + u >= 1: c = c + 1
                end
                """
            )
        )
        .getModel()
    )
    CubicHermiteSpline(
        sbml_id="u",
        evaluate_at=amici_time_symbol,
        nodes=[0, 10],
        values_at_nodes=[sp.Symbol("sp1"), sp.Symbol("sp2")],
        extrapolate=("constant", "constant"),
    ).add_to_sbml_model(sbml_model, auto_add=False)
    SbmlImporter(sbml_model).sbml2amici(
        model_name, tempdir, generate_sensitivity_code=False
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([1.0, 3.0, 6.0, 9.0])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("c"), [0, 0, 0, 1], rtol=0, atol=0)
    assert_allclose(rdata.by_id("z"), [1, 2, 2, 3], rtol=0, atol=1e-8)


@skip_on_valgrind
def test_event_time_sensitivities_with_time_varying_spline(tempdir):
    """Event-time sensitivities for a trigger that depends on an expression,
    in a model with a time-varying spline that the trigger does not depend
    on."""
    model_name = "test_event_time_sensitivities_with_time_varying_spline"
    sbml_model = (
        libsbml.SBMLReader()
        .readSBMLFromString(
            antimony2sbml(
                r"""
                model m
                    k = 0.5
                    x = 0; y = 0; q = 0
                    x' = k * u
                    q' = y
                    var u = 0; sp1 = 1; sp2 = 2
                    v := 2 * x
                    E1: at v >= 2: y = 1
                end
                """
            )
        )
        .getModel()
    )
    CubicHermiteSpline(
        sbml_id="u",
        evaluate_at=amici_time_symbol,
        nodes=[0, 10],
        values_at_nodes=[sp.Symbol("sp1"), sp.Symbol("sp2")],
        extrapolate=("constant", "constant"),
    ).add_to_sbml_model(sbml_model, auto_add=False)
    SbmlImporter(sbml_model).sbml2amici(
        model_name,
        tempdir,
        observation_model=[MC("obs_x", formula="x"), MC("obs_q", formula="q")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 10, 6))
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.by_id("q")[-1] > 0

    edata = ExpData(rdata, 1.0, 0.0)
    # fixed offset, so that the gradient is non-zero
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    point = np.asarray(model.get_free_parameters())
    ik = list(model.get_free_parameter_ids()).index("k")
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_meth in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, sensi_meth
        assert abs(rdata.sllh[ik]) > 0.1, sensi_meth
        check_gradient(function, point, rdata.sllh).assert_success(
            always_print=True
        )


@skip_on_valgrind
def test_triggers_gated_by_event_invariant_conditions(tempdir):
    """Trigger conditions that only change at events are evaluated exactly.

    E.g., for `E1`, a root function `Min(u, -u, s - c)` would be negative
    before `s = c` and zero afterwards for `u = 0`. It never changes sign,
    so the event would only be detected at the end of the next integration
    step (#3586).
    Strict conditions on parameters at their threshold are false (#3508).
    The species `v` is changed by `E5`, which opens the gates of `E6` and
    `E8` (whose trigger time has already passed) and closes the one of `E7`.
    `E9` is true at the start, due to an invariant condition.
    `E10`'s trigger time contains a time-independent function.
    """
    model_name = "test_triggers_gated_by_event_invariant_conditions"
    antimony2amici(
        """
        c = 0.3; tg = 0.5
        p0 = 0; p1 = 1
        s = 0; s' = 1
        u = 0
        species v = 1
        t1 = -1; t2 = -1; t3 = -1; t4 = -1; t6 = -1; t7 = -1; t8 = -1; t9 = -1
        t10 = -1
        E1: at (s > c) && (u == 0): u = 1, t1 = time
        E2: at (p0 > 0) && (time > 0.5): t2 = time
        E3: at (p0 != 0) && (s > 0.6): t3 = time
        E4: at (p0 > 0) || (s > c + 0.4): t4 = time
        E5: at time >= tg: v = 0
        E6: at (s > c) && (v == 0): t6 = time
        E7: at (v != 0) && (s > 0.7): t7 = time
        E8: at (v == 0) && (time > 0.3): t8 = time
        E9: at (p1 > 0) || (s > 0.8), t0=false: t9 = time
        E10: at time >= 0.6 * exp(p0): t10 = time
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC(f"obs_t{i}", formula=f"t{i}")
            for i in (1, 2, 3, 4, 6, 7, 8, 9, 10)
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    # E2, E5, E8, and E10 have explicit trigger times
    assert model.ne_solver == 6
    par_ids = model.get_free_parameter_ids()
    ip = [par_ids.index(pid) for pid in ("c", "tg", "p0")]
    c, tg, p0 = (model.get_free_parameters()[i] for i in ip)
    y = np.array([c, -1, -1, c + 0.4, tg, -1, tg, 0, 0.6 * np.exp(p0)])
    dy_dp = np.array(
        [
            # c
            [1, 0, 0, 1, 0, 0, 0, 0, 0],
            # tg
            [0, 0, 0, 0, 1, 0, 1, 0, 0],
            # p0
            [0, 0, 0, 0, 0, 0, 0, 0, 0.6 * np.exp(p0)],
        ]
    )

    for timepoints in ([1.0], [0.0, 0.25, 0.5, 0.75, 1.0]):
        model.set_timepoints(timepoints)
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(SensitivityMethod.forward)
        rdata = run_simulation(model, solver)
        err_msg = str(timepoints)
        assert rdata.status == AMICI_SUCCESS, err_msg
        assert_allclose(rdata.y[-1], y, rtol=1e-8, err_msg=err_msg)
        assert_allclose(rdata.sy[-1, ip], dy_dp, rtol=1e-6, err_msg=err_msg)

    model.set_timepoints([1.0])
    measurements = np.zeros_like(y)
    expected_sllh = -dy_dp @ (y - measurements)
    assert np.all(np.abs(expected_sllh) > 0.3)
    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones_like(measurements))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.sllh[ip], expected_sllh, rtol=1e-6)


@skip_on_valgrind
def test_dae_event_algebraic_equation_with_time_varying_spline(tempdir):
    """Sensitivities for simultaneous events in a DAE whose algebraic equation
    depends on a time-varying spline.

    `E2` reads `z` after `E1`, so the time derivative of the post-`E1` `z`,
    which includes that of the spline, enters its sensitivity w.r.t. `t1`.
    `E3` reads `z` at the trigger time.
    """
    model_name = "dae_event_algebraic_equation_with_time_varying_spline"
    sbml_model = (
        libsbml.SBMLReader()
        .readSBMLFromString(
            antimony2sbml(
                r"""
                model m
                    k = 0.5; t1 = 1.2
                    x = 1; z = 1; w = 0; v = 0
                    x' = -k * x
                    w' = 0
                    v' = 0
                    var u = 0; sp1 = 1; sp2 = 2
                    0 = z - x - u
                    E1: at time >= t1, priority=2, fromTrigger=false:
                        x = x + 1
                    E2: at time >= t1, priority=1, fromTrigger=false:
                        w = w + z
                    E3: at time >= t1, priority=0, fromTrigger=true:
                        v = v + z
                end
                """
            )
        )
        .getModel()
    )
    CubicHermiteSpline(
        sbml_id="u",
        evaluate_at=amici_time_symbol,
        nodes=[0, 2, 10],
        values_at_nodes=[sp.Symbol("sp1"), sp.Symbol("sp2"), sp.Symbol("sp1")],
        extrapolate=("constant", "constant"),
    ).add_to_sbml_model(sbml_model, auto_add=False)
    SbmlImporter(sbml_model).sbml2amici(
        model_name,
        tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_w", formula="w"),
            MC("obs_v", formula="v"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert set(model.get_free_parameter_ids()) == {"k", "t1", "sp1", "sp2"}
    rdatas = _check_dae_sensitivities(model, np.linspace(0, 4, 9), fd=True)

    # w = z(t1) after E1, v = z(t1) before E1
    rdata = rdatas[SensitivityMethod.forward]
    assert rdata.by_id("v")[-1] > 0
    assert rdata.by_id("w")[-1] == pytest.approx(
        rdata.by_id("v")[-1] + 1, rel=1e-8
    )


@skip_on_valgrind
def test_dae_adjoint_event_output_algebraic_state(tempdir):
    """Adjoint sensitivities for event outputs of an algebraic state, for
    a time-dependent and a state-dependent trigger."""
    model_name = "test_dae_adjoint_event_output_algebraic_state"
    antimony2amici(
        """
        const k = 0.5, p = 2
        x = 1; y = 2; c = 0
        x' = -k * x
        c' = 1
        0 = y - p * x^2
        E1: at time > 1: c = c + 1
        E2: at x < 0.5: c = c + 1
        # does not occur
        E3: at y > 5: c = c + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x"),
            MC("z1", formula="y", event_id="E1"),
            MC("z2", formula="y", event_id="E2"),
            MC("z3", formula="y", event_id="E3"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    assert model.get_free_parameter_ids() == ("k", "p")
    model.set_timepoints([0, 2, 3])
    edata = _event_output_problem(model, [0.1, 0.1])

    # z1 = y(1) = p * exp(-2 * k)
    k, p = 0.5, 2.0
    z1 = p * np.exp(-2 * k)
    dz1 = np.array([-2 * z1, z1 / p])
    # z2 = y(tau) = p / 4: independent of k, the dependence via y(t) and
    # the event time tau = ln(2) / k cancel
    z2 = p / 4
    dz2 = np.array([0.0, 1 / 4])
    sllh_expected = -(z1 - 0.1) * dz1 - (z2 - 0.1) * dz2
    assert np.all(np.abs(sllh_expected) > 0.1)

    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    solver.set_sensitivity_order(SensitivityOrder.first)
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        assert_allclose(
            rdata.sllh, sllh_expected, rtol=1e-6, err_msg=method.name
        )

    # Also measure occurrences that are filled in at the last timepoint,
    # for which only the root function values enter the likelihood:
    # the second one of E2 (`0.5 - x`) and the first two of E3 (`y - 5`,
    # depending on the algebraic state)
    T = 3.0
    x_T = np.exp(-k * T)
    rz2, drz2 = 0.5 - x_T, np.array([T * x_T, 0.0])
    rz3, drz3 = p * x_T**2 - 5, np.array([-2 * p * T * x_T**2, x_T**2])
    mz = np.full((model.n_max_event(), model.nztrue), np.nan)
    mz[0, :2] = 0.1
    mz[1, 1] = 1.0
    mz[:2, 2] = 1.0
    edata.set_event_measurements(mz.flatten())
    sllh_expected_filled = sllh_expected - rz2 * drz2 - 2 * rz3 * drz3
    assert np.all(np.abs(sllh_expected_filled - sllh_expected) > 0.05)
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        assert_allclose(rdata.rz[1, 1], rz2, rtol=1e-8, err_msg=method.name)
        assert_allclose(rdata.rz[:2, 2], rz3, rtol=1e-8, err_msg=method.name)
        assert_allclose(
            rdata.sllh, sllh_expected_filled, rtol=1e-6, err_msg=method.name
        )


@skip_on_valgrind
def test_dae_sensitivity_error_control_after_event(tempdir):
    """DAE forward sensitivities remain error-controlled after an event.

    Making the states consistent after an event must not disable
    sensitivity error control (#3464). ``x`` doesn't depend on ``p``,
    but ``sx`` oscillates and is unaffected by the bolus.
    Only the staggered corrector is checked, because IDAS doesn't include
    sensitivities in the error test of the simultaneous corrector.
    """
    from amici.sim.sundials import InternalSensitivityMethod, ParameterScaling

    model_name = "test_dae_sensitivity_error_control_after_event"
    antimony2amici(
        """
        p = 1; p0 = 1; w = 10
        x = 0; z = 0
        x' = 1 - x + (p - p0) * sin(w * time)
        0 = z - 2 * x
        at time >= 1: x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        fixed_parameters=["p0", "w"],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    t = np.linspace(0, 10, 101)
    model.set_timepoints(t)
    w = 10
    sx_expected = (np.sin(w * t) - w * np.cos(w * t) + w * np.exp(-t)) / (
        1 + w**2
    )

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_internal_sensitivity_method(InternalSensitivityMethod.staggered)
    solver.set_tolerances(rtol=1e-6, atol=1e-8)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    sx = rdata.sx[:, 0, model.get_state_ids().index("x")]
    assert np.abs(sx).max() > 0.1
    # without error control, the error after the event is ~3e-2
    assert_allclose(sx, sx_expected, rtol=0, atol=1e-5)


@skip_on_valgrind
def test_event_moves_difference_trigger_back_within_tolerance(
    tempdir, subtests
):
    """An event moves its trigger, a difference of states, back below its
    threshold by less than the tolerances.

    The uncertainty of the trigger must not cancel out for differences of
    states, so that the result is the same if the threshold is a constant
    state (`E1`) or a parameter (`E2`).
    """
    model_name = "test_event_moves_difference_trigger_back_within_tolerance"
    antimony2amici(
        r"""
        x1 = 0; x1' = 1; n1 = 0
        x2 = 0.5; x2' = 0
        y1 = 0; y1' = 1; n2 = 0
        p2 = 0.7
        E1: at x1 - x2 >= 0: x1 = x1 - 1e-10, n1 = n1 + 1
        E2: at y1 - p2 >= 0: y1 = y1 - 1e-10, n2 = n2 + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.4, 0.6, 0.8])
    solver = model.create_solver()
    solver.set_max_steps(20000)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    for counter, expected in {"n1": [0, 1, 1], "n2": [0, 0, 1]}.items():
        with subtests.test(msg=counter):
            assert_allclose(rdata.by_id(counter), expected, rtol=0, atol=0)


@skip_on_valgrind
def test_gated_trigger_moved_below_threshold(tempdir):
    """An event assignment moves an open-gated trigger below its threshold.

    The gate `u == 0` of `Ea` is evaluated exactly. A perturbation of `u`
    within the tolerances must not count as uncertainty of the trigger, or
    `Ea` would trigger at `Ej`, while `s < c` and increasing, instead of when
    `s` reaches `c`. `Ec` is the same without the gate. `E9` only makes `u`
    a state.
    """
    model_name = "test_gated_trigger_moved_below_threshold"
    antimony2amici(
        r"""
        c = 0.3
        s = 0.5; s' = 1
        u = 0
        E9: at time >= 5: u = 1
        Ej: at time >= 0.2: s = 0.1
        na = 0; nc = 0
        Ea: at (s > c) && (u == 0): na = na + 1
        Ec: at s > c: nc = nc + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0.1, 0.3, 0.5])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("nc"), [0, 0, 1], rtol=0, atol=0)
    assert_allclose(rdata.by_id("na"), [0, 0, 1], rtol=0, atol=0)


@skip_on_valgrind
@pytest.mark.parametrize("trigger", ["state", "clock", "fixed_clock", "dae"])
def test_adjoint_sensitivities_rhs_jumps(tempdir, trigger):
    """Adjoint sensitivities with events that change the right-hand side.

    ``x`` changes direction at each of about 100 events, triggered by
    ``x`` itself (``state``, the trigger is crossed back right after each
    event), by a clock ``y`` (``clock``), or by a clock that does not depend
    on ``k`` (``fixed_clock``, no event time sensitivities; ``dae``, where
    the direction is an algebraic state). The backward problem must be
    evaluated with the forward solution after an event up to the event time,
    and with the one before it below. Otherwise, the adjoint sensitivities
    differ from the forward sensitivities by much more than the tolerances.
    """
    models = {
        "state": """
            k = 1; r = 1; x = 0.5
            x' = k * r
            E1: at x > 1: r = -1
            E2: at x < 0: r = 1
            """,
        "clock": """
            k = 1; r = 1; x = 0.5; y = 0.5
            x' = k * r
            y' = k
            E1: at y > 1: r = -r, y = 0
            """,
        "fixed_clock": """
            k = 1; r = 1; x = 0.5; y = 0.5
            x' = k * r
            y' = 1
            E1: at y > 1: r = -r, y = 0
            """,
        "dae": """
            k = 1; r = 1; x = 0.5; y = 0.5; z = 1
            x' = k * z
            y' = 1
            r' = 0
            0 = z - r
            E1: at y > 1: r = -r, y = 0
            """,
    }
    model_name = f"test_adjoint_sensitivities_rhs_jumps_{trigger}"
    antimony2amici(
        models[trigger],
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([100.25])
    rdata = run_simulation(model, model.create_solver())
    edata = ExpData(rdata, 1, 0, 0)
    edata.set_measurements(rdata.by_id("obs_x") + 0.1)
    edata.set_noise_scales([1.0])
    for interpolation in (
        InterpolationType.hermite,
        InterpolationType.polynomial,
    ):
        sllh = {}
        for sens_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sens_method)
            solver.set_interpolation_type(interpolation)
            solver.set_relative_tolerance(1e-12)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS
            sllh[sens_method] = rdata.sllh
        assert_allclose(
            sllh[SensitivityMethod.adjoint],
            sllh[SensitivityMethod.forward],
            rtol=1e-9,
            err_msg=str(interpolation),
        )


@skip_on_valgrind
def test_adjoint_sensitivities_output_just_after_event(tempdir):
    """Adjoint sensitivities with an output just after an event.

    The backward problem is integrated from the output to the event over a
    few representable times: so few that the event time counts as reached
    (up to 4), slightly more, and more than that, but still within the
    rounding distance that CVODES allows around a time to stop at.
    """
    t_event = 1024.0
    model_name = "test_adjoint_sensitivities_output_just_after_event"
    antimony2amici(
        f"""
        k = 1; r = 1; x = 0
        x' = k * r
        E1: at time >= {t_event}: r = 3
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_x", formula="x")],
    )
    model = import_model_module(model_name, tempdir).get_model()
    for increments in (1, 3, 5, 8, 200):
        t_output = t_event
        for _ in range(increments):
            t_output = np.nextafter(t_output, np.inf)
        model.set_timepoints([t_output])
        rdata = run_simulation(model, model.create_solver())
        assert rdata.status == AMICI_SUCCESS
        edata = ExpData(rdata, 1, 0, 0)
        edata.set_measurements(rdata.by_id("obs_x") + 0.1)
        edata.set_noise_scales([1.0])
        sllh = {}
        for sens_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sens_method)
            solver.set_relative_tolerance(1e-12)
            rdata = run_simulation(model, solver, edata)
            assert rdata.status == AMICI_SUCCESS, (increments, sens_method)
            sllh[sens_method] = rdata.sllh
        assert_allclose(
            sllh[SensitivityMethod.adjoint],
            sllh[SensitivityMethod.forward],
            rtol=1e-9,
            err_msg=str(increments),
        )


@skip_on_valgrind
def test_events_with_conservation_laws_for_constant_species(tempdir):
    """Conservation laws for constant species in models with events.

    The constant species `B` and `D` enter the event assignments, triggers,
    event observables, a noise formula and a `piecewise` rate law, and their
    initial values depend on parameters. They are eliminated via conservation
    laws. `C` is constant between events, but changed by `E2`, so it is not
    eliminated. Results must match those without conservation laws.
    """
    ant_model = r"""
    b0 = 1; d0 = 1.2; k1 = 0.8; kb = 0.5
    species A = 2; species $B = b0; species $C = 1; species $D = d0
    R1: A -> ; k1 * A * B * C * piecewise(2, time > 3 * B, 1)
    ar := 3 * B
    E1: at (A < B), t0=false: A = A + kb * B
    E2: at (time > D + 1): A = A + D, C = 2 * C
    """
    observation_model = [
        MC("obs_A", formula="A"),
        MC("obs_B", formula="B", sigma="0.1 * B"),
        MC("obs_C", formula="C"),
        MC("z1", formula="A * B", event_id="E1"),
        MC("z2", formula="ar * D", event_id="E2"),
    ]
    models = {}
    for cls in (True, False):
        model_name = f"test_events_constant_species_cl_{cls}"
        model_dir = Path(tempdir, model_name)
        antimony2amici(
            ant_model,
            model_name=model_name,
            output_dir=model_dir,
            observation_model=observation_model,
            compute_conservation_laws=cls,
        )
        model = import_model_module(model_name, model_dir).get_model()
        model.set_timepoints(np.linspace(0, 6, 13))
        models[cls] = model

    assert models[True].nx_rdata == models[False].nx_rdata == 4
    assert models[True].nx_solver == 2
    assert models[False].nx_solver == 4

    rdata = run_simulation(models[False], models[False].create_solver())
    assert rdata.status == AMICI_SUCCESS
    edata = ExpData(rdata, 1.0, 1.0, 42)
    # use the noise formula of `obs_B`, which depends on the eliminated `B`
    edata.set_noise_scales(
        np.nan, list(models[True].get_observable_ids()).index("obs_B")
    )

    par_ids = list(models[True].get_free_parameter_ids())
    # all parameters, and a reordered subset
    plists = [
        list(range(len(par_ids))),
        [par_ids.index("kb"), par_ids.index("d0"), par_ids.index("b0")],
    ]
    for plist, sensi_meth in itertools.product(
        plists, (SensitivityMethod.forward, SensitivityMethod.adjoint)
    ):
        rdatas = {}
        for cls, model in models.items():
            model.set_parameter_list(plist)
            solver = model.create_solver()
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sensi_meth)
            solver.set_relative_tolerance(1e-12)
            solver.set_absolute_tolerance(1e-12)
            solver.set_relative_tolerance_b(1e-12)
            solver.set_absolute_tolerance_b(1e-12)
            solver.set_relative_tolerance_quadratures(1e-10)
            solver.set_absolute_tolerance_quadratures(1e-12)
            rdatas[cls] = run_simulation(model, solver, edata)
            assert rdatas[cls].status == AMICI_SUCCESS

        fields = ["x", "z", "rz", "sigmay", "llh", "sllh"]
        if sensi_meth == SensitivityMethod.forward:
            fields += ["sx", "sz", "srz", "ssigmay"]
        for field in fields:
            assert_allclose(
                rdatas[True][field],
                rdatas[False][field],
                rtol=1e-6,
                atol=1e-8,
                err_msg=f"{plist} {sensi_meth}: {field}",
            )
        # the parameters that only enter via `B`/`D` / the event assignment
        for par_id in ("b0", "d0", "kb"):
            ip = plist.index(par_ids.index(par_id))
            assert rdatas[True].sllh[ip] != 0, par_id
        if sensi_meth == SensitivityMethod.forward:
            for par_id in ("b0", "d0"):
                ip = plist.index(par_ids.index(par_id))
                assert np.any(rdatas[True].sz[:, ip, :] != 0), par_id
            ip = plist.index(par_ids.index("b0"))
            iy = list(models[True].get_observable_ids()).index("obs_B")
            assert np.all(rdatas[True].ssigmay[:, ip, iy] != 0)


@skip_on_valgrind
def test_simultaneous_events_different_event_times(tempdir):
    """Sensitivities for simultaneous events whose event times depend on
    different parameters.

    At `t = 1`, `E1`, `E2` and the switch in `x2'` trigger, with event times
    defined by `p1`, `p2`, and `p3`, respectively (time triggers).
    `E1`'s assignment triggers `E3` and the switch in `x3'`, which share its
    event time. `E2` is executed after that switch and before `E3`. `E1` and
    `E3` use values from the trigger time, `E2` doesn't. `E3`'s assignment
    triggers the switch in `x6'`, without any further event.
    At `t = 3`, `E4` and `E5` trigger, with event times defined by `p4` and
    `p5` (state-dependent triggers, also depending on `k` via the state
    sensitivities). The events are independent of each other, so the
    sensitivities are well-defined.
    """
    from amici.sim.sundials import ParameterScaling

    model_name = "test_simultaneous_events_different_event_times"
    antimony2amici(
        """
        c = 0; c' = k
        x1 = 1; x1' = -x1
        x2 = 1; x2' = -0.5 * x2 + piecewise(a, time >= p3, 0)
        x3 = 0; x3' = piecewise(0.3, c2 >= 1.5, 0)
        c2 = 0; c2' = 1
        x4 = 1; x4' = -0.3 * x4
        x5 = 1; x5' = -0.2 * x5
        x6 = 0; x6' = piecewise(0.4, x1 >= 2.5, 0)
        p1 = 1; p2 = 1; p3 = 1; p4 = 3; p5 = 3; a = 0.7; k = 1
        E1: at time >= p1, priority=3: x1 = x1 + 1, x3 = x3 + 1, c2 = c2 + 1
        E3: at x3 >= 0.5, priority=1: x1 = 2 * x1
        E2: at time >= p2, priority=2, fromTrigger=false: x2 = x2 + 1
        E4: at c >= p4: x4 = x4 + 1
        E5: at c >= p5: x5 = x5 + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("y1", formula="x1"),
            MC("y2", formula="x2"),
            MC("y3", formula="x3"),
            MC("y4", formula="x4"),
            MC("y5", formula="x5"),
            MC("y6", formula="x6"),
            MC("z1", formula="time", event_id="E1"),
            MC("z2", formula="time + x4", event_id="E2"),
            MC("z3", formula="time", event_id="E3"),
            MC("z4", formula="time", event_id="E4"),
            MC("z5", formula="time + x5", event_id="E5"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    model.set_timepoints([2.0, 4.0])
    p0 = np.asarray(model.get_free_parameters())

    def simulate(p, sensi_meth=None, edata=None):
        model.set_free_parameters(p)
        solver = model.create_solver()
        solver.set_absolute_tolerance(1e-14)
        solver.set_relative_tolerance(1e-12)
        if sensi_meth is not None:
            solver.set_sensitivity_order(SensitivityOrder.first)
            solver.set_sensitivity_method(sensi_meth)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        return rdata

    rdata = simulate(p0)
    edata = ExpData(rdata, 1.0, 1.0)
    edata.set_measurements((np.asarray(rdata.y) + 0.5).flatten())
    mz = np.asarray(rdata.z).copy()
    mz[0] += 0.5
    mz[1:] = np.nan
    edata.set_event_measurements(mz.flatten())

    # central finite differences
    eps = 1e-6
    fd_sx, fd_sz, fd_sllh = [], [], []
    for dp in np.eye(len(p0)) * eps:
        rp = simulate(p0 + dp, edata=edata)
        rm = simulate(p0 - dp, edata=edata)
        fd_sx.append((rp.x - rm.x) / (2 * eps))
        fd_sz.append((rp.z[0] - rm.z[0]) / (2 * eps))
        fd_sllh.append((rp.llh - rm.llh) / (2 * eps))
    # time x parameter x state
    fd_sx = np.array(fd_sx).transpose(1, 0, 2)
    # parameter x event output
    fd_sz = np.array(fd_sz)
    fd_sllh = np.array(fd_sllh)
    # every parameter matters
    assert np.all(np.abs(fd_sx).max(axis=(0, 2)) > 0.1)
    assert np.all(np.abs(fd_sllh) > 0.1)
    # all event-time sensitivities (event outputs in the order defined above)
    for iz, p_id in enumerate(("p1", "p2", "p1", "p4", "p5")):
        ip = model.get_free_parameter_ids().index(p_id)
        assert np.abs(fd_sz[ip, iz]) > 0.1, (iz, p_id)

    for sensi_meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        rdata = simulate(p0, sensi_meth, edata)
        if sensi_meth == SensitivityMethod.forward:
            assert_allclose(rdata.sx, fd_sx, rtol=1e-5, atol=1e-6)
            assert_allclose(rdata.sz[0], fd_sz, rtol=1e-5, atol=1e-6)
        assert_allclose(
            rdata.sllh, fd_sllh, rtol=1e-5, atol=1e-6, err_msg=str(sensi_meth)
        )
        # only for DAEs
        assert not _has_simultaneous_events_warning(rdata)
