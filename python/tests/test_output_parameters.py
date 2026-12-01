"""Tests for output parameters, i.e., parameters that the model state does
not depend on, and whose forward sensitivity equations are not integrated."""

import numpy as np
import pytest
from amici import MeasurementChannel, SbmlImporter, import_model_module
from amici.adapters.fiddy import run_simulation_to_function_and_derivative
from amici.importers.antimony import antimony2amici, antimony2sbml
from amici.sim.sundials import (
    AMICI_SUCCESS,
    ExpData,
    InternalSensitivityMethod,
    SensitivityMethod,
    SensitivityOrder,
    run_simulation,
)
from amici.testing import skip_on_valgrind
from fiddy import check_gradient, check_jacobian
from numpy.testing import assert_allclose, assert_array_equal

# `obs_factor` only enters via an expression that is only used by an
# observable; `k_expr` enters via an expression that is used in the dynamics.
ODE_MODEL = """
model output_parameters
    scale = 2; offset = 0.1; obs_factor = 3; sd = 0.5;
    k1 = 0.8; k2 = 0.5; k_expr = 0.2; a0 = 1; threshold = 0.3; bolus = 0.7;
    t_bolus = 2.13;
    A = a0; B = 0;
    flux := k_expr * B
    A' = -k1 * A + flux
    B' = k1 * A - k2 * B - flux
    obs_expr := obs_factor * B
    E1: at B > threshold: A = A + bolus;
    E2: at time > t_bolus: B = 2 * B;
end
"""
ODE_OBSERVATION_MODEL = [
    MeasurementChannel(id_="obs_a", formula="scale * A + offset", sigma="sd"),
    MeasurementChannel(id_="obs_b", formula="obs_expr", sigma=1.0),
]
OUTPUT_PARAMETERS = {"scale", "offset", "obs_factor", "sd"}
DYNAMIC_PARAMETERS = {
    "k1",
    "k2",
    "k_expr",
    "a0",
    "threshold",
    "bolus",
    "t_bolus",
}


@skip_on_valgrind
def test_output_parameter_indices():
    """Output parameters are those that do not occur in the dynamics, the
    initial conditions, or the event triggers and assignments, be it
    directly or via expressions."""
    de_model = SbmlImporter(
        antimony2sbml(ODE_MODEL), from_file=False
    )._build_ode_model(observation_model=ODE_OBSERVATION_MODEL)
    par_ids = [str(p) for p in de_model.sym("p")]
    assert set(par_ids) == OUTPUT_PARAMETERS | DYNAMIC_PARAMETERS
    assert {
        par_ids[ip] for ip in de_model.output_parameter_indices()
    } == OUTPUT_PARAMETERS


@pytest.fixture(scope="module")
def ode_model_module(tmp_path_factory):
    model_name = "test_output_parameters"
    outdir = tmp_path_factory.mktemp(model_name)
    antimony2amici(
        ODE_MODEL,
        model_name=model_name,
        output_dir=outdir,
        observation_model=ODE_OBSERVATION_MODEL,
    )
    return import_model_module(model_name, outdir)


def _get_model_and_solver(model_module):
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 4, 21))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_relative_tolerance(1e-12)
    solver.set_absolute_tolerance(1e-14)
    solver.set_relative_tolerance_fsa(1e-12)
    solver.set_absolute_tolerance_fsa(1e-14)
    return model, solver


@skip_on_valgrind
@pytest.mark.filterwarnings(
    "ignore:Adjoint sensitivity analysis for models with discontinuous "
    "right hand sides .*:UserWarning",
)
@pytest.mark.parametrize(
    "ism",
    [
        InternalSensitivityMethod.simultaneous,
        InternalSensitivityMethod.staggered,
        InternalSensitivityMethod.staggered1,
    ],
)
def test_forward_sensitivities_with_output_parameters(ode_model_module, ism):
    """The sensitivity equations are only integrated for the parameters the
    model state depends on, and all sensitivities are correct."""
    model, solver = _get_model_and_solver(ode_model_module)
    solver.set_internal_sensitivity_method(ism)
    par_ids = model.get_free_parameter_ids()
    assert {
        par_id
        for ip, par_id in enumerate(par_ids)
        if model.is_output_parameter(ip)
    } == OUTPUT_PARAMETERS

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    integrated = solver.get_integrated_sensitivity_indices()
    assert {par_ids[ip] for ip in integrated} == DYNAMIC_PARAMETERS
    for ip, par_id in enumerate(par_ids):
        # all parameters affect the observables or their noise model
        assert np.any(rdata.sy[:, ip, :] != 0) or np.any(
            rdata.ssigmay[:, ip, :] != 0
        ), par_id
        if par_id in OUTPUT_PARAMETERS:
            assert_array_equal(rdata.sx[:, ip, :], 0.0)
        else:
            assert np.any(rdata.sx[:, ip, :] != 0), par_id

    edata = ExpData(rdata, 1.0, 0.0, 1)
    point = np.asarray(model.get_free_parameters())
    function, derivative = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["x", "y", "sigmay", "llh"],
    )
    check_jacobian(function, point, derivative(point)).assert_success(
        always_print=True
    )

    # adjoint sensitivities
    function, _ = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=edata,
        derivative_variables=["llh"],
    )
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    rdata_asa = run_simulation(model, solver, edata)
    assert rdata_asa.status == AMICI_SUCCESS
    check_gradient(function, point, rdata_asa.sllh).assert_success(
        always_print=True
    )


@skip_on_valgrind
def test_forward_sensitivities_for_subsets_of_parameters(ode_model_module):
    """The integrated sensitivities are selected from the parameter list,
    independent of its order."""
    model, solver = _get_model_and_solver(ode_model_module)
    par_ids = model.get_free_parameter_ids()
    rdata_all = run_simulation(model, solver)

    def check(plist):
        model.set_parameter_list(plist)
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS
        assert list(solver.get_integrated_sensitivity_indices()) == [
            i
            for i, ip in enumerate(plist)
            if par_ids[ip] in DYNAMIC_PARAMETERS
        ]
        assert_allclose(
            rdata.sx, rdata_all.sx[:, plist, :], rtol=1e-8, atol=1e-10
        )
        assert_allclose(
            rdata.sy, rdata_all.sy[:, plist, :], rtol=1e-8, atol=1e-10
        )

    output = [i for i, p in enumerate(par_ids) if p in OUTPUT_PARAMETERS]
    dynamic = [i for i, p in enumerate(par_ids) if p in DYNAMIC_PARAMETERS]
    # output parameters first, in between, and last
    check([*output[:2], *reversed(dynamic), *output[2:]])
    check([dynamic[0], output[0], dynamic[1]])
    # the number of integrated sensitivities changes for a re-used solver
    check(dynamic)
    check(output)
    check(list(range(len(par_ids))))


@skip_on_valgrind
def test_initial_state_sensitivities_for_output_parameter(ode_model_module):
    """If non-zero initial state sensitivities are provided for an output
    parameter, the respective sensitivity equations are integrated."""
    model, solver = _get_model_and_solver(ode_model_module)
    par_ids = model.get_free_parameter_ids()
    ip_scale = par_ids.index("scale")
    x0 = np.array(run_simulation(model, solver).x0)

    direction = np.array([0.3, -0.2])
    sx0 = np.zeros((len(par_ids), model.nx_rdata))
    sx0[ip_scale] = direction
    model.set_initial_state_sensitivities(sx0.flatten())
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert {
        par_ids[ip] for ip in solver.get_integrated_sensitivity_indices()
    } == DYNAMIC_PARAMETERS | {"scale"}

    # the sensitivity is the directional derivative w.r.t. the initial state
    def simulate(initial_state):
        model.set_initial_state(initial_state)
        model.set_initial_state_sensitivities([])
        solver.set_sensitivity_order(SensitivityOrder.none)
        return {"x": np.asarray(run_simulation(model, solver).x)}

    sx_scale = np.asarray(rdata.sx[:, ip_scale, :])
    assert np.any(sx_scale != 0)
    check_jacobian(
        simulate, x0, {"x": sx_scale[..., np.newaxis]}, directions=[direction]
    ).assert_success(always_print=True)


@skip_on_valgrind
def test_forward_sensitivities_with_output_parameters_dae(tempdir):
    """Forward sensitivities of a DAE are only integrated for the
    parameters the model state depends on."""
    model_name = "test_output_parameters_dae"
    antimony2amici(
        """
        model output_parameters_dae
            const scale = 2, k = 0.5, p = 2, q = 0.3, offset = 0.1
            x = 1; y = 2
            x' = -k * y + q
            0 = y - p * x
        end
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MeasurementChannel(id_="obs_y", formula="scale * y + offset")
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 3, 16))
    par_ids = model.get_free_parameter_ids()
    # an output parameter precedes the other parameters
    assert par_ids[0] == "scale"

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_relative_tolerance(1e-12)
    solver.set_absolute_tolerance(1e-14)
    solver.set_relative_tolerance_fsa(1e-12)
    solver.set_absolute_tolerance_fsa(1e-14)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert {
        par_ids[ip] for ip in solver.get_integrated_sensitivity_indices()
    } == {"k", "p", "q"}
    for ip, par_id in enumerate(par_ids):
        assert np.any(rdata.sy[:, ip, :] != 0), par_id
        if par_id in ("scale", "offset"):
            assert_array_equal(rdata.sx[:, ip, :], 0.0)

    function, derivative = run_simulation_to_function_and_derivative(
        amici_model=model,
        amici_solver=solver,
        amici_edata=ExpData(rdata, 1.0, 0.0, 1),
        derivative_variables=["x", "y", "llh"],
    )
    point = np.asarray(model.get_free_parameters())
    check_jacobian(function, point, derivative(point)).assert_success(
        always_print=True
    )
