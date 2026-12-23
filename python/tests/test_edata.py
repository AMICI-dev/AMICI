"""Tests related to amici.ExpData via Python"""

import re

import numpy as np
import pytest
from amici.sim.sundials import (
    AMICI_ERROR,
    AMICI_SUCCESS,
    ExpData,
    ParameterScaling,
    SensitivityOrder,
    parameter_scaling_from_int_vector,
    run_simulation,
)
from amici.testing import skip_on_valgrind
from numpy.testing import assert_allclose


@skip_on_valgrind
def test_edata_from_model_uses_t0(model_units_module):
    """ExpData(model) starts the simulation at the model's t0."""
    model = model_units_module.get_model()
    model.set_timepoints(np.linspace(0, 1, 3))
    solver = model.create_solver()
    rdata_t0_default = run_simulation(model, solver)

    model.set_t0(-1.0)
    edata = ExpData(model)
    assert edata.t_start == -1.0

    rdata_model = run_simulation(model, solver)
    rdata_edata = run_simulation(model, solver, edata)
    assert rdata_model.status == rdata_edata.status == AMICI_SUCCESS
    # ensure the start time matters for this model
    assert not np.allclose(rdata_model.x, rdata_t0_default.x)
    assert_allclose(rdata_edata.x, rdata_model.x, rtol=1e-12, atol=0)


@skip_on_valgrind
@pytest.mark.usefixtures("model_units_module")
def test_edata_sensi_unscaling(model_units_module):  # noqa: F811
    """
    ExpData parameters should be used for unscaling initial state
    sensitivities.
    """
    parameters0 = (5, 5)
    parameters1 = (2, 2)

    sx0 = (3, 3, 3, 3)

    parameter_scales_log10 = [ParameterScaling.log10.value] * len(parameters0)
    amici_parameter_scales_log10 = parameter_scaling_from_int_vector(
        parameter_scales_log10
    )

    model = model_units_module.get_model()
    model.set_timepoints(np.linspace(0, 1, 3))
    model.set_parameter_scale(parameter_scales_log10)
    model.set_free_parameters(parameters0)

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)

    edata0 = ExpData(model)
    edata0.pscale = amici_parameter_scales_log10
    edata0.free_parameters = parameters0
    edata0.sx0 = sx0

    edata1 = ExpData(model)
    edata1.pscale = amici_parameter_scales_log10
    edata1.free_parameters = parameters1
    edata1.sx0 = sx0

    rdata0 = run_simulation(model, solver, edata0)
    rdata1 = run_simulation(model, solver, edata1)

    # The initial state sensitivities are as specified.
    assert_allclose(rdata0.sx0.flatten(), sx0)
    assert_allclose(rdata1.sx0.flatten(), sx0)


def test_set_sparse_data():
    """Measurements and noise scales from coordinate lists."""
    nan = np.nan
    edata = ExpData(2, 0, 0, [0.0, 1.0, 2.0])
    edata.set_sparse_data(
        [2, 0, 2], [1, 0, 0], [3.0, 1.0, nan], [0.5, nan, 0.2]
    )
    assert_allclose(
        np.asarray(edata.get_measurements()).reshape(3, 2),
        [[1.0, nan], [nan, nan], [nan, 3.0]],
    )
    assert_allclose(
        np.asarray(edata.get_noise_scales()).reshape(3, 2),
        [[nan, nan], [nan, nan], [0.2, 0.5]],
    )
    assert edata.is_set_measurement(0, 0)
    assert not edata.is_set_measurement(2, 0)
    assert edata.is_set_noise_scale(2, 0)

    # same as the dense setters
    dense = ExpData(2, 0, 0, [0.0, 1.0, 2.0])
    dense.set_measurements(edata.get_measurements())
    dense.set_noise_scales(edata.get_noise_scales())
    assert dense == edata

    # invalid input leaves the data as they are, also if the error is only
    # found after the first entries
    with pytest.raises(RuntimeError, match="Duplicate"):
        edata.set_sparse_data([0, 0], [1, 1], [1.0, 2.0], [nan, nan])
    with pytest.raises(RuntimeError, match="Duplicate"):
        edata.set_sparse_data(
            [0, 1, 1], [0, 1, 1], [7.0, 8.0, 9.0], [nan, nan, nan]
        )
    assert dense == edata


@skip_on_valgrind
@pytest.mark.parametrize(
    "extra_observables, extra_event_observables", [(1, 0), (-1, 0), (0, 1)]
)
def test_edata_observables_differ_from_model(
    model_units_module, extra_observables, extra_event_observables
):
    """A simulation fails if the ExpData is for another number of
    observables or event observables than the model has."""
    model = model_units_module.get_model()
    model.set_timepoints([1.0, 2.0])
    solver = model.create_solver()
    assert model.nytrue > 0

    rdata = run_simulation(model, solver, ExpData(model))
    assert rdata.status == AMICI_SUCCESS

    edata = ExpData(
        model.nytrue + extra_observables,
        model.nztrue + extra_event_observables,
        model.n_max_event(),
        model.get_timepoints(),
    )
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_ERROR
    assert any(
        re.search(r"ExpData is for \d+ observables", m.message)
        for m in rdata.messages
    )
