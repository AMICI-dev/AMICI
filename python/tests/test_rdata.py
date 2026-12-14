"""Test amici.ReturnData(View)-related functionality"""

import copy
import subprocess
import sys

import numpy as np
import pytest
from amici.sim.sundials import (
    AMICI_SUCCESS,
    ExpData,
    SensitivityMethod,
    SensitivityOrder,
    evaluate,
    run_simulation,
)
from amici.testing import skip_on_valgrind
from numpy.testing import assert_almost_equal, assert_array_equal


@pytest.fixture(scope="session")
def rdata_by_id_fixture(sbml_example_presimulation_module):
    model_module = sbml_example_presimulation_module
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 61))
    solver = model.create_solver()
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    return model, rdata


@skip_on_valgrind
def test_invalidate_residuals_on_failure(sbml_example_presimulation_module):
    """Residuals of failed simulations must be invalidated.

    Otherwise, the residuals of the timepoints that were not reached would
    stay at their initial value of 0.0, i.e., they would look like a perfect
    fit.
    """
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 61))
    solver = model.create_solver()
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_sensitivity_order(SensitivityOrder.first)

    # residuals require measurements
    edata = ExpData(run_simulation(model, solver), 1.0, 0.0)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS
    assert np.all(np.isfinite(rdata.res))
    assert np.all(np.isfinite(rdata.sres))
    assert np.all(np.isfinite(rdata.FIM))

    # provoke an integration failure
    solver.set_max_steps(1)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status != AMICI_SUCCESS
    assert np.isnan(rdata.llh)
    # the timepoints up to the failure are still valid, ...
    nytrue = len(model.get_observable_ids())
    assert np.all(np.isfinite(rdata.res[:nytrue]))
    # ... the remaining ones are not
    assert np.all(np.isnan(rdata.res[nytrue:]))
    assert np.all(np.isnan(rdata.sres[nytrue:, :]))
    # the FIM is accumulated over all timepoints, so there is no valid
    #  partial result
    assert np.all(np.isnan(rdata.FIM))


@skip_on_valgrind
def test_rdata_by_id(rdata_by_id_fixture):
    model, rdata = rdata_by_id_fixture

    assert_array_equal(rdata.by_id(model.get_state_ids()[1]), rdata.x[:, 1])
    assert_array_equal(
        rdata.by_id(model.get_state_ids()[1], "x"), rdata.x[:, 1]
    )
    assert_array_equal(
        rdata.by_id(model.get_observable_ids()[0], "y"), rdata.y[:, 0]
    )
    assert_array_equal(
        rdata.by_id(model.get_expression_ids()[1]), rdata.w[:, 1]
    )
    assert_array_equal(
        rdata.by_id(model.get_expression_ids()[1], "w"), rdata.w[:, 1]
    )
    assert_array_equal(
        rdata.by_id(model.get_state_ids()[1], "sx"), rdata.sx[:, :, 1]
    )


@skip_on_valgrind
def test_copy_xarray_factory(rdata_by_id_fixture):
    """Shallow-copying `ReturnDataView.xr` works."""
    pytest.importorskip("xarray")
    model, rdata = rdata_by_id_fixture

    xr_copy = copy.copy(rdata.xr)
    assert_array_equal(xr_copy.x.values, rdata.x)
    assert list(xr_copy.x.coords["state"].values) == list(
        model.get_state_ids()
    )


@skip_on_valgrind
def test_evaluate(rdata_by_id_fixture):
    # get IDs of model components
    model, rdata = rdata_by_id_fixture
    expr0_id = model.get_expression_ids()[0]
    state1_id = model.get_state_ids()[1]
    observable0_id = model.get_observable_ids()[0]

    # ensure `evaluate` works for atoms
    expr0 = rdata.by_id(expr0_id)
    assert_array_equal(expr0, evaluate(expr0_id, rdata=rdata))

    state1 = rdata.by_id(state1_id)
    assert_array_equal(state1, evaluate(state1_id, rdata=rdata))

    observable0 = rdata.by_id(observable0_id)
    assert_array_equal(observable0, evaluate(observable0_id, rdata=rdata))

    # ensure `evaluate` works for expressions
    assert_almost_equal(
        expr0 + state1 * observable0,
        evaluate(f"{expr0_id} + {state1_id} * {observable0_id}", rdata=rdata),
    )

    # functions that numpy, but not sympy, would evaluate
    with pytest.raises(ValueError, match="unsupported functions: diff"):
        evaluate(f"diff({state1_id})", rdata=rdata)


def _assert_not_imported(import_stmt: str, modules: list[str]):
    """Check that `import_stmt` doesn't import any of `modules`."""
    script = (
        f"import sys\n{import_stmt}\n"
        f"print(sorted(set({modules!r}) & set(sys.modules)))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.stdout.strip() == "[]"


def test_simulation_imports_are_lazy():
    """Simulation doesn't import packages it only needs for some features."""
    _assert_not_imported(
        "import amici.sim.sundials", ["pandas", "pysb", "sympy", "xarray"]
    )


def test_petab_imports_are_lazy():
    """PEtab import and simulation only import pysb for PySB models."""
    pytest.importorskip("petab")
    _assert_not_imported(
        "import amici.importers.petab.v1, amici.sim.sundials.petab.v1",
        ["pysb"],
    )
