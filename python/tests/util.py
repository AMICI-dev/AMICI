"""Tests for SBML events, including piecewise expressions."""

from pathlib import Path

import numpy as np
import pandas as pd
from amici.importers.sbml import SbmlImporter
from amici.sim.sundials import (
    AMICI_SUCCESS,
    AmiciModel,
    ExpData,
    SensitivityMethod,
    SensitivityOrder,
    Solver,
    import_model_module,
    run_simulation,
)
from amici.sim.sundials.gradient_check import _check_close
from numpy.testing import assert_allclose


def create_amici_model(sbml_model, model_name, **kwargs) -> AmiciModel:
    """
    Import an sbml file and create an AMICI model from it
    """
    sbml_test_models_output_dir = Path("amici_models")
    sbml_test_models_output_dir.mkdir(parents=True, exist_ok=True)

    sbml_importer = SbmlImporter(sbml_model)
    output_dir = sbml_test_models_output_dir / model_name

    sbml_importer.sbml2amici(
        model_name=model_name, output_dir=output_dir, **kwargs
    )

    model_module = import_model_module(model_name, output_dir)
    return model_module.get_model()


def check_trajectories_without_sensitivities(
    amici_model: AmiciModel,
    result_expected_x: np.ndarray,
):
    """
    Check whether the AMICI simulation matches a known solution
    (ideally an analytically calculated one).
    """
    solver = amici_model.create_solver()
    solver.set_tolerances(atol=1e-15, rtol=1e-12)
    rdata = run_simulation(amici_model, solver=solver)
    _check_close(
        rdata["x"], result_expected_x, field="x", rtol=5e-9, atol=1e-13
    )


def check_trajectories_with_forward_sensitivities(
    amici_model: AmiciModel,
    result_expected_x: np.ndarray,
    result_expected_sx: np.ndarray,
):
    """
    Check whether the forward sensitivities of the AMICI simulation match
    a known solution (ideally an analytically calculated one).
    """
    solver = amici_model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_tolerances(
        atol=1e-15, rtol=1e-13, atol_fsa=1e-15, rtol_fsa=1e-13
    )
    rdata = run_simulation(amici_model, solver=solver)
    _check_close(
        rdata["x"], result_expected_x, field="x", rtol=1e-10, atol=1e-12
    )
    _check_close(
        rdata["sx"], result_expected_sx, field="sx", rtol=1e-7, atol=1e-9
    )


def check_trajectories_with_adjoint_sensitivities(amici_model: AmiciModel):
    """
    Check whether adjoint sensitivities match forward sensitivities and finite
    differences.

    :param amici_model: AMICI model to test
    """
    # First compute dummy experimental data to use adjoints
    solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, solver=solver)
    assert rdata.status == AMICI_SUCCESS
    rng_seed = 42
    edata = ExpData(rdata, 1.0, 1.0, rng_seed)

    # FSA
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_tolerances(atol=1e-15, rtol=1e-13)
    rdata_fsa = run_simulation(amici_model, solver=solver, edata=edata)
    assert rdata_fsa.status == AMICI_SUCCESS

    # ASA
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    solver.set_tolerances(
        atol=1e-16,
        rtol=1e-14,
        atol_b=1e-16,
        rtol_b=1e-15,
        atol_quad=1e-14,
        rtol_quad=1e-10,
    )
    rdata_asa = run_simulation(amici_model, solver=solver, edata=edata)
    assert rdata_asa.status == AMICI_SUCCESS

    assert_allclose(rdata_fsa.x, rdata_asa.x, atol=1e-14, rtol=1e-10)
    assert_allclose(rdata_fsa.llh, rdata_asa.llh, atol=1e-14, rtol=1e-10)
    df = pd.DataFrame(
        {
            "fsa": rdata_fsa["sllh"],
            "asa": rdata_asa["sllh"],
            "fd": np.nan,
        },
        index=list(amici_model.get_free_parameter_ids()),
    )
    df["abs_diff"] = df["fsa"] - df["asa"]
    df["rel_diff"] = df["abs_diff"] / df["fsa"]

    # Also test against finite differences
    parameters = amici_model.get_unscaled_parameters()
    solver.set_sensitivity_order(SensitivityOrder.none)
    sllh_fd = []
    eps = 1e-5
    for i_par, par in enumerate(parameters):
        tmp_par = np.array(parameters[:])
        tmp_par[i_par] += eps
        amici_model.set_free_parameters(tmp_par)
        rdata_p = run_simulation(amici_model, solver=solver, edata=edata)
        tmp_par = np.array(parameters[:])
        tmp_par[i_par] -= eps
        amici_model.set_free_parameters(tmp_par)
        rdata_m = run_simulation(amici_model, solver=solver, edata=edata)
        sllh_fd.append((rdata_p["llh"] - rdata_m["llh"]) / (2 * eps))
    df["fd"] = sllh_fd
    df["asa_matches_fsa"] = np.isclose(
        df["asa"], df["fsa"], rtol=1e-8, atol=1e-12
    )
    print()
    with pd.option_context(
        "display.max_rows",
        None,
        "display.max_columns",
        None,
        "display.width",
        None,
    ):
        print(df)

    assert_allclose(
        df["fd"],
        df["fsa"],
        rtol=1e-5,
        atol=1e-8,
        err_msg="Finite differences and forward sensitivities do not match.",
    )

    assert_allclose(
        rdata_fsa["sllh"],
        rdata_asa["sllh"],
        rtol=1e-8,
        atol=1e-12,
        err_msg="Adjoint and forward sensitivities do not match.",
    )
    assert_allclose(
        df["fd"],
        df["asa"],
        rtol=1e-5,
        atol=1e-6,
        err_msg="Finite differences and adjoint sensitivities do not match.",
    )


#: Solver and model setters taking an enum
ENUM_SETTERS = {
    f"set_{name}"
    for name in (
        "sensitivity_order",
        "sensitivity_method",
        "sensitivity_method_pre_equilibration",
        "internal_sensitivity_method",
        "newton_damping_factor_mode",
        "linear_multistep_method",
        "non_linear_solver_iteration",
        "linear_solver",
        "interpolation_type",
        "return_data_reporting_mode",
        "steady_state_computation_mode",
        "steady_state_sensitivity_mode",
    )
}


def modify_solver_attrs(solver):
    """Change all settings of `solver` to non-default values."""
    import random

    from amici.sim.sundials import RDataReporting

    for attr in dir(solver):
        if not attr.startswith("set") or not hasattr(
            solver, attr.replace("set", "get")
        ):
            continue

        val = getattr(solver, attr.replace("set", "get"))()

        if isinstance(val, bool):
            cval = not val
        elif attr == "set_stability_limit_flag":
            cval = 0
        elif attr == "set_return_data_reporting_mode":
            cval = RDataReporting.likelihood
        elif attr == "set_max_time":
            # default value 0 means unlimited
            cval = random.random() + 1
        elif attr == "set_constraints":
            cval = [1.0, 1.0]
        elif isinstance(val, int):
            cval = val + 1
        else:
            cval = val + random.random()

        try:
            getattr(solver, attr)(cval)
        except RuntimeError:
            # enums: use the previous value if there is no next one
            if attr not in ENUM_SETTERS:
                raise
            getattr(solver, attr)(val - 1)


def check_solver_reuse_across_sensitivity_settings(
    model: AmiciModel,
    solver: Solver,
    edatas: dict[SensitivityMethod, ExpData],
    plists: tuple[list[int], list[int], list[int]],
    fields: tuple[str, ...],
    nonzero_fields: tuple[str, ...] = (),
    nonzero_fsa_fields: tuple[str, ...] = (),
):
    """Check simulations with changing sensitivity settings on one solver.

    Changes the sensitivity order, method, and parameter list between
    simulations with the same solver, and compares the results to those of
    a fresh clone of the solver.

    :param edatas: experimental data for each sensitivity method
    :param plists: the full parameter list, a subset, and a differently
        ordered list
    :param fields: the `ReturnData` fields to compare
    :param nonzero_fields: fields that must not be all zero for first-order
        sensitivities, to ensure that the comparison is meaningful
    :param nonzero_fsa_fields: as `nonzero_fields`, but only checked for
        forward sensitivities
    """
    fsa, asa = SensitivityMethod.forward, SensitivityMethod.adjoint
    none, first = SensitivityOrder.none, SensitivityOrder.first
    full, subset, reordered = plists
    for order, method, plist in [
        (none, fsa, full),
        (first, fsa, full),
        (none, fsa, full),
        (first, asa, full),
        (first, fsa, subset),
        (none, asa, subset),
        (first, fsa, reordered),
    ]:
        model.set_parameter_list(plist)
        solver.set_sensitivity_order(order)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edatas[method])
        rdata_ref = run_simulation(model, solver.clone(), edatas[method])
        assert rdata.status == AMICI_SUCCESS
        assert rdata_ref.status == AMICI_SUCCESS
        if order == first:
            assert np.all(np.abs(rdata.sllh) > 1e-3)
            for field in nonzero_fields:
                assert np.any(np.abs(rdata[field]) > 1e-3), field
        if order == first and method == fsa:
            for field in nonzero_fsa_fields:
                assert np.any(np.abs(rdata[field]) > 1e-3), field
        for field in fields:
            if rdata[field] is None:
                assert rdata_ref[field] is None, field
                continue
            assert_allclose(
                rdata[field],
                rdata_ref[field],
                rtol=1e-12,
                atol=1e-14,
                err_msg=f"{field} {order} {method} {plist}",
            )
