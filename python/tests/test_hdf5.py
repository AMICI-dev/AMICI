"""AMICI HDF5 I/O tests"""

import math
import os

import amici
import pytest
from util import modify_solver_attrs


@pytest.mark.skipif(
    not amici.sim.sundials.hdf5_enabled,
    reason="AMICI was compiled without HDF5",
)
def test_solver_hdf5_roundtrip(sbml_example_presimulation_module):
    """TestCase class for AMICI HDF5 I/O"""
    from amici.sim.sundials import (
        read_solver_settings_from_hdf5,
        write_solver_settings_to_hdf5,
    )

    model = sbml_example_presimulation_module.get_model()
    solver = model.create_solver()
    modify_solver_attrs(solver)

    hdf5file = "solverSettings.hdf5"

    write_solver_settings_to_hdf5(solver, hdf5file, "ssettings")

    new_solver = model.create_solver()

    # check that we changed everything
    for attr in dir(solver):
        if not attr.startswith("set") or not hasattr(
            solver, attr.replace("set", "get")
        ):
            continue

        assert (
            getattr(solver, attr.replace("set", "get"))()
            != getattr(new_solver, attr.replace("set", "get"))()
        ), attr

    read_solver_settings_from_hdf5(hdf5file, new_solver, "ssettings")

    # check that reading in settings worked
    for attr in dir(solver):
        if not attr.startswith("set") or not hasattr(
            solver, attr.replace("set", "get")
        ):
            continue

        assert getattr(solver, attr.replace("set", "get"))() == pytest.approx(
            getattr(new_solver, attr.replace("set", "get"))()
        ), attr

    os.remove(hdf5file)


@pytest.mark.skipif(
    not amici.sim.sundials.hdf5_enabled,
    reason="AMICI was compiled without HDF5",
)
def test_solver_hdf5_unset_tolerances(tmp_path):
    """Unset tolerances remain unset after an HDF5 round trip."""

    from amici.sim.sundials import (
        CVodeSolver,
        read_solver_settings_from_hdf5,
        write_solver_settings_to_hdf5,
    )

    names = [
        f"{kind}_tolerance_{suffix}"
        for kind in ("relative", "absolute")
        for suffix in ("fsa", "b", "steady_state", "steady_state_sensi")
    ]
    hdf5file = str(tmp_path / "solver_settings.h5")
    write_solver_settings_to_hdf5(CVodeSolver(), hdf5file, "ssettings")

    solver = CVodeSolver()
    for name in names:
        getattr(solver, f"set_{name}")(1e-3)
    read_solver_settings_from_hdf5(hdf5file, solver, "ssettings")

    solver.set_relative_tolerance(1e-4)
    solver.set_absolute_tolerance(1e-5)
    for name in names:
        assert math.isnan(getattr(solver, f"_get_{name}_raw")()), name
    assert solver.get_relative_tolerance_fsa() == 1e-4
    assert solver.get_absolute_tolerance_b() == 1e-5
