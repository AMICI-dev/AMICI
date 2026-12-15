import copy
from collections import Counter
from pathlib import Path

import numpy as np
import petab
import pytest
from amici.importers.petab import (
    PetabImporter,
    flatten_timepoint_specific_output_overrides,
    has_timepoint_specific_overrides,
    unflatten_simulation_df,
)
from amici.importers.petab._petab_importer import ExperimentsToPySBConverter
from amici.importers.utils import symbol_with_assumptions
from amici.sim.sundials import SensitivityOrder
from amici.testing import TemporaryDirectoryWinSafe
from packaging.version import Version
from petab.v2 import C, Problem
from petab.v2.models.sbml_model import SbmlModel


def test_problem_has_timepoint_specific_overrides():
    """Test Problem.measurement_table_has_timepoint_specific_mappings"""
    problem = Problem()
    problem.add_measurement(
        obs_id="obs1",
        time=1.0,
        measurement=0.1,
        observable_parameters=["obsParOverride"],
    )
    problem.add_measurement(
        obs_id="obs1",
        time=1.0,
        measurement=0.2,
        observable_parameters=["obsParOverride2"],
    )
    assert has_timepoint_specific_overrides(problem) is True

    # different observables
    problem.measurement_tables[0].measurements[1].observable_id = "obs2"
    assert has_timepoint_specific_overrides(problem) is False

    # mixed numeric string
    problem.measurement_tables[0].measurements[1].observable_id = "obs1"
    problem.measurement_tables[0].measurements[1].observable_parameters = [
        "obsParOverride"
    ]
    assert has_timepoint_specific_overrides(problem) is False

    # different numeric values
    problem.measurement_tables[0].measurements[1].noise_parameters = [2.0]
    assert has_timepoint_specific_overrides(problem) is True
    assert (
        has_timepoint_specific_overrides(
            problem, ignore_scalar_numeric_noise_parameters=True
        )
        is False
    )


def test_flatten_timepoint_specific_output_overrides():
    """Test flatten_timepoint_specific_output_overrides"""
    problem = Problem()
    problem.model = SbmlModel.from_antimony("""x = 1""")
    for par_id in (
        "noiseParOverride1",
        "noiseParOverride2",
        "obsParOverride1",
        "obsParOverride2",
    ):
        problem.add_parameter(par_id, estimate=False, nominal_value=1)

    problem_expected = copy.deepcopy(problem)

    problem.add_observable(
        "obs1",
        formula="observableParameter1_obs1 + observableParameter2_obs1",
        noise_formula=(
            "(observableParameter1_obs1 + "
            "observableParameter2_obs1) * noiseParameter1_obs1"
        ),
        observable_placeholders=[
            "observableParameter1_obs1",
            "observableParameter2_obs1",
        ],
        noise_placeholders=["noiseParameter1_obs1"],
    )
    problem.add_observable("obs2", formula="x", noise_formula="1")

    # new observable IDs
    #  (obs${i_obs}_${i_obsParOverride}_${i_noiseParOverride})
    obs1_1_1 = "obs1__obsParOverride1_1__noiseParOverride1"
    obs1_2_1 = "obs1__obsParOverride2_1__noiseParOverride1"
    obs1_2_2 = "obs1__obsParOverride2_1__noiseParOverride2"

    for obs_id in (obs1_1_1, obs1_2_1, obs1_2_2):
        problem_expected.add_observable(
            obs_id,
            formula=(
                f"observableParameter1_{obs_id} "
                f"+ observableParameter2_{obs_id}"
            ),
            noise_formula=(
                f"(observableParameter1_{obs_id} + "
                f"observableParameter2_{obs_id}) "
                f"* noiseParameter1_{obs_id}"
            ),
            observable_placeholders=[
                f"observableParameter1_{obs_id}",
                f"observableParameter2_{obs_id}",
            ],
            noise_placeholders=[f"noiseParameter1_{obs_id}"],
        )

    problem_expected.add_observable(
        "obs2",
        formula="x",
        noise_formula="1",
    )

    # Measurement table with timepoint-specific overrides
    problem.add_measurement(
        obs_id="obs1",
        time=1.0,
        measurement=0.1,
        observable_parameters=["obsParOverride1", "1.0"],
        noise_parameters=["noiseParOverride1"],
    )
    problem.add_measurement(
        obs_id="obs1",
        time=1.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride1"],
    )
    problem.add_measurement(
        obs_id="obs1",
        time=2.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride2"],
    )
    problem.add_measurement(
        obs_id="obs1",
        time=2.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride2"],
    )
    problem.add_measurement(obs_id="obs2", time=3.0, measurement=0.1)

    problem_expected.add_measurement(
        obs_id=obs1_1_1,
        time=1.0,
        measurement=0.1,
        observable_parameters=["obsParOverride1", "1.0"],
        noise_parameters=["noiseParOverride1"],
    )
    problem_expected.add_measurement(
        obs_id=obs1_2_1,
        time=1.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride1"],
    )
    problem_expected.add_measurement(
        obs_id=obs1_2_2,
        time=2.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride2"],
    )
    problem_expected.add_measurement(
        obs_id=obs1_2_2,
        time=2.0,
        measurement=0.1,
        observable_parameters=["obsParOverride2", "1.0"],
        noise_parameters=["noiseParOverride2"],
    )
    problem_expected.add_measurement(obs_id="obs2", time=3.0, measurement=0.1)

    problem.assert_valid()
    unflattened_problem = copy.deepcopy(problem)
    problem_expected.assert_valid()

    # Ensure having timepoint-specific overrides
    assert has_timepoint_specific_overrides(problem) is True
    assert has_timepoint_specific_overrides(problem_expected) is False

    flatten_timepoint_specific_output_overrides(problem)

    # Timepoint-specific overrides should be gone now
    assert has_timepoint_specific_overrides(problem) is False

    assert problem_expected.observables == problem.observables
    assert problem_expected.measurements == problem.measurements
    problem.assert_valid()

    simulation_df = copy.deepcopy(problem.measurement_df)
    simulation_df.rename(columns={C.MEASUREMENT: C.SIMULATION})
    unflattened_simulation_df = unflatten_simulation_df(
        simulation_df=simulation_df,
        petab_problem=unflattened_problem,
    )
    # The unflattened simulation dataframe has the original observable IDs.
    assert (
        unflattened_simulation_df[C.OBSERVABLE_ID] == ["obs1"] * 4 + ["obs2"]
    ).all()


def test_flatten_timepoint_specific_output_overrides_special_cases():
    """Test flatten_timepoint_specific_output_overrides
    for special cases:
    * no observable parameters
    """
    problem = Problem()
    problem.model = SbmlModel.from_antimony("""species1 = 1""")
    for p in ("noiseParOverride2", "noiseParOverride1"):
        problem.add_parameter(p, estimate=False, nominal_value=1)
    problem_expected = copy.deepcopy(problem)
    problem.add_observable(
        "obs1",
        formula="species1",
        noise_formula="noiseParameter1_obs1",
        noise_placeholders=["noiseParameter1_obs1"],
    )

    problem_expected.add_observable(
        "obs1__noiseParOverride1",
        formula="species1",
        noise_formula="noiseParameter1_obs1__noiseParOverride1",
        noise_placeholders=["noiseParameter1_obs1__noiseParOverride1"],
    )
    problem_expected.add_observable(
        "obs1__noiseParOverride2",
        formula="species1",
        noise_formula="noiseParameter1_obs1__noiseParOverride2",
        noise_placeholders=["noiseParameter1_obs1__noiseParOverride2"],
    )

    # Measurement table with timepoint-specific overrides
    problem.add_measurement(
        "obs1",
        time=1.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride1"],
    )
    problem.add_measurement(
        "obs1",
        time=1.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride1"],
    )
    problem.add_measurement(
        "obs1",
        time=2.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride2"],
    )
    problem.add_measurement(
        "obs1",
        time=2.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride2"],
    )

    problem_expected.add_measurement(
        "obs1__noiseParOverride1",
        time=1.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride1"],
    )
    problem_expected.add_measurement(
        "obs1__noiseParOverride1",
        time=1.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride1"],
    )
    problem_expected.add_measurement(
        "obs1__noiseParOverride2",
        time=2.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride2"],
    )
    problem_expected.add_measurement(
        "obs1__noiseParOverride2",
        time=2.0,
        measurement=0.1,
        noise_parameters=["noiseParOverride2"],
    )

    problem.assert_valid()
    problem_expected.assert_valid()

    # Ensure having timepoint-specific overrides
    assert has_timepoint_specific_overrides(problem) is True

    flatten_timepoint_specific_output_overrides(problem)

    # Timepoint-specific overrides should be gone now
    assert has_timepoint_specific_overrides(problem) is False

    assert problem_expected.observables == problem.observables
    assert problem_expected.measurements == problem.measurements
    problem.assert_valid()


def test_flatten_timepoint_specific_output_overrides_noise_self_reference():
    """A noise formula that refers to its own observable refers to the
    replicated observable after flattening."""
    problem = Problem()
    problem.model = SbmlModel.from_antimony("species1 = 1")
    for p in ("scale1", "scale2", "sigma"):
        problem.add_parameter(p, estimate=False, nominal_value=1)
    problem.add_observable(
        "obs1",
        formula="observableParameter1_obs1 * species1",
        noise_formula="noiseParameter1_obs1 * sqrt(obs1)",
        observable_placeholders=["observableParameter1_obs1"],
        noise_placeholders=["noiseParameter1_obs1"],
    )
    for time, scale in ((1.0, "scale1"), (2.0, "scale2")):
        problem.add_measurement(
            "obs1",
            time=time,
            measurement=0.1,
            observable_parameters=[scale],
            noise_parameters=["sigma"],
        )
    problem.assert_valid()

    flatten_timepoint_specific_output_overrides(problem)

    assert {str(o.noise_formula) for o in problem.observables} == {
        f"noiseParameter1_obs1__{scale}__sigma*sqrt(obs1__{scale}__sigma)"
        for scale in ("scale1", "scale2")
    }
    problem.assert_valid()


def test_petab_simulator_deepcopy_and_pickle():
    """Test that PetabImporter can be deep-copied"""
    problem = Problem()
    problem.model = SbmlModel.from_antimony("x = 1; x' = k;")
    problem.add_parameter("k", nominal_value=1.0, estimate=True, lb=0, ub=10)
    problem.add_observable("obs1", "x", noise_formula="1")
    for i in range(5):
        problem.add_measurement("obs1", time=i, measurement=2 * i)

    pi = PetabImporter(problem)
    ps = pi.create_simulator(force_import=False)
    ps.solver.set_sensitivity_order(SensitivityOrder.none)

    ps_copy = copy.deepcopy(ps)

    assert ps.simulate({"k": 2}).llh == ps_copy.simulate({"k": 2}).llh

    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    assert (
        ps.solver.get_sensitivity_order()
        != ps_copy.solver.get_sensitivity_order()
    )

    import pickle

    ps_pickle = pickle.loads(pickle.dumps(ps))
    assert ps.simulate({"k": 2}).llh == ps_pickle.simulate({"k": 2}).llh


def _residual_test_problem() -> Problem:
    """A small two-experiment problem for residual (sensitivity) tests.

    All three observable placeholders are mapped to the same estimated
    parameter (``scale``), so that several model parameters map to a single
    problem parameter -- for ``obs_a`` even within a single residual. The
    noise formulas are parameter-independent, such that the least-squares
    identities ``FIM == sres.T @ sres`` and ``sllh == -res @ sres`` hold.
    """
    problem = Problem()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -k_decay * xa; xb' = -0.3 * xb; k_decay = 0.5;"
    )
    problem.add_parameter(
        "k_decay", nominal_value=0.5, estimate=True, lb=0.01, ub=10
    )
    problem.add_parameter(
        "scale", nominal_value=2.0, estimate=True, lb=0.01, ub=10
    )
    problem.add_observable(
        "obs_a",
        formula=(
            "observableParameter1_obs_a * xa + observableParameter2_obs_a"
        ),
        noise_formula="0.5",
        observable_placeholders=[
            "observableParameter1_obs_a",
            "observableParameter2_obs_a",
        ],
    )
    problem.add_observable(
        "obs_b",
        formula="observableParameter1_obs_b * xb",
        noise_formula="0.7",
        observable_placeholders=["observableParameter1_obs_b"],
    )
    # two experiments with different initial conditions, plus one experiment
    #  without any measurements, which must not contribute any residuals
    problem.add_condition("cond_lo", xa=1.0)
    problem.add_condition("cond_hi", xa=4.0)
    problem.add_experiment("exp_lo", 0, "cond_lo")
    problem.add_experiment("exp_hi", 0, "cond_hi")
    problem.add_experiment("exp_no_measurements", 0, "cond_lo")

    for experiment_id in ("exp_lo", "exp_hi"):
        for t in (0.0, 1.0, 2.0):
            problem.add_measurement(
                "obs_a",
                experiment_id=experiment_id,
                time=t,
                measurement=1.9 - 0.1 * t,
                observable_parameters=["scale", "scale"],
            )
            problem.add_measurement(
                "obs_b",
                experiment_id=experiment_id,
                time=t,
                measurement=3.8 - 0.2 * t,
                observable_parameters="scale",
            )
    problem.assert_valid()
    return problem


@pytest.fixture(scope="module")
def residual_test_importer() -> PetabImporter:
    """Importer for the model of :func:`_residual_test_problem`.

    The model is generated once for all tests using this fixture, into a
    temporary directory of its own -- so the tests neither depend on nor
    interfere with any other model module, also when run concurrently or
    distributed across processes. Each test creates its own simulator (and
    thus its own model and solver instance) from the importer.
    """
    with TemporaryDirectoryWinSafe(prefix="petab_v2_residuals_") as output_dir:
        pi = PetabImporter(
            _residual_test_problem(),
            module_name="test_petab_v2_residuals",
            output_dir=output_dir,
            verbose=False,
        )
        pi.import_module(force_import=True)
        yield pi


def test_aggregated_residual_sensitivities(residual_test_importer):
    """Aggregated residual sensitivities are consistent with the aggregated
    log-likelihood sensitivities, the FIM, and finite differences."""
    import numpy as np
    from amici.sim.sundials import SensitivityMethod

    problem = _residual_test_problem()
    ps = residual_test_importer.create_simulator()
    ps.solver.set_tolerances(atol=1e-14, rtol=1e-12)

    x_ids = problem.x_free_ids
    x = {"k_decay": 0.4, "scale": 1.5}

    ps.solver.set_sensitivity_method(SensitivityMethod.forward)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    result = ps.simulate(x)

    res = result.res
    sres = result.sres
    # 2 experiments (the third one has no measurements)
    #  x 3 timepoints x 2 observables
    assert len(result.rdatas) == 3
    assert res.shape == (12,)
    assert sres.shape == (12, problem.n_estimated)

    # least-squares identities (valid for parameter-independent sigmas)
    np.testing.assert_allclose(
        result.s2llh, sres.T @ sres, rtol=1e-5, atol=1e-8
    )
    np.testing.assert_allclose(
        [result.sllh[par_id] for par_id in x_ids],
        -res @ sres,
        rtol=1e-5,
        atol=1e-8,
    )

    # compare to finite differences
    ps.solver.set_sensitivity_order(SensitivityOrder.none)
    sres_fd = np.zeros_like(sres)
    for i, par_id in enumerate(x_ids):
        eps = 1e-5 * x[par_id]
        sres_fd[:, i] = (
            ps.simulate(x | {par_id: x[par_id] + eps}).res
            - ps.simulate(x | {par_id: x[par_id] - eps}).res
        ) / (2 * eps)
    np.testing.assert_allclose(sres, sres_fd, rtol=1e-4, atol=1e-6)

    # without sensitivities, no residual sensitivities are computed
    assert ps.simulate(x).sres is None


def test_simulate_experiment_subsets(residual_test_importer):
    """Results for disjoint subsets of the experiments add up to those for
    all experiments."""
    import numpy as np
    from amici.sim.sundials import SensitivityMethod

    ps = residual_test_importer.create_simulator()
    ps.solver.set_sensitivity_method(SensitivityMethod.forward)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    x = {"k_decay": 0.4, "scale": 1.5}
    experiment_ids = [
        experiment.id for experiment in ps.exp_man.petab_problem.experiments
    ]
    assert ps.experiment_ids == experiment_ids
    expected = ps.simulate(x)

    results = []
    for subset in (experiment_ids[2:], experiment_ids[:2][::-1]):
        ps.experiment_ids = subset
        result = ps.simulate(x)
        assert [rdata.id for rdata in result.rdatas] == subset
        results.append(result)
    np.testing.assert_allclose(sum(r.llh for r in results), expected.llh)
    for par_id, sllh in expected.sllh.items():
        np.testing.assert_allclose(sum(r.sllh[par_id] for r in results), sllh)

    ps.experiment_ids = None
    assert ps.experiment_ids == experiment_ids
    np.testing.assert_allclose(ps.simulate(x).llh, expected.llh)

    with pytest.raises(ValueError, match="Unknown experiment"):
        ps.experiment_ids = ["no_such_experiment"]
    with pytest.raises(ValueError, match="unique"):
        ps.experiment_ids = experiment_ids[:1] * 2


def test_aggregated_residual_sensitivities_reporting_modes(
    residual_test_importer,
):
    """Aggregated residuals and their sensitivities are available in the
    residual-only reporting mode, but not in the likelihood-only mode."""
    import numpy as np
    from amici.sim.sundials import (
        RDataReporting,
        SensitivityMethod,
        SensitivityOrder,
    )

    ps = residual_test_importer.create_simulator()
    ps.solver.set_sensitivity_method(SensitivityMethod.forward)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    x = {"k_decay": 0.4, "scale": 1.5}

    expected = ps.simulate(x)

    ps.solver.set_return_data_reporting_mode(RDataReporting.residuals)
    result = ps.simulate(x)
    np.testing.assert_allclose(result.res, expected.res)
    np.testing.assert_allclose(result.sres, expected.sres)
    # the log-likelihood is computed from the residuals in this mode, ...
    np.testing.assert_allclose(result.llh, expected.llh)
    # ... but its sensitivities are not
    assert result.sllh is None
    assert result.s2llh is None

    ps.solver.set_return_data_reporting_mode(RDataReporting.likelihood)
    result = ps.simulate(x)
    assert result.res is None
    assert result.sres is None
    assert result.sllh is not None


def test_aggregated_residuals_failed_simulation(residual_test_importer):
    """No residuals are reported if any experiment failed to simulate.

    AMICI does not invalidate the residuals of failed simulations, so the
    residuals of the failed timepoints would look like a perfect fit.
    """
    import numpy as np
    from amici.sim.sundials import AMICI_SUCCESS, SensitivityMethod

    ps = residual_test_importer.create_simulator()
    ps.solver.set_sensitivity_method(SensitivityMethod.forward)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    # provoke an integration failure
    ps.solver.set_max_steps(1)

    result = ps.simulate({"k_decay": 0.4, "scale": 1.5})
    assert any(rdata.status != AMICI_SUCCESS for rdata in result.rdatas)
    assert np.isnan(result.llh)
    assert result.res is None
    assert result.sres is None
    assert result.sllh is None
    assert result.s2llh is None


def test_simulate_failfast(residual_test_importer):
    """With `failfast`, the experiments after a failed one are skipped;
    without, all experiments are simulated."""
    import numpy as np
    from amici.sim.sundials import (
        AMICI_NOT_RUN,
        AMICI_SUCCESS,
        AMICI_TOO_MUCH_WORK,
    )
    from amici.sim.sundials.petab import PetabSimulator

    x = {"k_decay": 0.4, "scale": 1.5}
    ps = residual_test_importer.create_simulator()
    assert ps.failfast is True
    # experiments with measurements fail, the one without succeeds
    ps.solver.set_max_steps(1)
    ps.experiment_ids = ["exp_lo", "exp_no_measurements", "exp_hi"]

    result = ps.simulate(x)
    assert [rdata.status for rdata in result.rdatas] == [
        AMICI_TOO_MUCH_WORK,
        AMICI_NOT_RUN,
        AMICI_NOT_RUN,
    ]

    ps = PetabSimulator(ps.exp_man, solver=ps.solver, failfast=False)
    ps.experiment_ids = ["exp_lo", "exp_no_measurements", "exp_hi"]
    result = ps.simulate(x)
    assert [rdata.status for rdata in result.rdatas] == [
        AMICI_TOO_MUCH_WORK,
        AMICI_SUCCESS,
        AMICI_TOO_MUCH_WORK,
    ]
    assert np.isnan(result.llh)

    # independent of the number of threads
    ps.num_threads = 3
    result = ps.simulate(x)
    assert [rdata.status for rdata in result.rdatas] == [
        AMICI_TOO_MUCH_WORK,
        AMICI_SUCCESS,
        AMICI_TOO_MUCH_WORK,
    ]


def test_simulate_does_not_scan_petab_problem(
    residual_test_importer, monkeypatch
):
    """Simulation does not use the linear-time lookups of the PEtab problem.

    Looking up experiments, conditions, or measurements by ID via
    `petab.v2.Problem` scans the respective tables, which would make
    creating the `ExpData` objects and aggregating the sensitivities
    quadratic in the size of the problem
    (https://github.com/AMICI-dev/AMICI/issues/3519).
    """
    from amici.sim.sundials import SensitivityMethod

    ps = residual_test_importer.create_simulator()
    ps.solver.set_sensitivity_method(SensitivityMethod.forward)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)

    def fail(*args, **kwargs):
        raise AssertionError("Linear-time lookup in the PEtab problem")

    for method in (
        "__getitem__",
        "get_changes_for_period",
        "get_measurements_for_experiment",
    ):
        monkeypatch.setattr(Problem, method, fail)

    result = ps.simulate({"k_decay": 0.4, "scale": 1.5})
    assert result.sllh is not None
    assert result.s2llh is not None
    assert result.sres is not None
    assert ps.exp_man.create_edata("exp_hi").id == "exp_hi"


def test_apply_parameters_checks_parameter_ids(residual_test_importer):
    """`apply_parameters` rejects missing and unknown problem parameters."""
    em = residual_test_importer.create_simulator().exp_man
    edata = em.create_edata("exp_lo")

    with pytest.raises(ValueError) as exc_info:
        em.apply_parameters(edata, {"k_decay": 0.4, "foo": 1.0})
    msg = str(exc_info.value)
    assert "missing parameters: {'scale'}" in msg
    assert "unknown parameters: {'foo'}" in msg

    with pytest.raises(ValueError) as exc_info:
        em.apply_parameters(edata, {"k_decay": 0.4, "scale": 1.5, "foo": 1.0})
    msg = str(exc_info.value)
    assert "missing" not in msg
    assert "unknown parameters: {'foo'}" in msg


def test_fiddy_derivative_check_leaves_solver_unchanged(
    residual_test_importer,
):
    """The fiddy adapter restores the simulator's solver settings."""
    import numpy as np
    from amici.adapters.fiddy import (
        simulate_petab_v2_to_function_and_derivative,
    )
    from fiddy import check_gradient

    ps = residual_test_importer.create_simulator()
    ps.solver.set_tolerances(atol=1e-14, rtol=1e-12)
    ps.solver.set_sensitivity_order(SensitivityOrder.first)

    function, derivative = simulate_petab_v2_to_function_and_derivative(ps)
    point = np.array([0.4, 1.5])
    expected = derivative(point)
    assert not np.allclose(expected, 0)
    check_gradient(function, point, expected).assert_success(always_print=True)
    assert ps.solver.get_sensitivity_order() == SensitivityOrder.first


def test_aggregated_residual_sensitivities_non_gaussian_noise():
    """No residuals are computed for non-Gaussian noise models, but the
    log-likelihood and its sensitivities are."""
    import numpy as np
    from amici.sim.sundials import SensitivityMethod

    problem = Problem()
    problem.model = SbmlModel.from_antimony("xa = 1; xa' = -k_decay * xa;")
    problem.add_parameter(
        "k_decay", nominal_value=0.5, estimate=True, lb=0.01, ub=10
    )
    problem.add_observable(
        "obs_a",
        formula="xa",
        noise_formula="0.5",
        noise_distribution="laplace",
    )
    for t in (0.0, 1.0, 2.0):
        problem.add_measurement("obs_a", time=t, measurement=0.9 - 0.1 * t)
    problem.assert_valid()

    with TemporaryDirectoryWinSafe(prefix="petab_v2_laplace_") as output_dir:
        ps = PetabImporter(
            problem,
            module_name="test_petab_v2_residuals_laplace",
            output_dir=output_dir,
            verbose=False,
        ).create_simulator(force_import=True)
        ps.solver.set_sensitivity_method(SensitivityMethod.forward)
        ps.solver.set_sensitivity_order(SensitivityOrder.first)

        result = ps.simulate({"k_decay": 0.4})

    assert result.res is None
    assert result.sres is None
    # ... but the likelihood and its sensitivities are computed
    assert np.isfinite(result.llh)
    assert result.sllh.keys() == {"k_decay"}
    # the FIM is not available for non-Gaussian noise models
    assert result.s2llh is None


def test_jax_matches_sundials_with_per_observable_noise_parameters():
    """JAX and SUNDIALS agree on the log-likelihood for a model with
    per-observable noise placeholders (``noiseParameter1_{observableId}``).

    Regression test for a bug where the JAX backend applied the first
    observable's noise value to every measurement, since the PEtab-standard
    observable-suffixed placeholder names were not recognized as such and
    leaked into the model parameters instead of the per-measurement noise
    parameter array.
    """
    import numpy as np
    from petab.v2.core import ProblemConfig
    from petab.v2.models.sbml_model import SbmlModel

    problem = Problem()
    problem.config = ProblemConfig()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -0.1*xa; xb' = 0.2*xb;"
    )
    problem.add_parameter(
        "sd_obsA", nominal_value=0.5, estimate=True, lb=0.01, ub=10
    )
    problem.add_parameter(
        "sd_obsB", nominal_value=2.0, estimate=True, lb=0.01, ub=10
    )
    problem.add_observable(
        "obsA",
        "xa",
        noise_formula="noiseParameter1_obsA",
        noise_placeholders=["noiseParameter1_obsA"],
    )
    problem.add_observable(
        "obsB",
        "xb",
        noise_formula="noiseParameter1_obsB",
        noise_placeholders=["noiseParameter1_obsB"],
    )
    for t in [0.0, 1.0, 2.0]:
        problem.add_measurement(
            "obsA",
            time=t,
            measurement=1.0 + 0.05 * t,
            noise_parameters="sd_obsA",
        )
        problem.add_measurement(
            "obsB",
            time=t,
            measurement=2.0 + 0.1 * t,
            noise_parameters="sd_obsB",
        )

    from amici.sim.jax.petab import run_simulations

    # give the model a unique name -- the default derives from the (here
    # anonymous) SBML model id, which would collide with other tests using
    # an unnamed antimony model in this file, causing a stale cached module
    # to be reused
    jax_problem = PetabImporter(
        problem,
        jax=True,
        module_name="test_noise_params_jax",
        verbose=False,
    ).create_simulator(force_import=True)
    llh_jax, _ = run_simulations(jax_problem, max_steps=10_000)
    llh_sundials = (
        PetabImporter(
            problem,
            jax=False,
            module_name="test_noise_params_sundials",
            verbose=False,
        )
        .create_simulator(force_import=True)
        .simulate()
        .llh
    )
    np.testing.assert_allclose(float(llh_jax), float(llh_sundials), rtol=1e-5)


def test_jax_matches_sundials_with_arbitrarily_named_noise_placeholders():
    """JAX and SUNDIALS agree on the log-likelihood when noise placeholders
    do not follow the ``noiseParameter{n}_{observableId}`` naming
    convention.

    PEtab v2 declares observable/noise placeholders explicitly via the
    ``observablePlaceholders``/``noisePlaceholders`` columns, matched to
    measurement overrides purely by count and position (see
    ``petab.v2.lint.CheckOverridesMatchPlaceholders``) -- any name is
    allowed, e.g. the PEtab test suite (v2.0.0/sbml/0021) uses
    ``obs_a_noise_scale`` rather than ``noiseParameter1_obs_a``. Regression
    test for a bug where placeholders were only recognized when they
    happened to follow the suffixed naming convention.
    """
    import numpy as np
    from petab.v2.core import ProblemConfig
    from petab.v2.models.sbml_model import SbmlModel

    problem = Problem()
    problem.config = ProblemConfig()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -0.1*xa; xb' = 0.05*xb;"
    )
    problem.add_parameter(
        "scale_val", nominal_value=2.0, estimate=True, lb=0.01, ub=10
    )
    problem.add_parameter(
        "sd_b", nominal_value=1.0, estimate=True, lb=0.01, ub=10
    )
    problem.add_observable(
        "obs_a",
        formula="xa",
        noise_formula="obs_a * obs_a_noise_scale",
        noise_placeholders=["obs_a_noise_scale"],
    )
    problem.add_observable(
        "obs_b",
        formula="xb",
        noise_formula="sd_b_placeholder",
        noise_placeholders=["sd_b_placeholder"],
    )
    for t in [0.0, 1.0, 2.0]:
        problem.add_measurement(
            "obs_a",
            time=t,
            measurement=1.0 - 0.05 * t,
            noise_parameters="scale_val",
        )
        problem.add_measurement(
            "obs_b",
            time=t,
            measurement=2.0 + 0.05 * t,
            noise_parameters="sd_b",
        )

    from amici.sim.jax.petab import run_simulations

    jax_problem = PetabImporter(
        problem,
        jax=True,
        module_name="test_arbitrary_placeholder_jax",
        verbose=False,
    ).create_simulator(force_import=True)
    llh_jax, _ = run_simulations(jax_problem, max_steps=10_000)
    llh_sundials = (
        PetabImporter(
            problem,
            jax=False,
            module_name="test_arbitrary_placeholder_sundials",
            verbose=False,
        )
        .create_simulator(force_import=True)
        .simulate()
        .llh
    )
    np.testing.assert_allclose(float(llh_jax), float(llh_sundials), rtol=1e-5)


def test_jax_placeholder_absent_from_formula():
    """JAX binds the placeholder values by position, also if a declared
    placeholder does not occur in the formula."""
    import numpy as np
    from petab.v2.core import ProblemConfig
    from petab.v2.models.sbml_model import SbmlModel

    problem = Problem()
    problem.config = ProblemConfig()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -0.1*xa; xb' = 0.05*xb;"
    )
    problem.add_parameter(
        "k_unused", nominal_value=7.0, estimate=True, lb=0, ub=10
    )
    problem.add_parameter(
        "k_offset", nominal_value=3.0, estimate=True, lb=0, ub=10
    )
    problem.add_parameter(
        "sd_a", nominal_value=1.0, estimate=True, lb=0.1, ub=10
    )
    problem.add_observable(
        "obs_a",
        formula="xa + offset",
        noise_formula="sd_a",
        observable_placeholders=["unused", "offset"],
    )
    ts = np.array([0.0, 1.0, 2.0])
    measurements = 4.0 - 0.05 * ts
    for t, measurement in zip(ts, measurements, strict=True):
        problem.add_measurement(
            "obs_a",
            time=t,
            measurement=measurement,
            observable_parameters=["k_unused", "k_offset"],
        )

    from amici.sim.jax.petab import run_simulations

    jax_problem = PetabImporter(
        problem,
        jax=True,
        module_name="test_placeholder_absent_from_formula_jax",
        verbose=False,
    ).create_simulator(force_import=True)
    llh_jax, _ = run_simulations(jax_problem, max_steps=10_000)

    # y = xa + k_offset, sigma = 1
    residuals = np.exp(-0.1 * ts) + 3.0 - measurements
    llh_expected = np.sum(-0.5 * np.log(2 * np.pi) - 0.5 * residuals**2)
    np.testing.assert_allclose(float(llh_jax), llh_expected, rtol=1e-5)


def _output_parameters_test_problem() -> Problem:
    """A problem with output parameters that are specific to some of the
    experiments.

    ``exp_a`` only measures ``obs_a``, ``exp_b`` only ``obs_b``, and
    ``exp_ab`` both. ``scale_ab`` enters both observables, ``obs_factor``
    enters ``obs_b`` via a model expression.
    """
    problem = Problem()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -k_decay * xa; xb' = -0.3 * xb; "
        "k_decay = 0.5; obs_factor = 3; xb_scaled := obs_factor * xb;"
    )
    for par_id, nominal_value in (
        ("k_decay", 0.5),
        ("obs_factor", 3.0),
        ("scale_ab", 0.7),
        ("scale_a", 2.0),
        ("offset_a", 0.1),
        ("sd_a", 0.5),
        ("scale_b", 1.5),
    ):
        problem.add_parameter(
            par_id, nominal_value=nominal_value, estimate=True, lb=0.01, ub=10
        )
    problem.add_observable(
        "obs_a",
        formula="scale_ab * scale_a * xa + offset_a",
        noise_formula="sd_a",
    )
    problem.add_observable(
        "obs_b",
        formula="scale_ab * scale_b * xb_scaled",
        noise_formula="0.7",
    )
    problem.add_condition("cond_lo", xa=1.0)
    problem.add_condition("cond_hi", xa=4.0)
    problem.add_experiment("exp_a", 0, "cond_lo")
    problem.add_experiment("exp_b", 0, "cond_hi")
    problem.add_experiment("exp_ab", 0, "cond_hi")
    for experiment_id, observable_ids in (
        ("exp_a", ("obs_a",)),
        ("exp_b", ("obs_b",)),
        ("exp_ab", ("obs_a", "obs_b")),
    ):
        for observable_id in observable_ids:
            for t in (0.0, 1.0, 2.0):
                problem.add_measurement(
                    observable_id,
                    experiment_id=experiment_id,
                    time=t,
                    measurement=1.9 - 0.1 * t,
                )
    problem.assert_valid()
    return problem


def test_output_parameters_only_in_plist_of_affected_experiments():
    """Sensitivities with respect to output parameters are only computed for
    the experiments in which an observable that depends on them is measured,
    and the aggregated sensitivities are correct."""
    from amici.adapters.fiddy import (
        simulate_petab_v2_to_function_and_derivative,
    )
    from amici.sim.sundials import SensitivityMethod
    from fiddy import check_gradient

    problem = _output_parameters_test_problem()
    with TemporaryDirectoryWinSafe(
        prefix="petab_v2_output_parameters_"
    ) as output_dir:
        pi = PetabImporter(
            problem,
            module_name="test_petab_v2_output_parameters",
            output_dir=output_dir,
            verbose=False,
        )
        pi.import_module(force_import=True)
        ps = pi.create_simulator()
        ps.solver.set_tolerances(atol=1e-14, rtol=1e-12)
        ps.solver.set_sensitivity_order(SensitivityOrder.first)

        result = ps.simulate(problem.get_x_nominal_dict(fixed=False))
        model_par_ids = ps.model.get_free_parameter_ids()
        shared = {"k_decay", "scale_ab"}
        only_a = {"scale_a", "offset_a", "sd_a"}
        only_b = {"scale_b", "obs_factor"}
        assert {
            rdata.id: {model_par_ids[ip] for ip in rdata.plist}
            & set(problem.x_free_ids)
            for rdata in result.rdatas
        } == {
            "exp_a": shared | only_a,
            "exp_b": shared | only_b,
            "exp_ab": shared | only_a | only_b,
        }

        function, derivative = simulate_petab_v2_to_function_and_derivative(ps)
        point = 1.1 * np.array(problem.x_nominal_free)
        for sensitivity_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            ps.solver.set_sensitivity_method(sensitivity_method)
            expected = derivative(point)
            assert np.all(expected != 0)
            check_gradient(function, point, expected).assert_success(
                always_print=True
            )


def test_estimated_parameters_without_effect():
    """Estimated parameters that affect no experiment still have an
    aggregated sensitivity, and an experiment that no estimated parameter
    affects is not simulated with sensitivities for all parameters.

    ``scale_c`` only enters ``obs_c``, which is never measured, and
    ``k_unused`` enters no equation. ``exp_x`` only measures ``obs_x``,
    which does not depend on any estimated parameter.
    """
    from amici.adapters.fiddy import (
        simulate_petab_v2_to_function_and_derivative,
    )
    from amici.sim.sundials import SensitivityMethod
    from fiddy import check_gradient

    problem = Problem()
    problem.model = SbmlModel.from_antimony(
        "xa = 1; xb = 2; xa' = -0.5 * xa; xb' = -0.3 * xb; k_unused = 1;"
    )
    for par_id, nominal_value in (
        ("scale_a", 2.0),
        ("scale_c", 3.0),
        ("k_unused", 1.0),
    ):
        problem.add_parameter(
            par_id, nominal_value=nominal_value, estimate=True, lb=0.01, ub=10
        )
    problem.add_observable(
        "obs_a", formula="scale_a * xa", noise_formula="0.5"
    )
    problem.add_observable(
        "obs_c", formula="scale_c * xb", noise_formula="0.5"
    )
    problem.add_observable("obs_x", formula="xb", noise_formula="0.5")
    problem.add_condition("cond", xa=1.0)
    problem.add_experiment("exp_a", 0, "cond")
    problem.add_experiment("exp_x", 0, "cond")
    for experiment_id, observable_id in (
        ("exp_a", "obs_a"),
        ("exp_x", "obs_x"),
    ):
        for t in (0.0, 1.0, 2.0):
            problem.add_measurement(
                observable_id,
                experiment_id=experiment_id,
                time=t,
                measurement=1.9 - 0.1 * t,
            )
    problem.assert_valid()

    with TemporaryDirectoryWinSafe(
        prefix="petab_v2_parameters_without_effect_"
    ) as output_dir:
        pi = PetabImporter(
            problem,
            module_name="test_petab_v2_parameters_without_effect",
            output_dir=output_dir,
            verbose=False,
        )
        pi.import_module(force_import=True)
        ps = pi.create_simulator()
        ps.solver.set_tolerances(atol=1e-14, rtol=1e-12)
        ps.solver.set_sensitivity_order(SensitivityOrder.first)

        result = ps.simulate(problem.get_x_nominal_dict(fixed=False))
        model_par_ids = ps.model.get_free_parameter_ids()
        plists = {
            rdata.id: [model_par_ids[ip] for ip in rdata.plist]
            for rdata in result.rdatas
        }
        assert plists["exp_a"] == ["scale_a"]
        # An empty `ExpData.plist` would select all parameters of the
        #  model, so a single estimated parameter is kept.
        assert len(plists["exp_x"]) == 1
        assert plists["exp_x"][0] in problem.x_free_ids
        for edata, rdata in zip(result.edatas, result.rdatas, strict=True):
            assert list(edata.plist) == list(rdata.plist)

        assert result.sllh.keys() == set(problem.x_free_ids)
        assert result.sllh["scale_a"] != 0
        assert result.sllh["scale_c"] == 0
        assert result.sllh["k_unused"] == 0

        function, derivative = simulate_petab_v2_to_function_and_derivative(ps)
        point = 1.1 * np.array(problem.x_nominal_free)
        for sensitivity_method in (
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ):
            ps.solver.set_sensitivity_method(sensitivity_method)
            check_gradient(function, point, derivative(point)).assert_success(
                always_print=True
            )


def _parameter_scales_test_problem() -> Problem:
    """A small two-experiment problem for parameter scale tests.

    The scaling factor ``s`` and the noise parameter ``sigma`` enter via
    placeholders that are overridden by problem parameters in ``e1``, but by
    numbers in ``e2``. ``k1`` is an estimated model parameter, ``k2`` a
    non-estimated one, which is turned into a fixed model parameter.
    """
    problem = Problem()
    problem.model = SbmlModel.from_antimony(
        """
        A = 1; B = 0
        k1 = 0.5; k2 = 0.1
        R1: A -> B; k1 * A
        R2: B -> A; k2 * B
        """
    )
    problem.add_observable(
        "obs_B",
        "observableParameter1_obs_B * B",
        noise_formula="noiseParameter1_obs_B",
        observable_placeholders=["observableParameter1_obs_B"],
        noise_placeholders=["noiseParameter1_obs_B"],
    )
    problem.add_parameter(
        "k1", estimate=True, nominal_value=0.5, lb=1e-3, ub=1e3
    )
    problem.add_parameter(
        "s", estimate=True, nominal_value=2.0, lb=1e-3, ub=1e3
    )
    problem.add_parameter("k2", estimate=False, nominal_value=0.1)
    problem.add_parameter("sigma", estimate=False, nominal_value=0.1)
    problem.add_condition("c0", A=1.0)
    problem.add_experiment("e1", 0, "c0")
    problem.add_experiment("e2", 0, "c0")
    for t, y in ((1.0, 0.8), (2.0, 1.0), (5.0, 1.4)):
        problem.add_measurement(
            "obs_B",
            experiment_id="e1",
            time=t,
            measurement=y,
            observable_parameters=["s"],
            noise_parameters=["sigma"],
        )
        problem.add_measurement(
            "obs_B",
            experiment_id="e2",
            time=t,
            measurement=y / 2,
            observable_parameters=[1.0],
            noise_parameters=[0.2],
        )
    problem.assert_valid()
    return problem


@pytest.fixture(scope="module")
def parameter_scales_test_importer() -> PetabImporter:
    """Importer for the model of :func:`_parameter_scales_test_problem`."""
    with TemporaryDirectoryWinSafe(prefix="petab_v2_pscale_") as output_dir:
        pi = PetabImporter(
            _parameter_scales_test_problem(),
            module_name="test_petab_v2_pscale",
            output_dir=output_dir,
            verbose=False,
        )
        pi.import_module(force_import=True)
        yield pi


#: Parameter scales for the tests based on
#: :func:`_parameter_scales_test_problem`
_PSCALE_TEST_SCALES = {
    "k1": "log10",
    "s": "log",
    "k2": "log10",
    "sigma": "log10",
}
#: Linear parameter values for the tests based on
#: :func:`_parameter_scales_test_problem`
_PSCALE_TEST_X = {"k1": 0.4, "s": 1.5, "k2": 0.2, "sigma": 0.3}


@pytest.fixture
def parameter_scales_simulators(parameter_scales_test_importer):
    """Simulators for :func:`_parameter_scales_test_problem` on linear scale
    and on the scales :data:`_PSCALE_TEST_SCALES`, with forward
    sensitivities and tight tolerances."""
    from amici.sim.sundials import SensitivityMethod

    simulators = (
        parameter_scales_test_importer.create_simulator(),
        parameter_scales_test_importer.create_simulator(
            parameter_scales=_PSCALE_TEST_SCALES
        ),
    )
    for ps in simulators:
        ps.solver.set_sensitivity_method(SensitivityMethod.forward)
        ps.solver.set_sensitivity_order(SensitivityOrder.first)
        ps.solver.set_tolerances(atol=1e-14, rtol=1e-12)
    return simulators


def test_parameter_scales_default_to_linear(parameter_scales_test_importer):
    """Parameters without an explicitly chosen scale are on linear scale."""
    em = parameter_scales_test_importer.create_simulator().exp_man
    assert em.parameter_scales == dict.fromkeys(_PSCALE_TEST_SCALES, "lin")

    em = parameter_scales_test_importer.create_simulator(
        parameter_scales={"s": "log10"}
    ).exp_man
    assert em.parameter_scales == {
        "k1": "lin",
        "s": "log10",
        "k2": "lin",
        "sigma": "lin",
    }


def test_scale_unscale_parameters(parameter_scales_test_importer):
    """Parameter values are converted between linear scale and the chosen
    scales."""
    import numpy as np

    em = parameter_scales_test_importer.create_simulator(
        parameter_scales=_PSCALE_TEST_SCALES
    ).exp_man
    assert em.parameter_scales == _PSCALE_TEST_SCALES

    x_scaled = em.scale_parameters(_PSCALE_TEST_X)
    assert x_scaled == pytest.approx(
        {
            "k1": np.log10(0.4),
            "s": np.log(1.5),
            "k2": np.log10(0.2),
            "sigma": np.log10(0.3),
        }
    )
    assert em.unscale_parameters(x_scaled) == pytest.approx(_PSCALE_TEST_X)
    # integer-valued inputs, including negative exponents
    assert em.unscale_parameters(
        {"k1": -1, "s": 0, "k2": -2}
    ) == pytest.approx({"k1": 0.1, "s": 1.0, "k2": 0.01})


def test_parameter_scales_apply_parameters(parameter_scales_test_importer):
    """Each model parameter takes the scale of the problem parameter it is
    mapped to in the respective experiment. Everything else, including the
    fixed parameters, is on linear scale."""
    from amici.sim.sundials import ParameterScaling

    em = parameter_scales_test_importer.create_simulator(
        parameter_scales=_PSCALE_TEST_SCALES
    ).exp_man
    model = em.model
    pscales = {}
    for edata in em.create_edatas():
        em.apply_parameters(edata, em.scale_parameters(_PSCALE_TEST_X))
        pscales[edata.id] = dict(
            zip(model.get_free_parameter_ids(), edata.pscale)
        )
        fixed_parameters = dict(
            zip(model.get_fixed_parameter_ids(), edata.fixed_parameters)
        )
        assert fixed_parameters["k2"] == pytest.approx(_PSCALE_TEST_X["k2"])

    # `s` and `sigma` override the placeholders in `e1`, numbers in `e2`
    assert pscales == {
        "e1": {
            "k1": ParameterScaling.log10,
            "observableParameter1_obs_B": ParameterScaling.ln,
            "noiseParameter1_obs_B": ParameterScaling.log10,
        },
        "e2": {
            "k1": ParameterScaling.log10,
            "observableParameter1_obs_B": ParameterScaling.none,
            "noiseParameter1_obs_B": ParameterScaling.none,
        },
    }


@pytest.mark.parametrize("placeholder_type", ["observable", "noise"])
def test_apply_parameters_rejects_timepoint_specific_overrides(
    parameter_scales_test_importer, placeholder_type
):
    """`apply_parameters` rejects timepoint-specific placeholder overrides,
    except for numeric overrides of a bare noise placeholder."""
    from amici.sim.sundials.petab import ExperimentManager

    em = parameter_scales_test_importer.create_simulator().exp_man
    problem = copy.deepcopy(em.petab_problem)
    problem.add_parameter("p_new", estimate=True, nominal_value=3, lb=1, ub=5)
    # `e1`: symbolic overrides; `e2`: numeric overrides
    e1_measurements = problem.get_measurements_for_experiment(problem["e1"])
    e2_measurements = problem.get_measurements_for_experiment(problem["e2"])
    if placeholder_type == "observable":
        e1_measurements[-1].observable_parameters = ["p_new"]
        e2_measurements[-1].observable_parameters = [3.0]
    else:
        e1_measurements[-1].noise_parameters = ["p_new"]
        e2_measurements[-1].noise_parameters = [0.3]

    # `create_edata` applies the nominal parameter values
    em = ExperimentManager(em.model, problem)
    match = "Timepoint-specific placeholder overrides"
    with pytest.raises(NotImplementedError, match=match):
        em.create_edata("e1")

    if placeholder_type == "observable":
        with pytest.raises(NotImplementedError, match=match):
            em.create_edata("e2")
    else:
        # numeric noise overrides are passed as sigmas
        edata = em.create_edata("e2")
        em.apply_parameters(edata, _PSCALE_TEST_X | {"p_new": 3.0})
        assert list(edata.get_noise_scales()) == [0.2, 0.2, 0.3]
        # the placeholder still gets a numeric value, for the sigmas at
        #  unmeasured points
        free_parameters = dict(
            zip(em.model.get_free_parameter_ids(), edata.free_parameters)
        )
        assert free_parameters["noiseParameter1_obs_B"] == 0.3


def test_parameter_scales_sensitivities(parameter_scales_simulators):
    """Simulation results on non-linear parameter scales equal those on
    linear scale, and their sensitivities are related by the chain rule."""
    import numpy as np

    ps_lin, ps = parameter_scales_simulators
    x = _PSCALE_TEST_X
    result_lin = ps_lin.simulate(x)
    result = ps.simulate(ps.exp_man.scale_parameters(x))

    np.testing.assert_allclose(result.llh, result_lin.llh, rtol=1e-12)
    np.testing.assert_allclose(result.res, result_lin.res, rtol=1e-12)

    x_free_ids = ps.exp_man.petab_problem.x_free_ids
    assert x_free_ids == ["k1", "s"]
    # d x_lin / d x_scaled
    dlin_dscaled = np.array([x["k1"] * np.log(10), x["s"]])
    np.testing.assert_allclose(
        [result.sllh[par_id] for par_id in x_free_ids],
        [result_lin.sllh[par_id] for par_id in x_free_ids] * dlin_dscaled,
        rtol=1e-8,
    )
    np.testing.assert_allclose(
        result.sres, result_lin.sres * dlin_dscaled, rtol=1e-8, atol=1e-12
    )
    np.testing.assert_allclose(
        result.s2llh,
        result_lin.s2llh * np.outer(dlin_dscaled, dlin_dscaled),
        rtol=1e-8,
    )


def test_simulate_reuses_edatas(parameter_scales_test_importer, monkeypatch):
    """`PetabSimulator.simulate` creates the `ExpData`s on the first call
    only, applies the parameters once per experiment and call, and gives the
    same results as freshly created `ExpData`s
    (https://github.com/AMICI-dev/AMICI/issues/3521)."""
    from amici.sim.sundials import SensitivityMethod
    from amici.sim.sundials.petab import ExperimentManager

    def create_simulator():
        ps = parameter_scales_test_importer.create_simulator(
            parameter_scales=_PSCALE_TEST_SCALES
        )
        ps.solver.set_sensitivity_method(SensitivityMethod.forward)
        ps.solver.set_sensitivity_order(SensitivityOrder.first)
        return ps

    ps = create_simulator()
    em = ps.exp_man
    n_experiments = len(em.petab_problem.experiments)
    x1 = em.scale_parameters(_PSCALE_TEST_X)
    # differs from `x1` and from the nominal values in all parameters,
    #  including `k2` (fixed model parameter) and `s` and `sigma`
    #  (placeholder overrides)
    x2 = em.scale_parameters({"k1": 0.7, "s": 0.9, "k2": 0.05, "sigma": 0.2})

    calls = Counter()
    for method_name in ("create_edata", "apply_parameters"):
        method = getattr(ExperimentManager, method_name)

        def counting_method(*args, _method=method, _name=method_name, **kw):
            calls[_name] += 1
            return _method(*args, **kw)

        monkeypatch.setattr(ExperimentManager, method_name, counting_method)

    result1 = ps.simulate(x1)
    assert calls == {
        "create_edata": n_experiments,
        "apply_parameters": n_experiments,
    }
    result2 = ps.simulate(x2)
    assert calls == {
        "create_edata": n_experiments,
        "apply_parameters": 2 * n_experiments,
    }
    assert len(result2.edatas) == n_experiments
    assert all(
        edata1 is edata2
        for edata1, edata2 in zip(result1.edatas, result2.edatas, strict=True)
    )
    monkeypatch.undo()

    # the reused `ExpData`s equal freshly created ones, and so do the results
    #  -- also for the nominal parameters after using other ones
    for x in (x2, None):
        result = ps.simulate(x)
        expected = create_simulator().simulate(x)
        assert result.edatas == expected.edatas
        assert result.edatas == em.create_edatas(x)
        assert result.llh == expected.llh
        assert result.sllh == expected.sllh


def test_parameter_scales_simulate(parameter_scales_simulators):
    """Parameter values passed to the simulator are on the chosen scales,
    and unspecified parameters take their nominal values on those scales."""
    import numpy as np

    ps_lin, ps = parameter_scales_simulators
    np.testing.assert_allclose(
        ps.simulate().llh, ps_lin.simulate().llh, rtol=1e-12
    )
    np.testing.assert_allclose(
        ps.simulate({"k1": np.log10(0.4)}).llh,
        ps_lin.simulate({"k1": 0.4}).llh,
        rtol=1e-12,
    )
    # integer-valued inputs, including negative exponents
    np.testing.assert_allclose(
        ps.simulate({"k1": -1, "s": 0, "k2": -1, "sigma": -1}).llh,
        ps_lin.simulate({"k1": 0.1, "s": 1.0, "k2": 0.1, "sigma": 0.1}).llh,
        rtol=1e-12,
    )


def test_parameter_scales_invalid(parameter_scales_test_importer):
    """Invalid parameter scales are rejected."""
    with pytest.raises(ValueError, match="not PEtab problem parameters"):
        parameter_scales_test_importer.create_simulator(
            parameter_scales={
                "k1": "log10",
                "observableParameter1_obs_B": "log",
            }
        )
    with pytest.raises(ValueError, match="Invalid scale"):
        parameter_scales_test_importer.create_simulator(
            parameter_scales={"k1": "ln"}
        )


def test_parameter_scales_invalid_jax():
    """Invalid parameter scales are rejected for JAX models, too, before
    the model is imported."""
    with TemporaryDirectoryWinSafe(prefix="petab_v2_pscale_jax_") as tmp:
        pi = PetabImporter(
            _parameter_scales_test_problem(),
            module_name="test_petab_v2_pscale_jax",
            output_dir=tmp,
            jax=True,
            verbose=False,
        )
        with pytest.raises(ValueError, match="not PEtab problem parameters"):
            pi.create_simulator(parameter_scales={"typo": "lin"})
        with pytest.raises(ValueError, match="Invalid scale"):
            pi.create_simulator(parameter_scales={"k1": "ln"})


@pytest.fixture(scope="module")
def parameter_scales_test_jax_importer() -> PetabImporter:
    """JAX importer for the model of :func:`_parameter_scales_test_problem`."""
    from petab.v2.core import ProblemConfig

    problem = _parameter_scales_test_problem()
    problem.config = ProblemConfig()
    with TemporaryDirectoryWinSafe(
        prefix="petab_v2_pscale_jax_"
    ) as output_dir:
        pi = PetabImporter(
            problem,
            jax=True,
            module_name="test_petab_v2_pscale_jax",
            output_dir=output_dir,
            verbose=False,
        )
        pi.import_module(force_import=True)
        yield pi


@pytest.fixture
def parameter_scales_jax_problems(parameter_scales_test_jax_importer):
    """JAX problems for :func:`_parameter_scales_test_problem` on linear scale
    and on the scales :data:`_PSCALE_TEST_SCALES`.

    Double precision stays enabled until the end of the test using this
    fixture.
    """
    import jax

    with jax.enable_x64(True):
        yield (
            parameter_scales_test_jax_importer.create_simulator(),
            parameter_scales_test_jax_importer.create_simulator(
                parameter_scales=_PSCALE_TEST_SCALES
            ),
        )


def _pscale_jax_llh(jax_problem):
    """Log-likelihood of a JAX problem, computed with tight tolerances."""
    import diffrax
    from amici.sim.jax import run_simulations

    return run_simulations(
        jax_problem,
        controller=diffrax.PIDController(atol=1e-14, rtol=1e-12),
    )[0]


def test_parameter_scales_jax_default_to_linear(
    parameter_scales_jax_problems, parameter_scales_test_jax_importer
):
    """Parameters of JAX problems without an explicitly chosen scale are on
    linear scale."""
    jp_lin, _ = parameter_scales_jax_problems
    assert jp_lin.parameter_scales == dict.fromkeys(_PSCALE_TEST_SCALES, "lin")

    jp = parameter_scales_test_jax_importer.create_simulator(
        parameter_scales={"s": "log10"}
    )
    assert jp.parameter_scales == {
        "k1": "lin",
        "s": "log10",
        "k2": "lin",
        "sigma": "lin",
    }


def test_parameter_scales_jax_nominal_values(parameter_scales_jax_problems):
    """JAX problem parameters are initialised to the nominal values on the
    chosen scales."""
    import numpy as np

    jp_lin, jp = parameter_scales_jax_problems
    assert jp.parameter_scales == _PSCALE_TEST_SCALES
    # keys ordered like `Problem.x_ids`, also after pytree operations
    assert list(jp.update_parameters(jp.parameters).parameter_scales) == list(
        _PSCALE_TEST_SCALES
    )

    assert jp.parameter_ids == ["k1", "s"]
    np.testing.assert_allclose(
        jp.parameters, [np.log10(0.5), np.log(2.0)], rtol=1e-15
    )
    np.testing.assert_allclose(
        _pscale_jax_llh(jp), _pscale_jax_llh(jp_lin), rtol=1e-12
    )


def test_parameter_scales_jax_integer_values(parameter_scales_jax_problems):
    """Integer-valued JAX problem parameters are accepted, including negative
    exponents on log10 scale."""
    import jax.numpy as jnp
    import numpy as np

    jp_lin, jp = parameter_scales_jax_problems
    np.testing.assert_allclose(
        _pscale_jax_llh(jp.update_parameters(jnp.array([-1, 0]))),
        _pscale_jax_llh(jp_lin.update_parameters(jnp.array([0.1, 1.0]))),
        rtol=1e-12,
    )


def test_parameter_scales_jax_gradients(parameter_scales_jax_problems):
    """JAX log-likelihoods on non-linear parameter scales equal those on
    linear scale, and their gradients are related by the chain rule."""
    import equinox as eqx
    import jax
    import jax.numpy as jnp
    import numpy as np

    jp_lin, jp = parameter_scales_jax_problems
    x = _PSCALE_TEST_X
    p_lin = jnp.array([x["k1"], x["s"]])
    p_scaled = jnp.array([np.log10(x["k1"]), np.log(x["s"])])

    llh_lin, grad_lin = eqx.filter_value_and_grad(_pscale_jax_llh)(
        jp_lin.update_parameters(p_lin)
    )
    llh, grad = eqx.filter_value_and_grad(_pscale_jax_llh)(
        jp.update_parameters(p_scaled)
    )
    np.testing.assert_allclose(llh, llh_lin, rtol=1e-12)
    # d x_lin / d x_scaled
    dlin_dscaled = np.array([x["k1"] * np.log(10), x["s"]])
    np.testing.assert_allclose(
        grad.parameters, grad_lin.parameters * dlin_dscaled, rtol=1e-8
    )
    # `jax.grad` w.r.t. the parameter array gives the same gradient
    np.testing.assert_allclose(
        jax.grad(lambda p: _pscale_jax_llh(jp.update_parameters(p)))(p_scaled),
        grad.parameters,
        rtol=1e-12,
    )


def test_parameter_scales_jax_matches_sundials(
    parameter_scales_jax_problems, parameter_scales_simulators
):
    """JAX log-likelihoods and gradients on non-linear parameter scales
    match those of the SUNDIALS simulator on the same scales."""
    import equinox as eqx
    import jax.numpy as jnp
    import numpy as np

    _, jp = parameter_scales_jax_problems
    _, ps = parameter_scales_simulators
    # only the estimated parameters, the others take their nominal values
    x_scaled = ps.exp_man.scale_parameters(
        {par_id: _PSCALE_TEST_X[par_id] for par_id in jp.parameter_ids}
    )
    llh, grad = eqx.filter_value_and_grad(_pscale_jax_llh)(
        jp.update_parameters(
            jnp.array([x_scaled[par_id] for par_id in jp.parameter_ids])
        )
    )
    result = ps.simulate(x_scaled)

    np.testing.assert_allclose(llh, result.llh, rtol=1e-8)
    np.testing.assert_allclose(
        grad.parameters,
        [result.sllh[par_id] for par_id in jp.parameter_ids],
        rtol=1e-6,
    )


def _constant_species_problem() -> Problem:
    """A PEtab problem with a constant species (a conservation law)."""
    problem = Problem()
    problem.model = SbmlModel.from_antimony(
        "compartment c = 1; species A in c; const species B in c;"
        "A = 1; B = 2; k = 0.1; r: A -> ; k * A * B"
    )
    problem.add_parameter("k", nominal_value=0.1, estimate=True, lb=0.01, ub=1)
    problem.add_observable("obs_a", formula="A", noise_formula="1")
    problem.add_experiment("e1", 0, [])
    problem.add_measurement(
        "obs_a", experiment_id="e1", time=1.0, measurement=1.0
    )
    return problem


@pytest.mark.parametrize("compute_conservation_laws", [True, False])
def test_import_kwargs(compute_conservation_laws):
    """`import_kwargs` are passed to the model import function."""
    with TemporaryDirectoryWinSafe(prefix="petab_v2_import_kwargs_") as tmp:
        pi = PetabImporter(
            _constant_species_problem(),
            module_name="test_petab_v2_import_kwargs",
            output_dir=tmp,
            compile_=False,
            import_kwargs={
                "compute_conservation_laws": compute_conservation_laws
            },
        )
        pi._do_import_sbml()
        assert Path(tmp, "total_cl.cpp").exists() == compute_conservation_laws


def test_import_kwargs_invalid():
    """Invalid `import_kwargs` are rejected before the model import."""
    problem = _constant_species_problem()
    with pytest.raises(ValueError, match=r"\['fixed_parameters'\].*set by"):
        PetabImporter(problem, import_kwargs={"fixed_parameters": ["k"]})
    with pytest.raises(
        ValueError,
        match=r"Unknown.*compute_conservation_law'.*"
        r"Did you mean.*'compute_conservation_laws'",
    ):
        PetabImporter(
            problem, import_kwargs={"compute_conservation_law": False}
        )
    # not supported by `sbml2jax`
    with pytest.raises(ValueError, match=r"Unknown.*sbml2jax"):
        PetabImporter(
            problem,
            jax=True,
            import_kwargs={"generate_sensitivity_code": False},
        )


def test_import_kwargs_var_keyword(monkeypatch):
    """Arbitrary `import_kwargs` are passed to an import function with
    `**kwargs`, except for reserved ones."""

    def import_function(model_name, *args, **kwargs):
        pass

    monkeypatch.setattr(
        PetabImporter, "_import_function", lambda self: import_function
    )
    problem = _constant_species_problem()
    pi = PetabImporter(problem, import_kwargs={"foo": 1})
    assert pi._import_kwargs == {"foo": 1}
    with pytest.raises(ValueError, match=r"\['model_name'\].*set by"):
        PetabImporter(problem, import_kwargs={"model_name": "m"})


@pytest.fixture(scope="module")
def pysb_targets_model():
    """PySB model for checks of condition targets.

    Includes compartments with parameter- and expression-dependent sizes,
    a species that is not part of the reaction network (`Z`), and
    a monomer with a binding site (`L`).
    """
    pytest.importorskip("pysb")
    import pysb.bng

    model = pysb.Model("invalid_targets", _export=False)
    model.add_component(pysb.Parameter("V", 2.0, _export=False))
    model.add_component(pysb.Parameter("W", 2.0, _export=False))
    model.add_component(
        pysb.Expression("W_expr", 3 * model.parameters["W"], _export=False)
    )
    model.add_component(
        pysb.Compartment(
            "C", size=model.parameters["V"], dimension=3, _export=False
        )
    )
    model.add_component(
        pysb.Compartment(
            "C2", size=model.expressions["W_expr"], dimension=3, _export=False
        )
    )
    model.add_component(pysb.Monomer("A", _export=False))
    model.add_component(pysb.Monomer("Z", _export=False))
    model.add_component(pysb.Parameter("A0", 1.0, _export=False))
    model.add_component(pysb.Parameter("P", 1.0, _export=False))
    model.add_component(
        pysb.Expression("A0_expr", 2 * model.parameters["A0"], _export=False)
    )
    A = model.monomers["A"]
    for compartment, value in (
        ("C", model.expressions["A0_expr"]),
        ("C2", model.parameters["A0"]),
    ):
        model.add_initial(
            pysb.Initial(
                A() ** model.compartments[compartment], value, _export=False
            )
        )
        model.add_component(
            pysb.Rule(
                f"deg_{compartment}",
                A() ** model.compartments[compartment] >> None,
                model.parameters["A0"],
                _export=False,
            )
        )
    model.add_component(pysb.Observable("A_obs", A(), _export=False))
    L = pysb.Monomer("L", ["r"], _export=False)
    model.add_component(L)
    model.add_initial(
        pysb.Initial(
            L(r=None) ** model.compartments["C"],
            model.parameters["A0"],
            _export=False,
        )
    )
    model.add_component(
        pysb.Rule(
            "deg_L",
            L(r=None) ** model.compartments["C"] >> None,
            model.parameters["A0"],
            _export=False,
        )
    )
    pysb.bng.generate_equations(model)
    return model


def _create_pysb_targets_problem(model, *periods) -> Problem:
    """Create a PEtab problem for `pysb_targets_model` with a single
    experiment with the given periods."""
    from petab.v2.models.pysb_model import PySBModel

    problem = Problem()
    problem.model = PySBModel(model=model, model_id="invalid_targets")
    problem.add_observable("obs_a", "A_obs", noise_formula="1")
    problem.add_mapping("Z_amount", "Z() ** C")
    problem.add_mapping("A_any", "A()")
    problem.add_mapping("L_free", "L(r=None) ** C")
    problem.add_experiment("e1", *periods)
    problem.add_measurement(
        "obs_a", experiment_id="e1", time=10, measurement=0
    )
    return problem


@pytest.mark.parametrize(
    "periods",
    [[0, "c1"], [0, [], 5, "c1"]],
    ids=["first_period", "later_period"],
)
@pytest.mark.parametrize(
    "target_id, exception, message",
    [
        # algebraic entities
        ("A0_expr", ValueError, "Expressions cannot be targets"),
        ("A_obs", ValueError, "Observables cannot be targets"),
        # compartments and their sizes
        ("V", NotImplementedError, "compartment sizes"),
        ("C", NotImplementedError, "compartment sizes"),
        ("W", NotImplementedError, "compartment sizes"),
        # species that is not part of the reaction network
        ("Z_amount", ValueError, "not part of the generated reaction network"),
        # underspecified species (compartment missing)
        ("A_any", ValueError, "must be fully specified"),
        # neither a model entity nor a mapping table entry
        ("unknown", ValueError, "Expected a pysb.Parameter or a fully"),
    ],
)
def test_pysb_invalid_condition_targets(
    pysb_targets_model, target_id, exception, message, periods
):
    """Invalid or unsupported condition targets for PySB models."""

    problem = _create_pysb_targets_problem(pysb_targets_model, *periods)
    problem.add_condition("c1", **{target_id: 3})
    with pytest.raises(exception, match=message):
        ExperimentsToPySBConverter(problem).convert()


def test_pysb_reserved_name_in_later_period(pysb_targets_model):
    """Reserved names in later-period target values are not supported."""

    # `t` is only defined in the parameter table
    problem = _create_pysb_targets_problem(pysb_targets_model, 0, [], 5, "c1")
    problem.add_parameter("t", nominal_value=1, estimate=False)
    problem.add_condition("c1", L_free="2 * t")
    with pytest.raises(
        NotImplementedError, match="'t' can't be used in condition changes"
    ):
        ExperimentsToPySBConverter(problem).convert()


@pytest.mark.parametrize("symbol", ["A", "C", "deg_C"])
def test_pysb_invalid_symbols_in_target_values(pysb_targets_model, symbol):
    """Monomers, compartments, and rules in later-period target values."""

    problem = _create_pysb_targets_problem(pysb_targets_model, 0, [], 5, "c1")
    problem.add_condition("c1", L_free=f"2 * {symbol}")
    with pytest.raises(ValueError, match="can't be used in target values"):
        ExperimentsToPySBConverter(problem).convert()


def test_pysb_binding_site_species_target(pysb_targets_model):
    """Species with binding sites can be condition targets."""

    # libpetab<=0.10.0 fails to validate species with binding sites
    #  (libpetab#585), but conversion works
    problem = _create_pysb_targets_problem(
        pysb_targets_model, 0, "c1", 5, "c1"
    )
    problem.add_condition("c1", L_free=3)
    _, events, _ = ExperimentsToPySBConverter(problem).convert()
    (event,) = events
    ix_l = next(
        ix
        for ix, species in enumerate(pysb_targets_model.species)
        if species.monomer_patterns[0].monomer.name == "L"
    )
    assert event.assignment_targets == {symbol_with_assumptions(f"__s{ix_l}")}


def test_pysb_no_events_without_changes(pysb_targets_model):
    """No events are created for periods without changes."""

    problem = _create_pysb_targets_problem(
        pysb_targets_model, -np.inf, [], 0, []
    )
    _, events, _ = ExperimentsToPySBConverter(problem).convert()
    assert events == []


def test_pysb_observation_model(tmp_path, monkeypatch):
    """The PEtab observation model of PySB problems.

    Observable and noise formulas are passed to the PySB importer, without
    adding them to the PySB model. PEtab's `time` is the simulation time,
    an output parameter `t` is not. Noise formulas may refer to their own
    observable. Output parameters are added in a deterministic order.
    """
    pysb = pytest.importorskip("pysb")
    import amici.importers.pysb
    from amici.importers.utils import amici_time_symbol
    from petab.v2.models.pysb_model import PySBModel

    model = pysb.Model("pysb_observation_model_petab", _export=False)
    a = pysb.Monomer("A", _export=False)
    model.add_component(a)
    a0 = pysb.Parameter("a0", 1.0, _export=False)
    model.add_component(a0)
    model.add_initial(pysb.Initial(a(), a0, _export=False))
    model.add_component(pysb.Observable("a_obs", a(), _export=False))
    k = pysb.Parameter("k", 1.0, _export=False)
    model.add_component(k)
    model.add_component(pysb.Rule("deg", a() >> None, k, _export=False))

    problem = Problem()
    problem.models = [PySBModel(model=model, model_id=model.name)]
    problem.add_observable("obs_t", "time * a_obs + t", "sd * time + t")
    problem.add_observable("obs_self", "k * a_obs", "b_sd * obs_self + a_sd")
    for par_id in ("k", "t", "sd", "b_sd", "a_sd"):
        problem.add_parameter(par_id, estimate=True, lb=0, ub=10)
    for obs_id in ("obs_t", "obs_self"):
        problem.add_measurement(obs_id, time=1, measurement=1)

    ode_models = []
    orig = amici.importers.pysb.ode_model_from_pysb_importer

    def capture(*args, **kwargs):
        ode_models.append(orig(*args, **kwargs))
        return ode_models[-1]

    monkeypatch.setattr(
        amici.importers.pysb, "ode_model_from_pysb_importer", capture
    )
    importer = PetabImporter(
        problem,
        compile_=False,
        output_dir=tmp_path,
        module_name="pysb_om",
        # libpetab<=0.10.0 reports `time` as a missing parameter for PySB
        #  models (libpetab#588)
        validate=Version(petab.__version__) > Version("0.10.0"),
    )
    importer._do_import_pysb()
    (ode,) = ode_models

    pysb_model = importer.petab_problem.model.model
    # no expressions are added to the PySB model, and output parameters are
    #  added in a deterministic order
    assert not pysb_model.expressions
    assert pysb_model.parameters.keys()[:6] == [
        "a0",
        "k",
        "a_sd",
        "b_sd",
        "sd",
        "t",
    ]

    sym = symbol_with_assumptions
    # the output parameter `t` is renamed to avoid the clash with time
    t_par = next(
        p.get_sym() for p in ode.free_parameters() if p.get_name() == "t"
    )
    assert t_par != amici_time_symbol
    assert [str(w.get_sym()) for w in ode.expressions()] == ["a_obs"]
    y_t, y_self = (y.get_sym() for y in ode.observables())
    assert [y.get_val() for y in ode.observables()] == [
        amici_time_symbol * sym("a_obs") + t_par,
        sym("k") * sym("a_obs"),
    ]
    assert list(ode.eq("sigmay")) == [
        sym("sd") * amici_time_symbol + t_par,
        sym("b_sd") * y_self + sym("a_sd"),
    ]


def test_pysb_first_period_target_value_refers_to_target(pysb_targets_model):
    """First-period target values must not refer to other condition
    targets."""
    problem = _create_pysb_targets_problem(pysb_targets_model, 0, "c1")
    problem.add_condition("c1", A0="2 * P", P=2)
    with pytest.raises(ValueError, match="not condition targets.*'P'"):
        ExperimentsToPySBConverter(problem).convert()


def test_pysb_parameter_targets(tmp_path):
    """PEtab v2 condition changes of pysb.Parameters in the first and later
    periods."""
    import warnings

    import sympy as sp
    from amici.sim.sundials import SensitivityMethod
    from petab.v2.models.pysb_model import PySBModel

    pytest.importorskip("pysb")
    import pysb.bng

    # A -> B -> 0
    model = pysb.Model("pysb_parameter_targets", _export=False)
    model.add_component(pysb.Monomer("A", _export=False))
    model.add_component(pysb.Monomer("B", _export=False))
    model.add_component(pysb.Parameter("k", 0.1, _export=False))
    model.add_component(pysb.Parameter("kdeg", 0.0, _export=False))
    model.add_component(pysb.Parameter("A0", 1.0, _export=False))
    A, B = model.monomers["A"], model.monomers["B"]
    model.add_initial(pysb.Initial(A(), model.parameters["A0"], _export=False))
    model.add_component(
        pysb.Rule(
            "conversion", A() >> B(), model.parameters["k"], _export=False
        )
    )
    model.add_component(
        pysb.Rule(
            "degradation", B() >> None, model.parameters["kdeg"], _export=False
        )
    )
    model.add_component(pysb.Observable("A_obs", A(), _export=False))
    model.add_component(pysb.Observable("B_obs", B(), _export=False))

    problem = Problem()
    problem.model = PySBModel(model=model, model_id="pysb_parameter_targets")
    problem.add_observable("obs_a", "A_obs", noise_formula="1")
    problem.add_observable("obs_b", "B_obs", noise_formula="1")
    kk = 0.5
    problem.add_parameter("kk", nominal_value=kk, estimate=True, lb=0, ub=10)
    problem.add_condition("set_k", k="kk")
    problem.add_condition("set_kdeg", kdeg="kk / 10")
    problem.add_condition("set_A0_2", A0=2)
    problem.add_condition("set_A0_7", A0=7)
    problem.add_condition("set_A0_kk", A0="2 * kk")

    e = np.exp
    # B(20) and dB(20)/dkk for A -> B -> 0, kdeg = kk / 10, A(0) = 1
    kd = sp.Symbol("kd")
    b20 = 0.1 / (kd - 0.1) * (sp.exp(-0.1 * 20) - sp.exp(-kd * 20))
    b20_kdeg = float(b20.subs(kd, kk / 10))
    sb20_kdeg = float(b20.diff(kd).subs(kd, kk / 10) / 10)

    # experiment ID -> (periods, expected y(20), expected dy(20)/dkk,
    #  observable ID)
    experiments = {
        "no_change": ([(0, [])], e(-2), 0, "obs_a"),
        # later period: target value depends on an estimated parameter
        "parameter_10": (
            [(0, []), (10, ["set_k"])],
            e(-1) * e(-5),
            -10 * e(-1) * e(-5),
            "obs_a",
        ),
        # first period: parameter used in an initial, depending on an
        #  estimated parameter
        "initial_parameter_kk": (
            [(0, ["set_A0_kk"])],
            2 * kk * e(-2),
            2 * e(-2),
            "obs_a",
        ),
        # first period: parameter used in an initial; later period: changing
        #  that parameter does not affect the species
        "initial_parameter": (
            [(0, ["set_A0_2"]), (10, ["set_A0_7", "set_k"])],
            2 * e(-1) * e(-5),
            -10 * 2 * e(-1) * e(-5),
            "obs_a",
        ),
        # first period only: the parameter becomes a model expression
        "expression_parameter": (
            [(0, ["set_kdeg"])],
            b20_kdeg,
            sb20_kdeg,
            "obs_b",
        ),
    }
    for exp_id, (periods, _, _, obs_id) in experiments.items():
        args = []
        for time, condition_ids in periods:
            args.extend([time, condition_ids])
        problem.add_experiment(exp_id, *args)
        problem.add_measurement(
            obs_id, experiment_id=exp_id, time=20, measurement=0
        )

    # parameters changed after the first period become state variables,
    #  the others expressions
    pysb.bng.generate_equations(model)
    _, events, parameter_targets = ExperimentsToPySBConverter(
        problem
    ).convert()
    assert set(parameter_targets) == {"k", "kdeg", "A0"}
    assert {
        str(target) for event in events for target in event.assignment_targets
    } == {"k", "A0"}

    ps = PetabImporter(
        problem, output_dir=tmp_path / "model"
    ).create_simulator()
    ps.solver.set_sensitivity_order(SensitivityOrder.first)
    ps.solver.set_tolerances(rtol=1e-12, atol=1e-14)
    observable_ids = list(ps.model.get_observable_ids())
    free_parameter_ids = list(ps.model.get_free_parameter_ids())
    for sensi_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        ps.solver.set_sensitivity_method(sensi_method)
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", "Adjoint sensitivity analysis for models with"
            )
            result = ps.simulate({"kk": kk})
        assert len(result.rdatas) == len(experiments)
        for rdata in result.rdatas:
            _, expected_y, expected_sy, obs_id = experiments[rdata.id]
            msg = f"{sensi_method!r}: {rdata.id}"
            assert rdata.status == 0, msg
            iy = observable_ids.index(obs_id)
            np.testing.assert_allclose(
                rdata.y[0, iy], expected_y, rtol=1e-8, err_msg=msg
            )
            # llh = -0.5 * y^2 + const, as measurements are 0 and sigma is 1
            ip = [free_parameter_ids[i] for i in rdata.plist].index("kk")
            np.testing.assert_allclose(
                rdata.sllh[ip],
                -expected_y * expected_sy,
                rtol=1e-6,
                atol=1e-12,
                err_msg=msg,
            )


def test_pysb_parameter_targets_conservation_laws():
    """Conservation laws are kept for first-period-only parameter
    targets."""
    from amici.importers.pysb import ode_model_from_pysb_importer
    from petab.v2.models.pysb_model import PySBModel

    pytest.importorskip("pysb")
    import pysb.bng

    # A + B <-> AB
    model = pysb.Model("pysb_cl_targets", _export=False)
    model.add_component(pysb.Monomer("A", ["b"], _export=False))
    model.add_component(pysb.Monomer("B", ["a"], _export=False))
    model.add_component(pysb.Parameter("A0", 1.0, _export=False))
    model.add_component(pysb.Parameter("k", 1.0, _export=False))
    A, B = model.monomers["A"], model.monomers["B"]
    for monomer, site in ((A, "b"), (B, "a")):
        model.add_initial(
            pysb.Initial(
                monomer(**{site: None}), model.parameters["A0"], _export=False
            )
        )
    model.add_component(
        pysb.Rule(
            "binding",
            A(b=None) + B(a=None) | A(b=1) % B(a=1),
            model.parameters["k"],
            model.parameters["k"],
            _export=False,
        )
    )
    model.add_component(pysb.Observable("A_obs", A(), _export=False))
    pysb.bng.generate_equations(model)

    problem = Problem()
    problem.model = PySBModel(model=model, model_id="pysb_cl_targets")
    problem.add_observable("obs_a", "A_obs", noise_formula="1")
    problem.add_parameter("kk", nominal_value=2, estimate=True, lb=0, ub=10)
    problem.add_condition("c1", A0="kk")
    problem.add_experiment("e1", 0, "c1")
    problem.add_experiment("e2", 0, [])
    for exp_id in ("e1", "e2"):
        problem.add_measurement(
            "obs_a", experiment_id=exp_id, time=10, measurement=0
        )

    new_problem, events, parameter_targets = ExperimentsToPySBConverter(
        problem
    ).convert()
    assert events == []
    assert set(parameter_targets) == {"A0"}
    ode = ode_model_from_pysb_importer(
        new_problem.model.model,
        _parameter_targets=parameter_targets,
        _events=events,
    )
    assert ode.num_cons_law() == 2
    assert "A0" in {str(expr.get_sym()) for expr in ode.expressions()}
