"""PYSB model tests"""
# flake8: noqa: F821

import importlib
import logging
import os

import pytest

pysb = pytest.importorskip("pysb")

from collections.abc import Callable
from pathlib import Path

import amici
import numpy as np
import pysb.examples  # noqa: F811
import pytest
import sympy as sp
from amici import import_model_module
from amici._symbolic.de_model import DEModel
from amici._symbolic.de_model_components import Event
from amici.importers.pysb import pysb2amici
from amici.importers.utils import (
    MeasurementChannel,
    amici_time_symbol,
    symbol_with_assumptions,
)
from amici.sim.sundials import (
    ExpData,
    ParameterScaling,
    SensitivityOrder,
    SteadyStateSensitivityMode,
    parameter_scaling_from_int_vector,
    run_simulation,
)
from amici.sim.sundials.gradient_check import check_derivatives
from amici.testing import TemporaryDirectoryWinSafe, skip_on_valgrind
from numpy.testing import assert_allclose
from pysb.simulator import ScipyOdeSimulator


@skip_on_valgrind
def test_compare_to_sbml_import(
    pysb_example_presimulation_module, sbml_example_presimulation_module
):
    # -------------- PYSB -----------------

    model_pysb = pysb_example_presimulation_module.get_model()

    edata = get_data(model_pysb)

    rdata_pysb = get_results(model_pysb, edata)

    # -------------- SBML -----------------

    model_sbml = sbml_example_presimulation_module.get_model()

    rdata_sbml = get_results(model_sbml, edata)

    # check if preequilibration fixed parameters are correctly applied:
    for rdata, model, importer in zip(
        [rdata_sbml, rdata_pysb], [model_sbml, model_pysb], ["sbml", "pysb"]
    ):
        # check equilibrium fixed parameters
        assert_allclose(
            [sum(rdata["x_ss"][[1, 3]]), sum(rdata["x_ss"][[2, 4]])],
            edata.fixed_parameters_pre_equilibration,
            atol=1e-6,
            rtol=1e-6,
            err_msg=f"{importer} preequilibration",
        )

        # check equilibrium initial parameters
        assert_allclose(
            sum(rdata["x_ss"][[0, 3, 4, 5]]),
            model.get_free_parameter_by_name("PROT_0"),
            atol=1e-6,
            rtol=1e-6,
            err_msg=f"{importer} preequilibration",
        )

        # check reinitialization with fixed parameter after
        # presimulation
        assert_allclose(
            [rdata["x0"][1], rdata["x0"][2]],
            edata.fixed_parameters,
            atol=1e-6,
            rtol=1e-6,
            err_msg=f"{importer} presimulation",
        )

    skip_attrs = [
        "ptr",
        "preeq_t",
        "numsteps",
        "preeq_numsteps",
        "num_rhs_evals",
        "num_err_test_fails",
        "order",
        "J",
        "xdot",
        "preeq_wrms",
        "preeq_cpu_time",
        "cpu_time",
        "cpu_time_b",
        "cpu_time_total",
        "w",
    ]

    for field in rdata_pysb:
        if field in skip_attrs:
            continue

        if rdata_pysb[field] is None:
            assert rdata_sbml[field] is None, field
        elif rdata_sbml[field] is None:
            assert rdata_pysb[field] is None, field
        elif np.isnan(rdata_sbml[field]).all():
            assert np.isnan(rdata_pysb[field]).all(), field
        elif np.isnan(rdata_pysb[field]).all():
            assert np.isnan(rdata_sbml[field]).all(), field
        else:
            assert_allclose(
                rdata_sbml[field],
                rdata_pysb[field],
                atol=1e-6,
                rtol=1e-6,
                err_msg=field,
            )


pysb_models = [
    "tyson_oscillator",
    "robertson",
    "expression_observables",
    "bax_pore_sequential",
    "bax_pore",
    "bngwiki_egfr_simple",
    "bngwiki_enzymatic_cycle_mm",
    "bngwiki_simple",
    "earm_1_0",
    "earm_1_3",
    "move_connected",
    "michment",
    "kinase_cascade",
    "hello_pysb",
    "fricker_2010_apoptosis",
    "explicit",
    "fixed_initial",
    "localfunc",
]
custom_models = [
    "bngwiki_egfr_simple_deletemolecules",
]


@skip_on_valgrind
@pytest.mark.parametrize("example", pysb_models + custom_models)
def test_compare_to_pysb_simulation(example):
    atol = 1e-12
    rtol = 1e-10

    with amici.add_path(os.path.dirname(pysb.examples.__file__)):
        with amici.add_path(
            Path(__file__).parents[1] / "tests" / "pysb_test_models"
        ):
            # load example
            module = importlib.import_module(example)
            pysb_model = module.model
            pysb_model.name = pysb_model.name.replace("pysb.examples.", "")
            # avoid naming clash for custom pysb models
            pysb_model.name += "_amici"

            # pysb part
            tspan = np.linspace(0, 100, 101)
            sim = ScipyOdeSimulator(
                pysb_model,
                tspan=tspan,
                integrator_options={"rtol": rtol, "atol": atol},
                compiler="python",
            )
            pysb_simres = sim.run()

            # amici part
            with TemporaryDirectoryWinSafe(prefix=pysb_model.name) as outdir:
                if pysb_model.name in ["move_connected_amici"]:
                    with pytest.raises(Exception):
                        pysb2amici(
                            pysb_model,
                            outdir,
                            verbose=logging.INFO,
                            compute_conservation_laws=True,
                        )
                    compute_conservation_laws = False
                else:
                    compute_conservation_laws = True

                pysb2amici(
                    pysb_model,
                    outdir,
                    verbose=logging.INFO,
                    compute_conservation_laws=compute_conservation_laws,
                    observation_model=list(
                        map(
                            MeasurementChannel,
                            pysb_model.observables.keys(),
                        )
                    ),
                )

                amici_model_module = import_model_module(
                    pysb_model.name, outdir
                )
                model_pysb = amici_model_module.get_model()
                model_pysb.set_timepoints(tspan)

                solver = model_pysb.create_solver()
                solver.set_max_steps(int(1e6))
                solver.set_tolerances(atol=atol, rtol=rtol)
                rdata = run_simulation(model_pysb, solver)

                # check agreement of species simulations
                assert_allclose(rdata["x"], pysb_simres.species, 1e-4, 1e-4)

                if example not in [
                    "fricker_2010_apoptosis",
                    "fixed_initial",
                    "bngwiki_egfr_simple_deletemolecules",
                ]:
                    if example in [
                        "tyson_oscillator",
                        "bax_pore_sequential",
                        "bax_pore",
                        "kinase_cascade",
                        "bngwiki_egfr_simple",
                        "bngwiki_enzymatic_cycle_mm",
                        "bngwiki_simple",
                    ]:
                        solver.set_tolerances(atol=1e-14, rtol=1e-14)
                        epsilon = 1e-4
                    else:
                        solver.set_tolerances(atol=1e-10, rtol=1e-10)
                        epsilon = 1e-3
                    model_pysb.set_parameter_scale(
                        parameter_scaling_from_int_vector(
                            [
                                ParameterScaling.log10
                                if p > 0
                                else ParameterScaling.none
                                for p in model_pysb.get_free_parameters()
                            ]
                        )
                    )
                    check_derivatives(
                        model_pysb,
                        solver=solver,
                        epsilon=epsilon,
                        rtol=1e-2,
                        atol=1e-2,
                        skip_zero_pars=True,
                    )


def get_data(model):
    solver = model.create_solver()
    model.set_timepoints(np.linspace(0, 60, 61))
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrateIfNewtonFails
    )

    rdata = run_simulation(model, solver)
    # fixed seed for reproducible tests
    edata = ExpData(rdata, 0.1, 0.0, 1)
    edata.t_presim = 2
    edata.fixed_parameters = [10, 2]
    edata.fixed_parameters_presimulation = [3, 2]
    edata.fixed_parameters_pre_equilibration = [3, 0]
    edata.reinitialize_fixed_parameter_initial_states = True
    return edata


def get_results(model, edata):
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    edata.reinitialize_fixed_parameter_initial_states = True
    model.set_timepoints(np.linspace(0, 60, 61))
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrateIfNewtonFails
    )
    return run_simulation(model, solver, edata)


@skip_on_valgrind
def test_names_and_ids(pysb_example_presimulation_module):
    model_pysb = pysb_example_presimulation_module.get_model()
    expected = {
        "expression_ids": (
            "__s2",
            "__s1",
            "__s5",
            "pPROT",
            "tPROT",
            "initProt",
            "initDrug",
            "initKin",
            "pPROT_obs",
        ),
        "fixed_parameter_ids": ("DRUG_0", "KIN_0"),
        "fixed_parameter_names": ("DRUG_0", "KIN_0"),
        "observable_ids": ("pPROT_obs",),
        "observable_names": ("pPROT_obs",),
        "free_parameter_ids": (
            "PROT_0",
            "kon_prot_drug",
            "koff_prot_drug",
            "kon_prot_kin",
            "kphospho_prot_kin",
            "kdephospho_prot",
        ),
        "state_ids": ("__s0", "__s1", "__s2", "__s3", "__s4", "__s5"),
        "state_names": (
            "PROT(kin=None, drug=None, phospho='u')",
            "DRUG(bound=None)",
            "KIN(bound=None)",
            "DRUG(bound=1) % PROT(kin=None, drug=1, phospho='u')",
            "KIN(bound=1) % PROT(kin=1, drug=None, phospho='u')",
            "PROT(kin=None, drug=None, phospho='p')",
        ),
    }
    # Names and IDs are the same here
    expected["expression_names"] = expected["expression_ids"]
    expected["free_parameter_names"] = expected["free_parameter_ids"]

    for field_name, cur_expected in expected.items():
        actual = getattr(model_pysb, f"get_{field_name}")()
        assert actual == cur_expected


@skip_on_valgrind
def test_heaviside_and_special_symbols():
    model = pysb.Model("piecewise_test")
    a = pysb.Monomer("A")
    pysb.Initial(a(), pysb.Parameter("a0"))
    pysb.Rule(
        "deg",
        a() >> None,
        pysb.Expression(
            "rate",
            sp.Piecewise((1, pysb.Observable("a", a()) < 1), (0.0, True)),
        ),
    )

    with TemporaryDirectoryWinSafe(prefix=model.name) as outdir:
        amici_model = pysb2amici(
            model,
            outdir,
            verbose=True,
            observation_model=[MeasurementChannel("a")],
        )

        assert amici_model.ne


@skip_on_valgrind
def test_energy():
    model_pysb = pysb.Model("energy")
    pysb.Monomer("A", ["a", "b"])
    pysb.Monomer("B", ["a"])
    pysb.Parameter("RT", 2)
    pysb.Parameter("A_0", 10)
    pysb.Parameter("AB_0", 10)
    pysb.Parameter("phi", 0.5)
    pysb.Expression("E_AAB_RT", -5 / RT)
    pysb.Expression("E0_AA_RT", -1 / RT)
    pysb.Rule(
        "A_dimerize",
        A(a=None) + A(a=None) | A(a=1) % A(a=1),
        phi,
        E0_AA_RT,
        energy=True,
    )
    pysb.EnergyPattern("epAAB", A(a=1) % A(a=1, b=2) % B(a=2), E_AAB_RT)
    pysb.Initial(A(a=None, b=None), A_0)
    pysb.Initial(A(a=None, b=1) % B(a=1), AB_0)

    with TemporaryDirectoryWinSafe(prefix=model_pysb.name) as outdir:
        pysb2amici(model_pysb, output_dir=outdir)

        model_module = import_model_module(
            module_name=model_pysb.name, module_path=outdir
        )
        amici_model = model_module.get_model()
        amici_model.set_timepoints(np.logspace(-4, 5, 10))
        solver = amici_model.create_solver()
        solver.set_tolerances(rtol=1e-14, atol=1e-14)

        check_derivatives(
            amici_model, solver=solver, epsilon=1e-4, rtol=1e-2, atol=1e-2
        )


@skip_on_valgrind
def test_pysb_event(tempdir):
    """Test adding events to PySB models."""
    model = pysb.Model("pysb_event_test")
    a = pysb.Monomer("A")
    pysb.Initial(a(), pysb.Parameter("a0"))
    pysb.Rule("deg", a() >> None, pysb.Parameter("k", 1.0))
    pysb.Observable("obs_a", a())

    events = [
        Event(
            symbol=symbol_with_assumptions("event1"),
            name="Event1",
            value=amici_time_symbol - 5,
            assignments={
                symbol_with_assumptions("__s0"): symbol_with_assumptions(
                    "__s0"
                )
                + 1000
            },
            use_values_from_trigger_time=False,
        )
    ]

    outdir = tempdir
    pysb2amici(
        model,
        outdir,
        verbose=True,
        observation_model=[MeasurementChannel("obs_a")],
        compute_conservation_laws=False,
        _events=events,
    )

    model_module = import_model_module(
        module_name=model.name, module_path=outdir
    )
    amici_model = model_module.get_model()
    assert amici_model.ne
    amici_model.set_timepoints([0, 4, 5])

    np.testing.assert_allclose(
        amici_model.simulate().x, np.array([[0.0], [0.0], [1000.0]])
    )


@skip_on_valgrind
def test_pysb_reserved_names(tempdir):
    """Model quantities literally named one of AMICI's reserved
    array-parameter names (x, p, k, h, w, y) are renamed internally and
    have their original ids restored everywhere they're reported --
    mirrors SBML import's handling of the same collision class, see
    test_reserved_symbols.py."""
    model = pysb.Model("pysb_reserved_names_test")
    a = pysb.Monomer("A")
    pysb.Initial(a(), pysb.Parameter("a0", 1.0))
    pysb.Rule("deg", a() >> None, pysb.Parameter("p", 0.5))
    # reference "p" here too, so its renamed symbol survives substitution
    # into another expression
    pysb.Expression("h", 2 * model.parameters["p"])
    pysb.Observable("y", a())

    outdir = tempdir
    pysb2amici(
        model,
        outdir,
        observation_model=[MeasurementChannel("y")],
        compute_conservation_laws=False,
    )

    model_module = import_model_module(
        module_name=model.name, module_path=outdir
    )
    amici_model = model_module.get_model()

    assert amici_model.get_observable_ids() == ("y",)
    assert "p" in amici_model.get_free_parameter_ids()
    assert "h" in amici_model.get_expression_ids()

    amici_model.set_timepoints([0, 1, 2])
    solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, solver)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS
    assert np.all(np.isfinite(rdata.x))


@skip_on_valgrind
def test_pysb_time(tempdir):
    """`pysb.time` is mapped to the simulation time."""
    model = pysb.Model("pysb_time_test")
    a = pysb.Monomer("A")
    k = pysb.Parameter("k", 0.5)
    a0 = pysb.Parameter("a0", 10.0)
    # collides with AMICI's time symbol and is renamed internally
    t_par = pysb.Parameter("t", 3.0)
    pysb.Initial(a(), a0)
    pysb.Observable("a_obs", a())
    k_t = pysb.Expression("k_t", k * pysb.time)
    pysb.Expression("obs_t", pysb.time + t_par)
    pysb.Rule("deg", a() >> None, k_t)

    outdir = tempdir
    pysb2amici(
        model,
        outdir,
        observation_model=[
            MeasurementChannel("obs_t"),
            MeasurementChannel("a_obs"),
        ],
        compute_conservation_laws=False,
    )

    model_module = import_model_module(
        module_name=model.name, module_path=outdir
    )
    amici_model = model_module.get_model()
    t = np.linspace(0, 3, 7)
    amici_model.set_timepoints(t)
    solver = amici_model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(amici_model, solver)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS

    obs_ids = amici_model.get_observable_ids()
    iy_t = obs_ids.index("obs_t")
    iy_a = obs_ids.index("a_obs")
    # dA/dt = -k * t * A
    a_expected = a0.value * np.exp(-k.value * t**2 / 2)
    assert_allclose(rdata.y[:, iy_t], t + t_par.value, rtol=1e-12)
    assert_allclose(rdata.y[:, iy_a], a_expected, rtol=1e-8)

    par_ids = amici_model.get_free_parameter_ids()
    ik = par_ids.index("k")
    it = par_ids.index("t")
    # d a_obs / d k = -t^2 / 2 * A
    sy_a_k = rdata.sy[:, ik, iy_a]
    assert np.any(sy_a_k != 0)
    assert_allclose(sy_a_k, -(t**2) / 2 * a_expected, rtol=1e-6, atol=1e-10)
    assert_allclose(rdata.sy[:, it, iy_t], 1.0)


def test_pysb_component_named_time():
    """Observables named `time` are rejected, as in SBML import."""
    from amici.importers.pysb import ode_model_from_pysb_importer

    model = pysb.Model("pysb_time_name_test", _export=False)
    a = pysb.Monomer("A", _export=False)
    model.add_component(a)
    k = pysb.Parameter("k", 1.0, _export=False)
    model.add_component(k)
    model.add_initial(pysb.Initial(a(), k, _export=False))
    model.add_component(pysb.Rule("deg", a() >> None, k, _export=False))
    # BioNetGen already rejects parameters and expressions named `time`,
    # but not observables
    model.add_component(pysb.Observable("time", a(), _export=False))

    with pytest.raises(ValueError, match="must not be named `time`"):
        ode_model_from_pysb_importer(model, compute_conservation_laws=False)


@skip_on_valgrind
def test_pysb_derived_name_collisions(tempdir):
    """Model quantities literally named after AMICI-internally-derived
    symbols (a conservation-law total `tcl_s{n}`, or an observable's
    measurement/sigma symbols `m{obs}`/`sigma_{obs}`) must not collide
    with them -- the derived symbol is disambiguated instead, with the
    user's own parameter keeping its original id. See
    https://github.com/AMICI-dev/AMICI/issues/3240 and the analogous SBML
    coverage in test_derived_symbol_collisions.py."""
    model = pysb.Model("pysb_derived_name_collision_test")
    a = pysb.Monomer("A", ["b"])
    b = pysb.Monomer("B", ["a"])
    pysb.Parameter("A_0", 10)
    pysb.Parameter("B_0", 5)
    pysb.Parameter("kf", 1.0)
    pysb.Parameter("kr", 0.5)
    # decoys: whichever species index ends up being the conservation-law
    # target, one of these collides with its `tcl_s{n}` total-abundance
    # symbol
    for i in range(4):
        pysb.Parameter(f"tcl_s{i}", 42.0)
    # decoys colliding with the observable's derived measurement/sigma
    # symbols (`m{obs}` / `sigma_{obs}`)
    pysb.Parameter("mobs_f", 1.0)
    pysb.Parameter("sigma_obs_f", 1.0)

    pysb.Initial(a(b=None), model.parameters["A_0"])
    pysb.Initial(b(a=None), model.parameters["B_0"])
    pysb.Rule(
        "bind",
        a(b=None) + b(a=None) | a(b=1) % b(a=1),
        model.parameters["kf"],
        model.parameters["kr"],
    )
    pysb.Observable("obs_a", a())

    outdir = tempdir
    pysb2amici(
        model,
        outdir,
        observation_model=[MeasurementChannel("obs_f", formula="obs_a")],
        compute_conservation_laws=True,
    )

    model_module = import_model_module(
        module_name=model.name, module_path=outdir
    )
    amici_model = model_module.get_model()

    # the decoy parameters kept their own original ids
    free_ids = amici_model.get_free_parameter_ids()
    assert all(f"tcl_s{i}" in free_ids for i in range(4))
    assert "mobs_f" in free_ids
    assert "sigma_obs_f" in free_ids
    assert amici_model.get_observable_ids() == ("obs_f",)

    amici_model.set_timepoints([0, 1, 2, 5])
    solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, solver)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS
    assert np.all(np.isfinite(rdata.x))


def test_pysb_named_sigma():
    """Observables with a sigma given as the name of a `pysb.Expression`,
    mixed with observables using the default sigma.

    Sigmas must be ordered like the observables, and the sigma expression
    must remain a regular expression, since it may be used elsewhere in the
    model. See https://github.com/AMICI-dev/AMICI/issues/3538.
    """
    from amici.importers.pysb import ode_model_from_pysb_importer

    model = pysb.Model("pysb_named_sigma_test")
    a = pysb.Monomer("A")
    b = pysb.Monomer("B")
    pysb.Initial(a(), pysb.Parameter("A_0", 1.0))
    pysb.Initial(b(), pysb.Parameter("B_0", 1.0))
    p_sd = pysb.Parameter("p_sd", 0.1)
    obs_a = pysb.Observable("obs_a", a())
    pysb.Observable("obs_b", b())
    sd_a = pysb.Expression("sd_a", 2 * p_sd * obs_a)
    pysb.Rule("deg_a", a() >> None, pysb.Parameter("k", 1.0))
    # the sigma expression is also used in the dynamics
    pysb.Rule("deg_b", b() >> None, sd_a)

    ode = ode_model_from_pysb_importer(
        model,
        observation_model=[
            MeasurementChannel("obs_a", sigma="sd_a"),
            MeasurementChannel("obs_b", noise_distribution="log-laplace"),
        ],
    )

    assert _observable_ids(ode) == ["obs_a", "obs_b"]
    assert "sd_a" in {str(w.get_sym()) for w in ode.expressions()}
    assert ode.get_noise_distributions() == ["normal", "log-laplace"]
    y_a = ode.observables()[0].get_sym()
    assert [s.get_val() for s in ode.sigma_ys()] == [
        2 * symbol_with_assumptions("p_sd") * y_a,
        sp.Float(1.0),
    ]
    assert list(ode.eq("sigmay")) == [
        2 * symbol_with_assumptions("p_sd") * y_a,
        sp.Float(1.0),
    ]


def test_pysb_events_conservation_laws():
    """For PySB models with events, only constant species that aren't
    changed by events are eliminated via conservation laws, and event
    assignments to non-states are rejected during import."""
    from amici.importers.pysb import ode_model_from_pysb_importer

    model = pysb.Model("pysb_event_cl_test", _export=False)
    model.add_component(pysb.Monomer("A", ["b"], _export=False))
    model.add_component(pysb.Monomer("B", ["a"], _export=False))
    model.add_component(pysb.Monomer("C", _export=False))
    model.add_component(pysb.Parameter("a0", 1.0, _export=False))
    model.add_component(pysb.Parameter("c0", 1.0, _export=False))
    model.add_component(pysb.Parameter("k", 1.0, _export=False))
    model.add_initial(
        pysb.Initial(
            model.monomers["A"](b=None), model.parameters["a0"], _export=False
        )
    )
    model.add_initial(
        pysb.Initial(
            model.monomers["B"](a=None), model.parameters["a0"], _export=False
        )
    )
    # constant species `__s2`
    model.add_initial(
        pysb.Initial(
            model.monomers["C"](), model.parameters["c0"], _export=False
        )
    )
    model.add_component(
        pysb.Rule(
            "binding",
            model.monomers["A"](b=None) + model.monomers["B"](a=None)
            >> model.monomers["A"](b=1) % model.monomers["B"](a=1),
            model.parameters["k"],
            _export=False,
        )
    )

    def event(target):
        return Event(
            symbol=symbol_with_assumptions("event1"),
            name="event1",
            value=amici_time_symbol - 5,
            assignments={target: 2},
            use_values_from_trigger_time=False,
        )

    # without events: total A, total B, and the constant species C
    ode = ode_model_from_pysb_importer(model)
    assert ode.num_cons_law() == 3

    # with events: only the constant species, unless changed by an event
    ode = ode_model_from_pysb_importer(
        model, _events=[event(symbol_with_assumptions("__s0"))]
    )
    assert [str(cl.get_x_rdata()) for cl in ode.conservation_laws()] == [
        "tcl_s2"
    ]
    ode = ode_model_from_pysb_importer(
        model, _events=[event(symbol_with_assumptions("__s2"))]
    )
    assert ode.num_cons_law() == 0

    with pytest.raises(ValueError, match=r"\['foo'\].*not \(solver\) state"):
        ode_model_from_pysb_importer(
            model, _events=[event(symbol_with_assumptions("foo"))]
        )


def _conservation_law_root_model(
    compute_conservation_laws=True, reversible=False
):
    """PySB model with a conservation law and nested expressions.

    The conserved total of `R` enters the root function and the observable
    via the expression `Rp`, which depends on the eliminated state.
    If `reversible`, the eliminated state is also a reactant.
    """
    from amici.importers.pysb import ode_model_from_pysb_importer

    model = pysb.Model("cl_root", _export=False)
    r = pysb.Monomer("R", ["s"], {"s": ["u", "p"]}, _export=False)
    c = pysb.Monomer("C", _export=False)
    r_0 = pysb.Parameter("R_0", 2.0, _export=False)
    k1 = pysb.Parameter("k1", 1.0, _export=False)
    rp = pysb.Observable("Rp", r(s="p"), _export=False)
    # root function depending on `w`
    rate = pysb.Expression(
        "rate", sp.Piecewise((1, rp > 1.5), (0, True)), _export=False
    )
    # observable depending on `Rp`
    rp2 = pysb.Expression("Rp2", 2 * rp, _export=False)
    for component in (r, c, r_0, k1, rp, rate, rp2):
        model.add_component(component)
    model.add_initial(pysb.Initial(r(s="u"), r_0, _export=False))
    rules = [
        pysb.Rule("conv", r(s="u") >> r(s="p"), k1, _export=False),
        pysb.Rule("prod", None >> c(), rate, _export=False),
    ]
    if reversible:
        rules.append(
            pysb.Rule("back", r(s="p") >> r(s="u"), k1, _export=False)
        )
    for rule in rules:
        model.add_component(rule)
    de_model = ode_model_from_pysb_importer(
        model,
        observation_model=[MeasurementChannel("Rp2")],
        compute_conservation_laws=compute_conservation_laws,
    )
    assert de_model.num_cons_law() == int(compute_conservation_laws)
    return de_model


def _assert_eqs_equal(actual, expected, name):
    """Compare a matrix or a list of per-event matrices."""
    if isinstance(actual, sp.MatrixBase):
        actual, expected = [actual], [expected]
    for a, b in zip(actual, expected, strict=True):
        assert (a - b).is_zero_matrix, name


@pytest.mark.parametrize(
    "first", ["stau", "stau_explicit", "drootdp", "dtaudp", "drootdtcl"]
)
def test_conservation_law_derivatives_independent_of_order(first):
    """Derivatives involving conservation laws don't depend on the order in
    which they are computed."""
    names = (
        "dwdp",
        "drootdp",
        "stau",
        "stau_explicit",
        "dtaudp",
        "drootdtcl",
    )
    ref = _conservation_law_root_model()
    expected = {name: ref.eq(name) for name in names}

    # The conserved total of `R` enters the root functions via `Rp`, so
    #  `drootdp` contains the total's sensitivities, each exactly once.
    stcl = {
        str(s): s
        for s in expected["drootdp"].free_symbols
        if str(s).startswith("stcl_")
    }
    assert set(stcl) == {"stcl_s1__R_0", "stcl_s1__k1"}
    stcl_r0, stcl_k1 = stcl["stcl_s1__R_0"], stcl["stcl_s1__k1"]
    assert expected["drootdp"] == sp.Matrix(
        [[-stcl_r0, -stcl_k1], [stcl_r0, stcl_k1]]
    )
    for stau_explicit in expected["stau_explicit"]:
        assert set(stcl.values()) <= stau_explicit.free_symbols

    de_model = _conservation_law_root_model()
    de_model.eq(first)
    for name in names:
        _assert_eqs_equal(de_model.eq(name), expected[name], name)


@pytest.mark.parametrize("seed", [None, 0, 1])
def test_derivatives_independent_of_order_permuted(seed):
    """Derivatives don't depend on the order in which they are computed.

    Compares the derivatives computed in the order below with
    those computed in reversed (``seed=None``) or shuffled order.
    """
    import random

    names = [
        "dwdw",
        "dwdp",
        "dwdx",
        "dwdtcl",
        # (`dxdotdw`, `dxdotdx_explicit`, and `dxdotdp_explicit` are
        #  precomputed by the PySB importer, so their order can't be varied)
        "dydw",
        "dydx",
        "dydp",
        "drootdw",
        "drootdtcl",
        "drootdx",
        "drootdp",
        "stau",
        "stau_explicit",
        "dtaudx",
        "dtaudp",
        "deltasx",
    ]
    ref = _conservation_law_root_model()
    expected = {name: ref.eq(name) for name in names}
    # `y = 2 * Rp`; the derivative w.r.t. the eliminated state (`w[0]`)
    #  enters only via `dwdw`
    assert expected["dydw"][0, 0] == 2

    order = names[::-1]
    if seed is not None:
        random.Random(seed).shuffle(order)
    de_model = _conservation_law_root_model()
    for name in order:
        de_model.eq(name)
    for name in names:
        _assert_eqs_equal(de_model.eq(name), expected[name], name)


@pytest.mark.parametrize("compute_conservation_laws", [True, False])
def test_precomputed_xdot_derivatives(compute_conservation_laws):
    """The derivatives of `xdot` precomputed by the PySB importer match
    those computed by `DEModel`."""
    from amici._symbolic.de_model import PRECOMPUTABLE

    de_model = _conservation_law_root_model(
        compute_conservation_laws, reversible=True
    )
    # set by the importer, not computed on access
    assert set(PRECOMPUTABLE) <= de_model._eqs.keys()
    precomputed = {name: de_model.eq(name) for name in PRECOMPUTABLE}
    for value in precomputed.values():
        assert not value.is_zero_matrix
    if compute_conservation_laws:
        # the eliminated state is a reactant and is part of `w`
        eliminated = next(
            state.get_sym()
            for state in de_model.differential_states()
            if state.has_conservation_law()
        )
        i_w = list(de_model.sym("w")).index(eliminated)
        assert not precomputed["dxdotdw"][:, i_w].is_zero_matrix

    for name in PRECOMPUTABLE:
        del de_model._eqs[name]
    for name, value in precomputed.items():
        assert sp.simplify(de_model.eq(name) - value).is_zero_matrix, name

    with pytest.raises(RuntimeError, match="already computed"):
        de_model._set_precomputed("dxdotdw", precomputed["dxdotdw"])


def test_dtaudp_root_depending_on_total():
    """`dtaudp` includes direct dependencies of the root functions on
    conservation law totals."""
    de_model = _conservation_law_root_model()
    # the conserved total enters the root functions only via `w`
    assert de_model.eq("drootdtcl").is_zero_matrix
    dtaudp_via_w = de_model.eq("dtaudp")
    assert any(not dtaudp.is_zero_matrix for dtaudp in dtaudp_via_w)

    drootdtcl = sp.ones(*de_model.eq("drootdtcl").shape)
    for name in ("drootdp", "stau_explicit", "dtaudp"):
        de_model._eqs.pop(name, None)
    de_model._eqs["drootdtcl"] = drootdtcl
    dtcldp = de_model.sym("dtcldp")
    assert not dtcldp.is_zero_matrix
    drootdt_total = de_model.eq("drootdt_total")
    for ie, dtaudp in enumerate(de_model.eq("dtaudp")):
        assert not drootdt_total[ie].is_zero
        assert sp.simplify(
            dtaudp
            - dtaudp_via_w[ie]
            - drootdtcl[ie, :] * dtcldp / drootdt_total[ie]
        ).is_zero_matrix


def test_total_derivatives():
    """Total derivatives match the derivatives of the fully substituted
    formulas."""
    de_model = _conservation_law_root_model()
    w, p, x = de_model.sym("w"), de_model.sym("p"), de_model.sym("x")
    # `tcl` as a function of `p` with derivative `dtcldp`
    tcl = de_model.sym("tcl")
    tcl_of_p = tcl + de_model.sym("dtcldp") * p

    def substitute(expr):
        for _ in range(len(w)):
            expr = expr.subs(dict(zip(w, de_model.eq("w"), strict=True)))
        return expr.subs(dict(zip(tcl, tcl_of_p, strict=True)))

    for eq in ("y", "root"):
        formula = de_model.eq(eq).applyfunc(substitute)
        for var, sym_var in (("x", x), ("p", p)):
            actual = de_model.eq(f"d{eq}d{var}")
            if eq == "y" and var == "x":
                # stored transposed
                actual = actual.T
            expected = formula.jacobian(sym_var)
            assert not expected.is_zero_matrix
            assert sp.simplify(
                actual.applyfunc(substitute) - expected
            ).is_zero_matrix, f"d{eq}d{var}"


def test_chain_variables():
    """The chain variables of the total derivatives, see
    `DEModel._derivative`."""
    de_model = _conservation_law_root_model()
    expected = {
        # total in `tcl`; the dependencies on `w` are added at runtime
        ("w", "p"): ["tcl"],
        # `dwdx` is computed separately (`dtcldx = 0`)
        ("w", "x"): ["tcl"],
        # partial w.r.t. chain variables
        ("w", "w"): [],
        ("w", "tcl"): [],
        ("root", "w"): [],
        ("root", "tcl"): [],
        ("y", "w"): [],
        # total
        ("y", "p"): ["w"],
        ("y", "x"): ["w"],
        ("root", "p"): ["w", "tcl"],
        ("root", "x"): ["w", "tcl"],
        # the dependencies via `w` are added at runtime
        ("xdot", "p"): [],
        ("xdot", "x"): [],
        # `w` is substituted in per-event equations, `tcl` is not
        #  (see `DEModel._event_derivative`)
        ("deltax", "p"): ["tcl"],
        ("z", "p"): ["tcl"],
        ("rz", "p"): ["tcl"],
    }
    actual = {
        (eq, var): de_model._chain_variables(eq, var) for eq, var in expected
    }
    assert actual == expected


def _observable_ids(ode: DEModel) -> list[str]:
    """Get the public IDs of the observables of a DEModel."""
    return [
        ode.reserved_symbol_original_ids.get(
            str(y.get_sym()), str(y.get_sym())
        )
        for y in ode.observables()
    ]


def _observation_model_test_model(with_t: bool = True) -> pysb.Model:
    model = pysb.Model("pysb_observation_model_test", _export=False)

    def add[C: pysb.Component](component: C) -> C:
        model.add_component(component)
        return component

    a = add(pysb.Monomer("A", _export=False))
    b = add(pysb.Monomer("B", _export=False))
    a_0 = add(pysb.Parameter("A_0", 1.0, _export=False))
    b_0 = add(pysb.Parameter("B_0", 2.0, _export=False))
    model.add_initial(pysb.Initial(a(), a_0, _export=False))
    model.add_initial(pysb.Initial(b(), b_0, _export=False))
    p_sd = add(pysb.Parameter("p_sd", 0.1, _export=False))
    k = add(pysb.Parameter("k", 1.0, _export=False))
    obs_a = add(pysb.Observable("obs_a", a(), _export=False))
    obs_b = add(pysb.Observable("obs_b", b(), _export=False))
    sd_a = add(pysb.Expression("sd_a", 2 * p_sd * obs_a, _export=False))
    add(pysb.Expression("ratio", obs_a / (obs_b + k), _export=False))
    # can't be solved uniquely for the states
    sq = add(pysb.Expression("sq", obs_a**2 + obs_b, _export=False))
    add(pysb.Expression("sd_sq", 0.2 * sq, _export=False))
    add(pysb.Rule("deg_a", a() >> None, k, _export=False))
    # the sigma expression is also used in the dynamics
    add(pysb.Rule("deg_b", b() >> None, sd_a, _export=False))
    if with_t:
        add(pysb.Parameter("t", 3.0, _export=False))
    return model


@pytest.mark.parametrize("pysb_model_has_obs_and_noise", [None, True])
def test_pysb_observation_model(
    pysb_model_has_obs_and_noise: bool | None,
) -> None:
    """Observables given by reference or by formula, in the given order.

    The deprecated `pysb_model_has_obs_and_noise` has no effect.
    """
    import contextlib

    from amici.importers.pysb import ode_model_from_pysb_importer

    with (
        pytest.warns(DeprecationWarning, match="pysb_model_has_obs_and_noise")
        if pysb_model_has_obs_and_noise is not None
        else contextlib.nullcontext()
    ):
        ode = ode_model_from_pysb_importer(
            _observation_model_test_model(),
            observation_model=[
                MeasurementChannel("ratio", sigma="0.5 * ratio + p_sd"),
                MeasurementChannel(
                    "obs_a", sigma="sd_a", noise_distribution="log-normal"
                ),
                MeasurementChannel(
                    "y_t", formula="t * time + obs_b", sigma="0.1 * y_t"
                ),
                MeasurementChannel(
                    "scaled",
                    name="B scaled",
                    formula="k * obs_b",
                    noise_distribution="laplace",
                ),
                # the sigma depends on the observable via a model expression
                MeasurementChannel("sq", sigma="sd_sq"),
                # formula given as the name of a model expression
                MeasurementChannel("y_sq", formula="sq", sigma="sd_sq"),
                # the ID must not clash with names in the likelihood formula
                MeasurementChannel("pi", formula="obs_b"),
            ],
            compute_conservation_laws=False,
            pysb_model_has_obs_and_noise=pysb_model_has_obs_and_noise,
        )
    sym = symbol_with_assumptions

    assert _observable_ids(ode) == [
        "ratio",
        "obs_a",
        "y_t",
        "scaled",
        "sq",
        "y_sq",
        "pi",
    ]
    assert [y.get_name() for y in ode.observables()] == [
        "ratio",
        "obs_a",
        "y_t",
        "B scaled",
        "sq",
        "y_sq",
        "pi",
    ]
    # referenced model entities keep their symbols and IDs
    assert {"obs_a", "obs_b", "sd_a", "ratio", "sq"} <= {
        str(w.get_sym()) for w in ode.expressions()
    }
    y_ratio, y_a, y_t, y_scaled, y_sq, y_sq2, y_pi = (
        y.get_sym() for y in ode.observables()
    )
    assert (
        len({y_ratio, y_a, y_sq, sym("ratio"), sym("obs_a"), sym("sq")}) == 6
    )
    assert (y_t, y_scaled) == (sym("y_t"), sym("scaled"))
    # model parameter `t` is renamed, `time` is the time symbol
    t_par = sym(
        next(
            new_id
            for new_id, old_id in ode.reserved_symbol_original_ids.items()
            if old_id == "t" and new_id in map(str, ode.sym("p"))
        )
    )
    assert [y.get_val() for y in ode.observables()] == [
        sym("ratio"),
        sym("obs_a"),
        t_par * amici_time_symbol + sym("obs_b"),
        sym("k") * sym("obs_b"),
        sym("sq"),
        sym("sq"),
        sym("obs_b"),
    ]
    # sigmas depending on the referenced model entity are expressed in terms
    #  of the observable
    assert [s.get_val() for s in ode.sigma_ys()] == [
        0.5 * y_ratio + sym("p_sd"),
        2 * sym("p_sd") * y_a,
        0.1 * y_t,
        sp.Float(1.0),
        0.2 * y_sq,
        0.2 * y_sq2,
        sp.Float(1.0),
    ]
    assert list(ode.eq("sigmay")) == [
        0.5 * y_ratio + sym("p_sd"),
        2 * sym("p_sd") * y_a,
        0.1 * y_t,
        sp.Float(1.0),
        0.2 * y_sq,
        0.2 * y_sq2,
        sp.Float(1.0),
    ]
    llhs = ode.log_likelihood_ys()
    assert len(llhs) == 7
    assert llhs[-1].get_val().has(sp.pi)
    assert llhs[-1].get_val().has(y_pi)
    assert ode.get_noise_distributions() == [
        "normal",
        "log-normal",
        "normal",
        "laplace",
        "normal",
        "normal",
        "normal",
    ]


def test_pysb_custom_noise_distribution() -> None:
    """Names in custom noise distributions refer to the channel's
    observable, measurement, and sigma, PySB parameters, and other channels.

    Also checks a channel ID that is a Python keyword.
    """
    from amici.importers.pysb import ode_model_from_pysb_importer

    str_symbols: list[str] = []

    def nllh(str_symbol: str) -> str:
        str_symbols.append(str_symbol)
        return (
            f"t * obs_b * ({str_symbol} - m{str_symbol}) / sigma{str_symbol}"
        )

    def import_(
        noise_distribution: str | Callable[[str], str],
    ) -> DEModel:
        model = _observation_model_test_model()
        model.add_component(
            pysb.Expression(
                "lambda", 2 * model.observables["obs_b"], _export=False
            )
        )
        return ode_model_from_pysb_importer(
            model,
            observation_model=[
                MeasurementChannel(
                    "obs_a", noise_distribution=noise_distribution
                ),
                MeasurementChannel("obs_b"),
                MeasurementChannel("lambda"),
            ],
            compute_conservation_laws=False,
        )

    ode = import_(nllh)
    assert str_symbols == ["obs_a"]
    assert ode.get_noise_distributions() == ["custom", "normal", "normal"]
    y_a, y_b, y_lambda = (y.get_sym() for y in ode.observables())
    assert y_lambda != symbol_with_assumptions("lambda")
    assert ode.observables()[2].get_val() == symbol_with_assumptions("lambda")
    m_a = ode.observables()[0].get_measurement_symbol()
    sigma_a = ode.sigma_ys()[0].get_sym()
    t_par = next(
        p
        for p in ode.sym("p")
        if ode.reserved_symbol_original_ids.get(str(p)) == "t"
    )
    assert ode.log_likelihood_ys()[0].get_val() == (
        t_par * y_b * (y_a - m_a) / sigma_a
    )

    # model time, constants, and expressions aren't available
    for name in ("time", "pi", "sd_a"):
        with pytest.raises(ValueError, match=f"custom noise.*: {name}\\.$"):
            import_(lambda s, name=name: f"{name} * ({s} - m{s})")


def test_pysb_observation_model_time() -> None:
    """`pysb.time` and `time` in the observation model are the model time.

    Symbols named `t` are not.
    """
    from amici.importers.pysb import ode_model_from_pysb_importer

    model = _observation_model_test_model()
    obs_a = model.observables["obs_a"]
    k = model.parameters["k"]
    for component in (
        pysb.Expression(
            "obs_t", pysb.time + model.parameters["t"], _export=False
        ),
        pysb.Expression("sd_t", 0.1 * pysb.time * obs_a, _export=False),
    ):
        model.add_component(component)
    ode = ode_model_from_pysb_importer(
        model,
        observation_model=[
            MeasurementChannel("obs_t"),
            MeasurementChannel("obs_a", sigma="sd_t"),
            MeasurementChannel(
                "y_sym", formula=k * pysb.time * obs_a, sigma=pysb.time * k
            ),
            # sympy symbols are resolved by name: `t` is the parameter
            MeasurementChannel("y_t", formula=amici_time_symbol * k),
        ],
        compute_conservation_laws=False,
    )
    sym = symbol_with_assumptions
    t_par = next(
        p
        for p in ode.sym("p")
        if ode.reserved_symbol_original_ids.get(str(p)) == "t"
    )
    assert t_par != amici_time_symbol
    w = {w.get_sym(): w.get_val() for w in ode.expressions()}
    assert w[sym("obs_t")] == amici_time_symbol + t_par
    y_a = ode.observables()[1].get_sym()
    assert [y.get_val() for y in ode.observables()] == [
        sym("obs_t"),
        sym("obs_a"),
        sym("k") * amici_time_symbol * sym("obs_a"),
        t_par * sym("k"),
    ]
    assert list(ode.eq("sigmay")) == [
        sp.Float(1.0),
        0.1 * amici_time_symbol * y_a,
        sym("k") * amici_time_symbol,
        sp.Float(1.0),
    ]


def test_pysb_observation_model_errors() -> None:
    from amici.importers.pysb import ode_model_from_pysb_importer

    def import_(
        observation_model: list[MeasurementChannel], with_t: bool = True
    ) -> DEModel:
        return ode_model_from_pysb_importer(
            _observation_model_test_model(with_t),
            observation_model=observation_model,
            compute_conservation_laws=False,
        )

    with pytest.raises(ValueError, match="no PySB observable or expression"):
        import_([MeasurementChannel("k")])

    # IDs of channels with formula that denote model entities
    for channel_id in ("k", "obs_b", "ratio", "t", "time"):
        with pytest.raises(NotImplementedError, match="has a formula"):
            import_([MeasurementChannel(channel_id, formula="obs_a")])

    with pytest.raises(ValueError, match="Duplicate measurement channel"):
        import_([MeasurementChannel("obs_a"), MeasurementChannel("obs_a")])

    with pytest.raises(ValueError, match="Unknown symbols.*sd_typo"):
        import_([MeasurementChannel("obs_a", sigma="2 * sd_typo")])

    # internal observable symbols are not available
    with pytest.raises(ValueError, match="Unknown symbols.*: obs_a_2\\.$"):
        import_([MeasurementChannel("obs_a", sigma="obs_a_2 * k")])

    # `t` is not the model time
    with pytest.raises(ValueError, match="Unknown symbols.*: t\\.$"):
        import_([MeasurementChannel("y1", formula="t * obs_a")], False)

    # errors refer to the channel ID, not to the internal observable symbol
    with pytest.raises(NotImplementedError, match="sigma of obs_a depends"):
        import_([MeasurementChannel("obs_a", sigma="obs_b")]).eq("sigmay")

    with pytest.raises(NotImplementedError, match="Event-resolved"):
        import_([MeasurementChannel("obs_a", event_id="e1")])

    with pytest.raises(ValueError, match="Nested observables"):
        import_(
            [
                MeasurementChannel("y1", formula="obs_a"),
                MeasurementChannel("y2", formula="2 * y1"),
            ]
        )


def test_petab_v1_output_parameter_order():
    """PEtab v1 import adds output parameters to the PySB model in a
    deterministic order."""
    import pandas as pd
    import petab.v1 as petab
    from amici.importers.petab.v1._pysb_import import _add_observation_model

    model = pysb.Model("petab_v1_output_parameter_order")
    a = pysb.Monomer("A")
    pysb.Observable("a_obs", a())
    p_ids = [f"p{c}" for c in "jihgfedcba"]
    s_ids = [f"s{c}" for c in "jihgfedcba"]
    observable_df = pd.DataFrame(
        {
            petab.OBSERVABLE_ID: ["obs"],
            petab.OBSERVABLE_FORMULA: [" + ".join(p_ids) + " + a_obs"],
            petab.NOISE_FORMULA: [" + ".join(s_ids)],
        }
    ).set_index(petab.OBSERVABLE_ID)

    _add_observation_model(model, petab.Problem(observable_df=observable_df))

    assert model.parameters.keys() == sorted(p_ids) + sorted(s_ids)
