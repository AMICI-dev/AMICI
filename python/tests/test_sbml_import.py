"""Tests related to amici.importers.sbml"""

import itertools
import logging
import os
import re
import subprocess
import sys
from numbers import Number
from pathlib import Path

import amici
import libsbml
import numpy as np
import pytest
import sympy as sp
from amici import import_model_module
from amici.importers.antimony import antimony2amici, antimony2sbml
from amici.importers.sbml import (
    SBMLException,
    SbmlImporter,
    SymbolId,
    assignment_rules_to_observables,
    splines,
)
from amici.importers.utils import (
    MeasurementChannel as MC,
)
from amici.importers.utils import (
    symbol_with_assumptions,
)
from amici.sim.sundials import (
    AMICI_ERROR,
    AMICI_FIRST_RHSFUNC_ERR,
    AMICI_SUCCESS,
    Constraint,
    CpuTimer,
    ExpData,
    InternalSensitivityMethod,
    LogSeverity,
    ModelModule,
    NoiseDistribution,
    NonlinearSolverIteration,
    ObservableScaling,
    ParameterScaling,
    RDataReporting,
    ReturnDataView,
    SensitivityMethod,
    SensitivityOrder,
    SteadyStateComputationMode,
    SteadyStateSensitivityMode,
    parameter_scaling_from_int_vector,
    run_simulation,
    run_simulations,
)
from amici.sim.sundials.gradient_check import check_derivatives
from amici.testing import TemporaryDirectoryWinSafe as TemporaryDirectory
from amici.testing import skip_on_valgrind
from conftest import MODEL_STEADYSTATE_SCALED_XML
from numpy.testing import assert_allclose, assert_array_equal
from requests import HTTPError
from sympy.logic.boolalg import BooleanAtom


def simple_sbml_model():
    """Some testmodel"""
    document = libsbml.SBMLDocument(3, 1)
    model = document.createModel()
    model.setTimeUnits("second")
    model.setExtentUnits("mole")
    model.setSubstanceUnits("mole")
    c1 = model.createCompartment()
    c1.setId("C1")
    model.addCompartment(c1)
    s1 = model.createSpecies()
    s1.setId("S1")
    s1.setCompartment("C1")
    model.addSpecies(s1)
    p1 = model.createParameter()
    p1.setId("p1")
    p1.setValue(2.0)
    model.addParameter(p1)

    return document, model


def test_event_trigger_to_root_function():
    """Test that root functions for event triggers are generated correctly."""
    from amici.importers.sbml import _parse_event_trigger as to_trig

    a, b = sp.symbols("a b")

    assert to_trig(None) == sp.Float(-1)
    assert to_trig(sp.false) == sp.Float(-1)
    assert to_trig(sp.true) == sp.Float(1)

    assert to_trig(a > b) == a - b
    assert to_trig(a >= b) == a - b
    assert to_trig(a < b) == b - a
    assert to_trig(a <= b) == b - a

    # negations (unevaluated, as with SBMLMathMLParser(evaluate=False))
    assert to_trig(sp.Not(a <= b, evaluate=False)) == a - b
    assert to_trig(sp.Not(sp.And(a <= b, a < 1))) == sp.Max(a - b, a - 1)
    assert to_trig(sp.Not(sp.Or(a <= b, a > 1))) == sp.Min(a - b, 1 - a)


@pytest.mark.parametrize(
    "trigger, expected",
    [
        ("!(a <= 3)", "a - 3"),
        ("!(a < 3)", "a - 3"),
        ("!!(a > 3)", "a - 3"),
        ("!(a <= 3 || a > 10)", "Min(a - 3, 10 - a)"),
    ],
)
def test_negated_event_trigger(trigger, expected):
    """Test that negated event triggers and piecewise conditions are handled."""
    from amici.importers.sbml import _parse_event_trigger

    ant_model = f"""
    a = 0
    b := piecewise(1, {trigger}, 0)
    E: at {trigger}: a = 0
    """
    importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    model = importer.sbml_model
    a = sp.Symbol("a", real=True)

    trigger_sym = importer._sympify(
        model.getEvent(0).getTrigger(), bool2num=False
    )
    assert _parse_event_trigger(trigger_sym) == sp.sympify(
        expected, locals={"a": a}
    )
    # must not raise
    importer._sympify(model.getAssignmentRuleByVariable("b"))


_boolean_triggers = [
    sp.ITE(sp.Symbol("a") > 0, sp.Symbol("b") > 1, sp.Symbol("c") <= 0),
    sp.Not(sp.And(sp.Symbol("a") > 0, sp.Symbol("b") >= 1)),
    sp.ITE(
        sp.Or(sp.Symbol("a") > 0, sp.Symbol("c") > 0),
        sp.Not(sp.And(sp.Symbol("b") > 1, sp.Symbol("c") < 0)),
        sp.Symbol("a") < -1,
    ),
]


@pytest.mark.parametrize("trigger", _boolean_triggers)
def test_ite_and_not_event_trigger_to_root_function(trigger):
    """Test root functions for ITE and Not triggers."""
    from amici.importers.sbml import _parse_event_trigger

    root = _parse_event_trigger(trigger)
    assert not root.has(sp.ITE, sp.Not)

    a, b, c = sp.symbols("a b c")
    # values off the boundaries of all relations
    values = [-2.5, -0.5, 0.5, 1.5]
    for point in np.array(np.meshgrid(values, values, values)).T.reshape(
        -1, 3
    ):
        subs = dict(zip((a, b, c), point, strict=True))
        assert (root.subs(subs) > 0) == bool(trigger.subs(subs)), subs


_u, _p, _x = sp.symbols("u p x")


@pytest.mark.parametrize(
    "trigger",
    [
        sp.And(sp.Eq(_u, 0), _x > 1),
        sp.And(sp.Ne(_u, 0), _x > 1),
        sp.And(_u > 0, _p < 0, _x > 1),
        sp.Or(_u >= 0, _x > 1),
        sp.Or(sp.Eq(_u, 0), _x > 1),
        sp.Or(sp.And(sp.Eq(_u, 0), _x > 1), _x > 2),
        sp.Not(sp.And(sp.Eq(_u, 0), _x <= 1)),
        sp.Xor(sp.Eq(_u, 0), _x > 1),
        sp.ITE(_u > 0, _x > 1, _x < -1),
        sp.ITE(_u > 0, _p > 0, _x > 1),
        sp.ITE(_x > 1, sp.Eq(_u, 0), sp.false),
        sp.And(sp.Eq(_u, 0), sp.Or(_p > 0, _x > 1)),
        sp.And(_p > 0, _u < 1),
        sp.Ne(_p, 0),
    ],
)
def test_gated_event_trigger_to_root_function(trigger):
    """Conditions that only change at events are evaluated exactly.

    They must not be part of a root function that touches zero without
    changing sign when they are at their threshold.
    """
    from amici._symbolic.sympy_utils import is_exact_condition_root
    from amici.importers.sbml import _parse_event_trigger

    root = _parse_event_trigger(trigger, {_u, _p})
    # `u` and `p` only occur in exactly evaluated conditions
    stripped = root.replace(is_exact_condition_root, lambda _: sp.Dummy())
    assert not stripped.has(_u, _p)

    # values on the boundaries of the invariant conditions,
    #  off the boundaries of the time-dependent ones
    for u_val, p_val, x_val in itertools.product(
        [-1, 0, 1], [-1, 0, 1], [-2.5, -0.5, 0.5, 1.5, 2.5]
    ):
        subs = {_u: u_val, _p: p_val, _x: x_val}
        root_val = root.subs(subs)
        # a zero root would not be detected as a crossing
        assert root_val != 0, subs
        assert (root_val > 0) == bool(trigger.subs(subs)), subs


def test_event_invariant_symbols():
    """Only quantities that can only change at events are invariant."""
    ant_model = """
    compartment C = 1
    compartment V = 1; V' = 0.1
    compartment W; W := 1 + time
    species s_reaction in C = 1
    species s_free in C = 1
    species s_event in C = 1
    species s_conc_v in V = 1
    substanceOnly species s_amount_v in V = 1
    species s_conc_w in W = 1
    R: s_reaction -> ; k * s_reaction
    k = 1
    p_rate = 0; p_rate' = 1
    p_event = 0
    e_static := 2 * k
    e_time := k * time
    e_conc := s_free + s_amount_v
    E: at time > 1: p_event = 1, s_event = 2
    """
    importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    importer._process_sbml(hardcode_symbols=[])
    invariant = {str(s) for s in importer._event_invariant_symbols()}
    assert invariant == {
        "C",
        "k",
        "s_free",
        "s_event",
        "s_amount_v",
        "p_event",
        "e_static",
        "e_conc",
    }


def test_generated_event_ids_are_unique():
    """IDs generated for events without ID don't clash with other IDs."""
    ant_model = """
    event_0 = 0
    x = 0
    A: at time > 1: x = 1
    B: at time > 2: x = 2
    event_1: at time > 3: x = 3
    """
    sbml_doc = libsbml.readSBMLFromString(antimony2sbml(ant_model))
    for event_id in ("A", "B"):
        sbml_doc.getModel().getEvent(event_id).unsetId()
    importer = SbmlImporter(sbml_doc.getModel(), from_file=False)
    importer._process_sbml(hardcode_symbols=[])

    event_ids = [str(e) for e in importer._symbols[SymbolId.EVENT]]
    assert event_ids == ["event_0_2", "event_1_2", "event_1"]


def test_ite_event_trigger_condition_change():
    """Test ITE root functions when only the condition changes."""
    from amici.importers.sbml import _parse_event_trigger

    a, b, c = sp.symbols("a b c")
    root = _parse_event_trigger(sp.ITE(a > 0, b > 0, c > 0))
    # The value of the ITE does not change if both branches agree.
    #  The root function must not touch zero in that case.
    assert root.subs({a: 0, b: 1, c: 1}) > 0
    assert root.subs({a: 0, b: -1, c: -1}) < 0

    root = _parse_event_trigger(sp.Not(sp.ITE(a > 0, b > 0, c > 0)))
    assert root.subs({a: 0, b: 1, c: 1}) < 0
    assert root.subs({a: 0, b: -1, c: -1}) > 0


@pytest.mark.parametrize("trigger", _boolean_triggers)
def test_ite_and_not_piecewise_to_heaviside(trigger):
    """Test conversion of piecewise functions with ITE and Not conditions."""
    from amici.importers.utils import _parse_piecewise_to_heaviside

    a, b, c = sp.symbols("a b c")
    pw = sp.Piecewise((2, trigger), (3, True))
    heavisides = _parse_piecewise_to_heaviside(pw.args)
    assert not heavisides.has(sp.ITE, sp.Not, sp.Piecewise)
    assert heavisides.has(sp.Heaviside)

    # including values on the boundaries of all relations
    values = [-2, -1, -0.5, 0, 0.5, 1, 2]
    for point in np.array(np.meshgrid(values, values, values)).T.reshape(
        -1, 3
    ):
        subs = dict(zip((a, b, c), point, strict=True))
        assert heavisides.subs(subs) == pw.subs(subs), subs


def test_boolean_piecewise_to_ite():
    """Test conversion of Boolean-valued piecewise functions to ITE."""
    from amici.importers.utils import _boolean_piecewise_to_ite

    a, b = sp.symbols("a b")
    pw = sp.Piecewise((a > 1, b > 0), (a < 0, b > -1))
    assert _boolean_piecewise_to_ite(*pw.args) == sp.ITE(
        b > 0, a > 1, sp.ITE(b > -1, a < 0, sp.false)
    )
    # numeric piecewise functions are left unchanged
    pw = sp.Piecewise((a, b > 0), (2, True))
    assert _boolean_piecewise_to_ite(*pw.args) == pw
    # symbols are sympy Booleans, but here they are numeric
    pw = sp.Piecewise((a, b > 0), (b, True))
    assert _boolean_piecewise_to_ite(*pw.args) == pw


def test_convert_boolean_piecewise_used_as_number():
    """Test Boolean-valued piecewise functions in numeric contexts."""
    from amici.importers.utils import _convert_boolean_piecewise

    a = sp.Symbol("a")
    bool_pw = sp.Piecewise((sp.true, a > 1), (sp.false, True))
    as_number = sp.Piecewise((1, a > 1), (0, True))
    # relational operand
    rel = sp.StrictGreaterThan(bool_pw, 0.5, evaluate=False)
    assert _convert_boolean_piecewise(rel) == (as_number > 0.5)
    # piece of a numeric piecewise function
    pw = sp.Piecewise((bool_pw, a > 0), (3, True))
    assert _convert_boolean_piecewise(pw) == sp.Piecewise(
        (as_number, a > 0), (3, True)
    )


def test_boolean_piecewise_rule_and_trigger_to_roots():
    """Test import of Boolean-valued piecewise rules and event triggers.

    Both are converted to ITEs, and then to Heaviside functions or root
    functions, respectively.
    """
    # rule ID -> (formula, expected value as function of s, a, b, g)
    rules = {
        "z1": (
            "piecewise(s < b, s > a, s < g)",
            lambda s, a, b, g: sp.ITE(s > a, s < b, s < g),
        ),
        # no otherwise (defaults to false)
        "z2": (
            "piecewise(s > a, s < b)",
            lambda s, a, b, g: sp.And(s < b, s > a),
        ),
        # constant pieces
        "z3": (
            "piecewise(true, s < g, s > a)",
            lambda s, a, b, g: sp.Or(s < g, s > a),
        ),
        # used as number
        "z4": (
            "2 * piecewise(s < b, s > a, s < g) + 1",
            lambda s, a, b, g: 2 * int(bool(sp.ITE(s > a, s < b, s < g))) + 1,
        ),
        "z5": (
            "2 * piecewise(true, s > a, false)",
            lambda s, a, b, g: 2 * int(bool(s > a)),
        ),
        # Boolean pieces of numeric piecewise functions
        "z6": (
            "piecewise(piecewise(true, s > a, false), s > g, 3)",
            lambda s, a, b, g: int(bool(s > a)) if s > g else 3,
        ),
        "z7": (
            "piecewise(s > a, s < b, 2)",
            lambda s, a, b, g: int(bool(s > a)) if s < b else 2,
        ),
    }
    rules_str = "\n".join(
        f"{rule_id} := {formula}" for rule_id, (formula, _) in rules.items()
    )
    sbml_str = antimony2sbml(f"""
        s = 0
        s' = 1
        a = 2; b = 3; g = 1
        d = 2.5; e = 3.5; f = 1.5
        {rules_str}
        x = 0
        x' = z1 + z2 + z3 + z4 + z5 + z6 + z7
        # ITE(s > d, s > e, s > f)
        y = 0
        E1: at piecewise(s > e, s > d, s > f): y = y + 1
    """)
    de_model = SbmlImporter(
        sbml_source=sbml_str, from_file=False
    )._build_ode_model()

    roots = {event.get_sym(): event.get_val() for event in de_model.events()}
    # model symbols carry assumptions
    model_syms = {
        str(sym): sym for root in roots.values() for sym in root.free_symbols
    }
    s, a, b, g, d, e, f = (model_syms[x] for x in "sabgdef")
    par = {a: 2, b: 3, g: 1, d: 2.5, e: 3.5, f: 1.5}
    trigger_expected = sp.ITE(s > d, s > e, s > f)

    rule_exprs = {
        expr.get_id(): expr.get_val()
        for expr in de_model.expressions()
        if expr.get_id() in rules
    }
    assert set(rule_exprs) == set(rules)
    trigger = roots[sp.Symbol("E1")]
    for expr in (*rule_exprs.values(), trigger):
        assert not expr.has(sp.ITE, sp.Piecewise, sp.Heaviside)
        assert not expr.atoms(sp.core.relational.Relational)
        assert not expr.atoms(BooleanAtom)
    # the rules only depend on the time-dependent root functions,
    # which are tracked by the solver
    for expr in rule_exprs.values():
        assert expr.free_symbols <= set(roots)
    assert not trigger.has(*roots)

    # including values on the boundaries of all relations
    for s_val in np.arange(0, 4.25, 0.25):
        subs = {**par, s: s_val}
        # Heaviside functions are 1 at 0
        h = {
            sym: int(bool(root.subs(subs) >= 0))
            for sym, root in roots.items()
            if sym != sp.Symbol("E1")
        }
        for rule_id, (_, expected) in rules.items():
            val = expected(*(x.subs(subs) for x in (s, a, b, g)))
            if isinstance(val, BooleanAtom):
                val = int(bool(val))
            assert rule_exprs[rule_id].subs(h) == val, (rule_id, s_val)
        if s_val not in (par[d], par[e], par[f]):
            assert (trigger.subs(subs) > 0) == bool(
                trigger_expected.subs(subs)
            ), s_val


def test_sbml2amici_no_observables(tempdir):
    """Test model generation works for model without observables"""
    sbml_doc, sbml_model = simple_sbml_model()
    sbml_importer = SbmlImporter(sbml_source=sbml_model, from_file=False)
    model_name = "test_sbml2amici_no_observables"
    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
        observation_model=None,
        compute_conservation_laws=False,
    )

    # Ensure import succeeds (no missing symbols)
    module_module = amici.import_model_module(model_name, tempdir)
    assert hasattr(module_module, "get_model")


@skip_on_valgrind
def test_sbml2amici_nested_observables_fail(tempdir):
    """Test that import fails if nested observables are used."""
    sbml_doc, sbml_model = simple_sbml_model()
    sbml_importer = SbmlImporter(sbml_source=sbml_model, from_file=False)
    model_name = "test_sbml2amici_nested_observables_fail"

    with pytest.raises(ValueError, match="(?i)nested"):
        sbml_importer.sbml2amici(
            model_name=model_name,
            output_dir=tempdir,
            observation_model=[
                MC("outer", formula="inner"),
                MC("inner", formula="S1"),
            ],
            compute_conservation_laws=False,
            generate_sensitivity_code=False,
            compile=False,
        )


def test_nosensi(tempdir):
    sbml_doc, sbml_model = simple_sbml_model()
    sbml_importer = SbmlImporter(sbml_source=sbml_model, from_file=False)
    model_name = "test_nosensi"

    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
        observation_model=None,
        compute_conservation_laws=False,
        generate_sensitivity_code=False,
        verbose=True,
    )

    model_module = amici.import_model_module(
        module_name=model_name, module_path=tempdir
    )

    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 61))
    rdata = model.simulate(sensi_order="first", sensi_method="forward")
    assert rdata.status == AMICI_ERROR


# names that need escaping in generated C++ code
SPECIAL_CHAR_NAMES = {
    "S1": 'S1 "quoted"',
    "p1": r"p1 \ \n backslash",
    "relative_sigma": "relative\tsigma\nµ σ",
    "observable_s1": 'obs "s1" \\',
}


@pytest.fixture(scope="session")
def observable_dependent_error_model():
    sbml_doc, sbml_model = simple_sbml_model()
    # add parameter and rate rule
    sbml_model.getSpecies("S1").setInitialConcentration(1.0)
    sbml_model.getParameter("p1").setValue(0.2)
    rr = sbml_model.createRateRule()
    rr.setVariable("S1")
    rr.setMath(libsbml.parseL3Formula("p1"))
    relative_sigma = sbml_model.createParameter()
    relative_sigma.setId("relative_sigma")
    relative_sigma.setValue(0.05)
    for sid in ("S1", "p1", "relative_sigma"):
        sbml_model.getElementBySId(sid).setName(SPECIAL_CHAR_NAMES[sid])

    sbml_importer = SbmlImporter(sbml_source=sbml_model, from_file=False)

    model_name = "observable_dependent_error_model"
    with TemporaryDirectory() as tmpdir:
        sbml_importer.sbml2amici(
            model_name=model_name,
            output_dir=tmpdir,
            observation_model=[
                MC(
                    "observable_s1",
                    name=SPECIAL_CHAR_NAMES["observable_s1"],
                    formula="S1",
                    sigma="0.1 + relative_sigma * S1",
                ),
                MC(
                    "observable_s1_scaled",
                    formula="0.5 * S1",
                    sigma="0.02 * observable_s1_scaled",
                ),
            ],
        )
        yield amici.import_model_module(
            module_name=model_name, module_path=tmpdir
        )


@skip_on_valgrind
def test_sbml2amici_observable_dependent_error(
    observable_dependent_error_model,
):
    """Check gradients for model with observable-dependent error"""
    model_module = observable_dependent_error_model
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 61))
    solver = model.create_solver()

    # generate artificial data
    rdata = run_simulation(model, solver)
    assert_allclose(
        rdata.sigmay[:, 0],
        0.1 + 0.05 * rdata.y[:, 0],
        rtol=1.0e-5,
        atol=1.0e-8,
    )
    assert_allclose(
        rdata.sigmay[:, 1], 0.02 * rdata.y[:, 1], rtol=1.0e-5, atol=1.0e-8
    )
    edata = ExpData(rdata, 1.0, 0.0)
    edata.set_noise_scales(np.nan)

    # check sensitivities
    solver.set_sensitivity_order(SensitivityOrder.first)
    # FSA
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver, edata)
    assert np.any(rdata.ssigmay != 0.0)
    check_derivatives(model, solver=solver, edata=edata)
    # ASA
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
def test_sbml2amici_observable_dependent_error_given_sigmas(
    observable_dependent_error_model,
):
    """Check gradients for a model with observable-dependent error, if some
    sigmas are given in ExpData and some measurements are missing"""
    model = observable_dependent_error_model.get_model()
    nt = 61
    model.set_timepoints(np.linspace(0, 60, nt))
    solver = model.create_solver()

    edata = ExpData(run_simulation(model, solver), 1.0, 0.0)
    # sigma of the first observable (which depends on that observable) given
    #  at every other time point, model sigmas otherwise
    sigmas = np.full((nt, 2), np.nan)
    sigmas[::2, 0] = 0.3
    edata.set_noise_scales(sigmas.flatten())
    measurements = np.asarray(edata.get_measurements()).reshape(nt, 2)
    measurements[1::3, 1] = np.nan
    edata.set_measurements(measurements.flatten())

    solver.set_sensitivity_order(SensitivityOrder.first)
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        if method == SensitivityMethod.forward:
            # given sigmas don't depend on the parameters
            assert np.all(rdata.ssigmay[::2, :, 0] == 0.0)
            assert np.any(rdata.ssigmay[1::2, :, 0] != 0.0)
        check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
def test_sigma_depending_on_assignment_rules(tempdir, monkeypatch):
    """Check sigmas that depend on targets of assignment rules.

    https://github.com/AMICI-dev/AMICI/issues/3384
    """
    ant_model = """
    model test_sigma_depending_on_assignment_rules
        compartment C = 1
        species A in C = 1
        species B in C = 0
        k = 0.3; sd = 0.1; scale = 2
        R1: A => B; k * A
        readout := A
        sd_rule := 2 * sd
    end
    """
    model_name = "test_sigma_depending_on_assignment_rules"
    observation_model = [
        # state-dependent assignment rule
        MC("obs_a", formula="readout", sigma="sd * readout"),
        # state- and parameter-dependent assignment rules
        MC(
            "obs_a_scaled",
            formula="scale * readout",
            sigma="sd_rule * readout",
        ),
    ]

    # With conservation laws, `A` is replaced by `tcl_A - B`, where `tcl_A`
    #  is the conservation law total. Enable conservation laws for
    #  non-constant species, so that this is independent of the environment.
    monkeypatch.setenv("AMICI_EXPERIMENTAL_SBML_NONCONST_CLS", "1")
    for compute_cls, unavailable in ((False, "A"), (True, "B, tcl_A")):
        # a state-dependent sigma that cannot be expressed in terms of the
        #  respective observable is rejected at import
        sbml_importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
        with pytest.raises(SBMLException) as excinfo:
            sbml_importer.sbml2amici(
                model_name=model_name,
                output_dir=tempdir,
                observation_model=[
                    MC("obs_b", formula="B", sigma="sd * readout")
                ],
                compute_conservation_laws=compute_cls,
                compile=False,
            )
        assert str(excinfo.value.__cause__).endswith(
            f"the sigma of obs_b depends on {unavailable}."
        )

    # sigmas of observables of `A` can be expressed without `tcl_A`
    sbml_importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
        observation_model=observation_model,
        compute_conservation_laws=True,
        compile=False,
    )

    sbml_importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
        observation_model=observation_model,
        compute_conservation_laws=False,
    )
    model = amici.import_model_module(model_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 10, 11))
    solver = model.create_solver()
    # the sigmas are small and proportional to the observables, which makes
    #  the finite-difference check sensitive to integration errors
    solver.set_tolerances(rtol=1e-12, atol=1e-12)

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    a = rdata.by_id("A")
    assert_allclose(rdata.sigmay[:, 0], 0.1 * a, rtol=1e-10, atol=1e-14)
    assert_allclose(rdata.sigmay[:, 1], 0.2 * a, rtol=1e-10, atol=1e-14)

    # model sigmas are used, as no noise scales are set
    edata = ExpData(model)
    edata.set_measurements((1.1 * rdata.y).flatten())
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_method)
        check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
def test_static_and_dynamic_expression_chains(tempdir):
    """Check derivatives for chains of static and dynamic expressions.

    The chain rule for `dwdx` only follows chains of dynamic expressions.
    """
    ant_model = """
    model test_static_and_dynamic_expression_chains
        q = 0.2; c = 0.5
        species A = 1; species B = 0
        # static chain
        ks := 10^q
        ks2 := 2 * ks
        # dynamic chain, depending on the static one
        rate := ks2 * A
        rate2 := rate * A + c * A
        R1: A => B; rate2
        R2: B => A; c * B
        # no conservation law, which would turn A into an expression
        R3: B => ; c * B
    end
    """
    model_name = "test_static_and_dynamic_expression_chains"
    sbml_importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    de_model = sbml_importer._build_ode_model(
        observation_model=[MC("obs_a", formula="A"), MC("obs_b", formula="B")]
    )
    de_model.eq("dwdw")
    w_ids = list(map(str, de_model.sym("w")))
    static_ids = {w_ids[i] for i in de_model.static_indices("w")}
    assert {"ks", "ks2"} <= static_ids
    assert {"rate", "rate2"}.isdisjoint(static_ids)
    # static chains don't count for the dynamic recursion depth
    # (flux -> rate2 -> rate vs. flux -> rate2 -> rate -> ks2 -> ks)
    assert de_model.w_recursion_depth_dynamic == 2
    assert de_model._w_recursion_depth == 4

    sbml_importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)
    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[MC("obs_a", formula="A"), MC("obs_b", formula="B")],
    )
    model = amici.import_model_module(model_name, tempdir).get_model()
    assert model.w_recursion_depth_dynamic == 2
    assert model.w_recursion_depth == 4
    model.set_timepoints(np.linspace(0, 5, 6))
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    edata = ExpData(rdata, 1.0, 0.0)
    edata.set_measurements((1.1 * rdata.y).flatten())
    solver.set_sensitivity_order(SensitivityOrder.first)
    for sensi_method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(sensi_method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        assert np.all(rdata.sllh != 0.0)
        check_derivatives(model, solver=solver, edata=edata)


@skip_on_valgrind
def test_root_depending_on_zero_assignment_rule(tempdir):
    """Check roots that depend on an assignment rule with value zero."""
    ant_model = """
    model test_root_depending_on_zero_assignment_rule
        c := 0
        z = 0; z' = piecewise(1, c >= 0, 0)
        v = 0; v' = 0
        E: at (time >= 5) && (c >= 0), t0=false: v = 1
    end
    """
    model_name = "test_root_depending_on_zero_assignment_rule"
    antimony2amici(ant_model, model_name=model_name, output_dir=tempdir)
    model = amici.import_model_module(model_name, tempdir).get_model()
    assert model.get_expression_ids() == ("c",)
    model.set_timepoints([0, 10])
    rdata = run_simulation(model, model.create_solver())
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("z")[-1], 10, rtol=1e-6)
    assert_array_equal(rdata.by_id("v"), [0, 1])


@skip_on_valgrind
def test_noise_formula_with_expression(tempdir):
    """Test noise formulas that refer to model expressions, including
    expressions that depend on the states, and event noise formulas.

    https://github.com/AMICI-dev/AMICI/issues/3377
    """
    model_name = "test_noise_formula_with_expression"
    antimony2amici(
        """
        k = 0.5; p = 3
        x = 1
        x' = -k * x
        s := 0.1 * p
        r := 2 * x
        E1: at time > 1: x = x + 1
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=[
            MC("obs_x", formula="x", sigma="s"),
            MC("obs_r", formula="r", sigma="p * r"),
            MC("z1", formula="x", event_id="E1", sigma="2 * s"),
        ],
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    model.set_timepoints([0.5, 2])
    assert model.get_free_parameter_ids() == ("k", "p")
    edata = ExpData(model)
    edata.set_measurements(np.ones(4))
    mz = np.full(model.n_max_event() * model.nztrue, np.nan)
    mz[0] = 1.0
    edata.set_event_measurements(mz)
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.sigmay[:, 0], 0.3)
    assert_allclose(rdata.ssigmay[:, :, 0], [[0, 0.1], [0, 0.1]])
    # sigma_r = p * r = p * obs_r
    assert_allclose(rdata.sigmay[:, 1], 3 * rdata.y[:, 1])
    assert np.all(np.abs(rdata.sy[:, 0, 1]) > 0.1)
    assert_allclose(
        rdata.ssigmay[:, :, 1],
        3 * rdata.sy[:, :, 1] + np.column_stack([np.zeros(2), rdata.y[:, 1]]),
    )
    assert_allclose(rdata.sigmaz[0, 0], 0.6)


def test_unsupported_sigmas_rejected(tempdir):
    """Noise formulas that depend on quantities that are not available for
    their evaluation are rejected at import.

    https://github.com/AMICI-dev/AMICI/issues/3389
    """

    def assert_rejected(sbml_model, observation_model, expected):
        sbml_importer = SbmlImporter(sbml_model, from_file=False)
        with pytest.raises(SBMLException) as excinfo:
            sbml_importer.sbml2amici(
                model_name="test_unsupported_sigmas_rejected",
                output_dir=tempdir,
                observation_model=observation_model,
                compile=False,
            )
        assert expected in str(excinfo.value.__cause__)

    # piecewise functions
    assert_rejected(
        antimony2sbml("p = 3; x = 1; x' = -x; s := piecewise(1, time < 1, 2)"),
        [MC("obs_x", formula="x", sigma="p * s")],
        "the sigma of obs_x depends on Heaviside_",
    )

    # splines
    sbml_doc = libsbml.SBMLReader().readSBMLFromString(
        antimony2sbml("p = 3; x = 1; x' = -x; spl = 0")
    )
    sbml_model = sbml_doc.getModel()
    splines.CubicHermiteSpline(
        sbml_id="spl",
        nodes=[0, 1, 2],
        values_at_nodes=[sp.Symbol("p"), 4, 5],
    ).add_to_sbml_model(sbml_model)
    sbml_model.getElementBySId("spl").setConstant(False)
    assert_rejected(
        sbml_model,
        [MC("obs_x", formula="x", sigma="spl")],
        "the sigma of obs_x depends on spl_0.",
    )

    # event noise formulas that depend on the states, on the event
    #  observable itself, or on time-resolved observables; and noise formulas
    #  of time-resolved observables that depend on event observables
    ant_model_event = "p = 3; x = 1; x' = -x; E1: at time > 1: x = x + 1"
    for sigma_x, sigma_z1, expected in (
        (None, "x * p", "the sigma of z1 depends on x."),
        (None, "z1 * p", "the sigma of z1 depends on z1."),
        (None, "obs_x * p", "the sigma of z1 depends on obs_x."),
        ("z1 * p", None, "the sigma of obs_x depends on z1."),
    ):
        assert_rejected(
            antimony2sbml(ant_model_event),
            [
                MC("obs_x", formula="x", sigma=sigma_x),
                MC("z1", formula="x", event_id="E1", sigma=sigma_z1),
            ],
            expected,
        )


@skip_on_valgrind
def test_logging_works(observable_dependent_error_model, caplog):
    """Check that warnings are forwarded to Python logging"""
    model_module = observable_dependent_error_model
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 61))
    solver = model.create_solver()

    # this will prematurely stop the simulation
    solver.set_max_steps(1)

    rdata = run_simulation(model, solver)
    assert rdata.status != AMICI_SUCCESS
    # this is a DEBUG level message and should be there by default
    # (the text is also part of the ERROR level failure message)
    assert any(
        record.levelno == logging.DEBUG
        and "mxstep steps taken" in record.getMessage()
        for record in caplog.records
    ), caplog.text

    caplog.clear()

    # ensure that we can control amici.sim.sundials._swig_wrappers logging
    #  via the public amici.sim.sundials logger
    logger = logging.getLogger("amici.sim.sundials")
    old_lvl = logger.level
    try:
        logger.setLevel(logging.WARNING)
        rdata = run_simulation(model, solver)
        assert rdata.status != AMICI_SUCCESS
        assert "mxstep steps taken" in caplog.text
        assert not any(
            record.levelno < logging.WARNING for record in caplog.records
        ), caplog.text
    finally:
        logger.setLevel(old_lvl)


@skip_on_valgrind
def test_special_characters_in_names(observable_dependent_error_model):
    """Check that names are passed unchanged to the compiled model."""
    model = observable_dependent_error_model.get_model()
    assert model.get_state_names() == (SPECIAL_CHAR_NAMES["S1"],)
    assert model.get_free_parameter_names() == (
        SPECIAL_CHAR_NAMES["p1"],
        SPECIAL_CHAR_NAMES["relative_sigma"],
    )
    assert (
        model.get_observable_names()[0] == SPECIAL_CHAR_NAMES["observable_s1"]
    )


@skip_on_valgrind
def test_model_module_is_set(observable_dependent_error_model):
    model_module = observable_dependent_error_model
    assert model_module.get_model().module is model_module
    assert isinstance(model_module.get_model().module, ModelModule)


@pytest.fixture(scope="session")
def model_steadystate_module():
    sbml_file = MODEL_STEADYSTATE_SCALED_XML
    sbml_importer = SbmlImporter(sbml_file)

    observables = assignment_rules_to_observables(
        sbml_importer.sbml_model,
        filter_function=lambda variable: (
            variable.getId().startswith("observable_")
            and not variable.getId().endswith("_sigma")
        ),
        as_dict=True,
    )
    observables[
        "observable_x1withsigma"
    ].sigma = "observable_x1withsigma_sigma"

    module_name = "test_model_steadystate_scaled"
    with TemporaryDirectory(prefix=module_name) as outdir:
        sbml_importer.sbml2amici(
            model_name=module_name,
            output_dir=outdir,
            fixed_parameters=["k0"],
            observation_model=list(observables.values()),
        )

        yield amici.import_model_module(
            module_name=module_name, module_path=outdir
        )


def test_presimulation(sbml_example_presimulation_module):
    """Test 'presimulation' test model"""
    model = sbml_example_presimulation_module.get_model()
    solver = model.create_solver()
    model.set_timepoints(np.linspace(0, 60, 61))
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrationOnly
    )
    solver.set_sensitivity_order(SensitivityOrder.first)
    model.set_reinitialize_fixed_parameter_initial_states(True)

    rdata = run_simulation(model, solver)
    edata = ExpData(rdata, 0.1, 0.0)
    edata.fixed_parameters = [10, 2]
    edata.fixed_parameters_presimulation = [10, 2]
    edata.fixed_parameters_pre_equilibration = [3, 0]
    assert isinstance(run_simulation(model, solver, edata), ReturnDataView)

    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    check_derivatives(model, solver=solver, edata=edata, epsilon=1e-4)


@skip_on_valgrind
def test_num_state_reinits(tempdir):
    """Regression test for gh-3277.

    A solver state whose initial value depends on a fixed parameter, and
    which is not eliminated via a conservation law, must be counted by
    ``Model.nx_reinit()``.
    """
    from amici.importers.antimony import antimony2amici

    ant_model = """
    model test_num_state_reinits
        species A
        A = k_init
        A -> ; k1 * A
        k_init = 1
        k1 = 0.1
    end
    """
    model = antimony2amici(
        ant_model,
        model_name="test_num_state_reinits",
        output_dir=tempdir,
        fixed_parameters=["k_init"],
        observation_model=[MC("obs_A", formula="A")],
    )
    assert model.nx_reinit() == 1

    model.set_timepoints(np.linspace(0, 2, 3))

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    solver.set_sensitivity_method_pre_equilibration(SensitivityMethod.adjoint)

    edata = ExpData(run_simulation(model, solver), 0.1, 0.0)
    edata.fixed_parameters = [1.0]
    edata.fixed_parameters_pre_equilibration = [2.0]
    edata.reinitialize_fixed_parameter_initial_states = True

    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS

    # without reinitialization, adjoint preequilibration is supported
    edata.reinitialize_fixed_parameter_initial_states = False
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS


@skip_on_valgrind
def test_num_state_reinits_conservation_law(tempdir, monkeypatch):
    """A reinitialized state that was eliminated via a conservation law
    involving other states is counted by ``Model.nx_reinit()``, since the
    conserved total then depends on the remaining states."""
    from amici.importers.antimony import antimony2amici

    monkeypatch.setenv("AMICI_EXPERIMENTAL_SBML_NONCONST_CLS", "1")

    # E + C is conserved; E is eliminated and reinitialized from init_E
    ant_model = """
    model test_num_state_reinits_conservation_law
        species S = 0, E, C = 0, P = 0
        E = init_E
        -> S; ks
        S + E -> C; k1 * S * E
        C -> E + P; k2 * C
        P -> ; k3 * P
        init_E = 3
        ks = 1; k1 = 1; k2 = 1; k3 = 1
    end
    """
    model = antimony2amici(
        ant_model,
        model_name="test_num_state_reinits_conservation_law",
        output_dir=tempdir,
        fixed_parameters=["init_E"],
        observation_model=[MC("obs_P", formula="P")],
    )
    assert model.ncl() == 1
    assert "E" not in model.get_state_ids_solver()
    assert model.nx_reinit() == 1

    model.set_timepoints(np.linspace(0, 2, 3))

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    solver.set_sensitivity_method_pre_equilibration(SensitivityMethod.adjoint)

    edata = ExpData(run_simulation(model, solver), 0.1, 0.0)
    edata.fixed_parameters = [1.0]
    edata.fixed_parameters_pre_equilibration = [3.0]
    edata.reinitialize_fixed_parameter_initial_states = True

    rdata = run_simulation(model, solver, edata)
    assert rdata.status != AMICI_SUCCESS
    assert any("conservation law" in msg.message for msg in rdata.messages)

    # forward preequilibration with reinitialization is supported
    solver.set_sensitivity_method_pre_equilibration(SensitivityMethod.forward)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_SUCCESS


def test_presimulation_events(tempdir):
    """Test that events are handled during presimulation."""

    from amici.importers.antimony import antimony2amici

    model_name = "test_presim_events"
    antimony2amici(
        """
    t_initial_presim = -2
    one = 1
    presim_indicator = -1
    presim_target_initial = 0
    presim_target_1 = 0
    mainsim_target = 0

    some_time = time
    some_time' = 1

    at time >= t_initial_presim and presim_indicator == 1, t0=false: presim_target_initial = time
    at time >= -one and presim_indicator == 1: presim_target_1 = presim_target_1 + one
    at time >= one and presim_indicator == 0: mainsim_target = mainsim_target + 1
    """,
        fixed_parameters=["presim_indicator"],
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()
    model.set_timepoints([0, 1, 2])
    edata = ExpData(model)
    edata.t_presim = 2
    edata.fixed_parameters_presimulation = [1]
    edata.fixed_parameters = [0]
    solver = model.create_solver()

    # generate artificial data
    rdata = run_simulation(model, solver, edata)
    edata_tmp = ExpData(rdata, 1, 0)
    edata.set_timepoints(np.array(edata_tmp.get_timepoints()) + 0.1)
    edata.set_measurements(edata_tmp.get_measurements())
    edata.set_noise_scales(edata_tmp.get_noise_scales())

    # `t_initial_presim` equals the presimulation start time. Decreasing it
    #  doesn't change the trigger time (t0), increasing it does. I.e., the
    #  outputs aren't differentiable w.r.t. `t_initial_presim` here.
    edata.plist = [
        ip
        for ip, p in enumerate(model.get_free_parameter_ids())
        if p != "t_initial_presim"
    ]
    solver.set_sensitivity_order(SensitivityOrder.first)

    for sensi_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_method)
        rdata = run_simulation(model, solver, edata)

        assert rdata.status == AMICI_SUCCESS
        assert_allclose(
            rdata.by_id("some_time"), np.array([0, 1, 2]) + 0.1, atol=1e-14
        )
        assert np.all(
            rdata.by_id("presim_target_initial") == np.array([-2, -2, -2])
        ), rdata.by_id("presim_target_initial")
        assert np.all(rdata.by_id("presim_target_1") == np.array([1, 1, 1])), (
            rdata.by_id("presim_target_1")
        )
        assert np.all(rdata.by_id("mainsim_target") == np.array([0, 1, 1])), (
            rdata.by_id("mainsim_target")
        )

        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-6,
            rtol=1e-6,
            epsilon=1e-8,
        )


def test_presimulation_events_and_sensitivities(tempdir):
    """Test that presimulation with adjoint sensitivities works
    and test that events are handled during presimulation."""

    from amici.importers.antimony import antimony2amici

    model_name = "test_presim_events2"
    model = antimony2amici(
        """
    some_time = time
    some_time' = 1
    bolus = 1

    k_pre = 3
    k_main = 2
    x = 0
    x' = piecewise(k_pre, time < 0, k_main)

    at time < -1 , t0=false: some_time = some_time + bolus
    """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model.set_timepoints([0, 1, 2])
    edata = ExpData(model)
    edata.t_presim = 2
    solver = model.create_solver()

    # generate artificial data
    rdata = run_simulation(model, solver, edata)
    edata_tmp = ExpData(rdata, 1, 0)
    edata.set_timepoints(np.array(edata_tmp.get_timepoints()) + 0.1)
    edata.set_measurements(edata_tmp.get_measurements())
    edata.set_noise_scales(edata_tmp.get_noise_scales())

    solver.set_sensitivity_order(SensitivityOrder.first)

    for sensi_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_method)
        rdata = run_simulation(model, solver, edata)

        assert rdata.status == AMICI_SUCCESS
        assert_allclose(
            rdata.by_id("some_time"), np.array([0, 1, 2]) + 1.1, atol=1e-14
        )

        model.require_sensitivities_for_all_parameters()
        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-6,
            rtol=1e-6,
            epsilon=1e-8,
        )


def test_steadystate_simulation(model_steadystate_module):
    model = model_steadystate_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 60))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    edata = [ExpData(rdata, 1, 0)]
    edata[0].id = "some condition ID"
    rdata = run_simulations(model, solver, edata)

    assert rdata[0].status == AMICI_SUCCESS
    assert rdata[0].id == edata[0].id

    solver.set_tolerances(rtol=1e-12, atol=1e-12)
    check_derivatives(
        model,
        solver=solver,
        edata=edata[0],
        atol=1e-3,
        rtol=1e-3,
        epsilon=1e-4,
    )

    # Run some additional tests which need a working Model,
    # but don't need precomputed expectations.
    _test_set_parameters_by_dict(model_steadystate_module)


def test_solver_reuse(model_steadystate_module):
    model = model_steadystate_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 60))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    edata = ExpData(rdata, 1, 0)

    for sensi_method in (
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sensi_method)
        rdata1 = run_simulation(model, solver, edata)
        rdata2 = run_simulation(model, solver, edata)

        assert rdata1.status == AMICI_SUCCESS

        for attr in rdata1:
            if "time" in attr or attr == "messages":
                continue

            val1 = getattr(rdata1, attr)
            val2 = getattr(rdata2, attr)
            msg = f"Values for {attr} do not match for sensitivity method {sensi_method}"
            if isinstance(val1, np.ndarray):
                assert_array_equal(val1, val2, err_msg=msg)
            elif isinstance(val1, Number) and np.isnan(val1):
                assert np.isnan(val2)
            else:
                assert val1 == val2, msg


@pytest.fixture(scope="module")
def model_test_likelihoods(tmp_path_factory):
    """Test model for various likelihood functions."""
    # load sbml model
    sbml_file = MODEL_STEADYSTATE_SCALED_XML
    sbml_importer = SbmlImporter(sbml_file)

    # define observation model
    observation_model = [
        MC("o1", formula="x1", noise_distribution="normal"),
        MC("o2", formula="10^x1", noise_distribution="log-normal"),
        MC("o3", formula="10^x1", noise_distribution="log10-normal"),
        MC("o4", formula="x1", noise_distribution="laplace"),
        MC("o5", formula="10^x1", noise_distribution="log-laplace"),
        MC("o6", formula="10^x1", noise_distribution="log10-laplace"),
        MC(
            "o7",
            formula="x1",
            noise_distribution=lambda str_symbol: (
                f"Abs({str_symbol} - m{str_symbol}) / sigma{str_symbol}"
            ),
        ),
    ]

    module_name = "model_test_likelihoods"
    outdir = tmp_path_factory.mktemp(module_name)
    sbml_importer.sbml2amici(
        model_name=module_name,
        output_dir=outdir,
        fixed_parameters=["k0"],
        observation_model=observation_model,
    )

    return amici.import_model_module(
        module_name=module_name, module_path=outdir
    )


def _likelihoods_model_and_edata(model_module):
    """Create model, first-order solver, and data for all observables."""
    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 60, 60))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)

    rdata = model.simulate(solver=solver)
    sigmas = rdata["y"].max(axis=0) * 0.05
    edata = ExpData(rdata, sigmas, [], 1)
    # just make all observables positive since some are logarithmic
    while min(edata.get_measurements()) < 0:
        edata = ExpData(rdata, sigmas, [], 1)
    return model, solver, edata


@skip_on_valgrind
def test_likelihoods_noise_distributions(model_test_likelihoods):
    """Test the noise distributions stored in the generated model."""
    model = model_test_likelihoods.get_model()
    assert model.get_noise_distributions() == [
        NoiseDistribution.normal,
        NoiseDistribution.log_normal,
        NoiseDistribution.log10_normal,
        NoiseDistribution.laplace,
        NoiseDistribution.log_laplace,
        NoiseDistribution.log10_laplace,
        NoiseDistribution.custom,
    ]
    assert all(
        isinstance(nd, NoiseDistribution)
        for nd in model.get_noise_distributions()
    )
    assert model.get_event_noise_distributions() == []
    assert model.get_noise_distribution(5) == NoiseDistribution.log10_laplace
    assert not model.is_quadratic_llh(None)
    with pytest.warns(DeprecationWarning, match="has_quadratic_llh"):
        assert not model.has_quadratic_llh()
    with pytest.warns(DeprecationWarning, match="get_observable_scaling"):
        assert model.get_observable_scaling(2) == ObservableScaling.log10


@skip_on_valgrind
def test_likelihoods(model_test_likelihoods):
    """Test the custom noise distributions used to define cost functions."""
    model, solver, edata = _likelihoods_model_and_edata(model_test_likelihoods)
    rdata = model.simulate(solver=solver, edata=[edata])[0]

    # check if the values make overall sense
    assert np.isfinite(rdata["llh"])
    assert np.all(np.isfinite(rdata["sllh"]))
    assert np.any(rdata["sllh"])

    # check gradient
    for sensi_method in [
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ]:
        solver = model.create_solver()
        solver.set_sensitivity_method(sensi_method)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        check_derivatives(
            model,
            solver=solver,
            edata=edata,
            atol=1e-2,
            rtol=1e-2,
            epsilon=1e-5,
            check_least_squares=False,
        )


@skip_on_valgrind
def test_likelihoods_residuals(model_test_likelihoods):
    """Test that residuals, chi2, and FIM depend on the measured observables.

    They are only computed if all measured observables have
    (log-/log10-)normal noise.
    """
    model, solver, edata = _likelihoods_model_and_edata(model_test_likelihoods)

    # all observables measured
    assert not model.is_quadratic_llh(edata)
    rdata = model.simulate(solver=solver, edata=edata)
    assert rdata.status == AMICI_SUCCESS
    assert not rdata.quadratic_llh
    assert rdata.res is None
    assert rdata.sres is None
    assert rdata.FIM is None
    assert np.isnan(rdata.chi2)

    # only measure the (log-/log10-)normal observables o1-o3
    measurements = np.asarray(edata.get_measurements()).reshape(
        model.nt(), model.nytrue
    )
    measurements[:, 3:] = np.nan
    edata_normal = ExpData(edata)
    edata_normal.set_measurements(measurements.flatten())
    assert model.is_quadratic_llh(edata_normal)
    rdata = model.simulate(solver=solver, edata=edata_normal)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.quadratic_llh
    m, y, sigma = measurements[:, :3], rdata.y[:, :3], rdata.sigmay[:, :3]
    expected_res = np.column_stack(
        [
            (m[:, 0] - y[:, 0]) / sigma[:, 0],
            (np.log(m[:, 1]) - np.log(y[:, 1])) / sigma[:, 1],
            (np.log10(m[:, 2]) - np.log10(y[:, 2])) / sigma[:, 2],
        ]
    )
    res = rdata.res.reshape(model.nt(), model.nytrue)
    assert np.all(expected_res != 0)
    assert_allclose(res[:, :3], expected_res, rtol=1e-12, atol=1e-12)
    assert_array_equal(res[:, 3:], 0)
    assert np.isclose(rdata.chi2, np.sum(expected_res**2), rtol=1e-10)
    assert np.any(rdata.sres)
    assert np.any(rdata.FIM)
    assert_allclose(
        rdata.FIM,
        rdata.sres.T @ rdata.sres,
        rtol=1e-10,
        atol=1e-12 * np.abs(rdata.FIM).max(),
    )

    # residuals mode
    solver_res = solver.clone()
    solver_res.set_return_data_reporting_mode(RDataReporting.residuals)
    rdata_res = model.simulate(solver=solver_res, edata=edata_normal)
    assert rdata_res.status == AMICI_SUCCESS
    assert_allclose(
        rdata_res.res.reshape(model.nt(), model.nytrue)[:, :3],
        expected_res,
        rtol=1e-8,
    )
    assert np.isclose(rdata_res.chi2, np.sum(expected_res**2), rtol=1e-8)

    # check res and sres against finite differences
    solver_fwd = model.create_solver()
    solver_fwd.set_sensitivity_method(SensitivityMethod.forward)
    solver_fwd.set_sensitivity_order(SensitivityOrder.first)
    solver_fwd.set_tolerances(rtol=1e-12, atol=1e-12)
    check_derivatives(
        model,
        solver=solver_fwd,
        edata=edata_normal,
        atol=1e-2,
        rtol=1e-2,
        epsilon=1e-5,
        check_least_squares=True,
    )

    # a single Laplace measurement disables residuals, chi2, and FIM
    measurements[0, 3] = 1.0
    edata_normal.set_measurements(measurements.flatten())
    assert not model.is_quadratic_llh(edata_normal)
    rdata = model.simulate(solver=solver, edata=edata_normal)
    assert rdata.status == AMICI_SUCCESS
    assert not rdata.quadratic_llh
    assert rdata.res is None
    assert np.isnan(rdata.chi2)

    # also in residuals mode
    rdata = model.simulate(solver=solver_res, edata=edata_normal)
    assert rdata.status == AMICI_SUCCESS
    assert rdata.res is None
    assert np.isnan(rdata.chi2)


@skip_on_valgrind
def test_likelihoods_error():
    """Test whether wrong inputs lead to expected errors."""
    sbml_file = MODEL_STEADYSTATE_SCALED_XML
    sbml_importer = SbmlImporter(sbml_file)

    module_name = "test_likelihoods_error"
    outdir = "test_likelihoods_error"
    with pytest.raises(ValueError):
        sbml_importer.sbml2amici(
            model_name=module_name,
            output_dir=outdir,
            fixed_parameters=["k0"],
            observation_model=[
                MC("o1", formula="x1", noise_distribution="nörmal")
            ],
        )


@skip_on_valgrind
@pytest.mark.usefixtures("model_units_module")
def test_units(model_units_module):
    """
    Test whether SBML import works for models using sbml:units annotations.
    """
    model = model_units_module.get_model()
    model.set_timepoints(np.linspace(0, 1, 101))
    solver = model.create_solver()

    rdata = run_simulation(model, solver)
    assert rdata["status"] == AMICI_SUCCESS


@skip_on_valgrind
@pytest.mark.skipif(
    os.name == "nt", reason="Avoid `CERTIFICATE_VERIFY_FAILED` error"
)
@pytest.mark.parametrize("nprocs", [1, 2])
def test_sympy_exp_monkeypatch(tempdir, nprocs, monkeypatch):
    """
    This model contains a removable discontinuity at t=0 that requires
    monkeypatching sympy.Pow._eval_derivative in order to be able to compute
    non-nan sensitivities.

    With ``nprocs=2``, the model is imported in parallel, so that some of
    the derivatives are computed in the worker pool. The workers need the
    same patch (https://github.com/AMICI-dev/AMICI/issues/3735).
    """
    import pooch
    from amici._symbolic.sympy_utils import _shutdown_pool

    downloader = pooch.HTTPDownloader(headers={"User-Agent": "Mozilla/5.0"})

    try:
        model_file = pooch.retrieve(
            url="https://www.biomodels.org/model/download/BIOMD0000000529.2?filename=BIOMD0000000529_url.xml",
            known_hash="md5:c6e0b298397485b93d7acfab80b21fd4",
            downloader=downloader,
        )
    except HTTPError as e:
        # When running on GHA, we might be subject to some rate limiting
        #  or similar. In that case, skip instead of failing.
        if (
            "GITHUB_ACTIONS" in os.environ
            and e.response is not None
            and e.response.status_code in {403, 429, 503}
        ):
            pytest.skip(f"BioModels temporarily unavailable/rate-limited: {e}")
        raise

    importer = SbmlImporter(model_file)
    module_name = f"BIOMD0000000529_np{nprocs}"

    monkeypatch.setenv("AMICI_IMPORT_NPROCS", str(nprocs))
    try:
        importer.sbml2amici(module_name, tempdir)
    finally:
        _shutdown_pool()
    model_module = amici.import_model_module(
        module_name=module_name, module_path=tempdir
    )

    model = model_module.get_model()
    model.set_timepoints(np.linspace(0, 8, 250))
    model.require_sensitivities_for_all_parameters()
    model.set_always_check_finite(True)
    model.set_parameter_scale(
        parameter_scaling_from_int_vector(
            [
                ParameterScaling.none
                if re.match(r"n[0-9]+$", par_id)
                else ParameterScaling.log10
                for par_id in model.get_free_parameter_ids()
            ]
        )
    )

    solver = model.create_solver()
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_sensitivity_order(SensitivityOrder.first)

    rdata = run_simulation(model, solver)

    # print sensitivity-related results
    assert rdata.status == AMICI_SUCCESS
    check_derivatives(model, solver=solver, atol=1e-2, rtol=1e-2, epsilon=1e-3)


def normal_nllh(m, y, sigma):
    return sum(0.5 * (np.log(2 * np.pi * sigma**2) + ((y - m) / sigma) ** 2))


def log_normal_nllh(m, y, sigma):
    return sum(
        0.5
        * (
            np.log(2 * np.pi * sigma**2 * m**2)
            + ((np.log(y) - np.log(m)) / sigma) ** 2
        )
    )


def log10_normal_nllh(m, y, sigma):
    return sum(
        0.5
        * (
            np.log(2 * np.pi * sigma**2 * m**2 * np.log(10) ** 2)
            + ((np.log10(y) - np.log10(m)) / sigma) ** 2
        )
    )


def laplace_nllh(m, y, sigma):
    return sum(np.log(2 * sigma) + np.abs(y - m) / sigma)


def log_laplace_nllh(m, y, sigma):
    return sum(np.log(2 * sigma * m) + np.abs(np.log(y) - np.log(m)) / sigma)


def log10_laplace_nllh(m, y, sigma):
    return sum(
        np.log(2 * sigma * m * np.log(10))
        + np.abs(np.log10(y) - np.log10(m)) / sigma
    )


def custom_nllh(m, y, sigma):
    return sum(np.abs(m - y) / sigma)


def _test_set_parameters_by_dict(model_module):
    """Test setting parameter via id/name => value dicts"""
    model = model_module.get_model()
    old_parameter_values = model.get_free_parameters()
    free_parameter_ids = model.get_free_parameter_ids()
    change_par_id = free_parameter_ids[-1]
    new_par_val = 0.1234
    old_par_val = model.get_free_parameter_by_id(change_par_id)

    assert model.get_free_parameter_by_id(change_par_id) != new_par_val
    model.set_free_parameter_by_id({change_par_id: new_par_val})
    assert model.get_free_parameter_by_id(change_par_id) == new_par_val
    # reset and check we are back to original
    model.set_free_parameter_by_id(change_par_id, old_par_val)
    assert model.get_free_parameters() == old_parameter_values

    # Same for by-name
    parameter_names = model.get_free_parameter_names()
    change_par_name = parameter_names[-1]
    model.set_free_parameter_by_name({change_par_name: new_par_val})
    assert model.get_free_parameter_by_name(change_par_name) == new_par_val
    model.set_free_parameter_by_name(change_par_name, old_par_val)
    assert model.get_free_parameters() == old_parameter_values


@skip_on_valgrind
@pytest.mark.parametrize("extract_cse", [True, False])
def test_code_gen_uses_cse(extract_cse, tempdir):
    """Check that code generation honors AMICI_EXTRACT_CSE"""
    old_environ = os.environ.copy()
    try:
        os.environ["AMICI_EXTRACT_CSE"] = str(extract_cse)
        sbml_importer = SbmlImporter(MODEL_STEADYSTATE_SCALED_XML)
        model_name = "test_code_gen_uses_cse"
        sbml_importer.sbml2amici(
            model_name=model_name,
            compile=False,
            generate_sensitivity_code=False,
            output_dir=tempdir,
        )
        xdot = Path(tempdir, "xdot.cpp").read_text()
        assert ("amici_cse_0_ = " in xdot) == extract_cse
    finally:
        os.environ = old_environ


@skip_on_valgrind
def test_code_gen_uses_lhs_symbol_ids(tempdir):
    """Check that code generation uses symbol IDs instead of plain array
    indices"""
    sbml_importer = SbmlImporter(MODEL_STEADYSTATE_SCALED_XML)
    model_name = "test_code_gen_uses_lhs_symbol_ids"
    sbml_importer.sbml2amici(
        model_name=model_name,
        compile=False,
        generate_sensitivity_code=False,
        output_dir=tempdir,
    )
    dwdx = Path(tempdir, "dwdx.cpp").read_text()
    assert "dobservable_x1_dx1_ = " in dwdx


@skip_on_valgrind
def test_hardcode_parameters():
    """Test hardcoding parameters."""
    sbml_doc, sbml_model = simple_sbml_model()
    sbml_importer = SbmlImporter(sbml_source=sbml_model, from_file=False)
    r = sbml_model.createRateRule()
    r.setVariable("S1")
    r.setFormula("p1")
    assert sbml_model.getParameter("p1").getValue() != 0

    ode_model = sbml_importer._build_ode_model()
    assert str(ode_model.free_parameters()) == "[p1]"
    assert ode_model.differential_states()[0].get_dt().name == "p1"

    ode_model = sbml_importer._build_ode_model(
        fixed_parameters=[],
        hardcode_symbols=["p1"],
    )
    assert str(ode_model.free_parameters()) == "[]"
    assert (
        ode_model.differential_states()[0].get_dt()
        == sbml_model.getParameter("p1").getValue()
    )

    with pytest.raises(ValueError):
        sbml_importer._build_ode_model(
            # mutually exclusive
            fixed_parameters=["p1"],
            hardcode_symbols=["p1"],
        )


@skip_on_valgrind
def test_placeholder_parameters():
    """Test that only declared placeholders become noise or observable
    parameters."""
    sbml = antimony2sbml(
        "species A = 1; A' = -k * A; k = 0.1; E1: at A < 0.5: k = 0.2"
    )
    formulas = {
        "obs_a": {
            "formula": "observableParameter1 * A",
            "sigma": "noiseParameter1 + noiseParameter2 * obs_a",
        },
        "obs_b": {
            "formula": "observableParameter1 + observableParameter2 * A",
            "sigma": "noiseParameter1",
        },
    }
    observation_model = [
        MC(
            "obs_a",
            **formulas["obs_a"],
            observable_placeholders=["observableParameter1"],
            noise_placeholders=["noiseParameter2", "noiseParameter1"],
        ),
        # placeholders may be shared between channels
        MC(
            "obs_b",
            **formulas["obs_b"],
            observable_placeholders=[
                "observableParameter1",
                "observableParameter2",
            ],
            noise_placeholders=["noiseParameter1"],
        ),
    ]

    de_model = SbmlImporter(sbml, from_file=False)._build_ode_model(
        observation_model=observation_model,
    )
    noise_parameters = [p.get_sym() for p in de_model.noise_parameters()]
    observable_parameters = [
        p.get_sym() for p in de_model.observable_parameters()
    ]
    # no duplicates, in order of first declaration
    assert noise_parameters == [
        symbol_with_assumptions("noiseParameter2"),
        symbol_with_assumptions("noiseParameter1"),
    ]
    assert observable_parameters == [
        symbol_with_assumptions("observableParameter1"),
        symbol_with_assumptions("observableParameter2"),
    ]
    # the formulas refer to the very same symbols
    assert observable_parameters[0] in (
        de_model.observables()[0].get_val().free_symbols
    )
    assert set(observable_parameters) <= (
        de_model.observables()[1].get_val().free_symbols
    )
    assert set(noise_parameters) <= (
        de_model.sigma_ys()[0].get_val().free_symbols
    )

    # no name-based detection
    with pytest.raises(ValueError, match="unknown symbols"):
        SbmlImporter(sbml, from_file=False)._build_ode_model(
            observation_model=[
                MC(obs_id, **obs_formulas)
                for obs_id, obs_formulas in formulas.items()
            ],
        )

    # not supported for event observables and for the SUNDIALS backend
    with pytest.raises(NotImplementedError, match="time-resolved"):
        SbmlImporter(sbml, from_file=False)._build_ode_model(
            observation_model=[
                MC(
                    "obs_z",
                    formula="observableParameter1 * A",
                    event_id="E1",
                    observable_placeholders=["observableParameter1"],
                )
            ],
        )
    with pytest.raises(NotImplementedError, match="sbml2jax"):
        SbmlImporter(sbml, from_file=False).sbml2amici(
            model_name="test_placeholder_parameters",
            observation_model=observation_model,
        )
    # for JAX, placeholders are bound by the index in their identifier
    with pytest.raises(ValueError, match="Invalid placeholder identifier"):
        SbmlImporter(sbml, from_file=False).sbml2jax(
            model_name="test_placeholder_parameters",
            observation_model=[
                MC(
                    "obs_a",
                    formula="scaling * A",
                    observable_placeholders=["scaling"],
                )
            ],
        )
    with pytest.raises(ValueError, match="contiguous"):
        SbmlImporter(sbml, from_file=False).sbml2jax(
            model_name="test_placeholder_parameters",
            observation_model=[
                MC(
                    "obs_a",
                    formula="observableParameter2 * A",
                    observable_placeholders=["observableParameter2"],
                )
            ],
        )
    # placeholders must not collide with model entities
    with pytest.raises(ValueError, match="already used"):
        SbmlImporter(sbml, from_file=False)._build_ode_model(
            observation_model=[
                MC("obs_a", formula="k * A", observable_placeholders=["k"])
            ],
        )


def test_constraints(tempdir):
    """Test non-negativity constraint handling."""
    from amici.importers.antimony import antimony2amici

    ant_model = """
    model test_non_negative_species
        species A = 10
        species B = 0
        # R1: A => B; k1f * sqrt(A)
        R1: A => B; k1f * max(0, A)
        k1f = 1e10
    end
    """
    module_name = "test_non_negative_species"
    antimony2amici(
        ant_model,
        model_name=module_name,
        output_dir=tempdir,
        compute_conservation_laws=False,
    )
    model_module = amici.import_model_module(
        module_name=module_name, module_path=tempdir
    )
    amici_model = model_module.get_model()
    amici_model.set_timepoints(np.linspace(0, 100, 200))
    amici_solver = amici_model.create_solver()
    rdata = run_simulation(amici_model, amici_solver)
    assert rdata.status == AMICI_SUCCESS
    # should be non-negative in theory, but is expected to become negative
    #  in practice
    assert np.any(rdata.x < 0)

    amici_solver.set_relative_tolerance(1e-13)
    amici_solver.set_constraints(
        [Constraint.non_negative, Constraint.non_negative]
    )
    rdata = run_simulation(amici_model, amici_solver)
    assert rdata.status == AMICI_SUCCESS
    assert np.all(rdata.x >= 0)
    assert np.all(
        np.sum(rdata.x, axis=1) - np.sum(rdata.x[0])
        < max(
            np.sum(rdata.x[0]) * amici_solver.get_relative_tolerance(),
            amici_solver.get_absolute_tolerance(),
        )
    )


@skip_on_valgrind
def test_import_same_model_name(tempdir):
    """Test for error when loading a model with the same extension name as an
    already loaded model."""
    from amici.importers.antimony import antimony2amici

    # create three versions of a toy model with different parameter values
    #  to detect which model was loaded
    ant_model_1 = """
    model test_same_extension_error
        species A = 0
        p = 1
        A' = p
    end
    """
    ant_model_2 = ant_model_1.replace("1", "2")
    ant_model_3 = ant_model_1.replace("1", "3")

    module_name = "test_same_extension"
    outdir_1 = Path(tempdir, "model_1")
    outdir_2 = Path(tempdir, "model_2")

    # import the first two models, with the same name,
    #  but in different location (this is now supported)
    antimony2amici(
        ant_model_1,
        model_name=module_name,
        output_dir=outdir_1,
        compute_conservation_laws=False,
    )

    antimony2amici(
        ant_model_2,
        model_name=module_name,
        output_dir=outdir_2,
        compute_conservation_laws=False,
    )

    model_module_1 = import_model_module(
        module_name=module_name, module_path=outdir_1
    )
    assert model_module_1.get_model().get_free_parameters()[0] == 1.0

    # no error if the same model is loaded again without changes on disk
    model_module_1b = import_model_module(
        module_name=module_name, module_path=outdir_1
    )
    # downside: the modules will compare as different
    assert (model_module_1 == model_module_1b) is False
    assert model_module_1.__file__ == model_module_1b.__file__
    assert model_module_1b.get_model().get_free_parameters()[0] == 1.0

    model_module_2 = import_model_module(
        module_name=module_name, module_path=outdir_2
    )
    assert model_module_1.get_model().get_free_parameters()[0] == 1.0
    assert model_module_2.get_model().get_free_parameters()[0] == 2.0

    # import the third model, with the same name and location as the second
    #  model -- this is not supported, because there is some caching at
    #  the C level we cannot control (or don't know how to)

    # On Windows, this will give "permission denied" when building the
    #  extension, because we cannot delete a shared library that is in use

    if sys.platform == "win32":
        return

    with pytest.warns(Warning, match="in the same location"):
        antimony2amici(
            ant_model_3,
            model_name=module_name,
            output_dir=outdir_2,
        )

    with pytest.warns(Warning, match="in the same location"):
        import_model_module(module_name=module_name, module_path=outdir_2)

    # this should not affect the previously loaded models
    assert model_module_1.get_model().get_free_parameters()[0] == 1.0
    assert model_module_2.get_model().get_free_parameters()[0] == 2.0

    # test that we can still import the model classically if we wanted to:
    with amici.set_path(outdir_1):
        import test_same_extension as model_module_1c  # noqa: F401

        assert model_module_1c.get_model().get_free_parameters()[0] == 1.0
        assert model_module_1c.get_model().module is model_module_1c


@pytest.mark.parametrize(
    "model_name", ["x0", "Xdot", "main", "generic_model", "swig"]
)
def test_model_name_of_generated_file(tempdir, model_name):
    """Model names must not be names of generated files or directories."""
    from amici.importers.antimony import antimony2amici

    with pytest.raises(ValueError, match="generated source file"):
        antimony2amici(
            "x = 1; x' = -x",
            model_name=model_name,
            output_dir=tempdir,
            compile=False,
        )


@skip_on_valgrind
def test_regression_2642(tempdir):
    sbml_file = Path(__file__).parent / "sbml_models" / "regression_2642.xml"
    sbml_importer = SbmlImporter(sbml_file)
    model_name = "regression_2642"
    sbml_importer.sbml2amici(
        model_name=model_name,
        output_dir=tempdir,
    )
    module = amici.import_model_module(
        module_name=model_name, module_path=tempdir
    )
    model = module.get_model()
    solver = model.create_solver()
    model.set_timepoints(np.linspace(0, 1, 3))
    r = run_simulation(model, solver)
    assert (
        len(np.unique(r.w[:, model.get_expression_ids().index("binding")]))
        == 1
    )


@skip_on_valgrind
def test_regression_2700(tempdir):
    """Check comparison operators."""
    from amici.importers.antimony import antimony2amici

    model_name = "regression_2700"
    antimony2amici(
        """
    # we need some differential state, otherwise import will currently fail
    x = 0
    x' = 0

    a = 1
    # condition is always true, so `p` should be 1
    p := piecewise(1, a >= 1 && a <= 1, 0)
    """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)
    model = model_module.get_model()
    model.set_timepoints([0, 1, 2])
    rdata = model.simulate()

    assert np.all(rdata.by_id("p") == [1, 1, 1])


def test_heaviside_init_values_and_bool_to_float_conversion(tempdir):
    """
    Test that Boolean expressions are properly converted in a float context.

    FIXME: Test that Heavisides for Boolean / piecewise functions use a correct
    initial value. https://github.com/AMICI-dev/AMICI/issues/2724
    """
    from amici.importers.antimony import antimony2amici

    model_name = "test_bool2float"
    antimony2amici(
        """
    # https://github.com/AMICI-dev/AMICI/issues/2717
    a := 2 * (time >= t_a)  # TODO: change '>=' to '>' to trigger gh-2724
    b := time >= t_b

    # to trigger at t_0, to test for proper root function initial value
    #  see https://github.com/AMICI-dev/AMICI/issues/2724
    t_a = 0
    # we need some differential state, otherwise root-finding won't work
    t_a' = 0

    # trigger after t_0
    t_b = 1
    """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()
    model.set_timepoints([0, 1, 2])
    rdata = model.simulate()

    assert np.all(rdata.by_id("a") == np.array([2, 2, 2])), rdata.by_id("a")
    assert np.all(rdata.by_id("b") == np.array([0, 1, 1])), rdata.by_id("b")


@skip_on_valgrind
def test_t0(tempdir):
    """Test that a custom initial time for the simulation is applied correctly
    during species initialization."""
    from amici.importers.antimony import antimony2amici

    model_name = "test_t0"
    antimony2amici(
        """
        my_time = time
        my_time' = 1
    """,
        model_name=model_name,
        output_dir=tempdir,
    )

    model_module = import_model_module(model_name, tempdir)

    model = model_module.get_model()
    model.set_timepoints([2])
    model.set_t0(2)

    solver = model.create_solver()
    rdata = run_simulation(model, solver)
    assert rdata.x == [[2.0]], rdata.x


@skip_on_valgrind
def test_contains_periodic_subexpression():
    """Test that periodic subexpressions are detected."""
    from amici.importers.utils import contains_periodic_subexpression as cps

    t = sp.Symbol("t")

    assert cps(t, t) is False
    assert cps(sp.sin(t), t) is True
    assert cps(sp.cos(t), t) is True
    assert cps(t + sp.sin(t), t) is True


@skip_on_valgrind
@pytest.mark.parametrize("compute_conservation_laws", [True, False])
def test_time_dependent_initial_assignment(compute_conservation_laws: bool):
    """Check that dynamic expressions for initial assignments are only
    evaluated at t=t0."""
    from amici.importers.antimony import antimony2sbml
    from amici.importers.sbml import splines
    from amici.importers.utils import amici_time_symbol

    ant_model = """
    x1' = 1
    x1 = p0
    p0 = 1
    p1 = x1
    x2 := x1
    p2 = x2
    spline1 = 0 # replaced by actual spline below
    x3' = 0
    x3 = spline1
    """
    sbml_str = antimony2sbml(ant_model)
    sbml_reader = libsbml.SBMLReader()
    sbml_document = sbml_reader.readSBMLFromString(sbml_str)
    sbml_model = sbml_document.getModel()

    spline = splines.CubicHermiteSpline(
        sbml_id="spline1",
        nodes=[0, 1, 2],
        values_at_nodes=[3, 4, 5],
    )
    spline.add_to_sbml_model(sbml_model)
    sbml_model.getElementBySId("spline1").setConstant(False)

    si = SbmlImporter(sbml_model, from_file=False)
    de_model = si._build_ode_model(
        observation_model=[
            MC("obs_p1", formula="p1"),
            MC("obs_p2", formula="p2"),
        ],
        compute_conservation_laws=compute_conservation_laws,
    )
    # "species", because the initial assignment expression is time-dependent
    assert (
        symbol_with_assumptions("p2") in si._symbols[SymbolId.SPECIES].keys()
    )
    # "species", because differential state
    assert (
        symbol_with_assumptions("x1") in si._symbols[SymbolId.SPECIES].keys()
    )

    assert "p0" in [p.get_id() for p in de_model.free_parameters()]
    assert "p1" not in [p.get_id() for p in de_model.free_parameters()]
    assert "p2" not in [p.get_id() for p in de_model.free_parameters()]

    assert list(de_model.sym("x_rdata")) == [
        symbol_with_assumptions("p2"),
        symbol_with_assumptions("x1"),
        symbol_with_assumptions("x3"),
    ]
    assert list(de_model.eq("x0")) == [
        symbol_with_assumptions("p0"),
        symbol_with_assumptions("p0"),
        amici_time_symbol * 1.0 + 3.0,
    ]


@skip_on_valgrind
def test_initial_assignment_parameter_not_constant_folded():
    """Regression test for #3214.

    A parameter that both carries an ``initialAssignment`` with a
    dependency-free (numeric) right-hand side and defines a species' initial
    condition must not be constant-folded out of ``x0``. Such a parameter is
    still offered as a free (differentiable) parameter, so folding its value
    into ``x0`` would silently return a zero sensitivity for it.

    This is the shape antimony produces for every parameter assignment whose
    right-hand side is a compound expression (e.g. ``init_STAT = 10^0`` in
    ``jakstat_adjoint``).
    """
    # `X0 = 6 * 1` is a compound expression, so antimony emits it as an
    # initial assignment on the parameter X0 (a bare literal would not).
    sbml_str = antimony2sbml("""
        model test_ia_not_folded
            species X;
            X = X0;
            X0 = 6 * 1;
            k = 0.33;
            degradation: X -> ; k * X;
        end
    """)
    sbml_importer = SbmlImporter(sbml_source=sbml_str, from_file=False)
    # The test only exercises the bug if X0 actually carries an initial
    # assignment; guard against a future antimony/libSBML folding `6 * 1` to a
    # plain value, which would silently turn this into a false negative.
    assert sbml_importer.sbml_model.getInitialAssignment("X0") is not None

    de_model = sbml_importer._build_ode_model()

    # X0 is offered as a differentiable free parameter ...
    assert "X0" in [p.get_id() for p in de_model.free_parameters()]
    # ... so x0 must retain the symbolic dependence on it rather than folding
    # in its nominal value.
    (x0_x,) = de_model.eq("x0")
    assert x0_x == symbol_with_assumptions("X0")
    assert sp.diff(x0_x, symbol_with_assumptions("X0")) == 1


@skip_on_valgrind
def test_dae_forward_sensitivities_default_tolerances(tempdir):
    """Forward sensitivities of a DAE with consistent initial values.

    `IDACalcIC` used to fail to converge for this model with the default
    sensitivity tolerances.
    """
    ant_model = """
    model dae_fsa_calcic
        const k = 0.5, p = 2, q = 0.3
        x = 1; y = 2
        x' = -k * y + q
        0 = y - p * x
    end
    """
    module_name = "dae_fsa_calcic"
    SbmlImporter(antimony2sbml(ant_model), from_file=False).sbml2amici(
        module_name, tempdir
    )
    model = import_model_module(module_name, tempdir).get_model()
    t = np.linspace(0, 5, 6)
    model.set_timepoints(t)
    model.set_parameter_list([model.get_free_parameter_ids().index("k")])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS

    # x = c + (1 - c) * exp(-a * t), y = p * x, with a = k * p, c = q / a
    k, p, q = 0.5, 2, 0.3
    a, c = k * p, q / (k * p)
    dx_da = c / a * (np.exp(-a * t) - 1) - (1 - c) * t * np.exp(-a * t)
    dx_dk = p * dx_da
    assert np.all(np.abs(dx_dk[1:]) > 0.1)
    assert_allclose(
        rdata.sx[:, 0, :],
        np.column_stack([dx_dk, p * dx_dk]),
        rtol=1e-5,
        atol=1e-8,
    )


def _algebraic_rule_model(algebraic_rules: list[str]) -> str:
    """SBML model with `x' = -k * x` and the given algebraic rules.

    Built with libsbml instead of antimony, as the overdetermined test case
    is invalid SBML, which antimony 3.1 rejects, whereas antimony 3.2
    accepts it.
    """
    doc = libsbml.SBMLDocument(3, 2)
    model = doc.createModel()
    for par_id, value, constant in [
        ("k", 0.5, True),
        ("p", 2, False),
        ("x", 1, False),
        ("y", 2, False),
        ("z", 0.5, False),
        ("w", 0.5, False),
    ]:
        par = model.createParameter()
        par.setId(par_id)
        par.setValue(value)
        par.setConstant(constant)
    rule = model.createRateRule()
    rule.setVariable("x")
    rule.setMath(libsbml.parseL3Formula("-k * x"))
    for formula in algebraic_rules:
        model.createAlgebraicRule().setMath(libsbml.parseL3Formula(formula))
    return libsbml.writeSBMLToString(doc)


@skip_on_valgrind
@pytest.mark.parametrize(
    "algebraic_rules",
    [
        # underdetermined: `p` is not constant
        ["y - p * x"],
        # structurally singular (overdetermined, invalid SBML):
        # two rules for `y`, one for `z` and `w`
        ["y - x", "y - 2 * x", "z + w - x"],
    ],
    ids=["underdetermined", "singular"],
)
def test_algebraic_rules_not_determined(algebraic_rules):
    """Test that import fails if algebraic rules don't determine all
    variables."""
    sbml_importer = SbmlImporter(
        _algebraic_rule_model(algebraic_rules), from_file=False
    )
    with pytest.raises(
        SBMLException, match="algebraic rules do not determine"
    ):
        sbml_importer._build_ode_model()


@skip_on_valgrind
def test_chained_initial_assignment_parameter_not_constant_folded():
    """Regression test for #3214 (chained-parameter variant).

    ``X0`` is defined via an initial assignment referencing another parameter
    ``X1`` whose own initial assignment has a dependency-free (numeric)
    right-hand side. The dependence of the initial condition on ``X1`` must be
    retained rather than folded into ``X1``'s nominal value while parameters
    are being classified.
    """
    sbml_str = antimony2sbml("""
        model test_chained_ia_not_folded
            species X;
            X = X0;
            X0 = X1;
            X1 = 5 * 1;
            k = 0.33;
            degradation: X -> ; k * X;
        end
    """)
    sbml_importer = SbmlImporter(sbml_source=sbml_str, from_file=False)
    assert sbml_importer.sbml_model.getInitialAssignment("X0") is not None
    assert sbml_importer.sbml_model.getInitialAssignment("X1") is not None

    de_model = sbml_importer._build_ode_model()

    # X1 remains the differentiable free parameter; X0 becomes an expression
    # for it rather than an independent, constant-folded parameter.
    free_parameter_ids = [p.get_id() for p in de_model.free_parameters()]
    assert "X1" in free_parameter_ids
    assert "X0" not in free_parameter_ids

    (x0_x,) = de_model.eq("x0")
    assert x0_x == symbol_with_assumptions("X1")
    assert sp.diff(x0_x, symbol_with_assumptions("X1")) == 1


@pytest.fixture(scope="session")
def dae_model_module(tmp_path_factory):
    """A DAE model with an algebraic state that enters the differential
    equation.

    Free parameters ``k``, ``p``, ``q``, fixed parameters ``x0``, ``r``,
    observables ``obs_x``, ``obs_y``.
    """
    sbml_str = antimony2sbml("""
        model dae_shared
            const k = 0.5, p = 2, q = 0.3, x0 = 1, r = 1
            x = x0; y = 2
            x' = -k * y + q
            0 = y - r * p * x
        end
    """)
    model_name = "dae_shared"
    outdir = tmp_path_factory.mktemp(model_name)
    SbmlImporter(sbml_str, from_file=False).sbml2amici(
        model_name,
        outdir,
        fixed_parameters=["x0", "r"],
        observation_model=[
            MC("obs_x", formula="x"),
            MC("obs_y", formula="y"),
        ],
    )
    return import_model_module(model_name, outdir)


def _dae_model_edata(model, observable_ids, value):
    """Create ExpData for `dae_model_module`.

    Measurements are `value` for the given observables and NaN for the
    others.
    """
    measured = [oid in observable_ids for oid in model.get_observable_ids()]
    measurements = np.tile(np.where(measured, value, np.nan), model.nt())
    edata = ExpData(model)
    edata.set_measurements(measurements)
    edata.set_noise_scales(np.ones_like(measurements))
    return edata


@skip_on_valgrind
def test_dae_adjoint_sensitivities_observed_algebraic_state(
    dae_model_module,
):
    """Test adjoint sensitivities of a DAE with a measured algebraic
    state."""
    model = dae_model_module.get_model()
    t = np.linspace(0, 5, 11)
    model.set_timepoints(t)
    model.set_parameter_scale(ParameterScaling.none)
    edata = _dae_model_edata(model, ["obs_y"], 1.0)

    sllh = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        sllh[method] = rdata.sllh

    # all parameters have an effect
    assert np.all(np.abs(sllh[SensitivityMethod.forward]) > 1e-2)
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


@skip_on_valgrind
def test_initial_assignment_fixed_parameter_not_constant_folded():
    """Regression test for #3214 (fixed-parameter variant).

    The same constant-folding must be avoided for a fixed (constant)
    parameter: even though it is excluded from sensitivity analysis, its
    symbol must be retained in ``x0`` so that changing the constant still
    moves the initial condition, rather than being baked in as a literal.
    """
    sbml_str = antimony2sbml("""
        model test_ia_not_folded_fixed
            species X;
            X = X0;
            X0 = 6 * 1;
            k = 0.33;
            degradation: X -> ; k * X;
        end
    """)
    sbml_importer = SbmlImporter(sbml_source=sbml_str, from_file=False)
    assert sbml_importer.sbml_model.getInitialAssignment("X0") is not None

    de_model = sbml_importer._build_ode_model(fixed_parameters=["X0"])

    assert "X0" in [p.get_id() for p in de_model.fixed_parameters()]
    assert "X0" not in [p.get_id() for p in de_model.free_parameters()]
    (x0_x,) = de_model.eq("x0")
    assert x0_x == symbol_with_assumptions("X0")


@skip_on_valgrind
def test_dae_reinitialization_after_preequilibration(dae_model_module):
    """Test that algebraic states and their sensitivities are consistent
    with the re-initialized differential states after pre-equilibration or
    presimulation."""
    model = dae_model_module.get_model()
    assert model.get_state_ids() == ("x", "y")
    model.set_timepoints([0.0, 1.0, 2.0])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    edata_ref = ExpData(model)
    # x0, r
    edata_ref.fixed_parameters = [1.0, 1.0]
    rdata_ref = run_simulation(model, solver, edata_ref)
    assert rdata_ref.status == AMICI_SUCCESS
    assert_allclose(rdata_ref.x[0], [1.0, 2.0])
    # d(x, y)(t=0)/d(k, p, q)
    assert_allclose(rdata_ref.sx[0], [[0, 0], [0, 1], [0, 0]], atol=1e-12)

    for pre in ("preequilibration", "presimulation"):
        edata = ExpData(edata_ref)
        if pre == "preequilibration":
            edata.fixed_parameters_pre_equilibration = [0.8, 1.0]
        else:
            edata.fixed_parameters_presimulation = [0.8, 1.0]
            edata.t_presim = 2.0
        edata.reinitialize_fixed_parameter_initial_states = True
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, pre
        assert_allclose(rdata.x, rdata_ref.x, rtol=1e-6, err_msg=pre)
        assert_allclose(
            rdata.sx, rdata_ref.sx, rtol=1e-6, atol=1e-8, err_msg=pre
        )


@skip_on_valgrind
def test_dae_fixed_parameters_changed_after_presimulation(dae_model_module):
    """Test that algebraic states and their sensitivities are consistent
    with the fixed parameters of the main simulation after
    pre-equilibration or presimulation without re-initialization."""
    model = dae_model_module.get_model()
    assert model.get_state_ids() == ("x", "y")
    assert model.get_free_parameter_ids() == ("k", "p", "q")
    model.set_timepoints([0.0, 1.0])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    p, r = 2, 3
    for pre in ("preequilibration", "presimulation"):
        edata = ExpData(model)
        # x0, r
        edata.fixed_parameters = [1.0, r]
        if pre == "preequilibration":
            edata.fixed_parameters_pre_equilibration = [1.0, 1.0]
        else:
            edata.fixed_parameters_presimulation = [1.0, 1.0]
            edata.t_presim = 2.0
        edata.reinitialize_fixed_parameter_initial_states = False
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, pre
        x, y = rdata.x.T
        sx, sy = rdata.sx[:, :, 0], rdata.sx[:, :, 1]
        # y = r * p * x
        assert_allclose(y, r * p * x, rtol=1e-6, err_msg=pre)
        assert np.all(np.abs(sx) > 0.05), pre
        sy_expected = r * p * sx
        sy_expected[:, 1] += r * x
        assert_allclose(sy, sy_expected, rtol=1e-6, err_msg=pre)


@skip_on_valgrind
def test_chained_initial_assignment_parameter_stays_expression():
    """A chain of parameter initial assignments must not create states.

    ``c`` is defined via an initial assignment referencing ``q``, which is
    itself an expression. Since expressions may depend on other expressions,
    ``c`` is representable as an expression too, and must not be turned into a
    constant state (which would needlessly inflate the state vector, as it did
    for ``C2ss``/``C3ss`` in the ``calvetti`` test model).
    """
    sbml_str = antimony2sbml("""
        model test_chained_ia_stays_expression
            species X;
            X = 1;
            kf = 0.5;
            q = 1 - kf;
            c = 2 / (q - 0.25 * kf);
            k = 0.33;
            degradation: X -> ; k * c * X;
        end
    """)
    sbml_importer = SbmlImporter(sbml_source=sbml_str, from_file=False)
    assert sbml_importer.sbml_model.getInitialAssignment("q") is not None
    assert sbml_importer.sbml_model.getInitialAssignment("c") is not None

    de_model = sbml_importer._build_ode_model()

    # only X is a state; q and c are expressions
    assert [s.get_id() for s in de_model.states()] == ["X"]
    expression_ids = [e.get_id() for e in de_model.expressions()]
    assert "q" in expression_ids
    assert "c" in expression_ids


@skip_on_valgrind
def test_initial_assignment_reading_event_target(tempdir):
    """Regression test for #3506.

    Initial assignments referencing event-assigned parameters or compartments
    must use their initial values, and must not follow later changes.
    """
    model = antimony2sbml("""
        model ia_event_target
            compartment c = 1, c_ev = 1, c_ia;
            k = 1;
            a = 1;
            p = 2 * k * a;
            const cf;
            cf = k;
            c_ia = k * a;
            q = c_ev * a;
            p_sr = sr / a;
            # B' = cf * 1, D' = sr * sr
            substanceOnly species B in c, D in c;
            B = 0;
            D = 0;
            B.conversionFactor = cf;
            R1: -> B; 1;
            R2: -> sr D; sr;
            sr = k * a;
            E: at time >= 1: k = 5, c_ev = 5;
        end
    """)

    module_name = "ia_event_target"
    SbmlImporter(model, from_file=False).sbml2amici(
        module_name,
        tempdir,
        observation_model=[
            MC(id_=f"obs_{x}", formula=x) for x in ("k", "p", "c_ia", "q", "D")
        ],
    )
    amici_model = import_model_module(module_name, tempdir).get_model()
    # determined by the event target, so not free parameters
    assert set(amici_model.get_free_parameter_ids()) == {"a"}
    t = np.array([0, 0.5, 2, 3])
    amici_model.set_timepoints(t)
    amici_model.set_parameter_list(
        [amici_model.get_free_parameter_ids().index("a")]
    )
    solver = amici_model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(amici_model, solver)
    assert rdata.status == AMICI_SUCCESS

    # `k` and `c_ev` change at t=1, everything else uses their initial values
    assert_allclose(rdata.by_id("obs_k"), [1, 1, 5, 5])
    assert_allclose(rdata.by_id("obs_p"), 2)
    assert_allclose(rdata.by_id("obs_c_ia"), 1)
    assert_allclose(rdata.by_id("obs_q"), 1)
    # conversion factor `cf` and `sr` remain 1
    assert_allclose(rdata.by_id("B"), t, rtol=1e-6)
    assert_allclose(rdata.by_id("D"), t, rtol=1e-6)
    # sensitivities w.r.t. `a` must not follow the event either
    # (D = a^2 * t)
    assert_allclose(
        rdata.sy[:, 0, :],
        np.column_stack(
            [np.zeros_like(t), *[np.full_like(t, x) for x in (2, 1, 1)], 2 * t]
        ),
        rtol=1e-6,
        atol=1e-8,
    )


def test_initial_assignment_reading_rate_rule_compartment():
    """Test initial assignments referencing rate-rule targets.

    Regression test for #3620.
    """
    sbml_importer = SbmlImporter(
        antimony2sbml("""
            model test_ia_rate_rule_compartment
                compartment c = 2;
                c' = 1;
                species S in c;
                S = 3 * c;
                p = 2 * c;
                y := p;
                k = 1;
                k' = 1;
                at time >= 1: k = 5;
                p2 = 2 * k;
                y2 := p2;
            end
        """),
        from_file=False,
    )
    for ia_target in ("S", "p", "p2"):
        assert (
            sbml_importer.sbml_model.getInitialAssignment(ia_target)
            is not None
        )
    # a rate-rule target that is also an event target can be read by
    # fixed parameters
    de_model = sbml_importer._build_ode_model(fixed_parameters=["p2"])
    x0 = dict(
        zip(
            [str(x) for x in de_model.sym("x_rdata")],
            de_model.eq("x0"),
            strict=True,
        )
    )
    assert float(x0["c"]) == 2
    assert float(x0["S"]) == 6
    values = {
        q.get_id(): q.get_val()
        for q in (
            *de_model.free_parameters(),
            *de_model.fixed_parameters(),
            *de_model.expressions(),
        )
    }
    assert float(values["p"]) == 4
    assert float(values["p2"]) == 2
    assert "p2" in {q.get_id() for q in de_model.fixed_parameters()}


def test_initial_assignment_reading_event_target_symbolic():
    """Test indirect references to event targets in initial assignments."""
    sbml_str = antimony2sbml("""
        model test_ia_event_target_symbolic
            a = 1;
            k = 1 * a;
            compartment C = 2;
            at time >= 1: k = 5, C = 4;
            p = 2 * k;
            species S;
            S = k;
            q = 2 * S;
            S' = 0;
            species T in C;
            T = 3;
            r = 2 * T;
            species U in C;
            U = 3;
            u = 2 * U;
            # stoichiometry with initial assignment referencing `C`, and `v`
            # referencing the reaction rate depending on it
            species W;
            W = 0;
            J1: -> sr W; sr;
            sr = C;
            v = J1;
            compartment C2;
            C2 = sr;
            species X in C2;
            X = 3;
            w = X;
        end
    """)
    sbml_model = libsbml.SBMLReader().readSBMLFromString(sbml_str).getModel()
    # initial concentration of an amount-based species: initial amount
    # depends on the event-assigned compartment `C`, for `X` via `C2 = sr`
    # (not expressible in Antimony)
    for species_id in ("T", "X"):
        sbml_model.getSpecies(species_id).setHasOnlySubstanceUnits(True)
    for ia_target in ("k", "p", "S", "q", "r", "u", "sr", "v", "C2"):
        assert sbml_model.getInitialAssignment(ia_target) is not None
    for species_id in ("T", "U", "X"):
        assert sbml_model.getSpecies(species_id).isSetInitialConcentration()

    de_model = SbmlImporter(sbml_model, from_file=False)._build_ode_model()
    a = symbol_with_assumptions("a")
    expressions = {e.get_id(): e.get_val() for e in de_model.expressions()}
    # initial value of `k`, not `k`
    assert sp.simplify(expressions["p"] - 2 * a) == 0
    assert sp.simplify(expressions["q"] - 2 * a) == 0
    assert float(expressions["r"]) == 12
    assert float(expressions["v"]) == 2
    assert float(expressions["w"]) == 6
    # determined by event targets, therefore not free parameters,
    # except for `u`, which does not depend on `C`
    free_parameters = {
        p.get_id(): p.get_val() for p in de_model.free_parameters()
    }
    assert free_parameters.keys() == {"a", "u"}
    assert float(free_parameters["u"]) == 6


@skip_on_valgrind
def test_dae_consistent_initial_conditions_single_timepoint(tempdir):
    """Inconsistent algebraic initial states are corrected for any `ts`."""
    ant_model = """
    model dae_single_timepoint
        const k = 0.5, p = 2
        x = 1; y = 1.5
        x' = -k * x
        0 = y - p * x
    end
    """
    module_name = "dae_single_timepoint"
    SbmlImporter(antimony2sbml(ant_model), from_file=False).sbml2amici(
        module_name, tempdir
    )
    model = import_model_module(module_name, tempdir).get_model()

    for ts in ([0.0], [5.0], [0.0, 5.0]):
        model.set_timepoints(ts)
        solver = model.create_solver()
        solver.set_tolerances(rtol=1e-10, atol=1e-12)
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS, ts
        x_exact = np.exp(-0.5 * np.asarray(ts))
        assert_allclose(
            rdata.x, np.column_stack([x_exact, 2 * x_exact]), rtol=1e-8
        )


@skip_on_valgrind
def test_dae_steady_state(dae_model_module):
    """Test steady-state computation and steady-state sensitivities for
    DAEs."""
    model = dae_model_module.get_model()
    assert model.get_state_ids() == ("x", "y")
    assert model.get_free_parameter_ids() == ("k", "p", "q")
    model.set_parameter_scale(ParameterScaling.none)
    # post-equilibration, after simulating to t=1, so that the state
    # derivative is nonzero when the steady-state computation starts
    model.set_timepoints([0, 1, np.inf])

    k, p, q = 0.5, 2, 0.3
    x_ss_expected = [q / (k * p), q / k]
    sx_ss_expected = [
        [-q / (k**2 * p), -q / k**2],
        [-q / (k * p**2), 0],
        [1 / (k * p), 1 / k],
    ]
    for computation_mode, sensitivity_mode, sensi_order in (
        (
            SteadyStateComputationMode.integrationOnly,
            SteadyStateSensitivityMode.integrationOnly,
            SensitivityOrder.none,
        ),
        (
            SteadyStateComputationMode.integrationOnly,
            SteadyStateSensitivityMode.integrationOnly,
            SensitivityOrder.first,
        ),
        (
            SteadyStateComputationMode.newtonOnly,
            SteadyStateSensitivityMode.newtonOnly,
            SensitivityOrder.first,
        ),
    ):
        model.set_steady_state_computation_mode(computation_mode)
        model.set_steady_state_sensitivity_mode(sensitivity_mode)
        solver = model.create_solver()
        solver.set_newton_max_steps(10)
        solver.set_sensitivity_order(sensi_order)
        solver.set_sensitivity_method(SensitivityMethod.forward)
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS, computation_mode
        assert_allclose(rdata.x[-1], x_ss_expected, rtol=1e-5)
        if sensi_order == SensitivityOrder.first:
            assert_allclose(rdata.sx[-1], sx_ss_expected, rtol=1e-4, atol=1e-5)


@skip_on_valgrind
def test_minmax_piecewise_is_converted_to_minmax():
    """Test that _piecewise_to_minmax is applied during SBML import."""
    sbml_str = antimony2sbml("""
        x' = piecewise(a, a > b, b)
        y' = piecewise(a, a < b, b)
    """)
    sbml_importer = SbmlImporter(sbml_source=sbml_str, from_file=False)
    de_model = sbml_importer._build_ode_model()
    # no events should be created for min/max
    assert not de_model.events()
    assert len(de_model.sym("h")) == 0
    # min/max are present in the equations
    xdot = de_model.eq("xdot")
    assert xdot.has(sp.Min)
    assert xdot.has(sp.Max)


@skip_on_valgrind
def test_dae_staggered_forward_sensitivities(tempdir):
    """Staggered and simultaneous forward sensitivities agree for DAEs."""
    ant_model = """
    model dae_staggered
        const k = 0.5, p = 2, q = 0.3
        x = 1; y = 2
        x' = -k * x + q
        0 = y - p * x * x
    end
    """
    module_name = "dae_staggered"
    SbmlImporter(antimony2sbml(ant_model), from_file=False).sbml2amici(
        module_name, tempdir
    )
    model = import_model_module(module_name, tempdir).get_model()
    model.set_timepoints(np.linspace(0, 5, 6))

    sx = {}
    for ism in (
        InternalSensitivityMethod.simultaneous,
        InternalSensitivityMethod.staggered,
    ):
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(SensitivityMethod.forward)
        solver.set_internal_sensitivity_method(ism)
        solver.set_tolerances(rtol=1e-10, atol=1e-12)
        rdata = run_simulation(model, solver)
        assert rdata.status == AMICI_SUCCESS
        sx[ism] = rdata.sx

    # all parameters have an effect
    assert np.all(
        np.any(sx[InternalSensitivityMethod.simultaneous] != 0, axis=(0, 2))
    )
    assert_allclose(
        sx[InternalSensitivityMethod.staggered],
        sx[InternalSensitivityMethod.simultaneous],
        rtol=1e-6,
        atol=1e-10,
    )


@pytest.fixture(scope="module")
def dae_tout1_module(tmp_path_factory):
    sbml_str = antimony2sbml("""
        model test_dae_tout1
            const k1 = 1, k2 = 0.5
            x = 0.5; y = 0.5
            x' = k2 * y
            0 = x + y - k1
        end
    """)
    model_name = "test_dae_tout1"
    outdir = tmp_path_factory.mktemp(model_name)
    SbmlImporter(sbml_str, from_file=False).sbml2amici(model_name, outdir)
    return import_model_module(model_name, outdir)


@pytest.mark.parametrize(
    "timepoints",
    [
        [0.0, 0.0, 1.0],
        [1.0, np.nextafter(1.0, 2.0), 2.0],
        [1.0, np.inf],
    ],
    ids=["duplicate", "within_roundoff", "infinite"],
)
def test_dae_output_time_close_to_t0(dae_tout1_module, timepoints):
    """Test DAE simulation with the second output time within roundoff
    distance of the first one or infinite."""
    model = dae_tout1_module.get_model()
    model.set_t0(timepoints[0])
    model.set_timepoints(timepoints)
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-14)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS

    # y(t) = (k1 - x(t0)) * exp(-k2 * (t - t0)), x(t) = k1 - y(t)
    k1, k2, x0 = 1.0, 0.5, 0.5
    e = np.exp(-k2 * (np.asarray(timepoints) - timepoints[0]))
    y = (k1 - x0) * e
    assert_allclose(
        rdata.x, np.column_stack((k1 - y, y)), rtol=1e-8, atol=1e-12
    )
    # dy/dk1 = exp(-k2 * (t - t0)), nonzero at t0
    assert_allclose(rdata.sx[:, 0, 1], e, rtol=1e-8, atol=1e-12)


@skip_on_valgrind
def test_dae_forward_sensitivities_consistent_initial_conditions(tmp_path):
    """Test that state sensitivities of algebraic states are consistent at
    the initial time point."""
    sbml_str = antimony2sbml("""
        model test_dae_sx0
            const k1 = 1, k2 = 0.5
            x = 0.5; y = 0.5
            x' = k2 * y
            0 = x + y - k1
        end
    """)
    model_name = "test_dae_sx0"
    SbmlImporter(sbml_str, from_file=False).sbml2amici(model_name, tmp_path)
    model = import_model_module(model_name, tmp_path).get_model()
    t = np.linspace(0, 5, 6)
    model.set_timepoints(t)
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    solver.set_tolerances(rtol=1e-12, atol=1e-14)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS

    # y(t) = (k1 - x(0)) * exp(-k2 * t), x(t) = k1 - y(t)
    assert model.get_state_ids() == ("x", "y")
    assert model.get_free_parameter_ids() == ("k1", "k2")
    k1, k2, x0 = 1.0, 0.5, 0.5
    e = np.exp(-k2 * t)
    dy_dk1 = e
    dy_dk2 = -(k1 - x0) * t * e
    sx_expected = np.empty((len(t), 2, 2))
    sx_expected[:, 0, 0] = 1 - dy_dk1
    sx_expected[:, 0, 1] = dy_dk1
    sx_expected[:, 1, 0] = -dy_dk2
    sx_expected[:, 1, 1] = dy_dk2
    assert_allclose(rdata.sx, sx_expected, rtol=1e-8, atol=1e-10)
    assert_allclose(rdata.sx0, sx_expected[0], rtol=1e-8, atol=1e-10)


@pytest.fixture(scope="module")
def dae_asa_t0_module(tmp_path_factory):
    """A DAE model whose differential initial state is a free parameter."""
    sbml_str = antimony2sbml("""
        model test_dae_asa_t0
            const k = 0.5, p = 2, q = 0.3, x0 = 1
            x = x0; y = 2
            x' = -k * x + q
            0 = y - p * x
        end
    """)
    model_name = "test_dae_asa_t0"
    outdir = tmp_path_factory.mktemp(model_name)
    SbmlImporter(sbml_str, from_file=False).sbml2amici(
        model_name, outdir, observation_model=[MC("obs_x", formula="x")]
    )
    return import_model_module(model_name, outdir)


@skip_on_valgrind
@pytest.mark.parametrize("timepoints", [[0.0], [np.inf]], ids=["t0", "inf"])
def test_dae_adjoint_without_forward_integration(
    dae_asa_t0_module, timepoints
):
    """Test adjoint sensitivities for DAEs if the forward problem is not
    integrated (all outputs at t0, or post-equilibration by Newton's
    method)."""
    model = dae_asa_t0_module.get_model()
    assert model.get_free_parameter_ids() == ("k", "p", "q", "x0")
    model.set_timepoints(timepoints)
    model.set_parameter_scale(ParameterScaling.none)
    model.set_steady_state_computation_mode(
        SteadyStateComputationMode.newtonOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.newtonOnly
    )
    edata = ExpData(model)
    edata.set_measurements(np.full(len(timepoints), 2.0))
    edata.set_noise_scales(np.ones(len(timepoints)))

    sllh = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_newton_max_steps(10)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        sllh[method] = rdata.sllh
    assert np.any(np.abs(sllh[SensitivityMethod.forward]) > 0.1)
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
        atol=1e-8,
    )


def test_dae_free_solver_after_failed_adjoint_setup(dae_model_module):
    """Test that an IDAS solver can be freed after an adjoint simulation
    that failed before the first integration step."""
    model = dae_model_module.get_model()
    model.set_timepoints([0.0, 1.0])
    edata = ExpData(model)
    # x0, r
    edata.fixed_parameters_pre_equilibration = [0.8, 1.0]
    edata.fixed_parameters = [0.8, 1.0]

    for _ in range(5):
        # a successful run to leave non-zero freed memory on the heap
        model.set_steady_state_computation_mode(
            SteadyStateComputationMode.integrationOnly
        )
        model.set_steady_state_sensitivity_mode(
            SteadyStateSensitivityMode.integrationOnly
        )
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(SensitivityMethod.adjoint)
        assert run_simulation(model, solver, edata).status == AMICI_SUCCESS

        # pre-equilibration fails before the first call to IDASolveF
        model.set_steady_state_computation_mode(
            SteadyStateComputationMode.newtonOnly
        )
        model.set_steady_state_sensitivity_mode(
            SteadyStateSensitivityMode.newtonOnly
        )
        solver = model.create_solver()
        solver.set_newton_max_steps(0)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(SensitivityMethod.adjoint)
        assert run_simulation(model, solver, edata).status == AMICI_ERROR
        del solver


@skip_on_valgrind
def test_algebraic_state_order_is_deterministic():
    """Test that the order of algebraic states is deterministic.

    The order must not depend on string hashing (``PYTHONHASHSEED``).
    """
    # `z` is declared before `y`, so sorting by ID differs from the
    # declaration order
    sbml_str = antimony2sbml("""
        model test_algebraic_state_order
            const k = 0.5
            x = 1; z = 0.5; y = 0.5
            x' = -k * x
            0 = y + z - x
            0 = y - z
        end
    """)
    script = """
import sys
from amici.importers.sbml import SbmlImporter

de_model = SbmlImporter(sys.stdin.read(), from_file=False)._build_ode_model()
print(",".join(str(s.get_id()) for s in de_model.states()))
"""
    for seed in range(6):
        res = subprocess.run(
            [sys.executable, "-c", script],
            input=sbml_str,
            env={**os.environ, "PYTHONHASHSEED": str(seed)},
            capture_output=True,
            text=True,
            check=True,
        )
        assert res.stdout.strip() == "x,y,z", f"PYTHONHASHSEED={seed}"


def test_dae_adjoint_sensitivities_algebraic_feedback(dae_model_module):
    """Test adjoint sensitivities of a DAE whose algebraic state enters the
    differential equation."""
    model = dae_model_module.get_model()
    t = np.linspace(0, 5, 11)
    model.set_timepoints(t)
    model.set_parameter_scale(ParameterScaling.none)
    edata = _dae_model_edata(model, ["obs_x"], 1.0)

    sllh = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver = model.create_solver()
        solver.set_tolerances(rtol=1e-12, atol=1e-12)
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS, method
        sllh[method] = rdata.sllh

    # all parameters have an effect
    assert np.all(np.abs(sllh[SensitivityMethod.forward]) > 1e-2)
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-6,
    )


def test_adjoint_infinite_derivative(tempdir):
    """The backward integration fails if a derivative that enters the
    Jacobian is infinite, also where the adjoint state is zero."""
    ant_model = """
    model test_adjoint_infinite_derivative
        # d sqrt(B) / dB is infinite, as B stays at zero
        R1: -> A; sqrt(B)
        R2: B -> ; k * B
        R3: C -> ; k * C
        A = 1; B = 0; C = 1
        k = 0.5
    end
    """
    model = antimony2amici(
        ant_model,
        model_name="test_adjoint_infinite_derivative",
        output_dir=tempdir,
        observation_model=[MC("obs_c", formula="C")],
    )
    model.set_timepoints([1.0, 2.0])
    # the non-finite right-hand side is to be noticed without checking each
    # derivative
    model.set_always_check_finite(False)
    solver = model.create_solver()
    # the forward simulation doesn't evaluate the Jacobian
    solver.set_non_linear_solver_iteration(NonlinearSolverIteration.fixedpoint)
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS

    # Only C is observed. The adjoint state of A, which the infinite
    # derivative is multiplied with, is therefore zero.
    edata = ExpData(rdata, 0.1, 0.0)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_FIRST_RHSFUNC_ERR
    assert np.all(np.isnan(rdata.sllh))
    assert any(
        m.identifier == "AMICI:NaN" and "xBdot" in m.message
        for m in rdata.messages
    )


def test_adjoint_undefined_derivative_of_unused_expression(tempdir):
    """Derivatives of an expression that the right-hand side doesn't depend
    on don't enter the backward problem, even if they are undefined."""
    ant_model = """
    model test_adjoint_unused_expression
        R1: A -> ; k * A
        A = 1; k = 0.5; p = 2
        # only used by the observable; undefined for t < 1
        u := p * A * sqrt(time - 1)
        v := 2 * u
    end
    """
    model = antimony2amici(
        ant_model,
        model_name="test_adjoint_unused_expression",
        output_dir=tempdir,
        observation_model=[MC("obs_v", formula="v")],
    )
    model.set_timepoints([2.0, 3.0])
    # don't warn about each evaluation of `u` for t < 1
    model.set_always_check_finite(False)
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    edata = ExpData(rdata, 0.1, 0.0)
    # Fixed data: with random noise, the gradient sometimes has a small
    # entry for which the adjoint/forward difference exceeds `rtol`.
    edata.set_measurements(rdata.y.flatten() + np.array([0.1, -0.05]))

    sllh = {}
    for method in (SensitivityMethod.forward, SensitivityMethod.adjoint):
        solver.set_sensitivity_method(method)
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        sllh[method] = rdata.sllh
    assert_allclose(
        sllh[SensitivityMethod.adjoint],
        sllh[SensitivityMethod.forward],
        rtol=1e-4,
    )


def test_failure_before_main_simulation(tempdir):
    """A simulation that fails before the solver is set up doesn't report
    the results or diagnostics of the solver's previous simulation."""
    from amici.importers.antimony import antimony2amici

    ant_model = """
    model test_failure_before_main_simulation
        x = x0
        x' = -k * x
        x0 = 2; k = 0.5
    end
    """
    model = antimony2amici(
        ant_model,
        model_name="test_failure_before_main_simulation",
        output_dir=tempdir,
        fixed_parameters=["x0"],
        observation_model=[MC("obs_x", formula="x")],
    )
    # many timepoints, so that the first simulation takes some CPU time
    model.set_timepoints(np.linspace(0, 2, 1000))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    # Without a thread clock (Windows), the CPU time is the sum over the
    # short intervals between output timepoints, each measured in
    # std::clock ticks, and is often 0
    if CpuTimer.uses_thread_clock:
        assert rdata.cpu_time > 0
    assert np.all(rdata.numsteps[1:] > 0)

    # adjoint presimulation with reinitialization is not supported and
    # fails before the solver is set up
    edata = ExpData(rdata, 0.1, 0.0)
    edata.t_presim = 1.0
    edata.fixed_parameters_presimulation = [3.0]
    edata.reinitialize_fixed_parameter_initial_states = True
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_ERROR
    # only the original error, no secondary errors from processing the
    # results (debug builds additionally log a backtrace)
    errors = [m for m in rdata.messages if m.severity == LogSeverity.error]
    assert len(errors) == 1
    assert "not yet implemented" in errors[0].message
    assert rdata.cpu_time == 0
    assert np.all(rdata.numsteps == 0)
    assert np.isnan(rdata.t_last)
    assert np.all(np.isnan(rdata.J))
    assert np.all(np.isnan(rdata.xdot))
    assert np.isnan(rdata.llh)
    assert np.all(np.isnan(rdata.sllh))
    assert np.all(np.isnan(rdata.x))
    assert np.all(np.isnan(rdata.y))


def _custom_nllh(str_symbol, extra=""):
    return f"(m{str_symbol} - {str_symbol})**2 / sigma{str_symbol}{extra}"


@pytest.mark.parametrize(
    "channel",
    [
        MC("obs1", formula="2 * pi * x1"),
        MC("obs1", formula="x1", sigma="E * x1"),
        MC("obs1", formula="x1 + undeclared"),
        # undeclared placeholder
        MC("obs1", formula="x1", sigma="noiseParameter1"),
    ],
)
def test_observation_model_undeclared_symbols(tempdir, channel):
    """Unknown symbols in measurement channels are rejected."""
    sbml_importer = SbmlImporter(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1"), from_file=False
    )
    with pytest.raises(ValueError, match="contains unknown symbols"):
        sbml_importer.sbml2amici(
            model_name="test_observation_model_undeclared_symbols",
            output_dir=tempdir,
            observation_model=[channel],
            compile=False,
        )


@pytest.mark.parametrize(
    "channel, match",
    [
        # placeholder declared for another channel
        (
            MC("obs2", formula="observableParameter1 * x1"),
            "formula of measurement channel `obs2` .* unknown symbols: "
            "observableParameter1\\.",
        ),
        # observable placeholder in sigma
        (
            MC(
                "obs2",
                formula="x1",
                sigma="observableParameter1",
                observable_placeholders=["observableParameter1"],
            ),
            "sigma of measurement channel `obs2` .* unknown symbols: "
            "observableParameter1\\.",
        ),
        # noise placeholder in formula
        (
            MC(
                "obs2",
                formula="noiseParameter1 * x1",
                noise_placeholders=["noiseParameter1"],
            ),
            "formula of measurement channel `obs2` .* unknown symbols: "
            "noiseParameter1\\.",
        ),
        # placeholder in custom noise distribution
        (
            MC(
                "obs2",
                formula="x1",
                noise_placeholders=["noiseParameter1"],
                noise_distribution=lambda s: _custom_nllh(
                    s, " + noiseParameter1"
                ),
            ),
            "noise distribution of measurement channel `obs2` .* "
            "unavailable symbols: noiseParameter1\\.",
        ),
    ],
)
def test_observation_model_misplaced_placeholders(channel, match):
    """Placeholders can only be used where they are declared."""
    sbml_importer = SbmlImporter(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1"), from_file=False
    )
    with pytest.raises(ValueError, match=match):
        sbml_importer._build_ode_model(
            observation_model=[
                MC(
                    "obs1",
                    formula="observableParameter1 * x1",
                    observable_placeholders=["observableParameter1"],
                ),
                channel,
            ],
        )


@pytest.mark.parametrize(
    "event_id, extra, unavailable",
    [
        (None, " + pi", "pi"),
        (None, " + time", "time"),
        (None, " + x1", "x1"),
        # assignment rule target
        (None, " + v", "v"),
        # event target
        (None, " + k2", "k2"),
        # other channels' sigmas and measurements
        (None, " + sigma_obs1", "sigma_obs1"),
        (None, " + mobs1", "mobs1"),
        ("E1", " + obs1", "obs1"),
        # other event observables
        ("E1", " + obs3", "obs3"),
    ],
)
def test_observation_model_noise_distribution_unavailable(
    event_id, extra, unavailable
):
    """Custom noise distributions can only use parameters and the
    observables available when evaluating the log-likelihood."""
    sbml_importer = SbmlImporter(
        antimony2sbml(
            "x1' = -k * x1; x1 = 1; k = 1; v := 2 * k; k2 = 1;"
            "E1: at time > 1: k2 = 2"
        ),
        from_file=False,
    )
    with pytest.raises(
        ValueError, match=f"contains unavailable symbols: {unavailable}\\."
    ):
        sbml_importer._build_ode_model(
            observation_model=[
                MC("obs1", formula="x1"),
                MC(
                    "obs2",
                    formula="x1",
                    event_id=event_id,
                    noise_distribution=lambda s: _custom_nllh(s, extra),
                ),
                MC("obs3", formula="x1", event_id="E1"),
            ],
        )


@pytest.mark.parametrize(
    "channel",
    [
        MC("obs2", formula="x1 * obs3"),
        MC("obs2", formula="x1 * obs1", event_id="E1"),
    ],
)
def test_observation_model_other_kind_observables(channel):
    """Time-resolved and event-resolved observables can't refer to each
    other.

    For sigmas, see `test_unsupported_sigmas_rejected`.
    """
    sbml_importer = SbmlImporter(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1; E1: at time > 1: k = 2"),
        from_file=False,
    )
    with pytest.raises(ValueError, match="contains unknown symbols: obs"):
        sbml_importer._build_ode_model(
            observation_model=[
                MC("obs1", formula="x1"),
                channel,
                MC("obs3", formula="x1", event_id="E1"),
            ],
        )


def test_observation_model_declared_symbols():
    """Measurement channels may use model entities, observables, time, and
    declared placeholders."""
    from amici.importers.utils import amici_time_symbol

    sbml_importer = SbmlImporter(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1"), from_file=False
    )
    sbml_importer._build_ode_model(
        observation_model=[
            MC(
                "obs1",
                formula="observableParameter1 * x1 + time",
                observable_placeholders=["observableParameter1"],
            ),
            MC(
                "obs2",
                formula="x1",
                sigma="noiseParameter1 * obs2",
                noise_placeholders=["noiseParameter1"],
            ),
            MC(
                "obs3",
                formula="x1",
                noise_distribution=lambda s: _custom_nllh(s, " + k"),
            ),
            MC(
                "obs4",
                formula=symbol_with_assumptions("x1") * amici_time_symbol,
                sigma=amici_time_symbol,
            ),
            MC("obs5", formula=sp.Symbol("t") * sp.Symbol("x1")),
        ],
    )
    symbols = sbml_importer._symbols
    x1, k, obs2, obs3 = (
        symbol_with_assumptions(name) for name in ("x1", "k", "obs2", "obs3")
    )
    observable_parameter1 = symbol_with_assumptions("observableParameter1")
    noise_parameter1 = symbol_with_assumptions("noiseParameter1")
    assert set(symbols[SymbolId.OBSERVABLE_PARAMETER]) == {
        observable_parameter1
    }
    assert set(symbols[SymbolId.NOISE_PARAMETER]) == {noise_parameter1}
    observables = {
        str(obs_id): obs["value"]
        for obs_id, obs in symbols[SymbolId.OBSERVABLE].items()
    }
    assert (
        observables["obs1"] == observable_parameter1 * x1 + amici_time_symbol
    )
    sigmas = {
        str(sigma_id): sigma["value"]
        for sigma_id, sigma in symbols[SymbolId.SIGMAY].items()
    }
    assert sigmas["sigma_obs2"] == noise_parameter1 * obs2
    assert observables["obs4"] == x1 * amici_time_symbol
    assert sigmas["sigma_obs4"] == amici_time_symbol
    assert observables["obs5"] == x1 * amici_time_symbol
    nllh_obs3 = next(
        llh["value"]
        for llh_id, llh in symbols[SymbolId.LLHY].items()
        if str(llh_id) == "Jobs3"
    )
    assert k in nllh_obs3.free_symbols
    assert obs3 in nllh_obs3.free_symbols


def test_assignment_rules_to_observables_csymbols():
    """Observables from assignment rules may use SBML csymbols."""
    from amici.importers.sbml import assignment_rules_to_observables
    from amici.importers.utils import amici_time_symbol
    from sbmlmath import avogadro

    sbml_importer = SbmlImporter(
        antimony2sbml(
            "x1' = -k * x1; x1 = 1; k = 1; v := x1 * time * avogadro"
        ),
        from_file=False,
    )
    observation_model = assignment_rules_to_observables(
        sbml_importer.sbml_model,
        filter_function=lambda p: p.getId() == "v",
    )
    sbml_importer._build_ode_model(observation_model=observation_model)
    ((obs_id, obs),) = sbml_importer._symbols[SymbolId.OBSERVABLE].items()
    assert str(obs_id) == "v"
    assert obs["value"] == (
        symbol_with_assumptions("x1") * amici_time_symbol * avogadro.evalf()
    )


def test_sbml_ids_shadowing_special_names():
    """SBML entities may use IDs that have special meanings elsewhere."""
    special_ids = [
        "INF",
        "NaN",
        "rem",
        "avogadro",
        "exponentiale",
        "log10",
        "pi",
        "true",
        "false",
    ]
    # x1' = -(p0 + p1 + ...) * x1, x2' = <pi/> * p_pi, with p_i renamed to
    #  the special IDs (antimony doesn't accept these IDs)
    ant_model = "\n".join(
        [
            "x1 = 1",
            "x1' = -("
            + " + ".join(f"p{i}" for i in range(len(special_ids)))
            + ") * x1",
            "x2 = 0",
            f"x2' = pi * p{special_ids.index('pi')}",
            *(f"p{i} = 1" for i in range(len(special_ids))),
        ]
    )
    sbml_doc = libsbml.readSBMLFromString(antimony2sbml(ant_model))
    sbml_model = sbml_doc.getModel()
    for i, new_id in enumerate(special_ids):
        sbml_model.getParameter(f"p{i}").setId(new_id)
        for element in sbml_doc.getListOfAllElements():
            element.renameSIdRefs(f"p{i}", new_id)

    importer = SbmlImporter(sbml_model, from_file=False)
    importer._build_ode_model(observation_model=[MC("obs_pi", formula="pi")])
    symbols = importer._symbols

    params = [symbol_with_assumptions(sid) for sid in special_ids]
    assert list(symbols[SymbolId.FREE_PARAMETER]) == params
    x1 = symbol_with_assumptions("x1")
    assert symbols[SymbolId.SPECIES][x1]["dt"] == -sp.Add(*params) * x1
    p_pi = symbol_with_assumptions("pi")
    x2 = symbol_with_assumptions("x2")
    assert symbols[SymbolId.SPECIES][x2]["dt"] == sp.pi * p_pi
    (obs,) = symbols[SymbolId.OBSERVABLE].values()
    assert obs["value"] == p_pi


@pytest.mark.parametrize("sid", ["time", "True", "False"])
def test_sbml_id_rejected(sid):
    """SBML entities with certain IDs are not supported."""
    sbml_doc = libsbml.readSBMLFromString(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1")
    )
    sbml_doc.getModel().getParameter("k").setId(sid)
    for element in sbml_doc.getListOfAllElements():
        element.renameSIdRefs("k", sid)

    with pytest.raises(SBMLException, match=f"ID `{sid}`"):
        SbmlImporter(sbml_doc.getModel(), from_file=False)._build_ode_model()


def test_measurement_channel_id_pi():
    """A measurement channel with ID `pi` does not affect the constant `pi`
    in its log-likelihood."""
    sbml_importer = SbmlImporter(
        antimony2sbml("x1' = -k * x1; x1 = 1; k = 1"), from_file=False
    )
    sbml_importer._build_ode_model(
        observation_model=[MC("pi", formula="x1", sigma="2")]
    )
    ((y, _),) = sbml_importer._symbols[SymbolId.OBSERVABLE].items()
    ((_, llh),) = sbml_importer._symbols[SymbolId.LLHY].items()
    assert str(y) == "pi"
    assert llh["value"].has(sp.pi) and llh["value"].has(y)


@skip_on_valgrind
def test_abs_derivative(tempdir):
    """Models with `abs()` of an expression that sympy can't prove to be real
    can be imported and have correct sensitivities
    (https://github.com/AMICI-dev/AMICI/issues/3760)."""
    model_name = "test_abs_derivative"
    # log(S) isn't known to be real. S decays towards 1, but stays above, so
    #  k * log(S) < 0, to cover sign(.) == -1.
    antimony2amici(
        """
        k = -0.5
        species S = 2
        J: S -> ; abs(k * log(S))
        """,
        model_name=model_name,
        output_dir=tempdir,
    )
    model = import_model_module(model_name, tempdir).get_model()
    model.set_timepoints([0, 1, 5])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert np.all(rdata.sx[1:, 0, 0] != 0)
    check_derivatives(model, solver=solver)


@skip_on_valgrind
def test_custom_initial_state_sensitivities_conservation_laws(tempdir):
    """Custom initial state sensitivities of eliminated constant species.

    For constant species eliminated via conservation laws, sensitivities
    w.r.t. parameters that the species' initial value doesn't
    depend on aren't taken into account by the model equations, so they
    must be rejected.
    """
    ant_model = """
    species A = 2; species $B = b0; species $E = e0
    k1 = 0.8; b0 = 1.5; e0 = 0.7
    R1: A -> ; k1 * A * B * E
    """
    models = {}
    for cls in (True, False):
        model_name = f"custom_sx0_cl_{cls}"
        antimony2amici(
            ant_model,
            model_name=model_name,
            output_dir=Path(tempdir, model_name),
            observation_model=[MC("obs_A", formula="A")],
            compute_conservation_laws=cls,
        )
        model = import_model_module(
            model_name, Path(tempdir, model_name)
        ).get_model()
        model.set_timepoints(np.linspace(0, 5, 6))
        models[cls] = model
    assert models[True].nx_solver == 1

    par_ids = list(models[True].get_free_parameter_ids())
    state_ids = list(models[True].get_state_ids())
    ik1, ib0, ie0 = (par_ids.index(p) for p in ("k1", "b0", "e0"))
    iA, iB, iE = (state_ids.index(s) for s in ("A", "B", "E"))

    def simulate(model, sx0):
        model.set_unscaled_initial_state_sensitivities(sx0.flatten())
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        solver.set_sensitivity_method(SensitivityMethod.forward)
        solver.set_relative_tolerance(1e-12)
        solver.set_absolute_tolerance(1e-12)
        return run_simulation(model, solver)

    # sensitivities that the model equations take into account
    sx0 = np.zeros((len(par_ids), len(state_ids)))
    sx0[ib0, iB] = 2.0
    sx0[ie0, iE] = 3.0
    sx0[ik1, iA] = 0.5
    rdatas = {cls: simulate(model, sx0) for cls, model in models.items()}
    assert rdatas[True].status == AMICI_SUCCESS
    assert rdatas[False].status == AMICI_SUCCESS
    for field in ("sx", "sy"):
        assert_allclose(
            rdatas[True][field], rdatas[False][field], rtol=1e-8, atol=1e-12
        )

    # sensitivities of the constant species w.r.t. parameters their initial
    #  values don't depend on
    for ip, ix in ((ik1, iB), (ie0, iB), (ib0, iE)):
        sx0_bad = sx0.copy()
        sx0_bad[ip, ix] = 0.5
        rdata = simulate(models[True], sx0_bad)
        assert rdata.status != AMICI_SUCCESS
        assert any(
            "compute_conservation_laws=False" in m.message
            for m in rdata.messages
        )
        assert simulate(models[False], sx0_bad).status == AMICI_SUCCESS
