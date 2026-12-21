import libsbml
import pytest
import sympy as sp
from amici._symbolic.de_model_components import (
    DifferentialState,
    Event,
    Expression,
    FreeParameter,
)
from amici.importers.antimony import antimony2sbml
from amici.importers.sbml import SbmlImporter
from amici.importers.sbml.splines import CubicHermiteSpline
from amici.importers.utils import (
    MeasurementChannel,
    amici_time_symbol,
    canonicalize_noise_distribution,
)
from amici.testing import skip_on_valgrind


def _build_spline_model(*, with_spline_dependent_event: bool):
    """Build a minimal `DEModel` with a single state and a single spline,
    optionally with an event whose trigger depends on the spline's value.

    Kept intentionally tiny and built via `_build_ode_model` directly (no
    codegen/compilation) so these tests run fast.
    """
    event_line = (
        "e1: at u > 1: x = x + 1;\n" if with_spline_dependent_event else ""
    )
    ant_str = rf"""
    model spline_model
        p1 = 1;
        sp1 = 0;
        sp2 = 2;
        species x = 1;
        x' = -p1*x + u;
        var u = 0;
        {event_line}
    end
    """
    sbml_str = antimony2sbml(ant_str)
    sbml_model = libsbml.SBMLReader().readSBMLFromString(sbml_str).getModel()

    spline = CubicHermiteSpline(
        sbml_id="u",
        evaluate_at=amici_time_symbol,
        nodes=[0, 10],
        values_at_nodes=[sp.Symbol("sp1"), sp.Symbol("sp2")],
        extrapolate=("constant", "constant"),
    )
    spline.add_to_sbml_model(sbml_model, auto_add=False)

    importer = SbmlImporter(sbml_model)
    model = importer._build_ode_model(
        observation_model=[MeasurementChannel(id_="obs_x", formula="x")],
    )
    return model


@skip_on_valgrind
def test_spline_static_indices_and_substitution():
    """Splines occur in the model as `AmiciSpline`/`AmiciSplineSensitivity`
    sympy `Function` calls, which must be substituted for `spl`/`sspl`
    symbols so `static_indices()` can classify spline-dependent rows as
    dynamic without falling back to string matching (see the FIXMEs this
    replaces)."""
    model = _build_spline_model(with_spline_dependent_event=False)

    # the spline's own row in `w` is time-varying and must not be static
    w = model.eq("w")
    static_w = set(model.static_indices("w"))
    spline_row = next(
        i for i, sym in enumerate(model.sym("w")) if str(sym) == "u"
    )
    assert spline_row not in static_w

    # no raw spline Function calls should survive substitution anywhere
    for name in ("w", "dwdx", "dwdw", "dwdp"):
        eq = model.eq(name)
        for entry in eq:
            assert "AmiciSpline" not in str(entry)

    # dwdp's entry for the spline row references the sensitivity symbols
    assert set(model.sym("sspl")) & w[spline_row].free_symbols == set()
    dwdp_spline_row = model.eq("dwdp")[spline_row, :]
    assert set(model.sym("sspl")) & dwdp_spline_row.free_symbols


@skip_on_valgrind
def test_spline_derivative_in_event_not_supported():
    """`AmiciSplineDerivative` (a spline's time derivative) has no C++
    codegen support yet. A model where an event trigger depends on a
    time-varying spline must fail loudly at import time instead of
    silently generating C++ that references an undefined `dspl_N`."""
    model = _build_spline_model(with_spline_dependent_event=True)

    with pytest.raises(NotImplementedError, match="time derivative"):
        model.eq("drootdt_total")


@skip_on_valgrind
def test_model_quantity_reserved_name():
    """`t` is reserved for ModelQuantity symbols: it denotes simulation time
    symbolically, so importers must rename any model entity of that name
    before it reaches the model. Names that are merely unsafe in generated
    code -- amici's fixed array-parameter names (x, p, k, h, w, y), C++
    keywords/macros (e.g. NULL), Python keywords -- are handled by each
    backend's code printer mangling every identifier instead, and must not
    be rejected here."""
    for name in ("NULL", "x", "p", "k", "h", "w", "y", "class"):
        FreeParameter(symbol=sp.Symbol(name), name=name, value=1.0)

    with pytest.raises(ValueError, match="Cannot add"):
        FreeParameter(symbol=sp.Symbol("t"), name="t", value=1.0)


@skip_on_valgrind
def test_event_trigger_time():
    e = Event(
        symbol=sp.Symbol("event1"),
        name="event name",
        value=amici_time_symbol - 10,
        assignments=sp.Float(1),
        use_values_from_trigger_time=False,
    )
    assert e.triggers_at_fixed_timepoint() is True
    assert e.get_trigger_time() == 10

    # fixed, but multiple timepoints - not (yet) supported
    e = Event(
        symbol=sp.Symbol("event1"),
        name="event name",
        value=sp.sin(amici_time_symbol),
        assignments=sp.Float(1),
        use_values_from_trigger_time=False,
    )
    assert e.triggers_at_fixed_timepoint() is False

    e = Event(
        symbol=sp.Symbol("event1"),
        name="event name",
        value=amici_time_symbol / 2,
        assignments=sp.Float(1),
        use_values_from_trigger_time=False,
    )
    assert e.triggers_at_fixed_timepoint() is True
    assert e.get_trigger_time() == 0

    # parameter-dependent triggers - not (yet) supported
    e = Event(
        symbol=sp.Symbol("event1"),
        name="event name",
        value=amici_time_symbol - sp.Symbol("delay"),
        assignments=sp.Float(1),
        use_values_from_trigger_time=False,
    )
    assert e.triggers_at_fixed_timepoint() is False


@pytest.mark.parametrize(
    "trigger, expected",
    [
        # rounded by `sympy.solve`: left to root-finding
        ("t - (1 + 1e-8)", None),
        ("t - 0.33333334", None),
        ("t - 1.00000001 * p", None),
        ("2.00000002 - 2 * t", None),
        ("Min(t - (1 + 1e-8), p)", None),
        ("-Min(t - (1 + 1e-8), p)", None),
        ("exp(t) - 1.00000001", None),
        # changed by rounding errors only
        ("t - 2.5", "2.5"),
        ("t - 0.6931471805599453", "0.6931471805599453"),
        ("exp(t) - 0.6931471805599453 * p", "log(0.6931471805599453 * p)"),
        (
            "Min(t - 0.6931471805599453, p)",
            "Piecewise((0.6931471805599453, p >= 0), (oo, True))",
        ),
    ],
)
def test_event_trigger_time_float(trigger, expected):
    """Explicit trigger times aren't computed with rounded floats
    (AMICI#3514)."""
    t = amici_time_symbol
    p = sp.Symbol("p", real=True)
    syms = {"t": t, "p": p}
    e = Event(
        symbol=sp.Symbol("event1"),
        name="event name",
        value=sp.sympify(trigger, locals=syms),
        assignments=sp.Float(1),
        use_values_from_trigger_time=False,
    )
    if expected is None:
        assert not e.has_explicit_trigger_times({p})
        assert e.get_trigger_times() == set()
        return
    assert e.has_explicit_trigger_times({p})
    (t_root,) = e.get_trigger_times()
    expected = sp.sympify(expected, locals=syms)
    for p_val in (0.5, 2, 1e8):
        actual = float(t_root.subs(p, p_val))
        assert actual == pytest.approx(
            float(expected.subs(p, p_val)), rel=1e-15
        )


@skip_on_valgrind
def test_event_trigger_time_minmax():
    """``Min``/``Max``-based event triggers (as generated for ``And``/``Or``
    SBML triggers, and for PEtab v2 period-start events) are solved for
    ``t`` (AMICI#3126).

    ``sympy.solve`` raises ``NotImplementedError`` for most of them, and
    returns Heaviside-based expressions for two-leaf ones."""
    t = amici_time_symbol
    preeq, e0 = sp.symbols("preeq e0")
    static_syms = {preeq, e0}

    def make_event(value):
        return Event(
            symbol=sp.Symbol("event1"),
            name="event name",
            value=value,
            assignments=sp.Float(1),
            use_values_from_trigger_time=False,
        )

    # the exact trigger from the issue / PEtab v2 period-start events:
    # `And(preeq <= 1/2, e0 >= 1/2, t >= 10)`
    e = make_event(
        sp.Min(sp.Rational(1, 2) - preeq, e0 - sp.Rational(1, 2), t - 10)
    )
    assert e.has_explicit_trigger_times(static_syms)
    (t_root,) = e.get_trigger_times()
    expected = {
        (0, 0): sp.oo,
        (0, 1): 10,
        (1, 0): sp.oo,
        (1, 1): sp.oo,
    }
    for (preeq_v, e0_v), exp in expected.items():
        assert t_root.subs({preeq: preeq_v, e0: e0_v}) == exp

    # two leaves, which `sympy.solve` would solve
    T1, T2 = sp.symbols("T1 T2")
    e = make_event(sp.Min(t - T1, t - T2))
    assert e.has_explicit_trigger_times({T1, T2})
    assert e.get_trigger_times() == {sp.Max(T1, T2)}
    e = make_event(sp.Max(t - T1, t - T2))
    assert e.get_trigger_times() == {sp.Min(T1, T2)}
    e = make_event(-sp.Max(t - T1, t - T2))
    assert e.get_trigger_times() == {sp.Min(T1, T2)}

    # a pure gating `Min` (no time-dependence at all, as for the
    # preequilibration-period trigger) has no trigger *time* to compute
    e = make_event(sp.Min(e0 - sp.Rational(1, 2), preeq - sp.Rational(1, 2)))
    assert not e.has_explicit_trigger_times(static_syms)

    # `Or` of purely time-dependent, differently-scaled conditions:
    # triggers at the earliest
    e = make_event(sp.Max(t - 5, 2 * t - 20))
    assert e.has_explicit_trigger_times(static_syms)
    assert e.get_trigger_times() == {5}

    # `Max`/`Or` with a gating (time-independent) leaf is out of scope
    e = make_event(sp.Max(t - 5, e0 - sp.Rational(1, 2)))
    assert not e.has_explicit_trigger_times(static_syms)

    # decreasing leaves (e.g. from `t < 10`) are fine as long as every
    # time-dependent leaf goes the same way: the `Min` starts non-negative
    # and drops below zero as soon as the *first* condition fails
    e = make_event(sp.Min(10 - t, 20 - 2 * t, e0 - sp.Rational(1, 2)))
    assert e.has_explicit_trigger_times(static_syms)
    (t_root,) = e.get_trigger_times()
    assert t_root.subs({e0: 1}) == 10
    assert t_root.subs({e0: 0}) == sp.oo

    # ... but mixed monotonicity is not, since the expression may then
    # cross zero more than once. sympy>=1.15 solves it, though.
    e = make_event(sp.Min(t - 5, 10 - t))
    if e.has_explicit_trigger_times(static_syms):
        assert e.get_trigger_times() == {5, 10}
    # ... unless the result depends on the parameter values
    a, b = sp.symbols("a b")
    e = make_event(sp.Min(t - a, b - t))
    assert not e.has_explicit_trigger_times({a, b})

    # a trigger and its negated counterpart (AMICI tracks both for
    # persisted Heaviside variables) must resolve to the same time, or
    # `_reorder_events` would separate the pair (AMICI#3126 follow-up)
    trigger = sp.Min(sp.Rational(1, 2) - preeq, e0 - sp.Rational(1, 2), t - 10)
    pos, neg = make_event(trigger), make_event(-trigger)
    assert pos.has_explicit_trigger_times(static_syms)
    assert neg.has_explicit_trigger_times(static_syms)
    ((pos_t,),) = [pos.get_trigger_times()]
    ((neg_t,),) = [neg.get_trigger_times()]
    for preeq_v, e0_v in ((0, 0), (0, 1), (1, 0), (1, 1)):
        subs = {preeq: preeq_v, e0: e0_v}
        assert pos_t.subs(subs) == neg_t.subs(subs)

    # with a gating leaf exactly zero, the trigger reaches zero at `t = 10`,
    # but its negated counterpart stays at zero and never crosses
    pos = make_event(sp.Min(t - 10, e0 - 1))
    neg = make_event(-sp.Min(t - 10, e0 - 1))
    ((pos_t,),) = [pos.get_trigger_times()]
    ((neg_t,),) = [neg.get_trigger_times()]
    assert pos_t.subs(e0, 1) == 10
    assert neg_t.subs(e0, 1) == sp.oo
    assert pos_t.subs(e0, 2) == neg_t.subs(e0, 2) == 10
    # same for a constant zero gating leaf; both twins stay explicit
    pos = make_event(sp.Min(t - 10, 0))
    neg = make_event(-sp.Min(t - 10, 0))
    assert pos.has_explicit_trigger_times(static_syms)
    assert neg.has_explicit_trigger_times(static_syms)
    assert pos.get_trigger_times() == {10}
    assert neg.get_trigger_times() == {sp.oo}

    # a gating leaf that is negative for all parameter values: the event
    # never triggers, no trigger time
    e = make_event(sp.Min(t - 10, -1))
    assert not e.has_explicit_trigger_times(static_syms)

    # decreasing `Max`/`Or`: non-negative until the *last* condition fails
    e = make_event(sp.Max(10 - t, 40 - 2 * t))
    assert e.get_trigger_times() == {20}

    # a non-affine leaf is out of scope
    e = make_event(sp.Min(t**2 - 100, e0 - sp.Rational(1, 2)))
    assert not e.has_explicit_trigger_times(static_syms)

    # nested Min-inside-Max (or vice versa) is not (yet) supported by
    # `solve_minmax_trigger_for_t`, but sympy>=1.15 solves this one
    e = make_event(sp.Max(t - 5, sp.Min(t - 10, e0 - sp.Rational(1, 2))))
    if e.has_explicit_trigger_times(static_syms):
        assert e.get_trigger_times() == {5}


def _build_event_model(trigger: str):
    """Build a minimal one-state, one-observable `DEModel` with a single
    event using the given Antimony trigger expression."""
    ant_str = rf"""
    model m
        compartment_ = 1;
        species x = 1;
        y = 0;
        p1 = 10;
        x' = -x;
        at ({trigger}): y = y + 1;
    end
    """
    sbml_str = antimony2sbml(ant_str)
    sbml_model = libsbml.SBMLReader().readSBMLFromString(sbml_str).getModel()
    model = SbmlImporter(sbml_model)._build_ode_model(
        observation_model=[MeasurementChannel(id_="obs_y", formula="y")],
    )
    return model


@skip_on_valgrind
def test_event_trigger_time_state_dependence_stays_implicit():
    """A trigger comparing `time` directly to a state (`time >= x`) is
    solved by plain `sympy.solve` to a state-dependent expression
    (`solve(t - x, t) == [x]`) -- `x` is a dynamic state, not a static
    parameter, so this must not make the event count as having an explicit
    (precomputable) trigger time anywhere. Before the fix,
    `DEModel._reorder_events` (physical event/Heaviside-array order) and
    the JAX exporter's `iroot`/`eroot`/`ih`/`eh` split (root-detection
    order) disagreed on this, permuting the two orderings relative to each
    other (AMICI#3286)."""
    model = _build_event_model("time >= x")
    (event,) = model.events()

    # the trigger time *is* solved, but still references the state `x`
    (t_root,) = event.get_trigger_times()
    assert model.sym("x")[0] in t_root.free_symbols

    assert model.num_events_solver() == 1
    assert len(model.eq("iroot")) == 1
    assert len(model.eq("eroot")) == 0
    assert model.sym("ih").shape == (1, 1)
    assert model.sym("eh").shape == (0, 0)
    assert model.get_explicit_roots() == []
    assert len(model.get_implicit_roots()) == 1


@skip_on_valgrind
def test_event_trigger_time_purely_static_is_explicit():
    """The static-parameter counterpart of the above: a trigger comparing
    `time` to a genuine (fixed) parameter must be classified explicit
    everywhere, consistently."""
    model = _build_event_model("time >= p1")
    (event,) = model.events()

    assert model.num_events_solver() == 0
    assert len(model.eq("iroot")) == 0
    assert len(model.eq("eroot")) == 1
    assert model.sym("ih").shape == (0, 0)
    assert model.sym("eh").shape == (1, 1)
    assert len(model.get_explicit_roots()) == 1
    assert model.get_implicit_roots() == []


@skip_on_valgrind
def test_event_trigger_time_constant_state_is_explicit():
    """A trigger comparing `time` to a state with zero time derivative
    -- here, the parameter `y` that is converted to a state because it is
    the target of an event assignment -- has an explicit trigger time that
    only changes at events, so it does not require root-finding
    (AMICI#3365)."""
    model = _build_event_model("time >= y")
    (event,) = model.events()

    (y,) = (s for s in model.sym("x") if s.name == "y")
    assert model.constant_state_symbols == {y}
    assert event.get_trigger_times() == {y}

    assert model.num_events_solver() == 0
    assert len(model.eq("iroot")) == 0
    assert len(model.eq("eroot")) == 1
    assert model.sym("ih").shape == (0, 0)
    assert model.sym("eh").shape == (1, 1)
    assert model.get_explicit_roots() == [y]
    assert model.get_implicit_roots() == []


@skip_on_valgrind
def test_event_ordering_consistent_across_classifications():
    """Direct regression test for AMICI#3286: the physical event order
    (`DEModel._reorder_events`, used for `h`/`event_initial_values`/
    `deltax`) must never disagree with the order `iroot`++`eroot`
    reconstructs (used for the JAX backend's root-detection vector) --
    otherwise root crossings get attributed to the wrong Heaviside slot.
    Uses the issue's own reproduction shape: a state-vs-time trigger
    (solvable but not static) alongside a periodic, time-only trigger
    (genuinely unsolvable, agreeing under any criterion)."""
    ant_str = r"""
    model m
        compartment_ = 1;
        species x1 = 20;
        y = 0;
        x1' = -x1;
        ev_state: at (time >= x1): y = y + 1;
        ev_periodic: at (sin(time) > 0.5): y = y + 2;
    end
    """
    sbml_str = antimony2sbml(ant_str)
    sbml_model = libsbml.SBMLReader().readSBMLFromString(sbml_str).getModel()
    model = SbmlImporter(sbml_model)._build_ode_model(
        observation_model=[MeasurementChannel(id_="obs_y", formula="y")],
    )

    static_syms = model.static_symbols
    iroot_events = [
        e
        for e in model.events()
        if not e.has_explicit_trigger_times(static_syms)
    ]
    eroot_events = [
        e for e in model.events() if e.has_explicit_trigger_times(static_syms)
    ]
    assert [e.get_sym() for e in iroot_events + eroot_events] == [
        e.get_sym() for e in model.events()
    ]


@skip_on_valgrind
def test_has_implicit_event_assignments():
    """`has_implicit_event_assignments` gates JAX export of state-updating
    events. What it must reject is a trigger whose firing time depends on
    the trajectory; a trigger referencing only time and parameters is
    fine, whether or not it can be solved for `t`."""
    for trigger in ("time >= 10", "time >= p1", "sin(time) > 0.5"):
        model = _build_event_model(trigger)
        assert not model.has_implicit_event_assignments(), trigger

    for trigger in ("time >= x", "x > 0.5"):
        model = _build_event_model(trigger)
        assert model.has_implicit_event_assignments(), trigger


def test_event_assignment_to_non_state():
    """Event assignments to entities that aren't state variables are
    rejected instead of being silently ignored."""
    x1, x2, k = sp.symbols("x1 x2 k")
    x = sp.Matrix([x1, x2])
    event = Event(
        symbol=sp.Symbol("e1"),
        name="e1",
        value=amici_time_symbol - 1,
        assignments={x1: x2 + 1},
        use_values_from_trigger_time=False,
    )
    assert event.assignment_targets == {x1}
    assert sp.simplify(
        event.get_state_update(x, x) - sp.Matrix([x2 + 1 - x1, 0])
    ).is_zero_matrix

    event = Event(
        symbol=sp.Symbol("e2"),
        name="e2",
        value=amici_time_symbol - 1,
        assignments={x1: 1, k: 2},
        use_values_from_trigger_time=False,
    )
    with pytest.raises(ValueError, match=r"\['k'\].*not \(solver\) state"):
        event.get_state_update(x, x)


def test_noise_distributions():
    """Noise distributions are stored in canonical form for time- and
    event-resolved observables."""
    ant_str = r"""
    model m
        species x = 1;
        x' = -x;
        E1: at (time > 1): x = x + 1;
    end
    """
    sbml_str = antimony2sbml(ant_str)
    sbml_model = libsbml.SBMLReader().readSBMLFromString(sbml_str).getModel()
    model = SbmlImporter(sbml_model)._build_ode_model(
        observation_model=[
            MeasurementChannel("y1", formula="x"),
            MeasurementChannel(
                "y2", formula="x", noise_distribution="lin-laplace"
            ),
            MeasurementChannel(
                "y3", formula="x", noise_distribution="log10-normal"
            ),
            MeasurementChannel(
                "y4",
                formula="x",
                noise_distribution=lambda y: f"Abs({y} - m{y})",
            ),
            MeasurementChannel(
                "z1",
                formula="x",
                event_id="E1",
                noise_distribution="log-laplace",
            ),
        ],
    )
    assert model.get_noise_distributions() == [
        "normal",
        "laplace",
        "log10-normal",
        "custom",
    ]
    assert model.get_event_noise_distributions() == ["log-laplace"]


def test_canonicalize_noise_distribution():
    assert canonicalize_noise_distribution("lin-normal") == "normal"
    assert canonicalize_noise_distribution("log-normal") == "log-normal"
    assert (
        canonicalize_noise_distribution("lin-negative-binomial")
        == "negative-binomial"
    )
    assert canonicalize_noise_distribution(lambda y: y) == "custom"
    # "custom" is an output-only identifier
    for invalid in (
        "custom",
        "lin-custom",
        "lin-log-normal",
        "log-binomial",
        "nörmal",
    ):
        with pytest.raises(ValueError, match="not recognized"):
            canonicalize_noise_distribution(invalid)
    with pytest.raises(TypeError):
        canonicalize_noise_distribution(None)


def test_noise_distribution_ids_match_enum():
    """The canonical ids, the C++ enum, and the generated code agree."""
    from amici.constants import NOISE_DISTRIBUTIONS
    from amici.exporters.sundials.de_export import (
        _noise_distribution_to_cxx,
    )
    from amici.sim.sundials import NoiseDistribution

    assert {
        value.name.replace("_", "-") for value in NoiseDistribution
    } == set(NOISE_DISTRIBUTIONS)
    for id_ in NOISE_DISTRIBUTIONS:
        name = _noise_distribution_to_cxx(id_).removeprefix(
            "NoiseDistribution::"
        )
        assert NoiseDistribution[name].name.replace("_", "-") == id_


@skip_on_valgrind
def test_event_sensitivities_are_split_into_shared_and_explicit_parts():
    """The event time sensitivity and the state sensitivity update of an
    event depend on the parameter via its state sensitivities, and via the
    explicit parameter dependence of the trigger and the assignments. The
    former is the same expression for all parameters and is stored once per
    event, the latter only has entries for the parameters that occur."""
    n_output_parameters = 5
    ant_str = (
        """
    model event_sensitivities
        A = 1; B = 0;
        k1 = 1; k2 = 0.5; threshold = 0.3; bolus = 2; t_bolus = 1;
        A' = -k1*A
        B' = k1*A - k2*B
        E1: at B > threshold: A = A + bolus;
        E2: at time > t_bolus: B = 2*B;
    """
        + "".join(f"    scale{i} = 1;\n" for i in range(n_output_parameters))
        + "    end\n"
    )
    model = SbmlImporter(
        antimony2sbml(ant_str), from_file=False
    )._build_ode_model(
        observation_model=[
            MeasurementChannel(id_=f"obs{i}", formula=f"scale{i} * A")
            for i in range(n_output_parameters)
        ],
    )
    par_ids = [str(p) for p in model.sym("p")]
    assert len(par_ids) == 5 + n_output_parameters
    assert model.num_events() == 2

    def explicit_parameters(matrix: sp.Matrix) -> set[str]:
        return {par_ids[ip] for (_, ip) in matrix.todok()}

    e1, e2 = (
        next(
            ie
            for ie, root in enumerate(model.eq("root"))
            if root.has(sp.Symbol(par_id, real=True))
        )
        for par_id in ("threshold", "t_bolus")
    )

    for ie in (e1, e2):
        assert model.eq("stau")[ie].shape == (1, 1)
        assert model.eq("stau_explicit")[ie].shape == (1, len(par_ids))
        assert model.eq("deltasx")[ie].shape == (model.num_states_solver(), 1)
        assert not model.eq("deltasx")[ie].has(*model.sym("p"))

    sx = set(model.sym("sx"))
    # the trigger of E1 depends on the state, that of E2 does not
    assert model.eq("stau")[e1].free_symbols & sx
    assert model.eq("stau")[e2].is_zero_matrix
    assert explicit_parameters(model.eq("stau_explicit")[e1]) == {"threshold"}
    assert explicit_parameters(model.eq("stau_explicit")[e2]) == {"t_bolus"}
    assert explicit_parameters(model.eq("ddeltaxdp")[e1]) == {"bolus"}
    assert explicit_parameters(model.eq("ddeltaxdp")[e2]) == set()


@skip_on_valgrind
def test_event_time_sensitivities_without_states():
    """The event time sensitivity of a model without states only consists of
    the explicit parameter dependence of the trigger."""
    ant_str = """
    model event_time_sensitivities_without_states
        p1 = 1; t_switch = 2;
        x := piecewise(p1, time < t_switch, 2 * p1)
    end
    """
    model = SbmlImporter(
        antimony2sbml(ant_str), from_file=False
    )._build_ode_model(
        observation_model=[MeasurementChannel(id_="obs_x", formula="x")],
    )
    assert model.num_states_solver() == 0
    assert model.num_events() > 0
    par_ids = [str(p) for p in model.sym("p")]

    explicit_parameters = set()
    for stau, stau_explicit in zip(
        model.eq("stau"), model.eq("stau_explicit"), strict=True
    ):
        assert stau.shape == (1, 1)
        assert stau.is_zero_matrix
        explicit_parameters |= {
            par_ids[ip] for (_, ip) in stau_explicit.todok()
        }
    assert explicit_parameters == {"t_switch"}


@skip_on_valgrind
def test_output_parameter_observables():
    """Output parameters are the free parameters that the model state does
    not depend on. They are mapped to the observables that depend on them
    directly, via expressions, or via the noise model."""
    ant_str = """
    model output_parameters
        scale = 2; offset = 0.1; obs_factor = 3; sd = 0.5; sd_rel = 0.1;
        k1 = 0.8; k2 = 0.5; k_expr = 0.2; a0 = 1; threshold = 0.3;
        bolus = 0.7; t_bolus = 2;
        A = a0; B = 0;
        flux := k_expr * B
        A' = -k1 * A + flux
        B' = k1 * A - k2 * B - flux
        obs_expr := obs_factor * B
        E1: at B > threshold: A = A + bolus;
        E2: at time > t_bolus: B = 2 * B;
    end
    """
    model = SbmlImporter(
        antimony2sbml(ant_str), from_file=False
    )._build_ode_model(
        observation_model=[
            MeasurementChannel(
                id_="obs_a", formula="scale * A + offset", sigma="sd"
            ),
            MeasurementChannel(
                id_="obs_b", formula="obs_expr", sigma="sd_rel * obs_b"
            ),
            MeasurementChannel(id_="obs_c", formula="scale * B", sigma=1.0),
        ],
    )
    par_ids = [str(p) for p in model.sym("p")]
    obs_ids = [str(y) for y in model.sym("y")]
    assert {
        par_ids[ip]: {obs_ids[iy] for iy in iys}
        for ip, iys in model.output_parameter_observables().items()
    } == {
        "scale": {"obs_a", "obs_c"},
        "offset": {"obs_a"},
        "sd": {"obs_a"},
        "obs_factor": {"obs_b"},
        "sd_rel": {"obs_b"},
    }
    # the remaining parameters enter via the dynamics, the initial
    #  conditions, or the event triggers and assignments
    assert len(par_ids) == 12


@skip_on_valgrind
@pytest.mark.parametrize(
    "formula, sigma, expected",
    [
        # the observable formula occurs as is (e.g., PEtab noise formulas
        #  that repeat the observable formula)
        ("o + s * (A + B)", "n1 + n2 * (o + s * (A + B))", "n1 + n2 * obs"),
        # the states only cancel after simplification
        ("o + s * (A + B)", "n1 + n2 * o + n2 * s * (A + B)", "n1 + n2 * obs"),
        # ... in a rational function, without removable singularities
        ("A / (A + B)", "n1 * (A + B) / A", "n1 / obs"),
        # ... in a function argument
        ("A / (A + B)", "sqrt(n1 * (A + B) / A)", "sqrt(n1 / obs)"),
        # solving for the first state (A) is ambiguous, but B works
        ("A**2 + B", "n1 * A**2 + n1 * B", "n1 * obs"),
        # conservation law total (C + D)
        ("C + D", "n1 * (C + D)", "n1 * obs"),
        # Heaviside function
        ("sw", "n1 * sw", "n1 * obs"),
        # floats are not rounded (AMICI#3514): not supported
        ("1.00000001 * A", "n1 * A", None),
        # ... unless only by rounding errors
        # (`Float(<int> / <int>)`: the double, unlike a 16-digit literal)
        (
            "k * A / (0.6931471805599453 + A)",
            "n1 * A",
            "n1 * obs * Float(6931471805599453 / 10**16) / (k - obs)",
        ),
    ],
)
def test_sigma_expressed_by_observable(formula, sigma, expected, monkeypatch):
    """Sigmas that depend on states, conservation law totals, or Heaviside
    functions are expressed in terms of the respective observable."""
    # (`piecewise` disables conservation laws)
    piecewise = "sw := piecewise(n2, time > 5, 1)" if "sw" in formula else ""
    ant_model = f"""
    model sigma_model
        species A = 1
        species B = 2
        species C = 3
        species D = 0
        k = 0.3; o = 1; s = 2; n1 = 0.1; n2 = 0.2
        R1: A => ; k * A
        R2: B => ; 2 * k * B
        R3: C => D; k * C
        {piecewise}
    end
    """
    # conservation laws for non-constant species, independent of the
    #  environment
    monkeypatch.setenv("AMICI_EXPERIMENTAL_SBML_NONCONST_CLS", "1")
    importer = SbmlImporter(antimony2sbml(ant_model), from_file=False)

    def build_model():
        return importer._build_ode_model(
            observation_model=[
                MeasurementChannel(id_="obs", formula=formula, sigma=sigma)
            ],
            compute_conservation_laws=True,
        )

    if expected is None:
        with pytest.raises(
            NotImplementedError, match="the sigma of obs depends on A"
        ):
            build_model().eq("sigmay")
        return
    model = build_model()
    assert len(model.sym("tcl")) == (0 if piecewise else 1)
    (sigma_y,) = model.eq("sigmay")
    # (model symbols have assumptions)
    expected = sp.sympify(
        expected,
        locals={str(sym): sym for sym in sigma_y.free_symbols}
        | {"obs": model.sym("y")[0]},
    )
    # exact comparison: equivalent forms may have removable singularities
    assert sigma_y == expected


def test_finalize_regenerates_symbols():
    """Symbols, values, and names generated before `finalize()` are
    regenerated to reflect the final model."""
    from amici._symbolic.de_model import DEModel

    k, x1, x2 = sp.symbols("k x1 x2")
    de_model = DEModel()
    de_model.add_component(FreeParameter(symbol=k, name="k", value=1.0))
    for x in (x1, x2):
        de_model.add_component(
            DifferentialState(symbol=x, name=str(x), init=1.0, dt=-k * x)
        )
    assert de_model.sym("x") == sp.Matrix([x1, x2])
    assert de_model.sym("w") == sp.Matrix()
    assert de_model.name("w") == []
    assert de_model.val("p") == [1.0]

    de_model.add_conservation_law(x1, sp.Symbol("tcl_x1"), {x1: 1, x2: 1})
    de_model.add_component(
        FreeParameter(symbol=sp.Symbol("k2"), name="k2", value=2.0)
    )
    de_model.finalize()
    assert de_model.sym("x") == sp.Matrix([x2])
    assert de_model.sym("w") == sp.Matrix([x1])
    assert de_model.name("w") == ["x1"]
    assert de_model.val("p") == [1.0, 2.0]


def test_finalize():
    """The model structure can only be changed before `finalize()`, and
    equations can only be computed afterwards."""
    from amici._symbolic.de_model import DEModel

    k, w1, x1, x2 = sp.symbols("k w1 x1 x2")
    de_model = DEModel()
    de_model.add_component(FreeParameter(symbol=k, name="k", value=1.0))
    for x in (x1, x2):
        de_model.add_component(
            DifferentialState(symbol=x, name=str(x), init=1.0, dt=-k * x)
        )
    de_model.add_component(Expression(symbol=w1, name="w1", value=2 * k))
    with pytest.raises(RuntimeError, match="before `finalize\\(\\)`"):
        de_model.eq("w")
    with pytest.raises(RuntimeError, match="before `finalize\\(\\)`"):
        de_model._set_precomputed("dxdotdp_explicit", sp.zeros(2, 1))

    de_model.finalize()
    assert de_model.eq("w") == sp.Matrix([2 * k])
    de_model._set_precomputed("dxdotdp_explicit", sp.zeros(2, 1))

    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.add_component(
            FreeParameter(symbol=sp.Symbol("k2"), name="k2", value=1.0)
        )
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.toposort_expressions()
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.add_conservation_law(x1, sp.Symbol("tcl_x1"), {x1: 1, x2: 1})
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.add_spline(
            CubicHermiteSpline(
                sbml_id="spl", nodes=[0, 1], values_at_nodes=[0, 1]
            ),
            sp.Symbol("spl"),
        )
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.parse_events()
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model._process_hybridization({})
    with pytest.raises(RuntimeError, match="after `finalize\\(\\)`"):
        de_model.finalize()
    assert de_model.num_par() == 1
