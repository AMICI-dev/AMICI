"""Tests for static expressions (``ws``) in :class:`DEModel`."""

from pathlib import Path

import numpy as np
import pytest
import sympy as sp
from amici._symbolic.de_model import DEModel
from amici._symbolic.de_model_components import (
    DifferentialState,
    Event,
    Expression,
    FixedParameter,
    FreeParameter,
    LogLikelihoodY,
    Observable,
    SigmaY,
    StaticExpression,
)
from amici.importers.utils import amici_time_symbol as t
from amici.sim.sundials import (
    AMICI_SUCCESS,
    ExpData,
    SensitivityMethod,
    SensitivityOrder,
    import_model_module,
    run_simulation,
)
from amici.sim.sundials.gradient_check import check_derivatives
from amici.testing import skip_on_valgrind
from numpy.testing import assert_allclose

pytestmark = pytest.mark.filterwarnings(
    # https://github.com/AMICI-dev/AMICI/issues/18
    "ignore:Adjoint sensitivity analysis for models with discontinuous "
    "right hand sides .*:UserWarning",
)

p1, p2, k1 = sp.symbols("p1 p2 k1")
q1, q2, q3 = sp.symbols("q1 q2 q3")
x1, x2 = sp.symbols("x1 x2")
e1, e2 = sp.symbols("e1 e2")
y1, my1, sigma_y1, J_y1 = sp.symbols("y1 my1 sigma_y1 J_y1")

# static expressions, deliberately listed out of dependency order:
#  q3 depends on q2 and the initial time, q2 on q1 and the fixed parameter
#  (multiplicatively, so that its parameter derivative depends on `k1`)
P1, P2 = 0.5, 0.4

WS_DEFS = {
    q3: q2 * t,
    # equals k1 * q1 + 1 for the nominal value of p2
    q2: k1 * q1 + p2 / P2,
    q1: p1**2,
}


def _build_model(
    inline_ws: bool, t0: float, k1_init: float | None = None
) -> DEModel:
    """Build a test model using static expressions in every consumer.

    With ``inline_ws=True``, the static expressions are substituted into all
    equations, with the initial time ``t0`` and the fixed parameter value
    ``k1_init`` at initialization, yielding an equivalent reference model
    without static expressions.
    """
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(FreeParameter(p2, "p2", P2))
    model.add_component(FixedParameter(k1, "k1", 3.0))

    def ws(expr):
        if not inline_ws:
            return expr
        for _ in range(len(WS_DEFS)):
            expr = expr.subs(WS_DEFS)
        return expr.subs({t: t0, k1: k1_init})

    if not inline_ws:
        for sym, val in WS_DEFS.items():
            model.add_component(StaticExpression(sym, str(sym), val))

    # x0, xdot (via w and directly), y, sigmay, event trigger and
    # event assignment all reference static expressions
    # (both states have a steady state, for pre-equilibration)
    model.add_component(DifferentialState(x1, "x1", ws(q2), -e1 + ws(q3)))
    # directly depends on `k1`, so it is reinitialized after
    #  pre-equilibration, with the static expression keeping its value
    model.add_component(DifferentialState(x2, "x2", k1 + ws(q1), e1 - x2))
    model.add_component(Expression(e1, "e1", p2 * x1 * ws(q1)))
    # a static expression-dependent, but otherwise static `w` entry
    model.add_component(Expression(e2, "e2", p2 * ws(q2)))
    model.add_component(
        Observable(y1, "y1", x1 + ws(q2) + x2, measurement_symbol=my1)
    )
    model.add_component(SigmaY(sigma_y1, "sigma_y1", 0.5 + ws(q1)))
    model.add_component(
        LogLikelihoodY(
            J_y1,
            "J_y1",
            0.5 * sp.log(2 * sp.pi * sigma_y1**2)
            + 0.5 * ((y1 - my1) / sigma_y1) ** 2,
        )
    )
    model.add_component(
        Event(
            sp.Symbol("event_1"),
            "event_1",
            t - 1 - ws(q2),
            use_values_from_trigger_time=True,
            assignments={x2: x2 + 1 + ws(q3)},
        )
    )
    model.generate_basic_variables()
    return model


@skip_on_valgrind
def test_static_expression_equations():
    """Symbolic checks of the ``ws``-related equations."""
    model = _build_model(inline_ws=False, t0=1.0)

    # topologically sorted
    assert list(model.sym("ws")) == [q1, q2, q3]
    assert list(model.eq("ws")) == [p1**2, k1 * q1 + p2 / P2, q2 * t]

    # `dwsdp` are symbols, structurally zero for independent parameters
    dwsdp = model.sym("dwsdp")
    assert dwsdp.shape == (3, 2)
    assert dwsdp[0, 1] == 0
    s_q1, s_q2, s_q3 = dwsdp[:, 0]
    _, s_q2_p2, s_q3_p2 = dwsdp[:, 1]
    assert all(
        isinstance(s, sp.Symbol) for s in (s_q1, s_q2, s_q3, s_q2_p2, s_q3_p2)
    )
    # `sws` computes them sequentially
    assert list(model.eq("sws")[:, 0]) == [2 * p1, k1 * s_q1, t * s_q2]
    assert list(model.eq("sws")[:, 1]) == [0, 1 / P2, t * s_q2_p2]

    # x0 = q2 -> sx0 = dq2/dp1
    assert list(model.eq("x0")) == [q2, k1 + q1]
    assert model.eq("sx0")[0, 0] == s_q2
    assert model.eq("sx0")[1, 0] == s_q1

    # only direct `k` dependencies matter for reinitialization: static
    #  expressions are not re-evaluated
    model.eq("x0_fixedParameters")
    assert model._x0_fixedParameters_idx == [1]
    assert not model.state_has_fixed_parameter_initial_condition(0)
    assert model.state_has_fixed_parameter_initial_condition(1)
    assert model.eq("sx0_fixedParameters")[0, 0] == s_q1

    # chain rule through ws in the various derivatives
    assert model.eq("dwdp")[0, 0] == p2 * x1 * s_q1
    assert model.eq("dydp")[0, 0] == s_q2
    assert model.eq("dsigmaydp")[0, 0] == s_q1
    assert model.eq("dxdotdp_explicit")[0, 0] == s_q3
    assert model.eq("drootdp")[0, 0] == -s_q2
    assert model.eq("ddeltaxdp")[0][1, 0] == s_q3
    # static expressions are constant
    assert model.eq("drootdt_total")[0] == 1

    # `e1` depends on a state and is dynamic; `e2` only on `p` and `ws`
    assert model.static_indices("w") == [1]


def _compile(model: DEModel, name: str, tempdir) -> "amici.Model":  # noqa: F821
    from amici.exporters.sundials.de_export import DEExporter

    outdir = Path(tempdir) / name
    exporter = DEExporter(model, output_dir=outdir, model_name=name)
    exporter.generate_model_code()
    exporter.compile_model()
    return import_model_module(name, outdir).get_model()


def _ws_values(k1_init: float, t0: float) -> dict[str, float]:
    """Expected static expression values."""
    q1_ = P1**2
    q2_ = k1_init * q1_ + 1  # p2 at its nominal value
    return {"q1": q1_, "q2": q2_, "q3": q2_ * t0}


def _setup(model, t0, timepoints):
    model.set_t0(t0)
    model.set_timepoints(timepoints)
    # with this value, the event triggers inside the simulated interval
    model.set_fixed_parameters([1.5])
    model.set_reinitialize_fixed_parameter_initial_states(True)
    solver = model.create_solver()
    solver.set_relative_tolerance(1e-12)
    solver.set_absolute_tolerance(1e-14)
    # tight steady-state tolerances, so that the pre-equilibration result
    #  does not introduce noise into the finite differences
    solver.set_relative_tolerance_steady_state(1e-12)
    solver.set_absolute_tolerance_steady_state(1e-14)
    solver.set_relative_tolerance_steady_state_sensi(1e-12)
    solver.set_absolute_tolerance_steady_state_sensi(1e-14)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    return solver


@skip_on_valgrind
# non-zero, so that the `t`-dependent static expression is non-zero
@pytest.mark.parametrize("t0", [0.5, 1.0])
def test_static_expressions_simulation(tempdir, t0):
    """Static expressions reproduce the inlined reference model, including
    sensitivities, and keep their initial values after pre-equilibration
    with different fixed parameters."""
    k1_sim, k1_preeq = 1.5, 3.0
    model_ws = _compile(
        _build_model(inline_ws=False, t0=t0),
        f"ws_model_t0_{t0:g}".replace(".", "_"),
        tempdir,
    )
    # reference models with the static expressions evaluated with the fixed
    #  parameters of the simulation and of the pre-equilibration, resp.
    model_ref_sim = _compile(
        _build_model(inline_ws=True, t0=t0, k1_init=k1_sim),
        f"ws_ref_sim_t0_{t0:g}".replace(".", "_"),
        tempdir,
    )
    model_ref_preeq = _compile(
        _build_model(inline_ws=True, t0=t0, k1_init=k1_preeq),
        f"ws_ref_preeq_t0_{t0:g}".replace(".", "_"),
        tempdir,
    )
    assert model_ws.nws == 3
    assert model_ref_sim.nws == 0

    # avoid output timepoints coinciding with the event times (2.375 for the
    #  simulation and 2.75 for the pre-equilibration value of `k1`), where
    #  finite differences would straddle the jump
    timepoints = np.linspace(0, 4, 9) + t0 + 0.1

    # plain simulation, to generate data
    solver = _setup(model_ws, t0, timepoints)
    rdata = run_simulation(model_ws, solver)
    assert rdata.status == AMICI_SUCCESS
    # the event must actually trigger inside the simulated interval
    assert np.any(np.diff(rdata.x[:, 1]) > 0.5)
    # `ws` is appended to `rdata.w`, with matching expression IDs
    assert list(rdata.expression_ids) == ["e1", "e2", "q1", "q2", "q3"]
    assert rdata.w.shape == (len(timepoints), model_ws.nw + model_ws.nws)
    for ws_id, value in _ws_values(k1_sim, t0).items():
        assert_allclose(rdata.by_id(ws_id), value)
    assert_allclose(rdata.by_id("e2"), P2 * _ws_values(k1_sim, t0)["q2"])

    # without pre-equilibration
    edata_sim = ExpData(rdata, 0.1, 0.0, 1)
    edata_sim.t_start = t0
    edata_sim.fixed_parameters = [k1_sim]
    # pre-equilibration with a different fixed parameter + reinit
    edata_preeq = ExpData(edata_sim)
    edata_preeq.fixed_parameters_pre_equilibration = [k1_preeq]
    edata_preeq.reinitialize_fixed_parameter_initial_states = True

    for edata, model_ref, k1_init in (
        (edata_sim, model_ref_sim, k1_sim),
        (edata_preeq, model_ref_preeq, k1_preeq),
    ):
        rdatas = {}
        for label, model in (("ws", model_ws), ("ref", model_ref)):
            solver = _setup(model, t0, timepoints)
            res = {}
            for meth in (SensitivityMethod.forward, SensitivityMethod.adjoint):
                solver.set_sensitivity_method(meth)
                rdata = run_simulation(model, solver, edata)
                assert rdata.status == AMICI_SUCCESS
                res[meth] = rdata
                if label == "ws":
                    # static expressions keep the values from initialization
                    for ws_id, value in _ws_values(k1_init, t0).items():
                        assert_allclose(rdata.by_id(ws_id), value)
                if meth == SensitivityMethod.forward:
                    # `x_ss` is only accurate to the steady-state tolerance,
                    #  which makes its finite differences noisy; it is
                    #  compared against the reference model below instead
                    # `atol`: with pre-equilibration, `llh` is about -360,
                    #  and its derivative w.r.t. `p2` is about zero
                    check_derivatives(
                        model,
                        solver=solver,
                        edata=edata,
                        atol=1e-4,
                        rtol=1e-4,
                        epsilon=1e-4,
                        skip_fields=["x_ss"],
                    )
            rdatas[label] = res

        fsa_ws = rdatas["ws"][SensitivityMethod.forward]
        fsa_ref = rdatas["ref"][SensitivityMethod.forward]
        assert not np.allclose(fsa_ws.sllh, 0.0)
        assert not np.allclose(fsa_ws.sx[:, 0, :], 0.0)
        assert_allclose(fsa_ws.x_ss, fsa_ref.x_ss, rtol=1e-6, atol=1e-8)
        assert_allclose(fsa_ws.sx_ss, fsa_ref.sx_ss, rtol=1e-6, atol=1e-8)
        assert_allclose(fsa_ws.x, fsa_ref.x, rtol=1e-8, atol=1e-10)
        assert_allclose(fsa_ws.y, fsa_ref.y, rtol=1e-8, atol=1e-10)
        assert_allclose(fsa_ws.sx, fsa_ref.sx, rtol=1e-6, atol=1e-8)
        assert_allclose(fsa_ws.sllh, fsa_ref.sllh, rtol=1e-6, atol=1e-8)
        asa_ws = rdatas["ws"][SensitivityMethod.adjoint]
        asa_ref = rdatas["ref"][SensitivityMethod.adjoint]
        assert_allclose(asa_ws.sllh, asa_ref.sllh, rtol=1e-6, atol=1e-8)
        assert_allclose(asa_ws.sllh, fsa_ws.sllh, rtol=1e-5, atol=1e-7)


@skip_on_valgrind
def test_static_expressions_initial_state(tempdir):
    """`Model.get_initial_state*` use static expressions for the current
    parameters."""
    t0 = 1.0
    model_ws = _compile(
        _build_model(inline_ws=False, t0=t0), "ws_model_x0", tempdir
    )
    model_ref = _compile(
        _build_model(inline_ws=True, t0=t0, k1_init=2.0),
        "ws_ref_x0",
        tempdir,
    )
    for model in (model_ws, model_ref):
        model.set_t0(t0)
        model.set_timepoints([t0 + 1.0])
        model.set_fixed_parameters([1.5])
        # initialize the model state with different parameters
        solver = model.create_solver()
        solver.set_sensitivity_order(SensitivityOrder.first)
        assert run_simulation(model, solver).status == AMICI_SUCCESS
        model.set_fixed_parameters([2.0])
        model.set_free_parameters([0.7, P2])

    assert_allclose(
        model_ws.get_initial_state(t0), model_ref.get_initial_state(t0)
    )
    assert_allclose(
        model_ws.get_initial_state_sensitivities(t0),
        model_ref.get_initial_state_sensitivities(t0),
    )
    assert not np.allclose(model_ws.get_initial_state_sensitivities(t0), 0.0)


@pytest.mark.parametrize(
    "defs, match",
    [
        ([(q1, q1 + p1)], "refers to itself"),
        ([(q1, q2 + p1), (q2, q1 * 2)], "cyclically"),
        ([(q1, p1 * x1)], "may only depend on"),
        ([(p2, p1 * 2)], "also used by other model components"),
        ([(q1, p1), (q1, 3 * p1)], "Duplicate"),
    ],
)
def test_static_expressions_invalid(defs, match):
    """Invalid static expressions are rejected."""
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(FreeParameter(p2, "p2", P2))
    model.add_component(DifferentialState(x1, "x1", sp.Float(1.0), -x1))
    for sym, val in defs:
        model.add_component(StaticExpression(sym, str(sym), val))
    with pytest.raises(ValueError, match=match):
        model.generate_basic_variables()


def test_static_expressions_output_parameters():
    """Parameters that affect the state only via static expressions are no
    output parameters."""
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(FreeParameter(p2, "p2", P2))
    model.add_component(StaticExpression(q1, "q1", p1**2))
    model.add_component(StaticExpression(q2, "q2", q1 + p2))
    model.add_component(DifferentialState(x1, "x1", q1, -x1))
    model.add_component(Observable(y1, "y1", x1 + q2, measurement_symbol=my1))
    model.add_component(SigmaY(sigma_y1, "sigma_y1", sp.Float(1.0)))
    model.generate_basic_variables()
    assert model.output_parameter_observables() == {1: (0,)}


def test_static_expressions_heaviside():
    """Heaviside functions in static expressions become piecewise
    functions, since static expressions are evaluated only once."""
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(DifferentialState(x1, "x1", q1, -x1))
    model.add_component(
        StaticExpression(q1, "q1", sp.Heaviside(t - p1, sp.S.Half))
    )
    model.generate_basic_variables()
    (q1_eq,) = model.eq("ws")
    assert not q1_eq.has(sp.Heaviside)
    assert q1_eq.has(sp.Piecewise)
    assert q1_eq.subs({t: 1.0, p1: 0.5}) == 1
    assert q1_eq.subs({t: 0.0, p1: 0.5}) == 0
    assert q1_eq.subs({t: 0.5, p1: 0.5}) == sp.S.Half
    # no root functions for static expressions
    assert model.num_events() == 0


def test_static_expressions_derivative_order():
    """Derivatives through static expressions don't depend on the order in
    which they are computed."""
    model_a = _build_model(inline_ws=False, t0=1.0)
    dydp_a = model_a.eq("dydp")
    dwdp_a = model_a.eq("dwdp")
    model_b = _build_model(inline_ws=False, t0=1.0)
    dwdp_b = model_b.eq("dwdp")
    dydp_b = model_b.eq("dydp")
    assert dydp_a == dydp_b
    assert dwdp_a == dwdp_b
    assert dwdp_a[0, 0] != 0


@skip_on_valgrind
def test_static_expressions_all_zero(tempdir):
    """Models whose static expressions are all zero compile and simulate."""
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(StaticExpression(q1, "q1", sp.Integer(0)))
    model.add_component(
        DifferentialState(x1, "x1", sp.Float(1.0), -p1 * x1 + q1)
    )
    model.add_component(Observable(y1, "y1", x1 + q1, measurement_symbol=my1))
    model.add_component(SigmaY(sigma_y1, "sigma_y1", sp.Float(1.0)))
    model.add_component(
        LogLikelihoodY(J_y1, "J_y1", 0.5 * (y1 - my1) ** 2 / sigma_y1**2)
    )
    model.generate_basic_variables()
    amici_model = _compile(model, "ws_all_zero", tempdir)
    amici_model.set_timepoints([1.0])
    solver = amici_model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(amici_model, solver)
    assert rdata.status == AMICI_SUCCESS
    assert_allclose(rdata.by_id("q1"), 0.0)
    assert_allclose(rdata.y[0, 0], np.exp(-P1))


def test_static_expressions_sensitivity_name_clashes():
    """Clashing names of static expression sensitivities are rejected."""
    # with another model component
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(FixedParameter(sp.Symbol("sq1__p1"), "sq1__p1", 1.0))
    model.add_component(StaticExpression(q1, "q1", p1**2))
    model.add_component(DifferentialState(x1, "x1", q1, -x1))
    model.generate_basic_variables()
    with pytest.raises(ValueError, match="not unique"):
        model.sym("dwsdp")

    # between static expression sensitivities
    a, a__b, b__c, c = sp.symbols("a a__b b__c c")
    model = DEModel()
    model.add_component(FreeParameter(b__c, "b__c", P1))
    model.add_component(FreeParameter(c, "c", P2))
    model.add_component(StaticExpression(a, "a", b__c**2))
    model.add_component(StaticExpression(a__b, "a__b", c**2))
    model.add_component(DifferentialState(x1, "x1", a + a__b, -x1))
    model.generate_basic_variables()
    with pytest.raises(ValueError, match="not unique"):
        model.sym("dwsdp")


def test_static_expressions_precomputed():
    """`dxdotdp_explicit` can't be precomputed for models with static
    expressions, as it would lack the chain rule via `ws`."""
    model = DEModel()
    model.add_component(FreeParameter(p1, "p1", P1))
    model.add_component(StaticExpression(q1, "q1", p1**2))
    model.add_component(DifferentialState(x1, "x1", sp.Float(1.0), -x1 + q1))
    model.generate_basic_variables()
    with pytest.raises(NotImplementedError, match="static expressions"):
        model._set_precomputed("dxdotdp_explicit", sp.zeros(1, 1))
