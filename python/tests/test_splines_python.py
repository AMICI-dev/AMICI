"""
Test AMICI's Python spline implementation by
creating splines with different properties,
evaluating them and comparing them with
the true analytical values.
"""

import math
import xml.etree.ElementTree as ET

import pytest
import sympy as sp
from amici.importers.sbml.splines import (
    AbstractSpline,
    CubicHermiteSpline,
    UniformGrid,
)
from amici.importers.sbml.utils import create_sbml_model
from amici.importers.utils import (
    amici_time_symbol,
    sbml_time_symbol,
    symbol_with_assumptions,
)
from amici.testing import skip_on_valgrind
from sbmlmath import TimeSymbol, sbml_math_to_sympy


@skip_on_valgrind
def test_SplineUniform():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
    )
    assert math.isclose(float(spline.evaluate(0.0)), 0.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.74609375)
    assert math.isclose(float(spline.evaluate(1.0 / 3)), 2.0)
    assert math.isclose(float(spline.evaluate(0.50)), 1.3437499999999996)
    assert math.isclose(float(spline.evaluate(2.0 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.484375)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)


@skip_on_valgrind
def test_SplineNonUniform():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=[0.0, 0.1, 0.5, 1.0],
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
    )
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.05)), 1.1484375)
    assert math.isclose(float(spline.evaluate(0.10)), 2.0)
    assert math.isclose(float(spline.evaluate(0.25)), 2.0498046875)
    assert math.isclose(float(spline.evaluate(0.50)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.6015625)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)


@skip_on_valgrind
def test_SplineExplicit():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=5),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0, 0.75],
        derivatives_at_nodes=[1.0, 0.0, 0.1, -0.1, 0.0],
    )
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.20)), 1.8000000000000003)
    assert math.isclose(float(spline.evaluate(0.25)), 2.0)
    assert math.isclose(float(spline.evaluate(0.40)), 1.02439999999999985)
    assert math.isclose(float(spline.evaluate(0.50)), 0.5)
    assert math.isclose(float(spline.evaluate(0.60)), 0.6819999999999999)
    assert math.isclose(float(spline.evaluate(0.75)), 1.0)
    assert math.isclose(float(spline.evaluate(0.80)), 0.9707999999999999)
    assert math.isclose(float(spline.evaluate(1.00)), 0.75)


@skip_on_valgrind
def test_SplineZeroBC():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
        bc="zeroderivative",
    )
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.65234375)
    assert math.isclose(float(spline.evaluate(0.50)), 1.3437499999999996)
    assert math.isclose(float(spline.evaluate(0.75)), 0.5078125)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)


@skip_on_valgrind
def test_SplineLogarithmic():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=5),
        values_at_nodes=[0.2, 2.0, 0.5, 1.0, 0.75],
        logarithmic_parametrization=True,
    )
    assert math.isclose(float(spline.evaluate(0.00)), 0.2)
    assert math.isclose(float(spline.evaluate(0.20)), 2.07939779651678)
    assert math.isclose(float(spline.evaluate(0.25)), 2.0)
    assert math.isclose(float(spline.evaluate(0.40)), 0.947459046694449)
    assert math.isclose(float(spline.evaluate(0.50)), 0.5)
    assert math.isclose(float(spline.evaluate(0.60)), 0.545987404053269)
    assert math.isclose(float(spline.evaluate(0.75)), 1.0)
    assert math.isclose(float(spline.evaluate(0.80)), 0.996753014029391)
    assert math.isclose(float(spline.evaluate(1.00)), 0.75)


@skip_on_valgrind
def test_SplineUniformConstantExtrapolation():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
        extrapolate="constant",
    )
    assert math.isclose(float(spline.evaluate(-2.00)), 0.0)
    assert math.isclose(float(spline.evaluate(-1.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.65234375)
    assert math.isclose(float(spline.evaluate(1.0 / 3)), 2.0)
    assert math.isclose(float(spline.evaluate(0.50)), 1.3437499999999996)
    assert math.isclose(float(spline.evaluate(2.0 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.5078125)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)
    assert math.isclose(float(spline.evaluate(2.00)), 1.0)
    assert math.isclose(float(spline.evaluate(3.00)), 1.0)


@skip_on_valgrind
def test_SplineUniformLinearExtrapolation():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
        extrapolate="linear",
    )
    assert math.isclose(float(spline.evaluate(-2.00)), -12.0)
    assert math.isclose(float(spline.evaluate(-1.00)), -6.0)
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.74609375)
    assert math.isclose(float(spline.evaluate(1.0 / 3)), 2.0)
    assert math.isclose(float(spline.evaluate(0.50)), 1.3437499999999996)
    assert math.isclose(float(spline.evaluate(2.0 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.484375)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)
    assert math.isclose(float(spline.evaluate(2.00)), 2.5)
    assert math.isclose(float(spline.evaluate(3.00)), 4.0)


@skip_on_valgrind
def test_SplineUniformPolynomialExtrapolation():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[0.0, 2.0, 0.5, 1.0],
        extrapolate="polynomial",
    )
    assert math.isclose(float(spline.evaluate(-2.00)), 429.0)
    assert math.isclose(float(spline.evaluate(-1.00)), 57.0)
    assert math.isclose(float(spline.evaluate(0.00)), 0.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.74609375)
    assert math.isclose(float(spline.evaluate(1.0 / 3)), 2.0)
    assert math.isclose(float(spline.evaluate(0.50)), 1.3437499999999996)
    assert math.isclose(float(spline.evaluate(2.0 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.484375)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)
    assert math.isclose(float(spline.evaluate(2.00)), -33.5)
    assert math.isclose(float(spline.evaluate(3.00)), -248.0)


@skip_on_valgrind
def test_SplineUniformPeriodicExtrapolation():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[1.0, 2.0, 0.5, 1.0],
        extrapolate="periodic",
    )
    assert math.isclose(float(spline.evaluate(-4 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(-0.5)), 1.2812499999999996)
    assert math.isclose(float(spline.evaluate(0.00)), 1.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.9140625)
    assert math.isclose(float(spline.evaluate(1 / 3)), 2.0)
    assert math.isclose(float(spline.evaluate(0.50)), 1.2812499999999996)
    assert math.isclose(float(spline.evaluate(2 / 3)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.47265625)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)
    assert math.isclose(float(spline.evaluate(1.25)), 1.9140625)
    assert math.isclose(float(spline.evaluate(2.75)), 0.47265625)


@skip_on_valgrind
def test_SplineNonUniformPeriodicExtrapolation():
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=[0.0, 0.1, 0.5, 1.0],
        values_at_nodes=[1.0, 2.0, 0.5, 1.0],
        extrapolate="periodic",
    )
    assert math.isclose(float(spline.evaluate(-1.90)), 2.0)
    assert math.isclose(float(spline.evaluate(-0.25)), 0.3203125)
    assert math.isclose(float(spline.evaluate(0.00)), 1.0)
    assert math.isclose(float(spline.evaluate(0.05)), 1.5296875)
    assert math.isclose(float(spline.evaluate(0.10)), 2.0)
    assert math.isclose(float(spline.evaluate(0.25)), 1.7568359375)
    assert math.isclose(float(spline.evaluate(0.50)), 0.5)
    assert math.isclose(float(spline.evaluate(0.75)), 0.3203125)
    assert math.isclose(float(spline.evaluate(1.00)), 1.0)
    assert math.isclose(float(spline.evaluate(1.50)), 0.5)
    assert math.isclose(float(spline.evaluate(2.05)), 1.5296875)


@skip_on_valgrind
def check_gradient(spline, t, params, params_values, expected, rel_tol=1e-9):
    value = spline.evaluate(t)
    subs = {
        pname: pvalue
        for (pname, pvalue) in zip(params, params_values, strict=True)
    }
    for p, exp in zip(params, expected, strict=True):
        assert math.isclose(
            float(value.diff(p).subs(subs)), exp, rel_tol=rel_tol
        )


@skip_on_valgrind
def test_SplineUniformSensitivity():
    params = (a, b, c) = sp.symbols("a b c")
    params_values = [0.5, 1.0, 2.5]
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[3 * a + b, c**2 - 3, 1, sp.log(b) + 3 * c - 6 * a],
    )
    check_gradient(spline, 0.00, params, params_values, [3.0, 1.0, 0.0])
    check_gradient(
        spline,
        0.25,
        params,
        params_values,
        [0.539062, 0.179688, 4.45312],
        rel_tol=1e-5,
    )
    check_gradient(spline, 1.0 / 3, params, params_values, [0.0, 0.0, 5.0])
    check_gradient(
        spline, 0.50, params, params_values, [0.1875, -0.125, 2.625]
    )
    check_gradient(spline, 2.0 / 3, params, params_values, [0.0, 0.0, 0.0])
    check_gradient(
        spline,
        0.75,
        params,
        params_values,
        [-1.07812, 0.179688, 0.1875],
        rel_tol=1e-5,
    )
    check_gradient(spline, 1.00, params, params_values, [-6.0, 1.0, 3.0])


@skip_on_valgrind
def test_SplineNonUniformSensitivity():
    params = (a, b, c) = sp.symbols("a b c")
    params_values = [0.5, 1.0, 2.5]
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=[0.0, 0.1, 0.5, 1.0],
        values_at_nodes=[3 * a + b, c**2 - 3, 1, sp.log(b) + 3 * c - 6 * a],
    )
    check_gradient(spline, 0.00, params, params_values, [3.0, 1.0, 0.0])
    check_gradient(
        spline,
        0.05,
        params,
        params_values,
        [1.3125, 0.4375, 2.89062],
        rel_tol=1e-5,
    )
    check_gradient(spline, 0.10, params, params_values, [0.0, 0.0, 5.0])
    check_gradient(spline, 0.30, params, params_values, [-0.45, -0.3, 3.6])
    check_gradient(spline, 0.50, params, params_values, [0.0, 0.0, 0.0])
    check_gradient(
        spline, 0.75, params, params_values, [-2.625, 0.4375, 0.921875]
    )
    check_gradient(spline, 1.00, params, params_values, [-6.0, 1.0, 3.0])


@skip_on_valgrind
def test_SplineExplicitSensitivity():
    params = (a, b, c) = sp.symbols("a b c")
    params_values = [0.5, 1.0, 2.5]
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[3 * a + b, c**2 - 3, 1, sp.log(b) + 3 * c - 6 * a],
        derivatives_at_nodes=[
            c**3 - 2,
            sp.sqrt(b) * sp.log(b) + 3 * c,
            4 * a - sp.sin(b),
            1,
        ],
    )
    check_gradient(spline, 0.00, params, params_values, [3.0, 1.0, 0.0])
    check_gradient(
        spline,
        0.25,
        params,
        params_values,
        [0.46875, 0.109375, 4.37109],
        rel_tol=1e-6,
    )
    check_gradient(spline, 1.0 / 3, params, params_values, [0.0, 0.0, 5.0])
    check_gradient(
        spline,
        0.50,
        params,
        params_values,
        [-0.166667, 0.0641793, 2.625],
        rel_tol=1e-5,
    )
    check_gradient(spline, 2.0 / 3, params, params_values, [0.0, 0.0, 0.0])
    check_gradient(
        spline,
        0.75,
        params,
        params_values,
        [-0.75, 0.130923, 0.46875],
        rel_tol=1e-5,
    )
    check_gradient(spline, 1.00, params, params_values, [-6.0, 1.0, 3.0])


@skip_on_valgrind
def test_spline_annotation_roundtrip():
    """A spline's AMICI annotation round-trips through SBML unchanged,
    including rational node/value literals, which must come back as
    ``sp.Rational`` (``is_Number == True``) for
    ``AbstractSpline.__init__``'s validation checks to apply."""
    spline = CubicHermiteSpline(
        "spline1",
        nodes=[0, sp.Rational(1, 3), 2],
        values_at_nodes=[0, sp.Rational(2, 7), 4],
        derivatives_at_nodes=[1, 2, 3],
    )

    _, model = create_sbml_model("test_model")
    spline.add_to_sbml_model(model, auto_add="spline")

    rule = model.getRuleByVariable("spline1")
    assert rule is not None

    annotation = AbstractSpline.get_annotation(rule)
    assert annotation is not None
    spline_read = AbstractSpline.from_annotation(
        sp.Symbol("spline1", real=True), annotation, locals_={}
    )

    assert list(spline_read.nodes) == list(spline.nodes)
    assert list(spline_read.values_at_nodes) == list(spline.values_at_nodes)
    assert list(spline_read.derivatives_at_nodes) == list(
        spline.derivatives_at_nodes
    )
    assert all(n.is_Number for n in spline_read.nodes)
    assert all(v.is_Number for v in spline_read.values_at_nodes)


@skip_on_valgrind
def test_spline_fallback_formula_roundtrip():
    """A spline's fallback assignment-rule formula round-trips to an
    equivalent function, with model time as a proper SBML `<csymbol>`."""
    spline = CubicHermiteSpline(
        "spline1",
        nodes=[0, 1, 2],
        values_at_nodes=[0, 1, 4],
        derivatives_at_nodes=[1, 2, 3],
    )

    _, model = create_sbml_model("test_model")
    spline.add_to_sbml_model(model, auto_add="spline")
    rule = model.getRuleByVariable("spline1")

    parsed = sbml_math_to_sympy(
        rule.getMath(),
        symbol_kwargs={"real": True},
        ignore_units=True,
        evaluate=False,
    )
    # time must be a proper `<csymbol>`, not just a symbol named "time"
    assert parsed.atoms(TimeSymbol) == {TimeSymbol("time")}
    read_back = parsed.replace(TimeSymbol, lambda *args: sbml_time_symbol)

    # mathml_formula already has `sbml_time_symbol` substituted in
    original = spline.mathml_formula

    for t in [-0.5, 0, 0.3, 1.0, 1.7, 2.0, 2.5]:
        expected = float(original.subs(sbml_time_symbol, t))
        actual = float(read_back.subs(sbml_time_symbol, t))
        assert actual == expected, (t, actual, expected)


@skip_on_valgrind
def test_SplineLogarithmicSensitivity():
    params = (a, b, c) = sp.symbols("a b c")
    params_values = [0.5, 1.0, 2.5]
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=4),
        values_at_nodes=[3 * a + b, c**2 - 3, 1, sp.log(b) + 3 * c - 6 * a],
        logarithmic_parametrization=True,
    )
    check_gradient(spline, 0.00, params, params_values, [3.0, 1.0, 0.0])
    check_gradient(
        spline,
        0.25,
        params,
        params_values,
        [0.585881, 0.195294, 4.38532],
        rel_tol=1e-5,
    )
    check_gradient(spline, 1.0 / 3, params, params_values, [0.0, 0.0, 5.0])
    check_gradient(
        spline,
        0.50,
        params,
        params_values,
        [0.514003, -0.132395, 1.52044],
        rel_tol=1e-5,
    )
    check_gradient(spline, 2.0 / 3, params, params_values, [0.0, 0.0, 0.0])
    check_gradient(
        spline,
        0.75,
        params,
        params_values,
        [-0.820743, 0.13679, -0.0577988],
        rel_tol=1e-5,
    )
    check_gradient(spline, 1.00, params, params_values, [-6.0, 1.0, 3.0])


@skip_on_valgrind
def test_construction_from_strings_matches_canonical_symbols():
    """Node/value strings referencing model symbols must resolve to the
    same ``Symbol`` objects as :func:`symbol_with_assumptions`, not to a
    plain, non-matching ``sp.sympify`` result."""
    p1 = symbol_with_assumptions("p1")
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=2),
        values_at_nodes=["p1", 2.0],
    )
    assert spline.values_at_nodes[0] == p1
    assert spline._parameters() == {p1}


@skip_on_valgrind
def test_construction_from_strings_avoids_sympy_builtin_clash():
    """A node/value string like ``"I"`` must not be silently reinterpreted
    as a sympy builtin (``ImaginaryUnit``, ``Exp1``, ...)."""
    i_sym = symbol_with_assumptions("I")
    spline = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=2),
        values_at_nodes=["I", 2.0],
    )
    assert spline.values_at_nodes[0] == i_sym
    assert spline.values_at_nodes[0].is_Symbol


@skip_on_valgrind
def test_construction_from_invalid_string_raises_value_error():
    with pytest.raises(ValueError):
        CubicHermiteSpline(
            sbml_id="f",
            evaluate_at=amici_time_symbol,
            nodes=UniformGrid(0, 1, number_of_nodes=2),
            values_at_nodes=["1 +", 2.0],
        )


@skip_on_valgrind
def test_from_annotation_substitutes_local_symbols():
    """``locals_`` passed to ``AbstractSpline.from_annotation`` must be
    substituted into the parsed formulas, analogous to
    ``SbmlImporter._sympify``."""
    my_reaction = symbol_with_assumptions("my_reaction")
    kinetic_law = sp.sympify("2 * p1 * p2")

    original = CubicHermiteSpline(
        sbml_id="f",
        evaluate_at=amici_time_symbol,
        nodes=UniformGrid(0, 1, number_of_nodes=2),
        values_at_nodes=[my_reaction, 2.0],
    )
    annotation = ET.fromstring(original.amici_annotation)
    parsed = AbstractSpline.from_annotation(
        symbol_with_assumptions("f"),
        annotation,
        locals_={"my_reaction": kinetic_law},
    )
    assert parsed.values_at_nodes[0] == kinetic_law
    assert float(parsed.values_at_nodes[1]) == 2.0


@skip_on_valgrind
@pytest.mark.parametrize(
    "bc,extrapolate,nodes",
    [
        (None, None, [0, 0.3, 1.0, 1.5]),
        (None, "linear", [0, 0.3, 1.0, 1.5]),
        ("zeroderivative", "constant", UniformGrid(0, 1.5, number_of_nodes=4)),
        (None, "polynomial", UniformGrid(0, 1.5, number_of_nodes=4)),
        ("periodic", "periodic", UniformGrid(0, 1.5, number_of_nodes=4)),
        (
            "periodic",
            ("periodic", None),
            UniformGrid(0, 1.5, number_of_nodes=4),
        ),
    ],
)
def test_spline_integrate(bc, extrapolate, nodes):
    """Compare `AbstractSpline.integrate` against numerical quadrature."""
    import numpy as np

    p = sp.Symbol("p")
    params = {p: 2.5}
    spline = CubicHermiteSpline(
        "y",
        nodes=nodes,
        values_at_nodes=[1, p, -1, 1],
        bc=bc,
        extrapolate=extrapolate,
    )
    x = sp.Dummy("x")
    formula = spline._formula(x=x, cache=False)
    breakpoints = sorted(
        {float(n) + 1.5 * k for n in spline.nodes for k in (-1, 0, 1, 2)}
    )
    # Gauss-Legendre quadrature, exact for the polynomial pieces
    gl_x, gl_w = np.polynomial.legendre.leggauss(4)

    def quad(expr, a, b):
        pts = [a] + [c for c in breakpoints if a < c < b] + [b]
        res = 0.0
        for lo, hi in zip(pts[:-1], pts[1:]):
            for xi, wi in zip(gl_x, gl_w):
                xx = (hi - lo) / 2 * xi + (hi + lo) / 2
                res += wi * (hi - lo) / 2 * float(expr.subs(x, xx))
        return res

    # the analytical antiderivatives are used, not the symbolic fallback
    assert (
        spline._antiderivatives(periodic="periodic" in spline.extrapolate)
        is not None
    )

    f = formula.subs(params)
    dfdp = formula.diff(p).subs(params)
    any_nonzero_deriv = False
    for x0, x1 in [
        (0, sp.Rational(3, 4)),
        (sp.Rational(1, 5), sp.Rational(13, 10)),
        (sp.Rational(-1, 2), sp.Rational(1, 10)),
        (sp.Rational(-1, 1), sp.Rational(-1, 2)),
        (sp.Rational(6, 5), sp.Rational(37, 10)),
        (sp.Rational(-1, 1), sp.Rational(37, 10)),
        (sp.Rational(1, 5), sp.pi),
    ]:
        if "periodic" not in spline.extrapolate:
            if spline.extrapolate[0] is None and x0 < 0:
                continue
            if spline.extrapolate[1] is None and x1 > 1.5:
                continue
        integral = spline.integrate(x0, x1)
        assert math.isclose(
            float(integral.subs(params)),
            quad(f, float(x0), float(x1)),
            rel_tol=1e-12,
            abs_tol=1e-12,
        ), (x0, x1)
        # parameter dependence is captured
        expected_deriv = quad(dfdp, float(x0), float(x1))
        any_nonzero_deriv |= expected_deriv != 0
        assert math.isclose(
            float(integral.diff(p).subs(params)),
            expected_deriv,
            rel_tol=1e-12,
            abs_tol=1e-12,
        ), (x0, x1)
    assert any_nonzero_deriv
