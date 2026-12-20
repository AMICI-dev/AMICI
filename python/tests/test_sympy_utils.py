"""Tests related to the sympy_utils module."""

import contextlib
import importlib

import pytest
import sympy as sp
from amici._symbolic.sympy_utils import (
    _DERIVATIVE_PATCHES,
    _MIN_PARALLEL_ELEMENTS,
    _custom_abs_eval_derivative,
    _custom_pow_eval_derivative,
    _get_mp_context,
    _get_n_procs,
    _get_pool,
    _memoized_powsimp,
    _monkeypatched,
    _parallel_applyfunc,
    _piecewise_to_minmax,
    _shutdown_pool,
    _solve_unrounded,
    free_symbols_recursive,
    smart_jacobian,
)
from amici.testing import skip_on_valgrind


@pytest.fixture
def nprocs(request, monkeypatch):
    """Set ``AMICI_IMPORT_NPROCS`` and clean up any worker pool afterwards."""
    monkeypatch.setenv("AMICI_IMPORT_NPROCS", str(request.param))
    yield request.param
    _shutdown_pool()


def _simplify(x):
    """Module-level (i.e. picklable) simplification function."""
    return sp.simplify(x)


def _diff_x(expr):
    """Module-level (i.e. picklable) derivative with respect to ``x``."""
    return expr.diff(sp.Symbol("x"))


@skip_on_valgrind
def test_monkeypatch():
    t = sp.Symbol("t")
    n = sp.Symbol("n")
    vals = [(t, 0), (n, 1)]

    # check that the removable singularity still exists
    assert (t**n).diff(t).subs(vals) is sp.nan

    # check that we can monkeypatch it out
    with _monkeypatched(
        sp.Pow, "_eval_derivative", _custom_pow_eval_derivative
    ):
        assert (t**n).diff(t).subs(vals) is not sp.nan

    # check that the monkeypatch is transient
    assert (t**n).diff(t).subs(vals) is sp.nan


@skip_on_valgrind
def test_abs_derivative():
    """``Abs`` derivatives don't involve ``re``, ``im``, or ``arg``, also if
    sympy can't prove the argument to be real
    (https://github.com/AMICI-dev/AMICI/issues/3760)."""
    k, x = sp.symbols("k x", real=True)
    f = k * sp.log(x)
    complex_parts = (sp.re, sp.im, sp.arg)

    # sympy can't prove that log(x) is real
    assert sp.Abs(f).diff(k).has(*complex_parts)

    # sympy's cache doesn't record which rule a derivative was computed with
    #  (https://github.com/AMICI-dev/AMICI/issues/3737)
    sp.core.cache.clear_cache()
    with _monkeypatched(
        sp.Abs, "_eval_derivative", _custom_abs_eval_derivative
    ):
        assert sp.Abs(f).diff(k) == sp.sign(f) * sp.log(x)
        assert sp.Abs(f).diff(x) == sp.sign(f) * k / x
        # same as sympy's result for arguments that are known to be real
        assert sp.Abs(k * x).diff(k) == x * sp.sign(k * x)

    # check that the monkeypatch is transient
    sp.core.cache.clear_cache()
    assert sp.Abs(f).diff(k).has(*complex_parts)


@skip_on_valgrind
def test_rewrite_piecewise_minmax():
    """Test rewriting of piecewise min/max to sympy Min/Max functions."""
    x, y, z = sp.symbols("x y z")

    assert sp.Piecewise((x, x < y), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Min(x, y)
    assert sp.Piecewise((x, x <= y), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Min(x, y)
    assert sp.Piecewise((x, x > y), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Max(x, y)
    assert sp.Piecewise((x, x >= y), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Max(x, y)
    assert sp.Piecewise((x, y > x), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Min(x, y)
    assert sp.Piecewise((x, y >= x), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Min(x, y)
    assert sp.Piecewise((x, y < x), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Max(x, y)
    assert sp.Piecewise((x, y <= x), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Max(x, y)

    # can't replace
    assert sp.Piecewise((z, y <= x), (y, True)).replace(
        sp.Piecewise, _piecewise_to_minmax
    ) == sp.Piecewise((z, y <= x), (y, True))

    # replace recursively
    expr = sp.Piecewise(
        (sp.Piecewise((x, x < y), (y, True)), x < z),
        (sp.Piecewise((y, y < z), (z, True)), True),
    )
    replaced = expr.replace(sp.Piecewise, _piecewise_to_minmax)
    expected = sp.Piecewise(
        (sp.Min(x, y), x < z),
        (sp.Min(y, z), True),
    )
    assert replaced == expected


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [1, 2], indirect=True)
def test_smart_jacobian(nprocs):
    """Serial and parallel jacobians must agree with sympy's."""
    # enough elements to exceed the serial-processing threshold
    x = sp.Matrix(sp.symbols("x0:6"))
    eq = sp.Matrix([xi**2 * xj + sp.sin(xi) for xi in x for xj in x])
    expected = eq.jacobian(x)

    actual = smart_jacobian(eq, x)

    assert actual.shape == expected.shape
    assert (sp.Matrix(actual) - expected).is_zero_matrix

    # empty input gives an empty matrix, not an error
    empty = smart_jacobian(sp.Matrix(0, 1, []), x)
    assert empty.shape == (0, len(x))


def test_smart_jacobian_sparse_rows():
    """Rows only get entries for the variables they contain, also for
    repeated variables and for symbols that are not variables."""
    x = sp.symbols("x0:4")
    p = sp.Symbol("p")
    eq = sp.Matrix([p * x[2], x[0] + x[3] ** 2, p, 0])
    sym_var = sp.Matrix([x[0], x[1], x[2], x[3], x[0]])

    actual = smart_jacobian(eq, sym_var)

    assert actual.shape == (4, 5)
    assert sp.Matrix(actual) == eq.jacobian(sym_var)


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [1, 2], indirect=True)
def test_smart_jacobian_non_symbol_vars(nprocs):
    """The sparsity pattern must also be correct for non-``Symbol`` vars."""
    t = sp.Symbol("t")
    funcs = sp.Matrix([sp.Function("x")(t), sp.Function("y")(t)])
    eq = sp.Matrix([f**2 for f in funcs] * 10)

    actual = smart_jacobian(eq, funcs)

    assert (sp.Matrix(actual) - eq.jacobian(funcs)).is_zero_matrix


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [1, 2], indirect=True)
@pytest.mark.parametrize("n_elements", [4, 40])
@pytest.mark.parametrize("sparse", [True, False])
def test_parallel_applyfunc(nprocs, n_elements, sparse):
    """``_parallel_applyfunc`` must match ``Matrix.applyfunc``.

    Tested for dense/sparse matrices and for element counts below and above
    the threshold for switching to serial processing.
    """
    x = sp.Symbol("x")
    entries = [x ** (i + 2) / x for i in range(n_elements)]
    if sparse:
        obj = sp.MutableSparseMatrix(
            n_elements,
            n_elements,
            {(i, i): entry for i, entry in enumerate(entries)},
        )
    else:
        obj = sp.MutableDenseMatrix(n_elements, 1, entries)

    actual = _parallel_applyfunc(obj, _simplify)

    assert type(actual) is type(obj)
    assert actual == obj.applyfunc(_simplify)


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [1, 2], indirect=True)
@pytest.mark.parametrize("term", ["pow", "abs"])
def test_pool_uses_derivative_patches(nprocs, term):
    """Derivatives computed in the worker pool must use the derivative
    patches (https://github.com/AMICI-dev/AMICI/issues/3735),
    also after the workers computed unpatched derivatives (see
    https://github.com/AMICI-dev/AMICI/issues/3737)."""
    x, k, h = sp.symbols("x K h")
    term = {"pow": (x / k) ** h, "abs": sp.Abs(k * sp.log(x))}[term]
    # enough elements for the pool to be used
    n = 2 * _MIN_PARALLEL_ELEMENTS
    eq = sp.Matrix([term * sp.Symbol(f"z{i}") for i in range(n)])

    def patch():
        stack = contextlib.ExitStack()
        for cls, func in _DERIVATIVE_PATCHES:
            stack.enter_context(_monkeypatched(cls, "_eval_derivative", func))
        return stack

    # sympy's cache doesn't record which rule a derivative was computed
    #  with. Start with an empty cache and new workers.
    sp.core.cache.clear_cache()
    _shutdown_pool()
    with patch():
        expected = eq.jacobian([x])
    sp.core.cache.clear_cache()
    # the test only means something if the patch changes the result
    assert expected != eq.jacobian([x])

    # unpatched work first, so that its derivatives may get cached
    smart_jacobian(eq, sp.Matrix([x]))
    # only the caches of the workers are under test here
    sp.core.cache.clear_cache()

    with patch():
        jacobian = smart_jacobian(eq, sp.Matrix([x]))
        applied = _parallel_applyfunc(eq, _diff_x)

    assert sp.Matrix(jacobian) == expected
    assert applied == expected


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [2], indirect=True)
def test_parallel_applyfunc_unpicklable(nprocs):
    """Unpicklable functions must give an actionable error message."""
    x = sp.Symbol("x")
    obj = sp.MutableDenseMatrix(40, 1, [x**2 / x] * 40)

    with pytest.raises(ValueError, match="Couldn't pickle"):
        _parallel_applyfunc(obj, lambda e: sp.simplify(e))


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [2], indirect=True)
def test_pool_is_reused(nprocs):
    """The worker pool must be created once and reused."""
    pool = _get_pool(2)
    assert _get_pool(2) is pool
    # ... but recreated if a different number of processes is requested
    assert _get_pool(3) is not pool


@skip_on_valgrind
def test_get_mp_context():
    import multiprocessing

    available = multiprocessing.get_all_start_methods()
    expected = "forkserver" if "forkserver" in available else "spawn"
    # in particular, never fork the (potentially multi-threaded) main process
    assert _get_mp_context().get_start_method() == expected


@skip_on_valgrind
def test_get_n_procs(monkeypatch):
    monkeypatch.delenv("AMICI_IMPORT_NPROCS", raising=False)
    assert _get_n_procs() == 1

    monkeypatch.setenv("AMICI_IMPORT_NPROCS", "4")
    assert _get_n_procs() == 4

    for invalid in ("0", "-1", "some_string", ""):
        monkeypatch.setenv("AMICI_IMPORT_NPROCS", invalid)
        with pytest.raises(ValueError, match="AMICI_IMPORT_NPROCS"):
            _get_n_procs()


def test_free_symbols_recursive():
    """Defined symbols are resolved recursively, and are part of the result
    themselves."""
    a, b, c, d, w1, w2, w3 = sp.symbols("a b c d w1 w2 w3")
    definitions = {w1: a + w2, w2: b * c, w3: d}

    assert free_symbols_recursive([sp.sin(w1), sp.Matrix([c, 2])], {}) == {
        w1,
        c,
    }
    assert free_symbols_recursive([sp.sin(w1)], definitions) == {
        w1,
        w2,
        a,
        b,
        c,
    }
    assert free_symbols_recursive([], definitions) == set()


def test_memoized_powsimp(monkeypatch):
    """`_memoized_powsimp` gives the same result as `sympy.powsimp`, but
    simplifies repeated subexpressions only once."""
    x, y, z = sp.symbols("x y z")
    e = x
    for _ in range(3):
        e = sp.Piecewise((x**y * e**z, x > 1), (e * sp.exp(e), True)) * e

    # count `powsimp` invocations, each of which sympifies its argument once
    powsimp_module = importlib.import_module("sympy.simplify.powsimp")
    sympify = powsimp_module.sympify
    n_calls = 0

    def counting_sympify(*args, **kwargs):
        nonlocal n_calls
        n_calls += 1
        return sympify(*args, **kwargs)

    monkeypatch.setattr(powsimp_module, "sympify", counting_sympify)

    expected = sp.powsimp(e, deep=True)
    n_calls_plain = n_calls
    n_calls = 0
    actual = _memoized_powsimp(e, deep=True)
    assert sp.srepr(actual) == sp.srepr(expected)
    # atoms aren't cached, so `powsimp` runs once per argument of each
    #  distinct subexpression, plus some calls on parts of those
    n_args = sum(len(x.args) for x in set(sp.preorder_traversal(e)))
    # make sure the test expression is suitable
    assert n_calls_plain > 100 * n_args
    assert n_calls < 8 * n_args

    for expr, kwargs in (
        (x**y * x**z, {}),
        (x**y * x**z, {"combine": "base"}),
        ((x * y) ** z * x**z, {"force": True, "deep": True}),
        # equal to 1 and x**2, respectively, with sympy<1.13
        (sp.Float(1.0) * x**2.0 * sp.exp(x) * sp.exp(y), {"deep": True}),
        (sp.Piecewise((x**y * x**z, x > 1), (1, True)), {"deep": True}),
        ("x**y * x**z", {}),
    ):
        assert sp.srepr(_memoized_powsimp(expr, **kwargs)) == sp.srepr(
            sp.powsimp(expr, **kwargs)
        )


def test_memoized_powsimp_recursion_error(monkeypatch):
    """`_memoized_powsimp` falls back to `sympy.powsimp` on `RecursionError`."""
    x, y = sp.symbols("x y")
    e = sp.exp(x) * sp.exp(y) + x**y * x
    expected = sp.powsimp(e, deep=True)

    powsimp_module = importlib.import_module("sympy.simplify.powsimp")
    sympify = powsimp_module.sympify
    n_sympify = 0

    def failing_sympify(*args, **kwargs):
        nonlocal n_sympify
        n_sympify += 1
        if n_sympify == 1:
            raise RecursionError
        return sympify(*args, **kwargs)

    n_fallback = 0
    powsimp = sp.powsimp

    def counting_powsimp(*args, **kwargs):
        nonlocal n_fallback
        n_fallback += 1
        return powsimp(*args, **kwargs)

    monkeypatch.setattr(powsimp_module, "sympify", failing_sympify)
    monkeypatch.setattr(sp, "powsimp", counting_powsimp)
    assert sp.srepr(_memoized_powsimp(e, deep=True)) == sp.srepr(expected)
    assert n_fallback == 1


def test_solve_unrounded():
    """Equations aren't solved with rounded floats."""
    t = sp.Symbol("t", real=True)
    with pytest.raises(NotImplementedError):
        _solve_unrounded(t - 1.00000001, t)
    # not changed, or only by rounding errors (and no overflow for huge
    #  floats)
    for expr in (
        t - 2.5,
        sp.exp(t) - 0.6931471805599453,
        t - sp.Float("1e400"),
    ):
        assert _solve_unrounded(expr, t) == sp.solve(expr, t)
