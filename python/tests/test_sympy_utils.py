"""Tests related to the sympy_utils module."""

import contextlib
import importlib

import pytest
import sympy as sp
from amici._symbolic.sympy_utils import (
    _DERIVATIVE_PATCHES,
    _MIN_PARALLEL_ELEMENTS,
    _get_mp_context,
    _get_n_procs,
    _get_pool,
    _memoized_powsimp,
    _monkeypatch_sympy,
    _parallel_applyfunc,
    _piecewise_to_minmax,
    _shutdown_pool,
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
def test_pow_derivative():
    """AMICI's ``Pow`` derivative rule avoids a removable singularity."""
    t, n = sp.symbols("t n")

    def diff_t():
        return (t**n).diff(t).subs([(t, 0), (n, 1)])

    # check that the removable singularity still exists
    assert diff_t() is sp.nan

    # check that we can monkeypatch it out
    assert _monkeypatch_sympy(diff_t)() == 1

    # check that the monkeypatch is transient
    assert diff_t() is sp.nan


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

    @_monkeypatch_sympy
    def check_patched():
        assert sp.Abs(f).diff(k) == sp.sign(f) * sp.log(x)
        assert sp.Abs(f).diff(x) == sp.sign(f) * k / x
        # same as sympy's result for arguments that are known to be real
        assert sp.Abs(k * x).diff(k) == x * sp.sign(k * x)

    check_patched()

    # check that the monkeypatch is transient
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
@pytest.mark.parametrize("term", ["pow", "abs"])
@pytest.mark.parametrize(
    "patched_first", [True, False], ids=["patched_first", "unpatched_first"]
)
@pytest.mark.parametrize("raises", [False, True], ids=["returns", "raises"])
def test_monkeypatch_sympy_rule_switch(term, patched_first, raises):
    """Switching derivative rules doesn't reuse SymPy's cached derivatives.

    Also if the patched function raises.
    See https://github.com/AMICI-dev/AMICI/issues/3737.
    """
    x, k, h, z = sp.symbols("x K h z")
    # derivatives of products are cached by sympy
    expr = {"pow": (x / k) ** h, "abs": sp.Abs(k * sp.log(x))}[term] * z

    def diff_x():
        return expr.diff(x)

    results = []

    @_monkeypatch_sympy
    def diff_x_patched():
        results.append(diff_x())
        if raises:
            raise RuntimeError("expected")

    def run_patched():
        with (
            pytest.raises(RuntimeError, match="expected")
            if raises
            else contextlib.nullcontext()
        ):
            diff_x_patched()
        return results.pop()

    sp.core.cache.clear_cache()
    expected_patched = run_patched()
    sp.core.cache.clear_cache()
    expected_unpatched = diff_x()
    # the test only means something if the patch changes the result
    assert expected_patched != expected_unpatched

    sp.core.cache.clear_cache()
    if patched_first:
        assert run_patched() == expected_patched
        assert diff_x() == expected_unpatched
    else:
        assert diff_x() == expected_unpatched
        assert run_patched() == expected_patched

    for cls, patch in _DERIVATIVE_PATCHES:
        assert cls._eval_derivative is not patch


@skip_on_valgrind
def test_monkeypatch_sympy_nested(monkeypatch):
    """Nested patching doesn't clear SymPy's cache again."""
    n_clears = 0
    clear_cache = sp.core.cache.clear_cache

    def counting_clear_cache():
        nonlocal n_clears
        n_clears += 1
        clear_cache()

    monkeypatch.setattr(sp.core.cache, "clear_cache", counting_clear_cache)

    @_monkeypatch_sympy
    def inner():
        return n_clears

    @_monkeypatch_sympy
    def outer():
        return inner()

    # cleared once upon entering the outer function, not by the inner one
    assert outer() == 1
    # and once more upon leaving the outer function
    assert n_clears == 2
    for cls, patch in _DERIVATIVE_PATCHES:
        assert cls._eval_derivative is not patch


@skip_on_valgrind
@pytest.mark.parametrize("nprocs", [1, 2], indirect=True)
@pytest.mark.parametrize("term", ["pow", "abs"])
def test_pool_uses_derivative_patches(nprocs, term):
    """Derivatives computed in the worker pool use the derivative patches.

    Also after the workers did work for an unpatched caller, and without
    reusing the importing process's unpatched derivatives (nprocs=1).
    See https://github.com/AMICI-dev/AMICI/issues/3735 and
    https://github.com/AMICI-dev/AMICI/issues/3737.
    """
    x, k, h = sp.symbols("x K h")
    term = {"pow": (x / k) ** h, "abs": sp.Abs(k * sp.log(x))}[term]
    # enough elements for the pool to be used
    n = 2 * _MIN_PARALLEL_ELEMENTS
    eq = sp.Matrix([term * sp.Symbol(f"z{i}") for i in range(n)])

    # start with new workers
    _shutdown_pool()
    expected = _monkeypatch_sympy(eq.jacobian)([x])
    # the test only means something if the patch changes the result
    #  (clearing the cache here keeps this check independent of the clearing
    #  upon removing the patches, which is tested separately)
    sp.core.cache.clear_cache()
    assert expected != eq.jacobian([x])

    # an unpatched caller must not make the workers use sympy's rules
    smart_jacobian(eq, sp.Matrix([x]))

    @_monkeypatch_sympy
    def compute():
        return (
            smart_jacobian(eq, sp.Matrix([x])),
            _parallel_applyfunc(eq, _diff_x),
        )

    jacobian, applied = compute()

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
