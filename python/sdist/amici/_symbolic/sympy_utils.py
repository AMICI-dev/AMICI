"""Functionality for working with sympy objects."""

import atexit
import contextlib
import importlib
import logging
import os
import threading
import types
from collections.abc import Callable, Iterable, Mapping
from functools import wraps
from itertools import starmap
from typing import TYPE_CHECKING, Any

import sympy as sp

from amici.logging import get_logger, log_execution_time

if TYPE_CHECKING:
    from multiprocessing.pool import Pool

logger = get_logger(__name__, logging.ERROR)

__all__ = [
    "free_symbols_recursive",
    "smart_jacobian",
    "smart_multiply",
    "smart_is_zero_matrix",
    "_monkeypatch_sympy",
    "_parallel_applyfunc",
    "_piecewise_to_minmax",
    "solve_minmax_trigger_for_t",
    "exact_condition_root",
    "is_exact_condition_root",
]

# Number of matrix elements below which the inter-process communication
#  overhead is expected to outweigh any speed-up from parallel processing.
_MIN_PARALLEL_ELEMENTS = 16

# `sympy.simplify.powsimp` is shadowed by the function of that name
_powsimp_module = importlib.import_module("sympy.simplify.powsimp")

# The worker pool for parallel model import, the ``(n_procs, pid)`` it was
#  created for, and the lock guarding both. Creating a worker pool is expensive
#  (every worker has to import sympy and amici), and model import performs many
#  parallelizable operations. Therefore, a single pool is created lazily and
#  reused for all of them, instead of creating a new one for each operation.
_pool: "Pool | None" = None
_pool_config: tuple[int, int] | None = None
_pool_lock = threading.RLock()


def _get_n_procs() -> int:
    """Number of processes to be used for model import.

    Controlled via the ``AMICI_IMPORT_NPROCS`` environment variable.
    """
    val = os.environ.get("AMICI_IMPORT_NPROCS", "1")
    try:
        n_procs = int(val)
        if n_procs < 1:
            raise ValueError
    except ValueError:
        raise ValueError(
            f"Invalid value for AMICI_IMPORT_NPROCS: {val!r}. "
            "Must be a positive integer."
        ) from None
    return n_procs


def _get_mp_context():
    """Get the multiprocessing context to be used for model import.

    ``fork`` is not used, since forking a potentially multi-threaded process
    may deadlock (see e.g. https://stackoverflow.com/a/66113051).

    ``forkserver`` is used where available, because its workers are forked from
    a small, single-threaded server process that imports sympy and amici only
    once, whereas every ``spawn`` worker has to import them from scratch. This
    makes creating a pool several times cheaper, without being affected by the
    problems of forking the main process. Where ``forkserver`` is unavailable
    (Windows), ``spawn`` is used.
    """
    from multiprocessing import get_all_start_methods, get_context

    if "forkserver" not in get_all_start_methods():
        return get_context("spawn")

    ctx = get_context("forkserver")
    # import the modules required by the workers once in the forkserver
    #  process, instead of once in every worker process
    #  (unimportable modules are silently ignored by the forkserver)
    ctx.set_forkserver_preload(["sympy", __name__])
    return ctx


def _get_pool(n_procs: int) -> "Pool":
    """Get the (lazily created) worker pool with ``n_procs`` processes."""
    global _pool, _pool_config

    with _pool_lock:
        if _pool is not None and _pool_config != (n_procs, os.getpid()):
            # either the requested number of processes changed, or we are in a
            #  forked child process that inherited the parent's unusable pool
            _shutdown_pool()

        if _pool is None:
            _pool = _get_mp_context().Pool(
                n_procs, initializer=_patch_derivatives
            )
            _pool_config = (n_procs, os.getpid())

        return _pool


def _shutdown_pool() -> None:
    """Shut down the worker pool, if any."""
    global _pool, _pool_config

    with _pool_lock:
        if _pool is None:
            return
        if _pool_config[1] == os.getpid():
            # only the process that created the pool may terminate it
            _pool.terminate()
            _pool.join()
        _pool = _pool_config = None


atexit.register(_shutdown_pool)


def _custom_pow_eval_derivative(self, s):
    """
    Custom Pow derivative that removes a removable singularity for
    ``self.base == 0`` and ``self.base.diff(s) == 0``. This function is
    intended to be monkeypatched into :py:method:`sympy.Pow._eval_derivative`.

    :param self:
        sp.Pow class

    :param s:
        variable with respect to which the derivative will be computed
    """
    dbase = self.base.diff(s)
    dexp = self.exp.diff(s)
    part1 = sp.Pow(self.base, self.exp - 1) * self.exp * dbase
    part2 = self * dexp * sp.log(self.base)
    if self.base.is_nonzero or dbase.is_nonzero or part2.is_zero:
        # first piece never applies or is zero anyway
        return part1 + part2

    return part1 + sp.Piecewise(
        (self.base, sp.And(sp.Eq(self.base, 0), sp.Eq(dbase, 0))),
        (part2, True),
    )


def _custom_abs_eval_derivative(self, s):
    """Derivative of ``Abs`` for real-valued arguments.

    SymPy uses the derivative for complex arguments, involving ``re``,
    ``im``, or ``arg``, if it can't prove that the argument is real
    (e.g., ``log(x)`` for real ``x``). All model quantities are real-valued,
    so we use SymPy's rule for real arguments, ``sign(f) * df/ds``.
    This function is intended to be monkeypatched into
    :py:meth:`sympy.Abs._eval_derivative`.
    """
    arg = self.args[0]
    return sp.sign(arg) * arg.diff(s)


#: ``_eval_derivative`` replacements applied during model import
_DERIVATIVE_PATCHES = (
    (sp.Pow, _custom_pow_eval_derivative),
    (sp.Abs, _custom_abs_eval_derivative),
)


def _patch_derivatives() -> None:
    """Apply :data:`_DERIVATIVE_PATCHES` for the rest of the process.

    Initializer for the import worker pool. The workers don't inherit the
    patches from :func:`_monkeypatch_sympy` in the calling process. Patching
    them permanently, rather than per task, also keeps their sympy cache
    free of derivatives computed by sympy's own rules.
    """
    for cls, patch in _DERIVATIVE_PATCHES:
        cls._eval_derivative = patch


@contextlib.contextmanager
def _monkeypatched(obj: object, name: str, patch: Any):
    """
    Temporarily monkeypatches an object.

    :param obj:
        object to be patched

    :param name:
        name of the attribute to be patched

    :param patch:
        patched value
    """
    pre_patched_value = getattr(obj, name)
    setattr(obj, name, patch)
    try:
        yield object
    finally:
        setattr(obj, name, pre_patched_value)


def _monkeypatch_sympy(func):
    """
    Decorator that temporarily applies :data:`_DERIVATIVE_PATCHES`.
    """

    @wraps(func)
    def wrapper(*args, **kwargs):
        with contextlib.ExitStack() as stack:
            for cls, patch in _DERIVATIVE_PATCHES:
                stack.enter_context(
                    _monkeypatched(cls, "_eval_derivative", patch)
                )
            return func(*args, **kwargs)

    return wrapper


def free_symbols_recursive(
    expressions: Iterable[sp.Basic],
    definitions: Mapping[sp.Symbol, sp.Basic],
) -> set[sp.Symbol]:
    """
    Get the free symbols of expressions, resolving defined symbols.

    :param expressions:
        The expressions.
    :param definitions:
        Symbols mapped to the expressions they stand for. The definitions
        must not be circular.
    :return:
        The free symbols of ``expressions``, and, recursively, those of the
        definitions of all symbols encountered, including the defined
        symbols themselves.
    """
    to_visit: set[sp.Symbol] = set()
    for expression in expressions:
        to_visit |= expression.free_symbols

    symbols: set[sp.Symbol] = set()
    while to_visit:
        symbol = to_visit.pop()
        symbols.add(symbol)
        if (definition := definitions.get(symbol)) is not None:
            to_visit |= definition.free_symbols - symbols
    return symbols


@log_execution_time("running smart_jacobian", logger)
def smart_jacobian(
    eq: sp.MutableDenseMatrix, sym_var: sp.MutableDenseMatrix
) -> sp.MutableSparseMatrix:
    """
    Wrapper around symbolic jacobian with some additional checks that reduce
    computation time for large matrices

    :param eq:
        equation
    :param sym_var:
        differentiation variable
    :return:
        jacobian of eq wrt sym_var
    """
    nrow = eq.shape[0]
    ncol = sym_var.shape[0]
    if (
        not min(eq.shape)
        or not min(sym_var.shape)
        or smart_is_zero_matrix(eq)
        or smart_is_zero_matrix(sym_var)
    ):
        return sp.MutableSparseMatrix(nrow, ncol, dict())

    # preprocess sparsity pattern
    if all(b.is_Symbol for b in sym_var):
        # `Basic.has` traverses the full expression tree on every call.
        #  Collecting the symbols of each row once is equivalent, but avoids
        #  re-traversing every row for each of the `ncol` variables. Looking
        #  up the columns of these symbols, instead of testing every
        #  (row, variable) pair, keeps this linear in the size of the
        #  matrix rather than quadratic.
        var_columns: dict[sp.Symbol, list[int]] = {}
        for j, b in enumerate(sym_var):
            var_columns.setdefault(b, []).append(j)
        elements = (
            (i, j, a, sym_var[j])
            for i, a in enumerate(eq)
            for j in sorted(
                j for b in a.atoms(sp.Symbol) for j in var_columns.get(b, ())
            )
        )
    else:
        elements = (
            (i, j, a, b)
            for i, a in enumerate(eq)
            for j, b in enumerate(sym_var)
            if a.has(b)
        )

    if (n_procs := _get_n_procs()) == 1:
        # serial
        return sp.MutableSparseMatrix(
            nrow, ncol, dict(starmap(_jacobian_element, elements))
        )

    # parallel -- the pool consumes the full iterable anyway
    elements = list(elements)
    if len(elements) < _MIN_PARALLEL_ELEMENTS:
        return sp.MutableSparseMatrix(
            nrow, ncol, dict(starmap(_jacobian_element, elements))
        )

    mapped = _get_pool(n_procs).starmap(_jacobian_element, elements)
    return sp.MutableSparseMatrix(nrow, ncol, dict(mapped))


@log_execution_time("running smart_multiply", logger)
def smart_multiply(
    x: sp.MutableDenseMatrix | sp.MutableSparseMatrix,
    y: sp.MutableDenseMatrix,
) -> sp.MutableDenseMatrix | sp.MutableSparseMatrix:
    """
    Wrapper around symbolic multiplication with some additional checks that
    reduce computation time for large matrices

    :param x:
        educt 1
    :param y:
        educt 2
    :return:
        product
    """
    if (
        not x.shape[0]
        or not y.shape[1]
        or smart_is_zero_matrix(x)
        or smart_is_zero_matrix(y)
    ):
        return sp.zeros(x.shape[0], y.shape[1])
    return x.multiply(y)


def smart_is_zero_matrix(
    x: sp.MutableDenseMatrix | sp.MutableSparseMatrix,
) -> bool:
    """A faster implementation of sympy's is_zero_matrix

    Avoids repeated indexer type checks and double iteration to distinguish
    False/None. Found to be about 100x faster for large matrices.

    :param x: Matrix to check
    """

    if isinstance(x, sp.MutableDenseMatrix):
        return all(xx.is_zero is True for xx in x.flat())

    if isinstance(x, list):
        return all(smart_is_zero_matrix(xx) for xx in x)

    return x.nnz() == 0


def _jacobian_element(i, j, eq_i, sym_var_j):
    """Compute a single element of a jacobian"""
    return (i, j), eq_i.diff(sym_var_j)


def _parallel_applyfunc(obj: sp.Matrix, func: Callable) -> sp.Matrix:
    """Parallel implementation of sympy's Matrix.applyfunc"""
    if (n_procs := _get_n_procs()) == 1:
        # serial
        return obj.applyfunc(func)

    from multiprocessing.reduction import ForkingPickler

    from sympy.matrices.dense import DenseMatrix

    if isinstance(obj, DenseMatrix):
        values = list(obj)
        dok = None
    elif isinstance(obj, sp.SparseMatrix):
        dok = obj.todok()
        values = list(dok.values())
    else:
        raise ValueError(f"Unsupported matrix type {type(obj)}")

    if len(values) < _MIN_PARALLEL_ELEMENTS:
        # not worth the inter-process communication overhead
        return obj.applyfunc(func)

    try:
        # check upfront -- passing `func` to the pool would surface this as an
        #  opaque error from the pool's task handler thread, with an exception
        #  type that depends on why exactly `func` is unpicklable
        ForkingPickler.dumps(func)
    except Exception as e:
        raise ValueError(
            f"Couldn't pickle {func}. This is likely because the argument "
            "was not a module-level function. Either rewrite the argument "
            "to a module-level function or disable parallelization by "
            "setting `AMICI_IMPORT_NPROCS=1`."
        ) from e

    mapped = _get_pool(n_procs).map(func, values)

    if dok is None:
        return obj._new(obj.rows, obj.cols, mapped)

    dok = {k: v for k, v in zip(dok.keys(), mapped, strict=True) if v != 0}
    return obj._new(obj.rows, obj.cols, dok)


def _default_simplify(x):
    """Default simplification applied in DEModel"""
    # We need this as a free function instead of a lambda to have it picklable
    #  for parallel simplification
    return _memoized_powsimp(x, deep=True)


def _memoized_powsimp(expr, *args, **kwargs):
    """:func:`sympy.powsimp` with memoized recursive calls.

    Same result as :func:`sympy.powsimp`, but each distinct subexpression is
    simplified only once per call. ``powsimp`` itself is not memoized, and
    with ``deep=True``, it simplifies repeated subexpressions anew each time
    they occur, which can take hours for large derivatives.

    ``powsimp`` recurses through its module-level name. Therefore, we call a
    copy of it whose globals map that name to a caching wrapper, leaving the
    sympy module unchanged.
    """
    orig = _powsimp_module.powsimp
    if not isinstance(orig, types.FunctionType) or orig.__closure__:
        # unexpected sympy implementation; don't memoize
        return sp.powsimp(expr, *args, **kwargs)

    cache = {}

    def cached(expr, *args, **kwargs):
        if not isinstance(expr, sp.Basic) or expr.is_Atom:
            # Atoms are returned as is. Not caching them also avoids mixing up
            #  numbers that compare equal, such as `Float(2)` and `Integer(2)`
            #  in sympy<1.13.
            return powsimp(expr, *args, **kwargs)
        # The recursive calls pass all arguments positionally. Equivalent
        #  calls with keyword arguments merely get separate entries.
        key = (expr, args, tuple(sorted(kwargs.items())))
        try:
            return cache[key]
        except KeyError:
            result = cache[key] = powsimp(expr, *args, **kwargs)
            return result

    powsimp_globals = orig.__globals__ | {orig.__name__: cached}
    powsimp = types.FunctionType(
        orig.__code__,
        powsimp_globals,
        orig.__name__,
        orig.__defaults__,
    )
    powsimp.__kwdefaults__ = orig.__kwdefaults__
    try:
        return cached(expr, *args, **kwargs)
    except RecursionError:
        # `cached` adds a stack frame per recursion level
        return sp.powsimp(expr, *args, **kwargs)
    finally:
        # free the cache now, not only when the garbage collector gets to the
        #  reference cycle `cached` -> `powsimp` -> `powsimp_globals`
        cache.clear()
        powsimp_globals.clear()


def _solve_unrounded(expr: sp.Expr, sym: sp.Symbol) -> list[sp.Expr]:
    """Solve ``expr = 0`` for ``sym`` without rounding floats.

    :func:`sympy.solve` replaces floats by the results of
    :func:`sympy.nsimplify`, which may differ from the floats' values
    (e.g., ``nsimplify(1.00000001)`` is ``1``), so its solutions would be
    those of a different equation. Here, :func:`sympy.solve` is only used if
    ``nsimplify`` changes no float by more than ``1e-14`` (relative):
    it changes most floats with 16-17 significant digits by rounding
    errors. (In ill-conditioned equations, such changes may still change
    the solutions considerably, as for exact floats.)

    :param expr: The expression.
    :param sym: The symbol to solve for.
    :return: The solutions.
    :raises NotImplementedError: If :func:`sympy.solve` would round floats.
    """
    for f in expr.atoms(sp.Float):
        value = sp.Rational(f)
        if abs(sp.nsimplify(f, rational=True) - value) > abs(value) / 10**14:
            raise NotImplementedError(
                f"Can't solve {expr} for {sym} without rounding {f}"
            )
    return sp.solve(expr, sym)


def _piecewise_to_minmax(
    *expr_cond_pairs: tuple[tuple[sp.Basic, sp.Basic], ...],
) -> sp.Basic:
    """Replace min/max defined via Piecewise with plain Min/Max.

    To be used in ``expr = expr.replace(sp.Piecewise, pw_to_minmax)``.
    """
    if len(expr_cond_pairs) == 2 and expr_cond_pairs[-1][1] == sp.true:
        (expr1, cond1), (expr2, cond2) = expr_cond_pairs
        if cond1.args == (expr1, expr2) and cond1.func in (sp.Lt, sp.Le):
            return sp.Min(expr1, expr2)
        elif cond1.args == (expr1, expr2) and cond1.func in (sp.Gt, sp.Ge):
            return sp.Max(expr1, expr2)
    return sp.Piecewise(*expr_cond_pairs)


def solve_minmax_trigger_for_t(expr: sp.Basic, t: sp.Symbol) -> sp.Expr | None:
    """Solve a ``Min``/``Max`` event trigger root function for ``t``.

    ``sympy.solve`` cannot handle ``Min``/``Max`` expressions directly (it
    raises ``NotImplementedError``), but that is exactly how AMICI encodes
    ``And``/``Or``-combined event triggers as real-valued root functions
    (see ``_parse_event_trigger`` in the SBML importer, and the PEtab v2
    importer's period-start events): ``And`` becomes ``Min``, ``Or``
    becomes ``Max``, and each leaf is the (possibly negated) difference of
    a relational trigger atom, so every leaf that depends on ``t`` is
    affine in ``t``, and therefore monotonic with a single root.

    All ``t``-dependent leaves must be monotonic in the same direction, so
    that the expression as a whole crosses zero exactly once. With
    increasing leaves, a ``Min`` (``And``) turns non-negative once the
    *last* condition does and a ``Max`` (``Or``) once the *first* does;
    with decreasing leaves the expression starts out non-negative and the
    two roles swap. A purely ``t``-independent ("gating") leaf of a ``Min``
    must be non-negative for the crossing to happen at all; otherwise the
    ``Min`` never reaches zero and the event never triggers, represented
    here by ``sp.oo``. For the negated expression, the gating leaves must be
    positive, since a zero gating leaf keeps it at zero.
    Gating leaves of a ``Max`` are only supported if they are exactly
    evaluated conditions (see :func:`exact_condition_root`): while any of
    them holds, the ``Max`` stays positive and never crosses zero.

    A negated expression is solved by negating it first: AMICI tracks a
    persisted Heaviside trigger together with its negated counterpart, and
    both cross zero at the same time. Handling them through the same code
    path is what keeps the pair classified alike -- were only one of them
    to resolve, :py:meth:`DEModel._reorder_events` would separate them.

    Returns ``None`` whenever the trigger time cannot be established this
    way: a leaf that isn't affine in ``t``, leaves of mixed monotonicity,
    nested ``Min``-inside-``Max`` (or vice versa), or a ``Max`` with a
    gating leaf that is not an exactly evaluated condition.

    Examples:

    >>> from sympy import Max, Min
    >>> from sympy.abc import a, b, p, t
    >>> # t >= a && t >= b
    >>> solve_minmax_trigger_for_t(Min(t - a, t - b), t)
    Max(a, b)
    >>> # t >= a || t >= b
    >>> solve_minmax_trigger_for_t(Max(t - a, t - b), t)
    Min(a, b)
    >>> # t <= a && t <= b (decreasing leaves)
    >>> solve_minmax_trigger_for_t(Min(a - t, b - t), t)
    Min(a, b)
    >>> # t >= a && p >= 0 (gating leaf)
    >>> solve_minmax_trigger_for_t(Min(t - a, p), t)
    Piecewise((a, p >= 0), (oo, True))
    >>> # t >= a && p > 0 (exactly evaluated gating leaf)
    >>> solve_minmax_trigger_for_t(Min(t - a, exact_condition_root(p > 0)), t)
    Piecewise((a, p > 0), (oo, True))
    >>> # t >= a || p > 0 (exactly evaluated gating leaf)
    >>> solve_minmax_trigger_for_t(Max(t - a, exact_condition_root(p > 0)), t)
    Piecewise((oo, p > 0), (a, True))
    >>> # t >= a && t <= b (mixed monotonicity) -> not supported
    >>> solve_minmax_trigger_for_t(Min(t - a, b - t), t) is None
    True
    """
    # a trigger and its negated counterpart cross zero at the same time
    negated = expr.could_extract_minus_sign()
    if negated:
        expr = -expr

    if not isinstance(expr, sp.Min | sp.Max):
        return None

    gating = []
    roots = []
    increasing = None
    for arg in expr.args:
        if t not in arg.free_symbols:
            gating.append(arg)
            continue
        if isinstance(arg, sp.Min | sp.Max):
            # deeper mixed Min/Max nesting is not (yet) supported
            return None
        deriv = sp.diff(arg, t)
        if t in deriv.free_symbols:
            return None
        if deriv.is_positive:
            arg_increasing = True
        elif deriv.is_negative:
            arg_increasing = False
        else:
            return None
        if increasing is None:
            increasing = arg_increasing
        elif increasing is not arg_increasing:
            # not monotonic as a whole -- may cross zero more than once
            return None
        try:
            sol = _solve_unrounded(arg, t)
        except NotImplementedError:
            return None
        if len(sol) != 1:
            return None
        roots.append(sol[0])

    if not roots:
        return None

    if (
        isinstance(expr, sp.Max)
        and gating
        and not all(is_exact_condition_root(g) for g in gating)
    ):
        return None

    take_latest = isinstance(expr, sp.Min) == increasing
    crossing = sp.Max(*roots) if take_latest else sp.Min(*roots)
    if isinstance(expr, sp.Max) and gating:
        # true while any exactly evaluated condition holds: no crossing
        gate = sp.Or(*(_gate_condition(g, strict=False) for g in gating))
        return sp.Piecewise((sp.oo, gate), (crossing, True))

    if not gating:
        return crossing
    gate = sp.And(*(_gate_condition(g, strict=False) for g in gating))
    if gate == sp.false:
        # gated off for all parameter values: never triggers
        return None
    if negated:
        # Decided above on the non-strict condition, so that both twins are
        # classified the same.
        gate = sp.And(*(_gate_condition(g, strict=True) for g in gating))
    return sp.Piecewise((crossing, gate), (sp.oo, True))


def _gate_condition(leaf: sp.Expr, strict: bool) -> sp.Basic:
    """Condition under which a ``t``-independent root leaf is positive.

    For exactly evaluated conditions (see :func:`exact_condition_root`),
    this is the condition itself.
    """
    if is_exact_condition_root(leaf):
        return leaf.args[0].cond
    return leaf > 0 if strict else leaf >= 0


def exact_condition_root(condition: sp.Basic) -> sp.Piecewise:
    """Root function for a condition that is evaluated exactly.

    The root function is ``1`` if the condition holds and ``-1`` otherwise.
    It is used for conditions that only change at events, and which don't
    require root-finding.
    Unlike a root function derived from the difference of the two sides of
    a relational, it is never zero, and preserves strict and (in)equality
    comparisons.

    >>> from sympy import Eq
    >>> from sympy.abc import p
    >>> exact_condition_root(Eq(p, 0))
    Piecewise((1.0, Eq(p, 0)), (-1.0, True))
    """
    return sp.Piecewise((sp.Float(1.0), condition), (sp.Float(-1.0), True))


def is_exact_condition_root(expr: sp.Basic) -> bool:
    """Check whether ``expr`` was created by :func:`exact_condition_root`."""
    if not isinstance(expr, sp.Piecewise) or len(expr.args) != 2:
        return False
    (if_true, _), (if_false, otherwise) = expr.args
    # (`Float(1.0) == 1` is False)
    return (
        if_true.is_Number
        and if_false.is_Number
        and float(if_true) == 1.0
        and float(if_false) == -1.0
        and otherwise == sp.true
    )
