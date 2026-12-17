"""Symbolic differential equation model."""

from __future__ import annotations

import copy
import itertools
import logging
import re
from collections.abc import Callable, Sequence
from contextlib import suppress
from itertools import chain
from operator import itemgetter
from typing import TYPE_CHECKING

import numpy as np
import sympy as sp
from sympy import ImmutableDenseMatrix, MutableDenseMatrix

from amici.exporters.sundials.cxx_functions import (
    nobody_functions,
    row_functions,
    sensi_functions,
    sparse_functions,
    var_in_function_signature,
)
from amici.exporters.sundials.cxxcodeprinter import csc_matrix
from amici.importers.utils import (
    CircularDependencyError,
    _default_simplify,
    amici_time_symbol,
    make_name_unique,
    symbol_with_assumptions,
    toposort_symbols,
    unique_preserve_order,
)
from amici.logging import get_logger, log_execution_time, set_log_level

from .de_model_components import (
    AlgebraicEquation,
    AlgebraicState,
    ConservationLaw,
    DifferentialState,
    Event,
    EventObservable,
    Expression,
    FixedParameter,
    FreeParameter,
    LogLikelihood,
    LogLikelihoodRZ,
    LogLikelihoodY,
    LogLikelihoodZ,
    ModelQuantity,
    NoiseParameter,
    Observable,
    ObservableParameter,
    Sigma,
    SigmaY,
    SigmaZ,
    State,
    StaticExpression,
)
from .sympy_utils import (
    _parallel_applyfunc,
    free_symbols_recursive,
    smart_is_zero_matrix,
    smart_jacobian,
    smart_multiply,
)

if TYPE_CHECKING:
    from amici.importers.sbml.splines import AbstractSpline

logger = get_logger(__name__, logging.ERROR)


DERIVATIVE_PATTERN = re.compile(r"^d(x_rdata|xdot|\w+?)d(\w+?)(?:_explicit)?$")

# Variables through which the chain rule is applied in total derivatives,
#  see `DEModel._derivative`.
CHAIN_VARIABLES = ("w", "tcl", "ws")
# (eq, var) -> chain variable that is not applied for d{eq}d{var}
IGNORE_CHAIN_RULE = {
    # The C++ code adds dxdotdw * dwdx and dxdotdw * dwdp at runtime.
    ("xdot", "x"): "w",
    ("xdot", "p"): "w",
}
# Equations whose derivatives w.r.t. `w` include the dependencies of `w` on
#  itself (see `DEModel._close_w`). These are the equations for which the
#  chain rule via `w` is applied in Python, see `DEModel._derivative`.
W_CLOSED = ("y", "root")
# Equations that can be set via `DEModel._set_precomputed`, with the names
#  of the variables that determine their shape.
PRECOMPUTABLE = {
    "dxdotdx_explicit": ("x", "x"),
    "dxdotdw": ("x", "w"),
    "dxdotdp_explicit": ("x", "p"),
}

__all__ = [
    "DEModel",
]


def _eliminate_from_sigma(
    eq_sigma: sp.Expr,
    sym_y: sp.Symbol,
    eq_y: sp.Expr,
    syms_unavailable: Sequence[sp.Symbol],
) -> sp.Expr:
    """Try to express a sigma that depends on symbols that are not available
    in sigmas (e.g., states) in terms of its observable instead.

    :param eq_sigma: The sigma expression.
    :param sym_y: The observable symbol.
    :param eq_y: The observable formula.
    :param syms_unavailable: The symbols that are not available in sigmas.
    :return: An equivalent sigma expression without these symbols, or
        ``eq_sigma`` if none was found.
    """
    set_unavailable = set(syms_unavailable)

    def has_unavailable(expr: sp.Expr) -> bool:
        return bool(expr.free_symbols & set_unavailable)

    # the observable formula occurs as is
    if has_unavailable(eq_y) and not has_unavailable(
        candidate := eq_sigma.subs(eq_y, sym_y)
    ):
        return candidate

    # solve the observable formula for an unavailable symbol and substitute
    #  (in the given order, for deterministic results)
    for sym_to_eliminate in syms_unavailable:
        if (
            sym_to_eliminate not in eq_sigma.free_symbols
            or sym_to_eliminate not in eq_y.free_symbols
        ):
            continue
        try:
            replacement = sp.solve(sp.Eq(sym_y, eq_y), sym_to_eliminate)
        except NotImplementedError:
            # can't solve
            continue
        if len(replacement) != 1:
            continue
        candidate = eq_sigma.subs(sym_to_eliminate, replacement[0])
        # The substitution may leave symbols that only cancel after
        #  simplification. Cancelling first avoids removable singularities
        #  that expansion may introduce (e.g., `n1 / y` vs.
        #  `n1 * y / (y - 1) - n1 - n1 / (y - 1) + n1 / y`).
        for simplify in (
            lambda expr: expr,
            lambda expr: sp.bottom_up(expr, sp.cancel),
            sp.together,
            sp.expand,
        ):
            if not has_unavailable(simplified := simplify(candidate)):
                return simplified
    return eq_sigma


class DEModel:
    """
    Defines a Differential Equation as set of ModelQuantities.

    This class provides general purpose interfaces to compute arbitrary
    symbolic derivatives that are necessary for model simulation or
    sensitivity computation.

    All occurrences of a symbolic variable with a given name must use the same
    assumptions (e.g. real, positive, etc.) throughout the model. Mixing
    different assumptions for the same variable name will result in incorrect
    derivatives and potentially other errors.

    All symbols in the model are expected to be of type sympy.Symbol. If any
    subtypes are used, they must behave identically to sympy.Symbol in all
    relevant aspects (e.g. hashing, equality testing, etc.). In particular,
    `str(symbol)` is expected to return the same value as `symbol.name`.

    Time dependence of the model quantities during a simulation, which may
    consist of several periods (pre-equilibration, presimulation, main
    simulation, post-equilibration):

    * Constant: free parameters ``p``, which can only be changed before a
      simulation, and static expressions ``ws``, which are evaluated once at
      the start of the first period.
    * Constant within a period: fixed parameters ``k``, which can differ
      between periods (post-equilibration uses those of the main
      simulation); conservation-law totals ``tcl``, which are computed from
      the initial state and recomputed when states are reinitialized at the
      start of the next period; and time-independent expressions, i.e.,
      entries of ``w`` that only depend on ``p``, ``k``, ``ws``, and ``tcl``,
      which are re-evaluated at the start of the next period.
    * Piecewise constant within a period: Heaviside variables ``h``, which
      are re-initialized at the start of each period and updated at events.
    * Time-dependent: states ``x``, which change by integration, event
      assignments, and reinitialization at the start of the next period, and
      all other expressions.

    Events don't change ``p``, ``k``, or ``ws``; event-assigned parameters
    are states.

    :ivar _differential_states:
        differential state variables

    :ivar _algebraic_states:
        algebraic state variables

    :ivar _observables:
        observables

    :ivar _event_observables:
        event observables

    :ivar _sigma_ys:
        sigmas for observables

    :ivar _sigma_zs:
        sigmas for event observables

    :ivar _free_parameters:
        parameters included in sensitivity analysis

    :ivar _fixed_parameters:
        parameters excluded from sensitivity analysis

    :ivar _log_likelihood_ys:
        loglikelihoods for observables

    :ivar _log_likelihood_zs:
        loglikelihoods for event observables

    :ivar _log_likelihood_rzs:
        loglikelihoods for event observable regularizations

    :ivar _expressions:
        expressions instances

    :ivar _conservation_laws:
        conservation laws

    :ivar _static_expressions:
        static expressions, evaluated once at initialization, in topological
        order after :meth:`finalize`

    :ivar _symboldim_funs:
        define functions that compute model dimensions, these are functions as the underlying symbolic expressions have
        not been populated at compile time

    :ivar _eqs:
        symbolic formulas of the symbolic variables of the model

    :ivar _sparseeqs:
        linear list of all symbolic formulas for sparsified variables

    :ivar _vals:
        numeric values of symbolic identifiers of the symbolic variables of the model

    :ivar _names:
        the names of symbolic identifiers of the symbolic variables of the model

    :ivar _syms:
        symbolic identifiers of the symbolic variables of the model

    :ivar _sparsesyms:
        linear list of all symbols for sparsified variables

    :ivar _colptrs:
        column pointers for sparsified variables. See SUNMatrixContent_Sparse definition in
        ``sunmatrix/sunmatrix_sparse.h``

    :ivar _rowvals:
        row values for sparsified variables. See SUNMatrixContent_Sparse definition in ``sunmatrix/sunmatrix_sparse.h``

    :ivar _equation_prototype:
        attribute from which an equation should be generated via list comprehension
        (see :meth:`OEModel._generate_equation`)

    :ivar _variable_prototype:
        attribute from which a variable should be generated via list comprehension
        (see :meth:`DEModel._generate_symbol`)

    :ivar _value_prototype:
        attribute from which a value should be generated via list comprehension (see :meth:`DEModel._generate_value`)

    :ivar _simplify:
        If not ``None``, this function will be used to simplify symbolic
        derivative expressions. Receives sympy expressions as only argument.
        To apply multiple simplifications, wrap them in a lambda expression.

    :ivar _x0_fixedParameters_idx:
        Index list of subset of states for which x0_fixedParameters was computed

    :ivar _w_recursion_depth:
        recursion depth in w, quantified as nilpotency of dwdw

    :ivar _static_indices:
        indices of static variables for different model entities.

    :ivar _z2event:
        event indices for each event observable
    """

    def __init__(
        self,
        verbose: bool | int | None = False,
        simplify: Callable | None = _default_simplify,
        cache_simplify: bool = False,
        hybridisation: bool = False,
    ):
        """
        Create a new DEModel instance.

        :param verbose:
            verbosity level for logging, True/False default to
            ``logging.DEBUG``/``logging.ERROR``

        :param simplify:
            see :meth:`DEModel._simplify`

        :param cache_simplify:
            Whether to cache calls to the simplify method.
        """
        self._differential_states: list[DifferentialState] = []
        self._algebraic_states: list[AlgebraicState] = []
        self._algebraic_equations: list[AlgebraicEquation] = []
        self._observables: list[Observable] = []
        self._event_observables: list[EventObservable] = []
        self._sigma_ys: list[SigmaY] = []
        self._sigma_zs: list[SigmaZ] = []
        self._free_parameters: list[FreeParameter] = []
        self._fixed_parameters: list[FixedParameter] = []
        self._log_likelihood_ys: list[LogLikelihoodY] = []
        self._log_likelihood_zs: list[LogLikelihoodZ] = []
        self._log_likelihood_rzs: list[LogLikelihoodRZ] = []
        self._noise_parameters: list[NoiseParameter] = []
        self._observable_parameters: list[ObservableParameter] = []
        self._expressions: list[Expression] = []
        self._static_expressions: list[StaticExpression] = []
        self._conservation_laws: list[ConservationLaw] = []
        self._events: list[Event] = []
        self._splines: list[AbstractSpline] = []
        # internal symbol name -> original user-facing id, for symbols an
        # importer had to rename to avoid colliding with an amici-internal
        # symbol or another model entity; consulted wherever an id is
        # reported outward so the rename stays invisible to users
        self.reserved_symbol_original_ids: dict[str, str] = {}
        self._symboldim_funs: dict[str, Callable[[], int]] = {
            "sx": self.num_states_solver,
            "sx_eval": self.num_states_solver,
            "v": self.num_states_solver,
            "vB": self.num_states_solver,
            "xB": self.num_states_solver,
            "sigmay": self.num_obs,
            "sigmaz": self.num_eventobs,
        }
        self._eqs: dict[
            str,
            (sp.Matrix | sp.SparseMatrix | list[sp.Matrix | sp.SparseMatrix]),
        ] = dict()
        self._sparseeqs: dict[str, sp.Matrix | list[sp.Matrix]] = dict()
        self._vals: dict[str, list[sp.Expr]] = dict()
        self._names: dict[str, list[str]] = dict()
        self._syms: dict[str, sp.Matrix | list[sp.Matrix]] = dict()
        self._sparsesyms: dict[
            str, list[sp.Symbol] | list[list[sp.Symbol]]
        ] = dict()
        self._colptrs: dict[str, list[int] | list[list[int]]] = dict()
        self._rowvals: dict[str, list[int] | list[list[int]]] = dict()

        self._equation_prototype: dict[str, Callable] = {
            "total_cl": self.conservation_laws,
            "x0": self.states,
            "y": self.observables,
            "Jy": self.log_likelihood_ys,
            "Jz": self.log_likelihood_zs,
            "Jrz": self.log_likelihood_rzs,
            "w": self.expressions,
            "ws": self.static_expressions,
            "root": self.events,
            "sigmay": self.sigma_ys,
            "sigmaz": self.sigma_zs,
        }
        self._variable_prototype: dict[str, Callable] = {
            "tcl": self.conservation_laws,
            "x_rdata": self.states,
            "y": self.observables,
            "z": self.event_observables,
            "p": self.free_parameters,
            "k": self.fixed_parameters,
            "w": self.expressions,
            "ws": self.static_expressions,
            "sigmay": self.sigma_ys,
            "sigmaz": self.sigma_zs,
            "h": self.events,
            "np": self.noise_parameters,
            "op": self.observable_parameters,
        }
        self._value_prototype: dict[str, Callable] = {
            "p": self.free_parameters,
            "k": self.fixed_parameters,
        }
        self._simplify: Callable = simplify
        if cache_simplify and simplify is not None:

            def cached_simplify(
                expr: sp.Expr,
                _simplified: dict[str, sp.Expr] = {},  # noqa B006
                _simplify: Callable = simplify,
            ) -> sp.Expr:
                """Speed up expression simplification with caching.

                NB: This can decrease model import times for models that have
                    many repeated expressions during C++ file generation.
                    For example, this can be useful for models with events.
                    However, for other models, this may increase model import
                    times.

                :param expr:
                    The SymPy expression.
                :param _simplified:
                    The cache.
                :param _simplify:
                    The simplification method.

                :return:
                    The simplified expression.
                """
                expr_str = repr(expr)
                if expr_str not in _simplified:
                    _simplified[expr_str] = _simplify(expr)
                return _simplified[expr_str]

            self._simplify = cached_simplify
        self._x0_fixedParameters_idx: None | Sequence[int]
        self._w_recursion_depth: int = 0
        set_log_level(logger, verbose)

        self._static_indices: dict[str, list[int]] = {}
        self._finalized: bool = False

    def differential_states(self) -> list[DifferentialState]:
        """Get all differential states."""
        return self._differential_states

    def algebraic_states(self) -> list[AlgebraicState]:
        """Get all algebraic states."""
        return self._algebraic_states

    def algebraic_equations(self) -> list[AlgebraicEquation]:
        """Get all algebraic equations."""
        return self._algebraic_equations

    def observables(self) -> list[Observable]:
        """Get all observables."""
        return self._observables

    def free_parameters(self) -> list[FreeParameter]:
        """Get all parameters."""
        return self._free_parameters

    def fixed_parameters(self) -> list[FixedParameter]:
        """Get all constants."""
        return self._fixed_parameters

    def expressions(self) -> list[Expression]:
        """Get all expressions."""
        return self._expressions

    def static_expressions(self) -> list[StaticExpression]:
        """Get all static expressions."""
        return self._static_expressions

    def events(self) -> list[Event]:
        """Get all events."""
        return self._events

    def event_observables(self) -> list[EventObservable]:
        """Get all event observables."""
        return self._event_observables

    def sigma_ys(self) -> list[SigmaY]:
        """Get all observable sigmas."""
        return self._sigma_ys

    def sigma_zs(self) -> list[SigmaZ]:
        """Get all event observable sigmas."""
        return self._sigma_zs

    def conservation_laws(self) -> list[ConservationLaw]:
        """Get all conservation laws."""
        return self._conservation_laws

    def log_likelihood_ys(self) -> list[LogLikelihoodY]:
        """Get all observable log likelihoodss."""
        return self._log_likelihood_ys

    def log_likelihood_zs(self) -> list[LogLikelihoodZ]:
        """Get all event observable log likelihoods."""
        return self._log_likelihood_zs

    def log_likelihood_rzs(self) -> list[LogLikelihoodRZ]:
        """Get all event observable regularization log likelihoods."""
        return self._log_likelihood_rzs

    def noise_parameters(self) -> list[NoiseParameter]:
        """Get all noise parameters."""
        return self._noise_parameters

    def observable_parameters(self) -> list[ObservableParameter]:
        """Get all observable parameters."""
        return self._observable_parameters

    def is_ode(self) -> bool:
        """Check if model is ODE model."""
        return len(self._algebraic_equations) == 0

    def states(self) -> list[State]:
        """Get all states."""
        return self._differential_states + self._algebraic_states

    def _check_not_finalized(self) -> None:
        """Raise if the model structure was frozen by :meth:`finalize`."""
        if self._finalized:
            raise RuntimeError(
                "The model structure can't be changed after `finalize()`."
            )

    def add_component(
        self, component: ModelQuantity, insert_first: bool | None = False
    ) -> None:
        """
        Adds a new ModelQuantity to the model.

        :param component:
            model quantity to be added

        :param insert_first:
            whether to add quantity first or last, relevant when components
            may refer to other components of the same type.
        """
        if type(component) not in {
            Observable,
            Expression,
            StaticExpression,
            FreeParameter,
            FixedParameter,
            DifferentialState,
            AlgebraicState,
            AlgebraicEquation,
            LogLikelihoodY,
            LogLikelihoodZ,
            LogLikelihoodRZ,
            SigmaY,
            SigmaZ,
            ConservationLaw,
            Event,
            EventObservable,
            NoiseParameter,
            ObservableParameter,
        }:
            raise ValueError(f"Invalid component type {type(component)}")
        self._check_not_finalized()

        component_list = getattr(
            self,
            "_"
            + "_".join(
                s.lower()
                for s in re.split(r"([A-Z][^A-Z]+)", type(component).__name__)
                if s
            )
            + "s",
        )
        if insert_first:
            component_list.insert(0, component)
        else:
            component_list.append(component)

    def add_conservation_law(
        self,
        state: sp.Symbol,
        total_abundance: sp.Symbol,
        coefficients: dict[sp.Symbol, sp.Expr],
    ) -> None:
        r"""
        Adds a new conservation law to the model. A conservation law is defined
        by the conserved quantity :math:`T = \sum_i(a_i * x_i)`, where
        :math:`a_i` are coefficients and :math:`x_i` are different state
        variables.

        :param state:
            Symbol of the state that should be replaced by
            the conservation law (:math:`x_j`)

        :param total_abundance:
            Symbol of the total abundance (:math:`T/a_j`)

        :param coefficients:
            Dictionary of coefficients {x_i: a_i}
        """
        try:
            ix = next(
                filter(
                    lambda is_s: is_s[1].get_sym() == state,
                    enumerate(self._differential_states),
                )
            )[0]
        except StopIteration:
            raise ValueError(
                f"Specified state {state} was not found in the model states."
            )

        state_id = self._differential_states[ix].get_sym()

        # \sum_{i≠j}(a_i * x_i)/a_j
        target_expression = (
            sp.Add(
                *(
                    c_i * x_i
                    for x_i, c_i in coefficients.items()
                    if x_i != state
                )
            )
            / coefficients[state]
        )

        # x_j = T/a_j - \sum_{i≠j}(a_i * x_i)/a_j
        state_expr = total_abundance - target_expression

        # T/a_j = \sum_{i≠j}(a_i * x_i)/a_j + x_j
        abundance_expr = target_expression + state_id

        self.add_component(
            Expression(state_id, str(state_id), state_expr), insert_first=True
        )

        cl = ConservationLaw(
            total_abundance,
            f"total_{state_id}",
            abundance_expr,
            coefficients,
            state_id,
        )

        self.add_component(cl)
        self._differential_states[ix].set_conservation_law(cl)

    def add_spline(self, spline: AbstractSpline, spline_expr: sp.Expr) -> None:
        """Add a spline to the model.

        :param spline:
            Spline instance to be added
        :param spline_expr:
            Sympy function representation of `spline` from
            ``spline.ode_model_symbol()``.
        """
        self._check_not_finalized()
        self._splines.append(spline)
        self.add_component(
            Expression(
                symbol=spline.sbml_id,
                name=str(spline.sbml_id),
                value=spline_expr,
            )
        )

    def get_noise_distributions(self) -> list[str]:
        """
        Noise distributions of the time-resolved observables.

        :return:
            canonical noise distribution identifiers, see
            :func:`amici.importers.utils.canonicalize_noise_distribution`
        """
        return [obs.noise_distribution for obs in self._observables]

    def get_event_noise_distributions(self) -> list[str]:
        """
        Noise distributions of the event-resolved observables.

        :return:
            canonical noise distribution identifiers, see
            :func:`amici.importers.utils.canonicalize_noise_distribution`
        """
        return [obs.noise_distribution for obs in self._event_observables]

    def num_states_rdata(self) -> int:
        """
        Number of states.

        :return:
            number of state variable symbols
        """
        return len(self.sym("x_rdata"))

    def num_states_solver(self) -> int:
        """
        Number of states after applying conservation laws.

        :return:
            number of state variable symbols
        """
        return len(self.sym("x"))

    def num_cons_law(self) -> int:
        """
        Number of conservation laws.

        :return:
            number of conservation laws
        """
        return self.num_states_rdata() - self.num_states_solver()

    def num_state_reinits(self) -> int:
        """
        Number of non-constant states subject to fixed-parameter
        reinitialization.

        Counts the states whose initial value depends on fixed parameters,
        excluding constant species, i.e., states that were eliminated via a
        conservation law that does not involve any other state.
        Reinitializing a constant species only changes a constant, whereas
        reinitializing any other state changes the solver state or makes a
        conserved total depend on the remaining states.

        :return:
            number of non-constant states with fixed-parameter-dependent
            initial values
        """
        # populates self._x0_fixedParameters_idx as a side effect
        self.eq("x0_fixedParameters")
        states = self.states()
        constant_species = set()
        for cl in self._conservation_laws:
            members = [
                state.get_sym()
                for state in states
                if cl.get_ncoeff(state.get_sym()) != 0
            ]
            if len(members) == 1:
                constant_species.add(members[0])
        return sum(
            states[ix].get_sym() not in constant_species
            for ix in self._x0_fixedParameters_idx
        )

    def num_obs(self) -> int:
        """
        Number of Observables.

        :return:
            number of observable symbols
        """
        return len(self.sym("y"))

    def num_eventobs(self) -> int:
        """
        Number of Event Observables.

        :return:
            number of event observable symbols
        """
        return len(self.sym("z"))

    def num_const(self) -> int:
        """
        Number of Constants.

        :return:
            number of constant symbols
        """
        return len(self.sym("k"))

    def num_par(self) -> int:
        """
        Number of Parameters.

        :return:
            number of parameter symbols
        """
        return len(self.sym("p"))

    def num_expr(self) -> int:
        """
        Number of Expressions.

        :return:
            number of expression symbols
        """
        return len(self.sym("w"))

    def num_events(self) -> int:
        """
        Total number of Events (those for which root-functions are added and those without).

        :return:
            number of events
        """
        return len(self.sym("h"))

    def num_events_solver(self) -> int:
        """
        Number of Events that rely on numerical root-finding.

        :return:
            number of event symbols (length of the root vector in AMICI)
        """
        # TODO(performance): cache result, and don't repeat list symbols
        trigger_syms = self.explicit_trigger_symbols
        return sum(
            not event.has_explicit_trigger_times(trigger_syms)
            for event in self.events()
        )

    def sym(self, name: str) -> sp.Matrix:
        """
        Returns (and constructs if necessary) the identifiers for a symbolic
        entity.

        :param name:
            name of the symbolic variable

        :return:
            matrix of symbols
        """
        if name not in self._syms:
            self._generate_symbol(name)

        return self._syms[name]

    def sparsesym(
        self, name: str, force_generate: bool = True
    ) -> list[sp.Symbol]:
        """
        Returns (and constructs if necessary) the sparsified symbols for
        a sparsified symbolic variable.

        :param name:
            name of the symbolic variable

        :param force_generate:
            whether the symbols should be generated if not available

        :return:
            linearized Matrix containing the symbols
        """
        if name not in sparse_functions:
            raise ValueError(f"{name} is not marked as sparse")
        if name not in self._sparsesyms and force_generate:
            self._generate_sparse_symbol(name)
        return self._sparsesyms.get(name, [])

    def eq(self, name: str) -> sp.Matrix:
        """
        Returns (and constructs if necessary) the formulas for a symbolic
        entity.

        Unlike `_eq_raw`, any `AmiciSpline`/`AmiciSplineDerivative`/
        `AmiciSplineSensitivity` function calls occurring in the formulas are
        substituted for the corresponding `spl`/`dspl`/`sspl` symbols. This
        is the accessor that must be used by anything other than the small
        set of internal call sites that differentiate `w` itself (which need
        the un-substituted `Function` form intact for sympy to apply the
        correct chain rule) -- see `_eq_raw`.

        :param name:
            name of the symbolic variable

        :return:
            matrix of symbolic formulas
        """
        return self._substitute_splines_for_eq(name, self._eq_raw(name))

    def _set_precomputed(self, name: str, value: sp.MatrixBase) -> None:
        """
        Set the formulas of an equation instead of computing them.

        `value` must be mathematically equal to what :meth:`eq` would
        compute. It is used as is, without simplification.
        Must be called after :meth:`finalize` and before the equation is
        computed.

        :param name:
            name of the equation, one of ``PRECOMPUTABLE``

        :param value:
            the formulas
        """
        if name not in PRECOMPUTABLE:
            raise ValueError(f"Equation {name!r} can't be precomputed.")
        if not self._finalized:
            raise RuntimeError(
                f"Equation {name!r} can't be set before `finalize()`."
            )
        if name in self._eqs:
            raise RuntimeError(f"Equation {name!r} was already computed.")
        if name == "dxdotdp_explicit" and self._static_expressions:
            # would have to include the chain rule via `ws`
            raise NotImplementedError(
                f"`{name}` can't be precomputed for models with static "
                "expressions."
            )
        shape = tuple(len(self.sym(var)) for var in PRECOMPUTABLE[name])
        if value.shape != shape:
            raise ValueError(
                f"Expected shape {shape} for {name!r}, got {value.shape}."
            )
        self._eqs[name] = value

    def _substitute_splines_for_eq(
        self, name: str, raw: sp.Matrix | list[sp.Matrix]
    ) -> sp.Matrix | list[sp.Matrix]:
        """
        Substitutes spline function calls in ``raw`` (see :meth:`eq`).

        :param name:
            name of the symbolic variable ``raw`` belongs to
        :param raw:
            the un-substituted formulas
        :return:
            the substituted formulas
        """
        if not self._splines or name in ("spl", "sspl", "dspl"):
            return raw

        substituted = self._substitute_splines(raw)
        # `dwdt` may contain spline time derivatives, which are approximated
        # at runtime, see `Model_DAE::spline_time_derivatives`
        if name != "dwdt" and self._contains_dspl(substituted):
            raise NotImplementedError(
                f"Model uses a spline in an expression that depends on "
                f"its time derivative (encountered while computing "
                f"'{name}'). This typically means an event trigger "
                f"depends on a time-varying spline, which is not yet "
                f"supported."
            )
        return substituted

    def _eq_raw(self, name: str) -> sp.Matrix:
        """
        Returns (and constructs if necessary) the formulas for a symbolic
        entity, without substituting spline function calls for symbols.

        This must only be used internally, by code that differentiates `w`
        (the only named equation whose un-substituted `Function`-call form
        is required for correct further differentiation) -- see `eq`.

        :param name:
            name of the symbolic variable

        :return:
            matrix of symbolic formulas
        """
        if name not in self._eqs:
            dec = log_execution_time(f"computing {name}", logger)
            dec(self._compute_equation)(name)
        return self._eqs[name]

    def _contains_dspl(self, expr) -> bool:
        """
        Returns whether ``expr`` (as returned by `_substitute_splines`)
        contains any `self.sym("dspl")` entry. ``expr`` may be a plain
        matrix or, for equations defined per-event, a list of matrices.
        """
        if isinstance(expr, list):
            return any(self._contains_dspl(e) for e in expr)
        return expr.has(*self.sym("dspl"))

    def _substitute_splines_or_nan(self, expr: sp.Matrix) -> sp.Matrix:
        """
        Like `_substitute_splines`, but replaces the entries that depend on
        spline time derivatives by NaN, instead of failing as in `eq`.
        """
        if not self._splines:
            return expr
        return self._substitute_splines(expr).applyfunc(
            lambda e: sp.nan if self._contains_dspl(e) else e
        )

    def _substitute_splines(self, expr: sp.Matrix):
        """
        Substitutes ``AmiciSpline``/``AmiciSplineDerivative``/
        ``AmiciSplineSensitivity`` function calls (see
        :mod:`amici.importers.sbml.splines`) in ``expr`` for the
        corresponding ``self.sym("spl")``/``self.sym("dspl")``/
        ``self.sym("sspl")`` entries.

        Matching is done by function-class name (``e.func.__name__``), not
        by ``isinstance``/class identity: `AmiciSplineDerivative` and
        `AmiciSplineSensitivity` are freshly defined nested classes on every
        ``fdiff()`` call, so no single saved class reference would match all
        occurrences.

        :param expr:
            expression (or matrix of expressions) that may contain spline
            function calls; equations defined per-event are lists of
            matrices instead of a single matrix, and are handled by
            recursing over the list

        :return:
            ``expr`` with all spline function calls replaced by symbols
        """
        if isinstance(expr, list):
            return [self._substitute_splines(e) for e in expr]

        spline_index = {
            spline.sbml_id: i for i, spline in enumerate(self._splines)
        }
        param_index = {sym: i for i, sym in enumerate(self.sym("p"))}

        def repl(e: sp.Function) -> sp.Symbol:
            idx = spline_index[e.args[0]]
            if e.func.__name__ == "AmiciSpline":
                return self.sym("spl")[idx]
            if e.func.__name__ == "AmiciSplineDerivative":
                return self.sym("dspl")[idx]
            # AmiciSplineSensitivity(spline_id, x, param_id, *params)
            return self.sym("sspl")[idx, param_index[e.args[2]]]

        return expr.replace(
            lambda e: (
                isinstance(e, sp.Function)
                and e.func.__name__
                in (
                    "AmiciSpline",
                    "AmiciSplineDerivative",
                    "AmiciSplineSensitivity",
                )
            ),
            repl,
        )

    def sparseeq(self, name) -> sp.Matrix:
        """
        Returns (and constructs if necessary) the sparsified formulas for a
        sparsified symbolic variable.

        :param name:
            name of the symbolic variable

        :return:
            linearized matrix containing the symbolic formulas
        """
        if name not in sparse_functions:
            raise ValueError(f"{name} is not marked as sparse")
        if name not in self._sparseeqs:
            self._generate_sparse_symbol(name)
        return self._sparseeqs[name]

    def colptrs(self, name: str) -> list[sp.Number] | list[list[sp.Number]]:
        """
        Returns (and constructs if necessary) the column pointers for
        a sparsified symbolic variable.

        :param name:
            name of the symbolic variable

        :return:
            list containing the column pointers
        """
        if name not in sparse_functions:
            raise ValueError(f"{name} is not marked as sparse")
        if name not in self._sparseeqs:
            self._generate_sparse_symbol(name)
        return self._colptrs[name]

    def rowvals(self, name: str) -> list[sp.Number] | list[list[sp.Number]]:
        """
        Returns (and constructs if necessary) the row values for a
        sparsified symbolic variable.

        :param name:
            name of the symbolic variable

        :return:
            list containing the row values
        """
        if name not in sparse_functions:
            raise ValueError(f"{name} is not marked as sparse")
        if name not in self._sparseeqs:
            self._generate_sparse_symbol(name)
        return self._rowvals[name]

    def val(self, name: str) -> list[sp.Number]:
        """
        Returns (and constructs if necessary) the numeric values of a
        symbolic entity

        :param name:
            name of the symbolic variable

        :return:
            list containing the numeric values
        """
        if name not in self._vals:
            self._generate_value(name)
        return self._vals[name]

    def name(self, name: str) -> list[str]:
        """
        Returns (and constructs if necessary) the names of a symbolic
        variable

        :param name:
            name of the symbolic variable

        :return:
            list of names
        """
        if name not in self._names:
            self._generate_name(name)
        return self._names[name]

    def free_symbols(self) -> set[sp.Basic]:
        """
        Returns list of free symbols that appear in RHS and initial
        conditions.
        """
        return set(
            chain.from_iterable(
                state.get_free_symbols() for state in self.states()
            )
        )

    def static_indices(self, name: str) -> list[int]:
        """
        Returns the indices of time-independent entries of a model entity.

        Time-independent entries are those that do not depend on time,
        neither directly nor indirectly.

        :param name: Name of the model entity.
        :return: List of indices of time-independent entries.
        """
        # already computed?
        if (res := self._static_indices.get(name)) is not None:
            return res

        if name == "w":
            dwdx = self.sym("dwdx")
            dwdw = self.sym("dwdw")
            w = self.eq("w")

            # Check for direct (via `t`) or indirect (via `x`, `h`, or splines)
            # time dependency.
            # To avoid lengthy symbolic computations, we only check if we have
            # any non-zeros in hierarchy. We currently neglect the case where
            # different hierarchy levels may cancel out. Treating a
            # time-independent expression as dynamic in such rare cases
            # shouldn't be a problem.
            dynamic_dependency = np.asarray(
                dwdx.applyfunc(lambda x: int(not x.is_zero))
            ).astype(np.int64)
            # to check for other time-dependence, we add a column to the dwdx
            #  matrix
            dynamic_syms = [
                *self.sym("spl"),
                *self.sym("h"),
                amici_time_symbol,
            ]
            dynamic_dependency = np.hstack(
                (
                    dynamic_dependency,
                    np.array([expr.has(*dynamic_syms) for expr in w])[
                        :, np.newaxis
                    ],
                )
            )

            nonzero_dwdw = np.asarray(
                dwdw.applyfunc(lambda x: int(not x.is_zero))
            ).astype(np.int64)

            # `w` is made up an expression hierarchy. Any given entry is only
            # static if all its dependencies are static. Here, we unravel
            # the hierarchical structure of `w`.
            # If for an entry in `w`, the row sum of the intermediate products
            # is 0 across all levels, the expression is static.
            tmp = dynamic_dependency
            res = np.sum(tmp, axis=1)
            while np.any(tmp != 0):
                tmp = nonzero_dwdw.dot(tmp)
                res += np.sum(tmp, axis=1)
            self._static_indices[name] = (
                np.argwhere(res == 0).flatten().tolist()
            )

            return self._static_indices[name]

        if name in ("dwdw", "dwdx", "dwdp"):
            static_indices_w = set(self.static_indices("w"))
            dynamic_syms = [
                *(
                    sym
                    for i, sym in enumerate(self.sym("w"))
                    if i not in static_indices_w
                ),
                amici_time_symbol,
                *self.sym("x"),
                *self.sym("h"),
                *(self.sym("spl") if name in ("dwdw", "dwdx") else ()),
                *(self.sym("sspl") if name == "dwdp" else ()),
                *self.sym("dspl"),
            ]
            dynamic_syms = sp.Matrix(dynamic_syms)
            rowvals = self.rowvals(name)
            sparseeq = self.sparseeq(name)

            # collect the indices of time-independent entries of dwd* from the
            #  list of non-zeros entries of the sparse matrix
            self._static_indices[name] = [
                i
                for i, (expr, row_idx) in enumerate(
                    zip(sparseeq, rowvals, strict=True)
                )
                # derivative of a time-independent expression
                if row_idx in static_indices_w
                # constant expressions
                or expr.is_Number
                # check for dependencies on non-static entities.
                # If the expression contains dynamic symbols, it might still
                # be static. However, checking the derivative is currently
                # too expensive, and we rather accept false negatives.
                or not expr.has(*dynamic_syms)
                # or all(
                #     expr.diff(dyn_sym).is_zero
                #     for dyn_sym in dynamic_syms
                # )
            ]
            return self._static_indices[name]

        raise NotImplementedError(name)

    def _static_symbols(self, names: list[str]) -> set[sp.Symbol]:
        """
        Return the static symbols among the given model entities.

        E.g., `static_symbols(["p", "w"])` returns all symbols in `p` and `w`
        that do not depend on time, neither directly nor indirectly.
        """
        result = set()

        for name in names:
            if name in ("k", "p", "ws"):
                result |= set(self.sym(name))
            elif name == "w":
                static_indices = self.static_indices("w")
                if len(static_indices) == 1:
                    result.add(self.sym("w")[static_indices[0]])
                elif len(static_indices) > 1:
                    result |= set(itemgetter(*static_indices)(self.sym("w")))
            else:
                raise ValueError(name)

        return result

    @property
    def static_symbols(self) -> set[sp.Symbol]:
        """
        The model's static symbols: those in ``k``, ``p``, ``ws``, and the
        entries of ``w`` that do not depend on time or state, neither
        directly nor indirectly.

        This is the set of symbols a quantity may depend on and still be
        evaluable without a live simulation state -- e.g. what the JAX
        backend's known-discontinuity (``jump_ts``) hints can actually take
        as arguments.
        """
        return self._static_symbols(["k", "p", "ws", "w"])

    @property
    def constant_state_symbols(self) -> set[sp.Symbol]:
        """
        The symbols of the differential states with zero time derivative.

        These states only change at events or upon reinitialization, e.g.,
        model parameters that are targets of event assignments, which are
        converted to state variables.
        """
        return {
            state.get_sym()
            for state in self._differential_states
            if not state.has_conservation_law() and state.get_dt().is_zero
        }

    @property
    def explicit_trigger_symbols(self) -> set[sp.Symbol]:
        """
        The symbols that explicit event trigger times may depend on.

        These are the static symbols (see :py:attr:`static_symbols`) and the
        constant states (see :py:attr:`constant_state_symbols`).
        Events whose trigger times only depend on these symbols do not
        require root-finding, but are handled at their trigger times as
        computed by the sundials backend's ``fexplicit_roots(x, p, k, ws, w)``.
        Since constant states may be changed by events, the trigger times
        are re-evaluated after each event.
        See also
        :py:meth:`amici._symbolic.de_model_components.Event.has_explicit_trigger_times`.
        """
        return self.static_symbols | self.constant_state_symbols

    #: Names of the equations that determine the model state.
    _STATE_EQUATION_NAMES = (
        "xdot",
        "x0",
        "root",
        "deltax",
        "total_cl",
        "x_rdata",
    )

    def _free_symbols_via_expressions(
        self, names: Sequence[str]
    ) -> set[sp.Symbol]:
        """
        Return the symbols that the given model entities depend on, directly
        or via expressions.

        :param names:
            Names of the model entities.
        :return:
            The free symbols of the equations of the given entities, and
            those of all (static) expressions they depend on.
        """

        def equations(name: str) -> list[sp.Matrix]:
            # equations defined per event are lists of matrices
            eqs = self._eq_raw(name)
            return eqs if isinstance(eqs, list) else [eqs]

        return free_symbols_recursive(
            chain.from_iterable(map(equations, names)),
            dict(zip(self.sym("w"), self._eq_raw("w"), strict=True))
            | self._ws_definitions(),
        )

    def output_parameter_indices(self) -> list[int]:
        """
        Return the indices of the free parameters that the model state does
        not depend on.

        These parameters occur neither in the differential or algebraic
        equations, the initial conditions, the event triggers, the event
        assignments, nor the conservation laws, be it directly or via
        expressions. The state sensitivities with respect to these
        parameters are zero, unless non-zero initial state sensitivities are
        provided by the user.

        :return:
            Indices of the parameters in the list of free parameters.
        """
        state_dependencies = self._free_symbols_via_expressions(
            self._STATE_EQUATION_NAMES
        )
        return [
            ip
            for ip, parameter in enumerate(self.sym("p"))
            if parameter not in state_dependencies
        ]

    def output_parameter_observables(self) -> dict[int, tuple[int, ...]]:
        """
        Return the free parameters that the model state does not depend on,
        with the observables that depend on them.

        These *output parameters* only occur in the observation model, i.e.,
        in the observables and their noise models. They occur neither in the
        differential or algebraic equations, the initial conditions, the
        event triggers, the event assignments, nor the conservation laws, be
        it directly or via expressions. The simulation of an experiment only
        depends on an output parameter if one of its observables is measured.

        Parameters that event observables or their noise models depend on
        are not included.

        :return:
            Indices of the output parameters, mapped to the indices of the
            observables whose value or noise model depends on them.
        """
        # symbols the model state or the event observables depend on
        excluded = self._free_symbols_via_expressions(
            (*self._STATE_EQUATION_NAMES, "z", "rz", "sigmaz")
        )
        output_parameters = {
            parameter: ip
            for ip, parameter in enumerate(self.sym("p"))
            if parameter not in excluded
        }
        # expressions and observables, which noise models may depend on
        definitions = dict(
            zip(
                (*self.sym("w"), *self.sym("y")),
                (*self._eq_raw("w"), *self._eq_raw("y")),
                strict=True,
            )
        )
        definitions |= self._ws_definitions()
        observables: dict[int, list[int]] = {
            ip: [] for ip in output_parameters.values()
        }
        for iy, y_and_sigmay in enumerate(
            zip(self._eq_raw("y"), self._eq_raw("sigmay"), strict=True)
        ):
            for symbol in free_symbols_recursive(y_and_sigmay, definitions):
                if (ip := output_parameters.get(symbol)) is not None:
                    observables[ip].append(iy)

        return {ip: tuple(iys) for ip, iys in observables.items()}

    @property
    def w_recursion_depth_dynamic(self) -> int:
        """
        Recursion depth of ``w``, restricted to dynamic expressions.

        This is the smallest ``k`` with ``D^(k+1) == 0``, where ``D`` is
        ``dwdw`` restricted to the dynamic entries of ``w`` (see
        :meth:`dynamic_indices`).
        Time-independent expressions only depend on other time-independent
        expressions. Therefore, for derivatives whose explicit part is zero
        for all time-independent expressions (e.g., ``dwdx``), the chain rule
        only needs to follow chains of dynamic expressions.
        """
        dynamic_idxs = self.dynamic_indices("w")
        if not dynamic_idxs:
            return 0
        return self._compute_w_recursion_depth(
            self.eq("dwdw").extract(dynamic_idxs, dynamic_idxs)
        )

    def dynamic_indices(self, name: str) -> list[int]:
        """
        Return the indices of dynamic expressions in the given model entity.

        :param name: Name of the model entity.
        :return: List of indices of dynamic expressions.
        """
        static_idxs = set(self.static_indices(name))
        length = len(
            self.sparsesym(name)
            if name in sparse_functions
            else self.sym(name)
        )
        return [i for i in range(length) if i not in static_idxs]

    def _generate_symbol(self, name: str) -> None:
        """
        Generates the symbols for a symbolic variable

        :param name:
            name of the symbolic variable
        """
        if name in self._variable_prototype:
            components = self._variable_prototype[name]()
            # ensure placeholder parameters are consistently and correctly ordered
            # we want that components are ordered by their placeholder index
            if name == "op":
                components = sorted(
                    components,
                    key=lambda x: int(
                        x.get_id().replace("observableParameter", "")
                    ),
                )
            if name == "np":
                components = sorted(
                    components,
                    key=lambda x: int(
                        x.get_id().replace("noiseParameter", "")
                    ),
                )
            self._syms[name] = sp.Matrix(
                [comp.get_sym() for comp in components]
            )
            if name == "y":
                self._syms["my"] = sp.Matrix(
                    [comp.get_measurement_symbol() for comp in components]
                )
            if name == "z":
                self._syms["mz"] = sp.Matrix(
                    [comp.get_measurement_symbol() for comp in components]
                )
                self._syms["rz"] = sp.Matrix(
                    [comp.get_regularization_symbol() for comp in components]
                )
            return
        elif name == "x":
            self._syms[name] = sp.Matrix(
                [
                    state.get_sym()
                    for state in self.states()
                    if not state.has_conservation_law()
                ]
            )
            return
        elif name == "xdot":
            self._syms[name] = sp.Matrix(
                [
                    f"d{x.get_id()}dt" if self.is_ode() else f"de_{ix}"
                    for ix, x in enumerate(self._differential_states)
                    if not x.has_conservation_law()
                ]
                + [f"ae_{ix}" for ix in range(len(self._algebraic_equations))]
            )
            return
        elif name == "dx":
            self._syms[name] = sp.Matrix(
                [
                    f"d{state.get_id()}dt"
                    for state in self.states()
                    if not state.has_conservation_law()
                ]
            )
            return
        elif name == "sx0":
            self._syms[name] = sp.Matrix(
                [
                    f"s{state.get_id()}_0"
                    for state in self.states()
                    if not state.has_conservation_law()
                ]
            )
            return
        elif name == "sx_rdata":
            self._syms[name] = sp.Matrix(
                [f"sx_rdata_{i}" for i in range(len(self.states()))]
            )
            return
        elif name == "dtcldp":
            self._syms[name] = self._dtcldp_symbols()
            return
        elif name == "dwsdp":
            self._syms[name] = self._dwsdp_symbols()
            return
        elif name == "x_eval":
            length = len(self.eq("xdot"))
        elif name in ("xdot_eval", "xdot_pre"):
            length = len(self.eq("xdot"))
        elif name in sparse_functions:
            self._generate_sparse_symbol(name)
            return
        elif name in self._symboldim_funs:
            length = self._symboldim_funs[name]()
        elif name == "stau":
            # a single entry, passed for the respective parameter
            length = 1
        elif name in sensi_functions:
            length = self.eq(name).shape[0]
        elif name == "spl":
            # placeholders for the numeric spline values.
            # Need to create symbols
            self._syms[name] = sp.Matrix(
                [[f"spl_{isp}" for isp in range(len(self._splines))]]
            )
            return
        elif name == "sspl":
            # placeholders for spline sensitivities. Need to create symbols
            self._syms[name] = sp.Matrix(
                [
                    [f"sspl_{isp}_{ip}" for ip in range(len(self._syms["p"]))]
                    for isp in range(len(self._splines))
                ]
            )
            return
        elif name == "dspl":
            # placeholders for spline time derivatives. Need to create
            # symbols
            self._syms[name] = sp.Matrix(
                [[f"dspl_{isp}" for isp in range(len(self._splines))]]
            )
            return
        elif name == "ih":
            trigger_syms = self.explicit_trigger_symbols
            self._syms[name] = sp.Matrix(
                [
                    sym
                    for sym, event in zip(self.sym("h"), self._events)
                    if not event.has_explicit_trigger_times(trigger_syms)
                ]
            )
            return
        elif name == "eh":
            trigger_syms = self.explicit_trigger_symbols
            self._syms[name] = sp.Matrix(
                [
                    sym
                    for sym, event in zip(self.sym("h"), self._events)
                    if event.has_explicit_trigger_times(trigger_syms)
                ]
            )
            return
        elif name == "deltax":
            length = sp.Matrix(self.eq(name)).shape[0]
        else:
            length = len(self.eq(name))
        self._syms[name] = sp.Matrix(
            [sp.Symbol(f"{name}{i}", real=True) for i in range(length)]
        )

    def finalize(self) -> None:
        """
        Complete the model structure and freeze it.

        Adds the events for the Heaviside functions in the model, orders the
        events, and generates the symbols of the basic variables.

        Components can only be added before this step, and equations can
        only be computed afterwards. Symbols, values, and names generated
        before this step are regenerated.
        """
        self._check_not_finalized()
        self._process_static_expressions()
        self.parse_events()
        # symbols, values, and names generated before may be outdated, e.g.,
        #  `x` before adding a conservation law
        self._syms.clear()
        self._vals.clear()
        self._names.clear()
        # reordering the events requires computing equations
        self._finalized = True
        self._reorder_events()

        for var in self._variable_prototype:
            if var not in self._syms:
                self._generate_symbol(var)
        # symbols for spline values need to be created in addition
        for var in ["spl", "sspl", "dspl"]:
            self._generate_symbol(var)

        self._generate_symbol("x")

        for event in self._events:
            event.check_assignment_targets(self.sym("x"))

    def parse_events(self) -> None:
        """
        This function checks the right-hand side for roots of Heaviside
        functions or events, collects the roots, removes redundant roots,
        and replaces the formulae of the found roots by identifiers of AMICI's
        Heaviside function implementation in the right-hand side
        """
        self._check_not_finalized()
        # Track all roots functions in the right-hand side
        roots = copy.deepcopy(self._events)
        for state in self._differential_states:
            state.set_dt(self._process_heavisides(state.get_dt(), roots))

        for expr in self._expressions:
            expr.set_val(self._process_heavisides(expr.get_val(), roots))

        for eq in self._algebraic_equations:
            eq.set_val(self._process_heavisides(eq.get_val(), roots))

        # Now add the found roots to the model components
        for root in roots:
            # skip roots of SBML events, as these have already been added
            if root in self._events:
                continue
            # add roots of heaviside functions
            self.add_component(root)

    def _reorder_events(self) -> None:
        """
        Re-order events - first those that require root tracking,
        then the others.
        """
        # Currently, the C++ simulations relies on the order of events:
        #  those that require numerical root-finding must come first, then
        #  those with explicit trigger times that don't depend on dynamic
        #  variables.
        #  TODO: This re-ordering here is a bit ugly, because we already need
        #   to generate certain model equations to perform this ordering.
        #   Ideally, we'd split froot into explicit and implicit parts during
        #   code generation instead (as already done for jax models).
        if not self.events():
            return

        trigger_syms = self.explicit_trigger_symbols

        # ensure that we don't have computed any root-related symbols/equations
        #  yet, because the re-ordering might invalidate them
        # check after `self._static_symbols` which itself generates certain
        #  equations
        if (
            generated := set(self._syms)
            | set(self._eqs)
            | set(self._sparsesyms)
            | set(self._sparseeqs)
        ) and (
            "root" in generated
            or any(
                name.startswith("droot") or name.endswith("droot")
                for name in generated
            )
        ):
            raise AssertionError(
                "This function must be called before computing any "
                "root-related symbols/equations. "
                "The following symbols/equations are already "
                f"generated: {generated}"
            )

        self._events = list(
            chain(
                itertools.filterfalse(
                    lambda e: e.has_explicit_trigger_times(trigger_syms),
                    self._events,
                ),
                filter(
                    lambda e: e.has_explicit_trigger_times(trigger_syms),
                    self._events,
                ),
            )
        )

        # regenerate after re-ordering
        with suppress(KeyError):
            del self._syms["h"]
        self.sym("h")

    def get_appearance_counts(self, idxs: list[int]) -> list[int]:
        """
        Counts how often a state appears in the time derivative of
        another state and expressions for a subset of states

        :param idxs:
            list of state indices for which counts are to be computed

        :return:
            list of counts for the states ordered according to the provided
            indices
        """
        free_symbols_dt = list(
            itertools.chain.from_iterable(
                [str(symbol) for symbol in state.get_dt().free_symbols]
                for state in self.states()
            )
        )

        free_symbols_expr = list(
            itertools.chain.from_iterable(
                [str(symbol) for symbol in expr.get_val().free_symbols]
                for expr in self._expressions
            )
        )

        return [
            free_symbols_dt.count(
                str(self._differential_states[idx].get_sym())
            )
            + free_symbols_expr.count(
                str(self._differential_states[idx].get_sym())
            )
            for idx in idxs
        ]

    def _generate_sparse_symbol(self, name: str) -> None:
        """
        Generates the sparse symbolic identifiers, symbolic identifiers,
        sparse equations, column pointers and row values for a symbolic
        variable

        :param name:
            name of the symbolic variable
        """
        matrix = self.eq(name)

        if match_deriv := DERIVATIVE_PATTERN.match(name):
            eq = match_deriv[1]
            var = match_deriv[2]

            rownames = self.sym(eq)
            colnames = self.sym(var)

        # every name already claimed in the model, so the placeholder names
        # csc_matrix mints below can never alias an unrelated model entity
        # that happens to share the same id (#3246); shared and mutated
        # in-place across all csc_matrix calls below so they also can't
        # collide with each other
        taken_names = self._component_names()

        if name in ("dJydy", "dJydsigmay"):
            # One sparse matrix per observable: its row of dJydy (dJydsigmay),
            #  i.e., the derivative of its objective function w.r.t. all
            #  observables (sigmas).
            #  It is stored with compressed rows, i.e., as the transposed
            #  row in compressed sparse column format, so that its index
            #  arrays are proportional to its number of nonzeros rather than
            #  to the number of observables.
            self._colptrs[name] = []
            self._rowvals[name] = []
            self._sparseeqs[name] = []
            self._sparsesyms[name] = []
            self._syms[name] = []

            rows: dict[int, dict[tuple[int, int], sp.Expr]] = {}
            for (iy, iy_dy), value in matrix.todok().items():
                rows.setdefault(iy, {})[(iy_dy, 0)] = value

            for iy in range(self.num_obs()):
                (
                    symbol_col_ptrs,
                    symbol_row_vals,
                    sparse_list,
                    symbol_list,
                    sparse_matrix,
                ) = csc_matrix(
                    sp.MutableSparseMatrix(
                        matrix.shape[1], 1, rows.get(iy, {})
                    ),
                    rownames=colnames,
                    colnames=[rownames[iy]],
                    identifier=iy,
                    taken_names=taken_names,
                    sparse_output=True,
                )
                self._colptrs[name].append(symbol_col_ptrs)
                self._rowvals[name].append(symbol_row_vals)
                self._sparseeqs[name].append(sparse_list)
                self._sparsesyms[name].append(symbol_list)
                self._syms[name].append(sparse_matrix)
        elif name in ("dsigmaydy", *row_functions):
            # Stored with compressed rows, i.e., as the transposed matrix in
            #  compressed sparse column format, for direct access to the
            #  derivatives of each observable (sigma). These matrices have
            #  `ny` rows, so they are never represented densely.
            (
                symbol_col_ptrs,
                symbol_row_vals,
                sparse_list,
                symbol_list,
                sparse_matrix,
            ) = csc_matrix(
                matrix.T,
                rownames=colnames,
                colnames=rownames,
                pattern_only=name in nobody_functions,
                taken_names=taken_names,
                sparse_output=True,
            )
            self._colptrs[name] = symbol_col_ptrs
            self._rowvals[name] = symbol_row_vals
            self._sparseeqs[name] = sparse_list
            self._sparsesyms[name] = symbol_list
            self._syms[name] = sparse_matrix
        else:
            (
                symbol_col_ptrs,
                symbol_row_vals,
                sparse_list,
                symbol_list,
                sparse_matrix,
            ) = csc_matrix(
                matrix,
                rownames=rownames,
                colnames=colnames,
                pattern_only=name in nobody_functions,
                taken_names=taken_names,
            )

            self._colptrs[name] = symbol_col_ptrs
            self._rowvals[name] = symbol_row_vals
            self._sparseeqs[name] = sparse_list
            self._sparsesyms[name] = symbol_list
            self._syms[name] = sparse_matrix

    def _state_time_derivative(self) -> sp.Matrix:
        """Time derivative of the solver states.

        For DAEs, `xdot` is the residual. Use the right-hand side for the
        differential states and the solver's `dx` for the algebraic states.
        """
        if self.is_ode():
            return self.eq("xdot")
        differential = [
            s
            for s in self._differential_states
            if not s.has_conservation_law()
        ]
        return sp.Matrix(
            [s.get_dt() for s in differential]
            + list(self.sym("dx")[len(differential) :])
        )

    def _get_expression_substituter(
        self,
    ) -> Callable[[sp.Expr], sp.Expr]:
        """Get a function that replaces expressions by their definitions.

        For equations that are evaluated without access to `w`, expressions
        (e.g., targets of SBML assignment rules) have to be replaced
        recursively until none remain. Only the expressions that occur are
        substituted.
        """
        w_to_expr = dict(zip(self.sym("w"), self.eq("w"), strict=True))

        def substitute_w(expr: sp.Expr) -> sp.Expr:
            # expressions are acyclic, so this terminates.
            # `xreplace` replaces symbols in a single traversal of the
            #  expression; `subs` traverses it once per replacement.
            while syms_w := expr.free_symbols & w_to_expr.keys():
                expr = expr.xreplace({w: w_to_expr[w] for w in syms_w})
            return expr

        return substitute_w

    def _compute_equation(self, name: str) -> None:
        """
        Computes the symbolic formula for a symbolic variable

        :param name:
            name of the symbolic variable
        """
        if not self._finalized:
            raise RuntimeError(
                f"Equation {name!r} can't be computed before `finalize()`."
            )
        match_deriv = DERIVATIVE_PATTERN.match(name)
        time_symbol = sp.Matrix([amici_time_symbol])

        if name in self._equation_prototype:
            self._equation_from_components(
                name, self._equation_prototype[name]()
            )

        elif name == "xdot":
            if self.is_ode():
                self._eqs[name] = sp.Matrix(
                    [
                        state.get_dt()
                        for state in self._differential_states
                        if not state.has_conservation_law()
                    ]
                )
            else:
                self._eqs[name] = sp.Matrix(
                    [
                        x.get_dt() - dx
                        for x, dx in zip(
                            (
                                s
                                for s in self._differential_states
                                if not s.has_conservation_law()
                            ),
                            self.sym("dx"),
                            # dx contains extra elements for algebraic states
                            strict=False,
                        )
                    ]
                    + [eq.get_val() for eq in self._algebraic_equations]
                )

        elif name == "x_rdata":
            self._eqs[name] = sp.Matrix(
                [state.get_x_rdata() for state in self.states()]
            )

        elif name == "x_solver":
            self._eqs[name] = sp.Matrix(
                [
                    state.get_sym()
                    for state in self.states()
                    if not state.has_conservation_law()
                ]
            )

        elif name == "sx_solver":
            self._eqs[name] = sp.Matrix(
                [
                    self.sym("sx_rdata")[ix]
                    for ix, state in enumerate(self.states())
                    if not state.has_conservation_law()
                ]
            )

        elif name == "sx0":
            self._derivative(name[1:], "p", name=name)

        elif name == "sx0_fixedParameters":
            # deltax = -x+x0_fixedParameters if x0_fixedParameters>0 else 0
            # deltasx = -sx+dx0_fixed_parametersdx*sx+dx0_fixedParametersdp
            # if x0_fixedParameters>0 else 0
            # sx0_fixedParameters = sx+deltasx =
            # dx0_fixed_parametersdx*sx+dx0_fixedParametersdp
            self._eqs[name] = self._jacobian_p_through_ws(
                self.eq("x0_fixedParameters")
            )

            dx0_fixed_parametersdx = smart_jacobian(
                self.eq("x0_fixedParameters"), self.sym("x")
            )

            if not smart_is_zero_matrix(dx0_fixed_parametersdx):
                if isinstance(self._eqs[name], ImmutableDenseMatrix):
                    self._eqs[name] = MutableDenseMatrix(self._eqs[name])
                tmp = smart_multiply(dx0_fixed_parametersdx, self.sym("sx0"))
                for ip in range(self._eqs[name].shape[1]):
                    self._eqs[name][:, ip] += tmp

        elif name == "x0_fixedParameters":
            k = self.sym("k")
            self._x0_fixedParameters_idx = [
                ix
                for ix, eq in enumerate(self.eq("x0"))
                if any(sym in eq.free_symbols for sym in k)
            ]
            eq = self.eq("x0")
            self._eqs[name] = sp.Matrix(
                [eq[ix] for ix in self._x0_fixedParameters_idx]
            )

        elif name == "sws":
            # Total derivative of the static expressions w.r.t. the free
            #  parameters. Static expressions are sorted topologically, so
            #  entry `i` only refers to the (already computed) total
            #  derivatives `dwsdp` of the preceding entries.
            self._eqs[name] = self._jacobian_p_through_ws(self.eq("ws"))

        elif name == "dtotal_cldx_rdata":
            x_rdata = self.sym("x_rdata")
            self._eqs[name] = sp.Matrix(
                [
                    [cl.get_ncoeff(xr) for xr in x_rdata]
                    for cl in self._conservation_laws
                ]
            )

        elif name == "dtcldx":
            # this is always zero
            self._eqs[name] = sp.zeros(
                self.num_cons_law(), self.num_states_solver()
            )

        elif name in ("dtcldp", "dwsdp"):
            # force symbols; `dwsdp` values are computed by `sws`
            self._eqs[name] = self.sym(name)

        elif name == "dx_rdatadx_solver":
            if self.num_cons_law():
                x_solver = self.sym("x")
                self._eqs[name] = sp.Matrix(
                    [
                        [state.get_dx_rdata_dx_solver(xs) for xs in x_solver]
                        for state in self.states()
                    ]
                )
            else:
                # so far, dx_rdatadx_solver is only required for sx_rdata
                # in case of no conservation laws, C++ code will directly use
                # sx, we don't need this
                self._eqs[name] = sp.zeros(
                    self.num_states_rdata(), self.num_states_solver()
                )

        elif name == "dx_rdatadp":
            if self.num_cons_law():
                self._eqs[name] = self._jacobian_p_through_ws(
                    self.eq("x_rdata")
                )
            else:
                # so far, dx_rdatadp is only required for sx_rdata
                # in case of no conservation laws, C++ code will directly use
                # sx, we don't need this
                self._eqs[name] = sp.zeros(
                    self.num_states_rdata(), self.num_par()
                )

        elif name == "dx_rdatadtcl":
            self._eqs[name] = smart_jacobian(
                self.eq("x_rdata"), self.sym("tcl")
            )

        elif name == "dxdotdx_explicit":
            # force symbols
            self._derivative("xdot", "x", name=name)

        elif name == "dxdotdp_explicit":
            # force symbols
            self._derivative("xdot", "p", name=name)

        elif name == "dxdotdt_explicit":
            # only required for the algebraic equations
            n_alg = len(self._algebraic_equations)
            n_diff = self.num_states_solver() - n_alg
            self._eqs[name] = sp.zeros(n_diff, 1)
            if n_alg:
                self._eqs[name] = self._eqs[name].col_join(
                    smart_jacobian(self.eq("xdot")[n_diff:, :], time_symbol)
                )

        elif name == "spl":
            self._eqs[name] = self.sym(name)

        elif name == "sspl":
            # force symbols
            self._eqs[name] = self.sym(name)

        elif name == "dspl":
            # force symbols
            self._eqs[name] = self.sym(name)

        elif name == "spline_values":
            # force symbols
            self._eqs[name] = sp.Matrix(
                [y for spline in self._splines for y in spline.values_at_nodes]
            )

        elif name == "spline_slopes":
            # force symbols
            self._eqs[name] = sp.Matrix(
                [
                    d
                    for spline in self._splines
                    for d in (
                        sp.zeros(len(spline.derivatives_at_nodes), 1)
                        if spline.derivatives_by_fd
                        else spline.derivatives_at_nodes
                    )
                ]
            )

        elif name == "drootdt":
            self._eqs[name] = smart_jacobian(self.eq("root"), time_symbol)

        elif name == "drootdt_total":
            # root(t, x(t), w(t, x(t)))
            # drootdt_total = drootdt + drootdx * dxdt + drootdw * dwdt_total
            # dwdt_total = dwdt + dwdx * dxdt
            self._eqs[name] = self.eq("drootdt")
            xdot = self._state_time_derivative()

            # += drootdx * dxdt
            if self.num_states_solver() and not smart_is_zero_matrix(
                drootdx_explicit := smart_jacobian(
                    self.eq("root"), self.sym("x")
                )
            ):
                self._eqs[name] += smart_multiply(drootdx_explicit, xdot)

            # += drootdw * dwdt_total
            if not smart_is_zero_matrix(drootdw := self.eq("drootdw")):
                # raw, as only the root functions that depend on spline time
                # derivatives are unsupported (see `eq`)
                dwdt = self._eq_raw("dwdt")
                dwdx_explicit = smart_jacobian(
                    self._eq_raw("w"), self.sym("x")
                )
                dwdt_total = dwdt + smart_multiply(dwdx_explicit, xdot)
                self._eqs[name] += smart_multiply(drootdw, dwdt_total)

        elif name == "drootdt_total_or_nan":
            # `drootdt_total`, NaN where it depends on spline time
            # derivatives, which are not available in the generated code
            self._eqs[name] = self._substitute_splines_or_nan(
                self._eq_raw("drootdt_total")
            )

        elif name == "deltax":
            # fill boluses for Heaviside functions, as empty state updates
            # would cause problems when writing the function file later
            event_eqs = []
            # deltax is evaluated without access to `w`
            substitute_w = self._get_expression_substituter()
            for event in self._events:
                state_update = event.get_state_update(
                    x=self.sym("x"),
                    x_eval=self.sym("x_eval"),
                    substitute_expressions=substitute_w,
                )
                if state_update is None:
                    event_eqs.append(sp.zeros(self.num_states_solver(), 1))
                else:
                    event_eqs.append(state_update)

            self._eqs[name] = event_eqs

        elif name == "z":
            event_observables = [
                sp.zeros(self.num_eventobs(), 1) for _ in self._events
            ]
            event_ids = [e.get_sym() for e in self._events]
            z2event = [
                event_ids.index(event_obs.get_event())
                for event_obs in self._event_observables
            ]
            # z is evaluated without access to `w`
            substitute_w = self._get_expression_substituter()
            for (iz, ie), event_obs in zip(
                enumerate(z2event), self._event_observables, strict=True
            ):
                event_observables[ie][iz] = substitute_w(event_obs.get_val())
                if syms_spl := (
                    event_observables[ie][iz].free_symbols
                    & set(self.sym("spl"))
                ):
                    raise NotImplementedError(
                        "Event observables that depend on splines are not "
                        f"supported. However, {event_obs.get_id()} depends "
                        f"on {', '.join(sorted(map(str, syms_spl)))}."
                    )

            self._eqs[name] = event_observables
            self._z2event = z2event

        elif name in [
            "ddeltaxdx",
            "ddeltaxdx_eval",
            "ddeltaxdp",
            "ddeltaxdt",
            "dzdp",
            "dzdx",
            "dzdt",
            "drzdx",
            "drzdp",
        ]:
            # These are taken at a fixed event time. The dependence of the
            # event time on `x` and `p` is taken into account via `stau`
            # (see `deltasx` and `Model::get_event_sensitivity`).
            self._eqs[name] = self._event_derivative(
                match_deriv[1], match_deriv[2]
            )

        elif name == "rz":
            # rz is evaluated without access to `w`
            substitute_w = self._get_expression_substituter()
            root = self.eq("root")
            # sets `_z2event`
            self.eq("z")
            eq_events = []
            for ie in range(self.num_events()):
                val = sp.zeros(self.num_eventobs(), 1)
                # match event observables to root function
                for iz in range(self.num_eventobs()):
                    if ie == self._z2event[iz]:
                        val[iz] = substitute_w(root[ie])
                if syms_spl := val.free_symbols & set(self.sym("spl")):
                    raise NotImplementedError(
                        "Triggers of events with event observables that "
                        "depend on splines are not supported. However, the "
                        f"trigger of {self._events[ie].get_id()} depends on "
                        f"{', '.join(sorted(map(str, syms_spl)))}."
                    )
                eq_events.append(val)

            self._eqs[name] = eq_events

        elif name == "stau":
            # The event time sensitivity w.r.t. a parameter is
            #  (drootdp + drootdx * sx) / drootdt_total.
            # The second term depends on the parameter only via `sx`, which
            #  is passed for the respective parameter, so it is the same
            #  expression for all parameters. Only this shared part is stored
            #  here, as a single entry per event. The explicit parameter
            #  dependence is `stau_explicit`.
            drootdt_total = self.eq("drootdt_total")
            drootdx_sx = (
                smart_multiply(self.eq("drootdx"), self.sym("sx"))
                if self.num_states_solver()
                else sp.zeros(self.num_events(), 1)
            )
            self._eqs[name] = [
                sp.Matrix(
                    [
                        [
                            0
                            if drootdt_total[ie].is_zero
                            else drootdx_sx[ie] / drootdt_total[ie]
                        ]
                    ]
                )
                for ie in range(self.num_events())
            ]

        elif name == "stau_explicit":
            # The explicit parameter dependence of the event time
            #  sensitivity, see `stau`. One column per parameter.
            drootdp = self.eq("drootdp")
            drootdt_total = self.eq("drootdt_total")
            self._eqs[name] = [
                drootdp[ie, :] / drootdt_total[ie]
                if not drootdt_total[ie].is_zero
                else sp.zeros(*drootdp[ie, :].shape)
                for ie in range(self.num_events())
            ]

        elif name == "dtaudx":
            drootdx_explicit = smart_jacobian(self.eq("root"), self.sym("x"))
            drootdt_total = self.eq("drootdt_total")
            drootdw = self.eq("drootdw")
            dwdx = self.eq("dwdx")

            self._eqs[name] = [
                (
                    # drootdx + drootdw * dwdx
                    drootdx_explicit[ie, :] + drootdw[ie, :] * dwdx
                )
                / drootdt_total[ie]
                if not drootdt_total[ie].is_zero
                else sp.zeros(*drootdx_explicit[ie, :].shape)
                for ie in range(self.num_events())
            ]

        elif name == "dtaudp":
            # drootdp / drootdt_total, including the dependencies via `w`,
            #  `tcl`, and `ws`
            self._eqs[name] = list(self.eq("stau_explicit"))

        elif name == "deltasx":
            if (
                self.num_states_solver() * self.num_par() * self.num_events()
                == 0
            ):
                self._eqs[name] = []
                return

            xdot_is_zero = smart_is_zero_matrix(self.eq("xdot"))
            # The sensitivity update w.r.t. a parameter depends on that
            #  parameter via `sx`, `sx_eval`, and `stau`, which are passed
            #  for the respective parameter, and via the explicit parameter
            #  dependence of the state update (`ddeltaxdp`). The former
            #  terms are the same expression for all parameters. Only this
            #  shared part is stored here, as a single column per event.
            # `sx`/`xdot_pre`: sensitivities and right-hand side right before
            #  this event (which, for simultaneous events, may differ from
            #  those before the first one).
            # `sx_eval`/`xdot_eval`: at the state the event assignments are
            #  evaluated at (`x_eval`). For `useValuesFromTriggerTime=true`,
            #  that's the state when the event was triggered, otherwise
            #  the same as `sx`/`xdot_pre`.
            # The event time is shared, so `stau` refers to the original
            #  trigger.
            # deltax = assignment(x_eval) - x, so `ddeltaxdx` applies to `sx`,
            #  `ddeltaxdx_eval` to `sx_eval`.
            stau = self.sym("stau")[0]
            event_eqs = []
            for ie, event in enumerate(self._events):
                tmp_eq = sp.zeros(self.num_states_solver(), 1)

                # The event-time terms can't be dropped based on the symbolic
                # `stau`: events triggered by other events' assignments take
                # the event time sensitivity of the triggering event at
                # runtime, also if their own `stau` is symbolically zero.
                if not xdot_is_zero:
                    tmp_eq += (self.sym("xdot") - self.sym("xdot_pre")) * stau

                # only add deltax part if there is a state update
                if event.updates_state:
                    # chain rule for the time point
                    tmp_eq += self.eq("ddeltaxdt")[ie] * (-stau)

                    # chain rule for the state variables
                    tmp_dxdp = self.sym("sx") - self.sym("xdot_pre") * stau
                    tmp_dxdp_eval = (
                        self.sym("sx_eval") - self.sym("xdot_eval") * stau
                    )
                    tmp_eq += smart_multiply(
                        self.eq("ddeltaxdx")[ie], tmp_dxdp
                    ) + smart_multiply(
                        self.eq("ddeltaxdx_eval")[ie], tmp_dxdp_eval
                    )
                event_eqs.append(tmp_eq)

            self._eqs[name] = event_eqs

        elif name in ("deltaxB", "deltaxB_at_trigger"):
            # Adjoint of the state sensitivity update (`deltasx`) without the
            # event-time terms (see `stauB`), which are applied separately at
            # the trigger state. For events using values from the trigger
            # time, the part w.r.t. `x_eval` goes to the adjoint state at the
            # trigger time (`deltaxB_at_trigger`), otherwise, `x_eval` is the
            # state right before the event.
            event_eqs = []
            for ie, event in enumerate(self._events):
                tmp_eq = sp.zeros(self.num_states_solver())
                if event.updates_state:
                    if name == "deltaxB":
                        tmp_eq += self.eq("ddeltaxdx")[ie]
                    if (name == "deltaxB_at_trigger") == (
                        event.uses_values_from_trigger_time
                    ):
                        tmp_eq += self.eq("ddeltaxdx_eval")[ie]
                event_eqs.append(smart_multiply(self.sym("xB").T, tmp_eq))
            self._eqs[name] = event_eqs

        elif name == "stauB":
            # Adjoint of the event-time sensitivity: `xB` times the
            # derivative of `deltasx` w.r.t. `stau`
            event_eqs = []
            for ie, event in enumerate(self._events):
                tmp_eq = self.sym("xdot") - self.sym("xdot_pre")
                if event.updates_state:
                    tmp_eq -= self.eq("ddeltaxdt")[ie]
                    tmp_eq -= smart_multiply(
                        self.eq("ddeltaxdx")[ie], self.sym("xdot_pre")
                    )
                    tmp_eq -= smart_multiply(
                        self.eq("ddeltaxdx_eval")[ie], self.sym("xdot_eval")
                    )
                event_eqs.append(smart_multiply(self.sym("xB").T, tmp_eq))
            self._eqs[name] = event_eqs

        elif name == "deltaqB":
            # Adjoint of the explicit parameter dependence of the state update
            event_eqs = []
            for ie, event in enumerate(self._events):
                tmp_eq = sp.zeros(self.num_states_solver(), self.num_par())
                if event.updates_state:
                    tmp_eq += self.eq("ddeltaxdp")[ie]
                event_eqs.append(smart_multiply(self.sym("xB").T, tmp_eq))
            self._eqs[name] = event_eqs

        elif name in ("xdot_eval", "xdot_pre"):
            # force symbols
            self._eqs[name] = self.sym(name)

        elif name == "dwdx":
            expected = list(
                map(
                    ConservationLaw.get_x_rdata,
                    reversed(self.conservation_laws()),
                )
            )
            actual = self._eq_raw("w")[: self.num_cons_law()]
            # `self._eq_raw("w")` has been passed through `self._simplify`, whereas
            # `ConservationLaw.get_x_rdata` returns the unsimplified expression.
            # Apply the same simplification to the expected `x_rdata`
            # reconstruction before comparing, so that mathematically
            # equivalent but structurally different forms do not trigger a
            # spurious mismatch. This happens, e.g., for condition-dependent
            # compartment sizes, where the coefficients contain a product of
            # `Piecewise` factors that cancels to 1 in `w` but is retained in
            # `get_x_rdata`.
            if self._simplify:
                expected = [self._simplify(expr) for expr in expected]
            if expected != actual:
                raise AssertionError(
                    "Conservation laws are not at the beginning of 'w'. "
                    f"Got {actual}, expected {expected}."
                )
            x = self.sym("x")
            self._eqs[name] = sp.Matrix(
                [
                    [-cl.get_ncoeff(xs) for xs in x]
                    # the insert first in ode_model._add_conservation_law() means
                    # that we need to reverse the order here
                    for cl in reversed(self._conservation_laws)
                ]
            ).col_join(
                smart_jacobian(self._eq_raw("w")[self.num_cons_law() :, :], x)
            )

        elif name == "dwdw":
            self._eqs[name] = self._partial_derivative("w", "w")
            self._w_recursion_depth = self._compute_w_recursion_depth(
                self._eqs[name]
            )

        elif name == "dwdt":
            self._eqs[name] = smart_jacobian(self._eq_raw("w"), time_symbol)

        elif name == "iroot":
            trigger_syms = self.explicit_trigger_symbols
            self._eqs[name] = sp.Matrix(
                [
                    eq
                    for eq, event in zip(
                        self.eq("root"), self._events, strict=True
                    )
                    if not event.has_explicit_trigger_times(trigger_syms)
                ]
            )

        elif name == "eroot":
            trigger_syms = self.explicit_trigger_symbols
            self._eqs[name] = sp.Matrix(
                [
                    eq
                    for eq, event in zip(
                        self.eq("root"), self._events, strict=True
                    )
                    if event.has_explicit_trigger_times(trigger_syms)
                ]
            )

        elif match_deriv:
            self._derivative(match_deriv[1], match_deriv[2], name)

        else:
            raise ValueError(f"Unknown equation {name}")

        if name in ("sigmay", "sigmaz"):
            # sigma{y,z} are evaluated without access to `w`
            substitute_w = self._get_expression_substituter()
            self._eqs[name] = self._eqs[name].applyfunc(substitute_w)

            # States, conservation law totals, Heaviside functions, and
            #  splines in sigmay are currently only supported if they can be
            #  expressed in terms of the respective observable. sigmaz is
            #  evaluated without the event observables, so they are not
            #  supported there.
            syms_unavailable_ordered = [
                *self.sym("x"),
                *self.sym("tcl"),
                *self.sym("h"),
                *self.sym("spl"),
            ]
            syms_unavailable = set(syms_unavailable_ordered)
            syms_yz = self.sym(name.removeprefix("sigma"))
            if name == "sigmay":
                for i, (sym_y, eq_sigma_y) in enumerate(
                    zip(syms_yz, self._eqs[name], strict=True)
                ):
                    if not eq_sigma_y.free_symbols & syms_unavailable:
                        continue
                    # Can we replace them by an equivalent observable?
                    #  (currently, only the matching observable is supported)
                    self._eqs[name][i] = _eliminate_from_sigma(
                        eq_sigma_y,
                        sym_y,
                        substitute_w(self.eq("y")[i]),
                        syms_unavailable_ordered,
                    )

            # Report all symbols that are not available in sigma{y,z}: those
            #  that could not be replaced, and anything else the substituted
            #  expressions may have introduced
            if name == "sigmaz":
                syms_unavailable |= {*syms_yz, *self.sym("y")}
            else:
                syms_unavailable |= set(self.sym("z"))
            unavailable_in_sigma = {
                sym_yz: syms
                for sym_yz, eq_sigma_yz in zip(
                    syms_yz, self._eqs[name], strict=True
                )
                if (syms := eq_sigma_yz.free_symbols & syms_unavailable)
            }
            if unavailable_in_sigma:
                original_ids = self.reserved_symbol_original_ids
                msg = "; ".join(
                    f"the sigma of {original_ids.get(str(yz), yz)} depends on "
                    + ", ".join(
                        sorted(original_ids.get(str(s), str(s)) for s in syms)
                    )
                    for yz, syms in unavailable_in_sigma.items()
                )
                if name == "sigmay":
                    supported = (
                        "Sigmas may only depend on parameters, time, and the "
                        "respective observable. States, conservation law "
                        "totals, events (piecewise or Heaviside functions), "
                        "and splines are only supported if they can be "
                        "expressed in terms of the respective observable."
                    )
                else:
                    supported = (
                        "Sigmas of event observables may only depend on "
                        "parameters and time. States, conservation law "
                        "totals, events, and splines are not supported."
                    )
                raise NotImplementedError(f"{supported} However, {msg}.")

        if name == "root":
            # Events are processed after the model has been set up.
            # Equations are there, but symbols for roots must be added
            self.sym("h")

        self._eqs[name] = self._simplified(name, self._eqs[name])

    def _simplified(
        self, name: str, expr: sp.Matrix | list[sp.Matrix]
    ) -> sp.Matrix | list[sp.Matrix]:
        """
        Applies :attr:`_simplify` (if set).

        :param name:
            name of the symbolic variable, for logging
        :param expr:
            matrix, or list of per-event matrices
        :return:
            the simplified expression
        """
        if not self._simplify:
            return expr
        dec = log_execution_time(f"simplifying {name}", logger)
        if isinstance(expr, list):
            return [
                dec(_parallel_applyfunc)(sub_eq, self._simplify)
                for sub_eq in expr
            ]
        return dec(_parallel_applyfunc)(expr, self._simplify)

    def sym_names(self) -> list[str]:
        """
        Returns a list of names of generated symbolic variables

        :return:
            list of names
        """
        return list(self._syms.keys())

    def _chain_variables(self, eq: str, var: str) -> list[str]:
        """
        Returns the chain variables of the derivative ``d{eq}d{var}``.

        If the C++ function computing ``eq`` takes a chain variable as
        argument (see :data:`amici.exporters.sundials.cxx_functions.functions`),
        the formula of ``eq`` refers to it symbolically, and the derivative
        w.r.t. ``var`` must add the dependency via that variable through the
        chain rule.

        These are the non-empty variables from :data:`CHAIN_VARIABLES` in the
        signature of ``eq``, unless excluded by :data:`IGNORE_CHAIN_RULE`.
        Derivatives w.r.t. a chain variable have no chain variables, as they
        are the left factors of the chain rule.

        :param eq:
            name of the symbolic variable that defines the formula

        :param var:
            name of the symbolic variable w.r.t. which the derivative is
            computed

        :return:
            names of the chain variables
        """
        if var in CHAIN_VARIABLES:
            return []
        return [
            cv
            for cv in CHAIN_VARIABLES
            if var_in_function_signature(eq, cv, self.is_ode())
            and min(self.sym(cv).shape)
            and IGNORE_CHAIN_RULE.get((eq, var)) != cv
            # static expressions only depend on parameters
            and (cv != "ws" or var == "p")
        ]

    def _close_w(self, d_dw: sp.Matrix) -> sp.Matrix:
        """
        Adds the dependencies of `w` on itself to a derivative w.r.t. `w`.

        Returns ``d_dw * sum_{k>=0} dwdw^k`` (``dwdw`` is nilpotent).

        :param d_dw:
            partial derivative w.r.t. `w`

        :return:
            derivative w.r.t. `w`, including the dependencies via `w`
        """
        if smart_is_zero_matrix(d_dw):
            return d_dw
        dwdw = self.eq("dwdw")
        # h(k) = d_dw * dwdw^k
        h = smart_multiply(d_dw, dwdw)
        while not smart_is_zero_matrix(h):
            d_dw += h
            h = smart_multiply(h, dwdw)
        return d_dw

    @staticmethod
    def _chain_rule(
        base: sp.Matrix, terms: list[tuple[sp.Matrix, sp.Matrix]]
    ) -> sp.Matrix:
        """
        Applies the chain rule.

        Returns ``base + sum(dydx * dxdz for dydx, dxdz in terms)``.

        :param base:
            partial derivative

        :param terms:
            pairs of derivatives w.r.t. a chain variable and derivatives of
            that chain variable

        :return:
            total derivative
        """
        result = base
        for dydx, dxdz in terms:
            # Save time for large models if one multiplicand is zero,
            #  which is not checked for by sympy
            if smart_is_zero_matrix(dydx) or smart_is_zero_matrix(dxdz):
                continue
            result += smart_multiply(dydx, dxdz)
        return result

    def _derivative(self, eq: str, var: str, name: str | None = None) -> None:
        """
        Computes the derivative ``d{eq}d{var}``.

        The derivative is the total derivative w.r.t. ``var`` via the chain
        variables (:meth:`_chain_variables`)::

            d{eq}d{var} = ∂eq/∂var + sum_cv d{eq}d{cv} * d{cv}d{var}

        The left factors ``d{eq}d{cv}`` are derivatives w.r.t. a chain
        variable, which are partial, except for the dependencies of `w` on
        itself. The right factors ``d{cv}d{var}`` are total derivatives,
        except for the dependencies of `w` on itself in ``dwdx`` and
        ``dwdp``.

        The dependencies of `w` on itself (``dwdw``) must be included in
        exactly one factor of each product with a derivative w.r.t. `w`:
        in the left factor for the products formed in Python (derivatives
        of :data:`W_CLOSED` w.r.t. `w`, see :meth:`_close_w`), and in the
        right factor for the products formed in the C++ code (``dwdx`` and
        ``dwdp``, see ``Model::fdwdx`` and ``Model::fdwdp``). Therefore,
        ``dwdx`` and ``dwdp`` here do not include them.

        This results in the following kinds of derivatives:

        * partial: derivatives without chain variables, e.g.,
          w.r.t. `tcl` (``dwdtcl``, ``drootdtcl``),
          w.r.t. `w` of equations not in :data:`W_CLOSED` (``dxdotdw``),
          derivatives excluded by :data:`IGNORE_CHAIN_RULE`
          (``dxdotdx_explicit``, and ``dxdotdp_explicit`` except for the
          chain rule via `ws`),
          and derivatives of equations without chain variables in their
          signature (e.g., ``dJydy``)
        * partial, but including the dependencies of `w` on itself:
          derivatives of :data:`W_CLOSED` w.r.t. `w` (``dydw``,
          ``drootdw``)
        * total via `tcl` and `ws`, but not including the dependencies of `w`
          on itself: ``dwdp`` (``dwdx`` is computed in
          :meth:`_compute_equation`; `tcl` does not depend on `x`)
        * total: ``dydx``, ``dydp`` (via `w`, which includes `tcl` and `ws`
          via ``dwdp``, and via `ws`), ``drootdx``, ``drootdp`` (via `w`,
          `tcl`, and `ws`)

        :param eq:
            name of the symbolic variable that defines the formula

        :param var:
            name of the symbolic variable w.r.t. which the derivative is
            computed

        :param name:
            name of resulting symbolic variable, default is ``d{eq}d{var}``
        """
        name = name or f"d{eq}d{var}"
        chain_vars = self._chain_variables(eq, var)
        if "w" in chain_vars and eq not in W_CLOSED:
            raise NotImplementedError(
                f"Chain rule via `w` for `{name}` requires `{eq}` in "
                "`W_CLOSED`."
            )
        partial = self._partial_derivative(eq, var)
        if var == "w" and eq in W_CLOSED:
            partial = self._close_w(partial)

        if not chain_vars:
            self._eqs[name] = partial
            return

        # Simplify and substitute splines like for the factors below, which
        #  are obtained through `eq`. (The result is simplified again in
        #  `_compute_equation`.)
        partial = self._substitute_splines_for_eq(
            name, self._simplified(name, partial)
        )
        terms = []
        for cv in chain_vars:
            terms.append(
                (
                    self.sym_or_eq(name, f"d{eq}d{cv}"),
                    self.sym_or_eq(name, f"d{cv}d{var}"),
                )
            )
        self._eqs[name] = self._chain_rule(partial, terms)

    def _partial_derivative(self, eq: str, var: str) -> sp.Matrix:
        """
        Computes the partial derivative of ``eq`` w.r.t. ``var``.

        Chain variables are held fixed.

        :param eq:
            name of the symbolic variable that defines the formula

        :param var:
            name of the symbolic variable w.r.t. which the derivative is
            computed

        :return:
            partial derivative
        """
        if eq == "w":
            # differentiating `w` requires the un-substituted spline
            # `Function`-call form for sympy to apply the correct chain
            # rule (see `_eq_raw`)
            sym_eq = self._eq_raw(eq)
        else:
            sym_eq = self.eq(eq)

        return smart_jacobian(sym_eq, self.sym(var))

    def _event_derivative(self, eq: str, var: str) -> list[sp.Matrix]:
        """
        Computes the derivatives of a per-event equation.

        These are partial derivatives, except for the dependence via the
        conservation-law totals `tcl` and the static expressions `ws` for
        derivatives w.r.t. `p`.

        :param eq:
            name of the per-event symbolic variable that defines the formula

        :param var:
            name of the symbolic variable w.r.t. which the derivative is
            computed, or ``"t"`` for time

        :return:
            derivatives, one per event
        """
        chain_vars = self._chain_variables(eq, var)
        if unsupported := [cv for cv in chain_vars if cv not in ("tcl", "ws")]:
            raise NotImplementedError(
                f"Chain rule via {unsupported} for per-event equation `{eq}`."
            )
        # `tcl` and `ws` don't depend on `x` or `t`
        if var != "p":
            chain_vars = []
        sym_var = (
            sp.Matrix([amici_time_symbol]) if var == "t" else self.sym(var)
        )
        return [
            self._chain_rule(
                smart_jacobian(expr, sym_var),
                [
                    (smart_jacobian(expr, self.sym(cv)), self.sym(f"d{cv}dp"))
                    for cv in chain_vars
                ],
            )
            for expr in self.eq(eq)
        ]

    @staticmethod
    def _compute_w_recursion_depth(dwdw: sp.Matrix) -> int:
        """
        Returns the recursion depth of `w`.

        This is the smallest ``k`` with ``dwdw^(k+1) == 0``, computed on the
        sparsity pattern of ``dwdw``.

        :param dwdw:
            derivative of `w` w.r.t. `w`

        :return:
            the recursion depth of `w`
        """
        nonzeros = np.asarray(
            dwdw.applyfunc(lambda x: int(not x.is_zero))
        ).astype(np.int64)
        depth = 0
        power = nonzeros.copy()
        if max(power.shape):
            while power.max():
                power = power.dot(nonzeros)
                depth += 1
                if depth > dwdw.shape[0]:
                    raise RuntimeError(
                        "dwdw is not nilpotent. Something, somewhere went "
                        "terribly wrong. Please file a bug report at "
                        "https://github.com/AMICI-dev/AMICI/issues and "
                        "attach this model."
                    )
        return depth

    def sym_or_eq(self, name: str, varname: str) -> sp.Matrix:
        """
        Returns symbols or equations depending on whether a given
        variable appears in the function signature or not.

        :param name:
            name of function for which the signature should be checked

        :param varname:
            name of the variable which should be contained in the
            function signature

        :return:
            the variable symbols if the variable is part of the signature and
            the variable equations otherwise.
        """
        if var_in_function_signature(name, varname, self.is_ode()):
            if varname in [
                "dwdx",
                "dwdp",
            ]:
                # dwdx and dwdp will be dynamically computed, and their
                #  ordering within a column may differ from the initialization
                #  of symbols here, so those are not safe to use.
                raise AssertionError()
            return self.sym(varname)
        else:
            return self.eq(varname)

    def _multiplication(
        self,
        name: str,
        x: str,
        y: str,
        transpose_x: bool | None = False,
        sign: int | None = 1,
    ):
        """
        Creates a new symbolic variable according to a multiplication

        :param name:
            name of resulting symbolic variable, default is ``d{eq}d{var}``

        :param x:
            name of the symbolic variable that defines the first factor

        :param y:
            name of the symbolic variable that defines the second factor

        :param transpose_x:
            indicates whether the first factor should be
            transposed before multiplication

        :param sign:
            defines the sign of the product, should be +1 or -1
        """
        if sign not in [-1, 1]:
            raise TypeError(f"sign must be +1 or -1, was {sign}")

        variables = {
            varname: self.sym(varname)
            if var_in_function_signature(name, varname, self.is_ode())
            else self.eq(varname)
            for varname in [x, y]
        }

        xx = variables[x].transpose() if transpose_x else variables[x]
        yy = variables[y]

        self._eqs[name] = sign * smart_multiply(xx, yy)

    def _equation_from_components(
        self, name: str, components: list[ModelQuantity]
    ) -> None:
        """
        Generates the formulas of a symbolic variable from the attributes

        :param name:
            name of resulting symbolic variable

        :param component:
            name of the attribute
        """
        self._eqs[name] = sp.Matrix([comp.get_val() for comp in components])

    def get_conservation_laws(self) -> list[tuple[sp.Symbol, sp.Expr]]:
        """Returns a list of states with conservation law set

        :return:
            list of state identifiers
        """
        return [
            (state.get_sym(), state.get_x_rdata())
            for state in self.states()
            if state.has_conservation_law()
        ]

    def _generate_value(self, name: str) -> None:
        """
        Generates the numeric values of a symbolic variable from value
        prototypes

        :param name:
            name of resulting symbolic variable
        """
        if name in self._value_prototype:
            components = self._value_prototype[name]()
        else:
            raise ValueError(f"No values for {name}")

        self._vals[name] = [comp.get_val() for comp in components]

    def _generate_name(self, name: str) -> None:
        """
        Generates the names of a symbolic variable from variable prototypes or
        equation prototypes

        :param name:
            name of resulting symbolic variable
        """
        if name in self._variable_prototype:
            components = self._variable_prototype[name]()
        elif name in self._equation_prototype:
            components = self._equation_prototype[name]()
        else:
            raise ValueError(f"No names for {name}")

        self._names[name] = [comp.get_name() for comp in components]

    def state_has_fixed_parameter_initial_condition(self, ix: int) -> bool:
        """
        Checks whether the state at specified index has a fixed parameter
        initial condition

        :param ix:
            state index

        :return:
            boolean indicating if any of the initial condition free
            variables is contained in the model constants
        """
        ic = self.states()[ix].get_val()
        if not isinstance(ic, sp.Basic):
            return False
        return any(
            fp in (c.get_sym() for c in self._fixed_parameters)
            for fp in ic.free_symbols
        )

    def state_has_conservation_law(self, ix: int) -> bool:
        """
        Checks whether the state at specified index has a conservation
        law set

        :param ix:
            state index

        :return:
            boolean indicating if conservation_law is not None
        """
        return self.states()[ix].has_conservation_law()

    def get_solver_indices(self) -> dict[int, int]:
        """
        Returns a mapping that maps rdata species indices to solver indices

        :return:
            dictionary mapping rdata species indices to solver indices
        """
        solver_index = {}
        ix_solver = 0
        for ix in range(len(self.states())):
            if self.state_has_conservation_law(ix):
                continue
            solver_index[ix] = ix_solver
            ix_solver += 1
        return solver_index

    def state_is_constant(self, ix: int) -> bool:
        """
        Checks whether the temporal derivative of the state is zero

        :param ix:
            state index

        :return:
            boolean indicating if constant over time
        """
        state = self.states()[ix]
        if isinstance(state, AlgebraicState):
            return False

        return state.get_dt().is_zero

    def state_is_eliminable_constant(self, ix: int) -> bool:
        """
        Checks whether the state can be replaced by a conservation law.

        This is the case for states that are constant over time and that
        aren't changed by event assignments.

        :param ix:
            state index

        :return:
            boolean indicating whether the state can be eliminated
        """
        if not self.state_is_constant(ix):
            return False

        state_sym = self.states()[ix].get_sym()
        return not any(
            state_sym in event.assignment_targets for event in self._events
        )

    def conservation_law_has_multispecies(self, tcl: ConservationLaw) -> bool:
        """
        Checks whether a conservation law has multiple species or it just
        defines one constant species

        :param tcl:
            conservation law

        :return:
            boolean indicating if conservation_law is not None
        """
        state_set = set(self.sym("x_rdata"))
        n_species = len(state_set.intersection(tcl.get_val().free_symbols))
        return n_species > 1

    def _dtcldp_symbols(self) -> sp.Matrix:
        """
        Builds the symbol matrix for ``dtcldp``, the sensitivity of each
        conservation law's total abundance w.r.t. the free parameters.

        Multi-species conservation laws keep every entry as a live symbol:
        if only some of their states get reinitialized after
        preequilibration while others keep their (formula-less,
        dynamics-derived) preequilibration values, the recomputed total can
        depend on parameters invisible to the model's own ``x0``/``sx0``
        formulas. Single-species conservation laws only ever arise from
        states with ``dx/dt == 0`` identically, so they're never touched by
        dynamics in the first place: their sensitivity is fully determined
        by the free parameters in their own initial-value formula, and all
        other entries can stay a literal zero. This keeps ``dtcldp`` (and
        downstream quantities like ``dwdp``) sparse for models with many
        trivial single-species conservation laws.

        :return:
            symbol matrix, one row per conservation law
        """
        state_by_sym = {
            state.get_sym(): state for state in self._differential_states
        }

        def row(tcl: ConservationLaw) -> list[sp.Expr]:
            if self.conservation_law_has_multispecies(tcl):
                return [
                    symbol_with_assumptions(f"s{tcl.get_id()}__{par.get_id()}")
                    for par in self._free_parameters
                ]

            (state_sym,) = tcl.get_val().free_symbols
            init_free_syms = free_symbols_recursive(
                [state_by_sym[state_sym].get_val()], self._ws_definitions()
            )
            return [
                symbol_with_assumptions(f"s{tcl.get_id()}__{par.get_id()}")
                if par.get_sym() in init_free_syms
                else 0
                for par in self._free_parameters
            ]

        return sp.Matrix([row(tcl) for tcl in self._conservation_laws])

    def _dwsdp_symbols(self) -> sp.Matrix:
        """
        Builds the symbol matrix for ``dwsdp``, the total derivative of each
        static expression w.r.t. the free parameters.

        Entries for parameters a static expression does not depend on, also
        indirectly, are a literal zero.

        :return:
            symbol matrix, one row per static expression
        """
        ws_definitions = self._ws_definitions()
        free_syms = [
            free_symbols_recursive([e.get_val()], ws_definitions)
            for e in self._static_expressions
        ]
        # the names must be unique in the generated code
        taken = self._component_names() | {
            str(s) for s in self.sym("dtcldp") if not s.is_zero
        }
        return sp.Matrix(
            len(self._static_expressions),
            self.num_par(),
            lambda iws, ip: (
                symbol_with_assumptions(
                    make_name_unique(
                        f"s{self._static_expressions[iws].get_id()}__"
                        f"{self._free_parameters[ip].get_id()}",
                        taken,
                    )
                )
                if self._free_parameters[ip].get_sym() in free_syms[iws]
                else 0
            ),
        )

    def _expr_is_time_dependent(self, expr: sp.Expr) -> bool:
        """Determine whether an expression is time-dependent.

        This function is solely for checking whether `expr` has a discontinuity
        we need to track. Better report a false positive than miss a
        time-dependence.

        :param expr:
            The expression.

        :returns:
            Whether the expression is time-dependent.
        """
        if not (free_syms := expr.free_symbols):
            return False

        free_syms -= set(self.sym("p"))

        if not free_syms:
            return False

        free_syms -= set(self.sym("k"))
        free_syms -= set(self.sym("ws"))

        # TODO(performance): handle constant state variables,
        #  combine with other checks for time-dependence
        #   after https://github.com/AMICI-dev/AMICI/pull/3031
        return bool(free_syms)

    def _get_unique_root(
        self,
        root_found: sp.Expr,
        roots: list[Event],
    ) -> sp.Symbol | None:
        """
        Collects roots of Heaviside functions and events and stores them in
        the roots list. It checks for redundancy to not store symbolically
        equivalent root functions more than once.

        :param root_found:
            equation of the root function
        :param roots:
            list of already known root functions with identifier

        :returns:
            unique identifier for root, or ``None`` if the root is not
            time-dependent
        """
        for root in roots:
            if (difference := (root_found - root.get_val())).is_zero or (
                self._simplify and self._simplify(difference).is_zero
            ):
                return root.get_sym()

        # create an event for a new root function
        root_symstr = f"Heaviside_{len(roots)}"
        roots.append(
            Event(
                symbol=sp.Symbol(root_symstr),
                name=root_symstr,
                value=root_found,
                assignments=None,
                use_values_from_trigger_time=True,
            )
        )

        if not self._expr_is_time_dependent(root_found):
            # Not time-dependent. Return None, but we still need to create
            # the event above
            return None

        return roots[-1].get_sym()

    def _collect_heaviside_roots(
        self,
        args: Sequence[sp.Basic],
    ) -> list[tuple[sp.Expr, sp.Expr]]:
        """
        Recursively check an expression for the occurrence of Heaviside
        functions and return all roots found.

        :param args:
            args attribute of the expanded expression

        :returns:
            List of (root function, Heaviside x0)-tuples that were extracted
            from Heaviside function arguments.
        """
        root_funs = []
        for arg in args:
            if arg.func == sp.Heaviside:
                root_funs.append(arg.args)
            elif arg.has(sp.Heaviside):
                root_funs.extend(self._collect_heaviside_roots(arg.args))

        return root_funs

    def _process_heavisides(
        self,
        dxdt: sp.Expr,
        roots: list[Event],
    ) -> sp.Expr:
        """
        Parses the RHS of a state variable, checks for Heaviside functions,
        collects unique roots functions that can be tracked by SUNDIALS and
        replaces Heaviside Functions by amici helper variables that will be
        updated based on SUNDIALS root tracking.

        :param dxdt:
            right-hand side of state variable
        :param roots:
            list of known root functions with identifier
        :returns:
            dxdt with Heaviside functions replaced by amici helper variables
        """
        # track all the old Heaviside expressions in tmp_roots_old
        # replace them later by the new expressions
        heavisides = []
        # run through the expression tree and get the roots
        tmp_roots_old = self._collect_heaviside_roots((dxdt,))
        for tmp_root_old, tmp_x0_old in unique_preserve_order(tmp_roots_old):
            # we want unique identifiers for the roots
            tmp_root_new = self._get_unique_root(tmp_root_old, roots)
            # `tmp_new` is None if the root is not time-dependent.
            if tmp_root_new is None:
                continue
            # For Heavisides, we need to add the negative function as well
            self._get_unique_root(sp.sympify(-tmp_root_old), roots)
            heavisides.append(
                (sp.Heaviside(tmp_root_old, tmp_x0_old), tmp_root_new)
            )

        if heavisides:
            # only apply subs if necessary
            for heaviside_sympy, heaviside_amici in heavisides:
                dxdt = dxdt.subs(heaviside_sympy, heaviside_amici)

        return dxdt

    @property
    def _components(self) -> list[ModelQuantity]:
        """
        Returns the components of the model

        :return:
            components of the model
        """
        return (
            self._algebraic_states
            + self._algebraic_equations
            + self._conservation_laws
            + self._fixed_parameters
            + self._differential_states
            + self._event_observables
            + self._events
            + self._expressions
            + self._static_expressions
            + self._log_likelihood_ys
            + self._log_likelihood_zs
            + self._log_likelihood_rzs
            + self._observables
            + self._free_parameters
            + self._sigma_ys
            + self._sigma_zs
            + self._splines
        )

    def _process_hybridization(self, hybridization: dict) -> None:
        """
        Parses the hybridization information and updates the model accordingly

        :param hybridization:
            dict representation of the hybridization information in the PEtab YAML file, see
            https://petab-sciml.readthedocs.io/latest/format.html#problem-yaml-file
        """
        self._check_not_finalized()
        from petab.v2.math import sympify_petab

        def parse_petab_math(formula, sym_locals: dict[str, sp.Symbol]):
            # match symbols to model symbols by name, not by assumptions
            expr = sympify_petab(formula)
            return expr.subs(
                {
                    s: sym_locals[s.name]
                    for s in expr.free_symbols
                    if s.name in sym_locals
                }
            )

        added_expressions = False
        orig_obs = tuple([s.get_sym() for s in self._observables])
        for net_id, net in hybridization.items():
            if net["pre_initialization"]:
                # do not integrate into ODEs, handle in amici.sim.jax.petab
                continue
            comp_by_sym = {comp.get_id(): comp for comp in self._components}
            sym_locals = {s: comp.get_sym() for s, comp in comp_by_sym.items()}

            inputs = []
            unresolved_vars = []
            for input_var in net["input_vars"]:
                if input_var in comp_by_sym:
                    inputs.append(comp_by_sym[input_var])
                else:
                    try:
                        expr = parse_petab_math(input_var, sym_locals)
                    except ValueError:
                        unresolved_vars.append(input_var)
                        continue

                    if {str(s) for s in expr.free_symbols} - set(comp_by_sym):
                        unresolved_vars.append(input_var)
                        continue

                    expr_sym = symbol_with_assumptions(
                        f"_nn_{net_id}_input_{len(inputs)}"
                    )
                    new_expr_comp = Expression(
                        symbol=expr_sym,
                        name=f"{net_id}_input_{len(inputs)}",
                        value=expr,
                    )
                    self.add_component(new_expr_comp)
                    added_expressions = True
                    inputs.append(new_expr_comp)

            if len(inputs) != len(net["input_vars"]):
                missing_vars = set(unresolved_vars)
                if missing_vars == {"array"}:
                    array_inputs = net.get("array_inputs", {})
                    petab_ids = list(array_inputs.keys())
                    for i, input_var in enumerate(net["input_vars"]):
                        if input_var == "array":
                            if not petab_ids:
                                raise ValueError(
                                    f"Array input specified for {net_id} but no "
                                    f"array_inputs info provided in hybridization."
                                )
                            petab_id = petab_ids.pop(0)
                            array_sym = symbol_with_assumptions(
                                f"_nn_array_{petab_id}"
                            )
                            array_comp = Expression(
                                symbol=array_sym,
                                name=f"{net_id}_array_{petab_id}",
                                value=sp.Integer(0),
                            )
                            inputs.insert(i, array_comp)
                else:
                    raise ValueError(
                        f"Could not find all input variables for neural network {net_id}. "
                        f"Missing variables: {sorted(missing_vars)}"
                    )
            for inp in inputs:
                if isinstance(
                    inp,
                    Sigma
                    | LogLikelihood
                    | Event
                    | ConservationLaw
                    | Observable,
                ):
                    raise NotImplementedError(
                        f"{inp.get_name()} ({type(inp)}) is not supported as neural network input."
                    )

            outputs = {
                out_var: {"comp": comp, "ind": net["output_vars"][out_var]}
                for comp in self._components
                if (out_var := str(comp.get_sym())) in net["output_vars"]
                # TODO: SYNTAX NEEDS to CHANGE
                or (out_var := str(comp.get_sym()) + "_dot")
                in net["output_vars"]
            }
            if len(outputs.keys()) != len(net["output_vars"]):
                found_vars = set(outputs.keys())
                missing_vars = set(net["output_vars"]) - found_vars
                raise ValueError(
                    f"Could not find all output variables for neural network {net_id}. "
                    f"Missing variables: {sorted(missing_vars)}"
                )
            for out_var, parts in outputs.items():
                comp = parts["comp"]
                # remove output from model components
                if isinstance(comp, FreeParameter):
                    self._free_parameters.remove(comp)
                elif isinstance(comp, FixedParameter):
                    self._fixed_parameters.remove(comp)
                elif isinstance(comp, Expression):
                    self._expressions.remove(comp)
                elif isinstance(comp, DifferentialState):
                    pass
                else:
                    raise NotImplementedError(
                        f"{comp.get_name()} ({type(comp)}) is not supported as neural network output."
                    )

                # generate dummy Function
                out_val = sp.Function(net_id)(
                    *[input.get_sym() for input in inputs], parts["ind"]
                )

                # add to the model
                if isinstance(comp, DifferentialState):
                    ix = self._differential_states.index(comp)
                    # TODO: SYNTAX NEEDS to CHANGE
                    if out_var.endswith("_dot"):
                        self._differential_states[ix].set_dt(out_val)
                    else:
                        self._differential_states[ix].set_val(out_val)
                else:
                    self.add_component(
                        Expression(
                            symbol=comp.get_sym(),
                            name=net_id,
                            value=out_val,
                        )
                    )
                    added_expressions = True

            observables = {
                ob_var: {"comp": comp, **net["observable_vars"][ob_var]}
                for comp in self._components
                if (ob_var := str(comp.get_sym())) in net["observable_vars"]
                # # TODO: SYNTAX NEEDS to CHANGE
                # or (ob_var := str(comp.get_id()) + "_dot")
                # in net["observable_vars"]
            }
            if len(observables.keys()) != len(net["observable_vars"]):
                found_vars = set(observables.keys())
                missing_vars = set(net["observable_vars"]) - found_vars
                raise ValueError(
                    f"Could not find all observable variables for neural network {net_id}. "
                    f"Missing variables: {sorted(missing_vars)}"
                )

            for ob_var, parts in observables.items():
                comp = parts["comp"]
                if isinstance(comp, Observable):
                    self._observables.remove(comp)
                else:
                    raise ValueError(
                        f"{comp.get_name()} ({type(comp)}) is not an observable."
                    )
                nn_call = sp.Function(net_id)(
                    *[input.get_sym() for input in inputs], parts["index"]
                )
                formula = parts["formula"]
                petab_id = parts["petab_id"]
                if formula == petab_id:
                    out_val = nn_call
                else:
                    out_val = parse_petab_math(
                        formula, sym_locals | {petab_id: nn_call}
                    )
                # add to the model
                self.add_component(
                    Observable(
                        symbol=comp.get_sym(),
                        name=net_id,
                        value=out_val,
                        noise_distribution=comp.noise_distribution,
                    )
                )

        new_order = [orig_obs.index(s.get_sym()) for s in self._observables]
        self._observables = [self._observables[i] for i in new_order]

        if added_expressions:
            self.toposort_expressions()

    def get_explicit_roots(self) -> list[sp.Expr]:
        """
        Returns explicit formulas for all discontinuities (events)
        that can be precomputed

        :return:
            list of symbolic roots
        """
        trigger_syms = self.explicit_trigger_symbols
        return [
            root
            for e in self._events
            if e.has_explicit_trigger_times(trigger_syms)
            for root in e.get_trigger_times()
        ]

    def get_implicit_roots(self) -> list[sp.Expr]:
        """
        Returns implicit equations for all discontinuities (events)
        that have to be located via rootfinding

        :return:
            list of symbolic roots
        """
        trigger_syms = self.explicit_trigger_symbols
        return [
            e.get_val()
            for e in self._events
            if not e.has_explicit_trigger_times(trigger_syms)
        ]

    def has_algebraic_states(self) -> bool:
        """
        Checks whether the model has algebraic states

        :return:
            boolean indicating if algebraic states are present
        """
        return len(self._algebraic_states) > 0

    def has_event_assignments(self) -> bool:
        """
        Checks whether the model has event assignments

        :return:
            boolean indicating if event assignments are present
        """
        return any(event.updates_state for event in self._events)

    def has_priority_events(self) -> bool:
        """
        Checks whether the model has events with priorities defined

        :return:
            boolean indicating if priority events are present
        """
        return any(event.get_priority() is not None for event in self._events)

    def has_implicit_event_assignments(self) -> bool:
        """
        Check for state-updating events with state-dependent triggers.

        Such an event fires at a time that is not a function of time and
        parameters alone, but of the trajectory itself.

        :return:
            boolean indicating if event assignments with implicit triggers are present
        """
        allowed_symbols = self.static_symbols | {amici_time_symbol}
        return any(
            event.updates_state
            and event._has_implicit_triggers(allowed_symbols)
            for event in self._events
        )

    def toposort_expressions(
        self, reorder: bool = True
    ) -> dict[sp.Symbol, sp.Expr]:
        """
        Sort expressions in topological order.

        :param reorder:
            Whether to reorder the internal expression list (``True``) or
            just return the toposorted expressions (``False``).

        :return:
            dict of expression symbols to expressions in topological order
        """
        # NOTE: elsewhere, conservations law expressions are expected to
        #  occur before any other w expressions, so we must maintain their
        #  position.
        # toposort everything but conservation law expressions,
        #  then prepend conservation laws

        w_toposorted = toposort_symbols(
            {
                e.get_sym(): e.get_val()
                for e in self.expressions()[self.num_cons_law() :]
            }
        )

        w_toposorted = {
            e.get_sym(): e.get_val()
            for e in self.expressions()[: self.num_cons_law()]
        } | w_toposorted

        if not reorder:
            return w_toposorted

        self._check_not_finalized()

        # ensure no symbols or equations that depend on `w` have been generated
        #  yet, otherwise the re-ordering might break dependencies
        if (
            generated := set(self._syms)
            | set(self._eqs)
            | set(self._sparsesyms)
            | set(self._sparseeqs)
        ) - {"w", "p", "k", "x", "x_rdata"}:
            raise AssertionError(
                "This function must be called before computing any "
                "derivatives. The following symbols/equations are already "
                f"generated: {generated}"
            )

        old_syms = tuple(e.get_sym() for e in self.expressions())
        topo_expr_syms = tuple(w_toposorted)
        new_order = [old_syms.index(s) for s in topo_expr_syms]
        self._expressions = [self._expressions[i] for i in new_order]
        # regenerated on demand, from the expressions' values at that time
        self._syms.pop("w", None)
        self._eqs.pop("w", None)

        return w_toposorted

    def _process_static_expressions(self) -> None:
        """
        Validate the static expressions and sort them topologically.

        Static expressions may only depend on free and fixed parameters, time
        (evaluated at the initial time point), and other static expressions,
        not on themselves. Their symbols must not be used by other model
        components, and splines must not depend on them. They are evaluated
        sequentially, so dependencies must come first. Heaviside functions
        are converted to piecewise functions, as static expressions are only
        evaluated once.
        """
        if not self._static_expressions:
            return

        ws_ids = [e.get_id() for e in self._static_expressions]
        if duplicates := {i for i in ws_ids if ws_ids.count(i) > 1}:
            raise ValueError(
                f"Duplicate static expression symbols: {sorted(duplicates)}."
            )
        ws_names = set(ws_ids)
        other_names = self._component_names(exclude=StaticExpression)
        if clashes := ws_names & other_names:
            raise ValueError(
                "Static expression symbols are also used by other model "
                f"components: {sorted(clashes)}."
            )
        # spline sensitivities only cover parameters that occur directly in
        #  the spline nodes
        for spline in self._splines:
            if used := {str(s) for s in spline._parameters()} & ws_names:
                raise NotImplementedError(
                    f"Spline `{spline.sbml_id}` depends on static "
                    f"expressions {sorted(used)}, which is not supported."
                )
        allowed_syms = (
            {e.get_sym() for e in self._static_expressions}
            | {c.get_sym() for c in self._free_parameters}
            | {c.get_sym() for c in self._fixed_parameters}
            | {amici_time_symbol}
        )
        for e in self._static_expressions:
            val = e.get_val().rewrite(sp.Heaviside, sp.Piecewise)
            e.set_val(val)
            # `toposort` ignores self-references
            if e.get_sym() in val.free_symbols:
                raise ValueError(
                    f"Static expression `{e.get_id()}` refers to itself."
                )
            if invalid := val.free_symbols - allowed_syms:
                raise ValueError(
                    f"Static expression `{e.get_id()}` may only depend on "
                    "parameters, time, and other static expressions, but "
                    f"depends on {sorted(map(str, invalid))}."
                )

        try:
            ws_toposorted = toposort_symbols(self._ws_definitions())
        except CircularDependencyError as e:
            raise ValueError(
                "Static expressions must not depend on each other "
                f"cyclically: {e}"
            ) from e
        by_sym = {e.get_sym(): e for e in self._static_expressions}
        self._static_expressions = [by_sym[sym] for sym in ws_toposorted]

    def _component_names(self, exclude: type | None = None) -> set[str]:
        """Names of all model components, except those of type ``exclude``."""
        return {
            c.get_id() if isinstance(c, ModelQuantity) else c.sbml_id.name
            for c in self._components
            if exclude is None or not isinstance(c, exclude)
        }

    def _ws_definitions(self) -> dict[sp.Symbol, sp.Expr]:
        """Static expression symbols mapped to their definitions."""
        return {e.get_sym(): e.get_val() for e in self._static_expressions}

    def _jacobian_p_through_ws(self, eqs: sp.Matrix) -> sp.Matrix:
        """
        Jacobian of ``eqs`` with respect to the free parameters, including the
        chain rule through the static expressions.

        The derivatives of the static expressions enter as the ``dwsdp``
        symbols, so the generated function must take ``dwsdp``.

        :param eqs:
            column vector of expressions
        :return:
            total derivative ``d eqs / d p``
        """
        return self._chain_rule(
            smart_jacobian(eqs, self.sym("p")),
            [(smart_jacobian(eqs, self.sym("ws")), self.sym("dwsdp"))],
        )
