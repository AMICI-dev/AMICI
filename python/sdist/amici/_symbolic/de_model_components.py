"""Objects for AMICI's internal differential equation model representation"""

import abc
import numbers
from collections.abc import Callable, Iterable, Iterator
from typing import Any, SupportsFloat

import sympy as sp

from amici._symbolic.sympy_utils import (
    is_exact_condition_root,
    solve_minmax_trigger_for_t,
)
from amici.constants import SymbolId
from amici.importers.utils import (
    RESERVED_SYMBOLS,
    amici_time_symbol,
    canonicalize_noise_distribution,
    cast_to_sym,
    contains_periodic_subexpression,
    generate_measurement_symbol,
    generate_regularization_symbol,
)

__all__ = [
    "ConservationLaw",
    "FixedParameter",
    "Event",
    "Expression",
    "LogLikelihoodY",
    "LogLikelihoodZ",
    "LogLikelihoodRZ",
    "ModelQuantity",
    "NoiseParameter",
    "Observable",
    "ObservableParameter",
    "FreeParameter",
    "SigmaY",
    "SigmaZ",
    "StaticExpression",
    "DifferentialState",
    "EventObservable",
    "AlgebraicState",
    "AlgebraicEquation",
    "State",
]


class ModelQuantity:
    """
    Base class for model components
    """

    def __init__(
        self,
        symbol: sp.Symbol,
        name: str,
        value: SupportsFloat | numbers.Number | sp.Expr,
    ):
        """
        Create a new ModelQuantity instance.

        :param symbol:
            Symbol of the quantity with unique identifier.

        :param name:
            individual name of the quantity (does not need to be unique)

        :param value:
            either formula, numeric value or initial value
        """

        if not isinstance(symbol, sp.Symbol):
            raise TypeError(f"symbol must be sympy.Symbol, was {type(symbol)}")

        if str(symbol) in RESERVED_SYMBOLS or (
            hasattr(symbol, "name") and symbol.name in RESERVED_SYMBOLS
        ):
            raise ValueError(
                f'Cannot add model quantity with reserved name "{name}", '
                "please rename."
            )
        self._symbol: sp.Symbol = symbol

        if not isinstance(name, str):
            raise TypeError(f"name must be str, was {type(name)}")

        self._name: str = name

        self._value: sp.Expr = cast_to_sym(value, "value")

    def __repr__(self) -> str:
        """
        Representation of the ModelQuantity object

        :return:
            string representation of the ModelQuantity
        """
        return str(self._symbol)

    def get_sym(self) -> sp.Symbol:
        """
        ModelQuantity symbol

        :return:
            Symbol of the ModelQuantity
        """
        return self._symbol

    def get_id(self) -> str:
        """
        ModelQuantity identifier

        :return:
            identifier of the ModelQuantity
        """
        return (
            self._symbol.name
            if hasattr(self._symbol, "name")
            else str(self._symbol)
        )

    def get_name(self) -> str:
        """
        ModelQuantity name

        :return:
            name of the ModelQuantity
        """
        return self._name

    def get_val(self) -> sp.Expr:
        """
        ModelQuantity value

        :return:
            value of the ModelQuantity
        """
        return self._value

    def set_val(self, val: sp.Expr):
        """
        Set ModelQuantity value

        :return:
            value of the ModelQuantity
        """
        self._value = cast_to_sym(val, "value")


class ConservationLaw(ModelQuantity):
    """
    A conservation law defines the absolute the total amount of a
    (weighted) sum of states

    """

    def __init__(
        self,
        symbol: sp.Symbol,
        name: str,
        value: sp.Expr,
        coefficients: dict[sp.Symbol, sp.Expr],
        state_id: sp.Symbol,
    ):
        """
        Create a new ConservationLaw instance.

        :param symbol:
            unique symbol of the ConservationLaw

        :param name:
            individual name of the ConservationLaw (does not need to be
            unique)

        :param value: formula (sum of states)

        :param coefficients:
            coefficients of the states in the sum

        :param state_id:
            Symbol of the state that this conservation law replaces
        """
        self._state_expr: sp.Expr = symbol - (value - state_id)
        self._coefficients: dict[sp.Symbol, sp.Expr] = coefficients
        self._ncoeff: sp.Expr = coefficients[state_id]
        super().__init__(symbol, name, value)

    def get_ncoeff(self, state_sym: sp.Symbol) -> sp.Expr | int | float:
        """
        Computes the normalized coefficient a_i/a_j where i is the index of
        the provided state_id and j is the index of the state that is
        replaced by this conservation law. This can be used to compute both
        dtotal_cl/dx_rdata (=ncoeff) and dx_rdata/dx_solver (=-ncoeff).

        :param state_sym:
            Symbol of the state

        :return: normalized coefficient of the state
        """
        return self._coefficients.get(state_sym, 0.0) / self._ncoeff

    def get_x_rdata(self):
        """
        Returns the expression that allows computation of x_rdata for the state
        that this conservation law replaces.

        :return: x_rdata expression
        """
        return self._state_expr


class AlgebraicEquation(ModelQuantity):
    """
    An AlgebraicEquation defines an algebraic equation.
    """

    def __init__(self, symbol: sp.Symbol, value: sp.Expr):
        """
        Create a new AlgebraicEquation instance.

        :param value:
            Formula of the algebraic equation, the solution is given by
            ``formula == 0``
        """
        super().__init__(symbol, symbol.name, value)

    def get_free_symbols(self):
        return self._value.free_symbols

    def __repr__(self):
        return str(self._value)


class State(ModelQuantity):
    """
    Base class for differential and algebraic model states
    """

    _conservation_law: ConservationLaw | None = None

    def get_x_rdata(self):
        """
        Returns the expression that allows computation of x_rdata for this
        state, accounting for conservation laws.

        :return: x_rdata expression
        """
        if self._conservation_law is None:
            return self.get_sym()
        else:
            return self._conservation_law.get_x_rdata()

    def get_dx_rdata_dx_solver(self, state_id):
        """
        Returns the expression that allows computation of
        ``dx_rdata_dx_solver`` for this state, accounting for conservation
        laws.

        :return: dx_rdata_dx_solver expression
        """
        if self._conservation_law is None:
            return sp.Integer(self._symbol == state_id)
        else:
            return -self._conservation_law.get_ncoeff(state_id)

    @abc.abstractmethod
    def has_conservation_law(self):
        """
        Checks whether this state has a conservation law assigned.

        :return: True if assigned, False otherwise
        """
        ...


class AlgebraicState(State):
    """
    An AlgebraicState defines an entity that is algebraically determined
    """

    def __init__(self, symbol: sp.Symbol, name: str, init: sp.Expr):
        """
        Create a new AlgebraicState instance.

        :param symbol:
            unique symbol of the AlgebraicState

        :param name:
            individual name of the AlgebraicState (does not need to be unique)

        :param init:
            initial value of the AlgebraicState
        """
        super().__init__(symbol, name, init)

    def has_conservation_law(self) -> bool:
        """
        Checks whether this state has a conservation law assigned.

        :return: True if assigned, False otherwise
        """
        return False

    def get_free_symbols(self):
        return self._value.free_symbols

    def get_x_rdata(self):
        return self._symbol


class DifferentialState(State):
    """
    A State variable defines an entity that evolves with time according to
    the provided time derivative, abbreviated by ``x``.

    :ivar _conservation_law:
        algebraic formula that allows computation of this
        state according to a conservation law

    :ivar _dt:
        algebraic formula that defines the temporal derivative of this state

    """

    def __init__(
        self, symbol: sp.Symbol, name: str, init: sp.Expr, dt: sp.Expr
    ):
        """
        Create a new State instance. Extends :meth:`ModelQuantity.__init__`
        by ``dt``

        :param symbol:
            unique symbol of the state

        :param name:
            individual name of the state (does not need to be unique)

        :param init:
            initial value

        :param dt:
            time derivative
        """
        super().__init__(symbol, name, init)
        self._dt = cast_to_sym(dt, "dt")
        self._conservation_law: ConservationLaw | None = None

    def set_conservation_law(self, law: ConservationLaw) -> None:
        """
        Sets the conservation law of a state.

        If a conservation law is set, the respective state will be replaced by
        an algebraic formula according to the respective conservation law.

        :param law:
            linear sum of states that if added to this state remain
            constant over time
        """
        if not isinstance(law, ConservationLaw):
            raise TypeError(
                f"conservation law must have type ConservationLaw"
                f", was {type(law)}"
            )

        self._conservation_law = law

    def set_dt(self, dt: sp.Expr) -> None:
        """
        Sets the time derivative

        :param dt:
            time derivative
        """
        self._dt = cast_to_sym(dt, "dt")

    def get_dt(self) -> sp.Expr:
        """
        Gets the time derivative

        :return:
            time derivative
        """
        return self._dt

    def get_free_symbols(self) -> set[sp.Basic]:
        """
        Gets the set of free symbols in time derivative and initial conditions

        :return:
            free symbols
        """
        return self._dt.free_symbols.union(self._value.free_symbols)

    def has_conservation_law(self):
        """
        Checks whether this state has a conservation law assigned.

        :return: True if assigned, False otherwise
        """
        return self._conservation_law is not None


class Observable(ModelQuantity):
    """
    An Observable links model simulations to experimental measurements,
    abbreviated by ``y``.

    :ivar _measurement_symbol:
        sympy symbol used in the objective function to represent
        measurements to this observable

    :ivar noise_distribution:
        canonical noise distribution identifier, see
        :func:`amici.importers.utils.canonicalize_noise_distribution`
    """

    _measurement_symbol: sp.Symbol | None = None

    def __init__(
        self,
        symbol: sp.Symbol,
        name: str,
        value: sp.Expr,
        measurement_symbol: sp.Symbol | None = None,
        regularization_symbol: sp.Symbol | None = None,
        noise_distribution: str = "normal",
    ):
        """
        Create a new Observable instance.

        :param symbol:
            unique symbol of the Observable

        :param name:
            individual name of the Observable (does not need to be unique)

        :param value:
            formula

        :param measurement_symbol:
            symbol to use for measurements of this observable; generated
            on first use if not given (see `get_measurement_symbol`) --
            callers that already minted a (possibly disambiguated, see
            :func:`amici.importers.utils.make_name_unique`) symbol for
            this elsewhere must pass it here, since a later, independent
            call to `get_measurement_symbol`/`generate_measurement_symbol`
            is not guaranteed to reproduce the exact same symbol.

        :param regularization_symbol:
            as `measurement_symbol`, but for `get_regularization_symbol`.

        :param noise_distribution:
            noise distribution identifier, see
            :func:`amici.importers.utils.noise_distribution_to_cost_function`.
            Only used for model metadata and for residuals; the
            log-likelihood itself is defined separately.
        """
        super().__init__(symbol, name, value)
        self._measurement_symbol = measurement_symbol
        self._regularization_symbol = regularization_symbol
        self.noise_distribution = canonicalize_noise_distribution(
            noise_distribution
        )

    def get_measurement_symbol(self) -> sp.Symbol:
        if self._measurement_symbol is None:
            self._measurement_symbol = generate_measurement_symbol(
                self.get_sym()
            )

        return self._measurement_symbol

    def get_regularization_symbol(self) -> sp.Symbol:
        if self._regularization_symbol is None:
            self._regularization_symbol = generate_regularization_symbol(
                self.get_sym()
            )

        return self._regularization_symbol


class EventObservable(Observable):
    """
    An Event Observable links model simulations to event related experimental
    measurements, abbreviated by ``z``.

    :ivar _event:
        symbolic event identifier
    """

    def __init__(
        self,
        symbol: sp.Symbol,
        name: str,
        value: sp.Expr,
        event: sp.Symbol,
        measurement_symbol: sp.Symbol | None = None,
        regularization_symbol: sp.Symbol | None = None,
        noise_distribution: str = "normal",
    ):
        """
        Create a new EventObservable instance.

        :param symbol:
            See :py:meth:`Observable.__init__`.

        :param name:
            See :py:meth:`Observable.__init__`.

        :param value:
            See :py:meth:`Observable.__init__`.

        :param measurement_symbol:
            See :py:meth:`Observable.__init__`.

        :param regularization_symbol:
            See :py:meth:`Observable.__init__`.

        :param noise_distribution:
            See :py:meth:`Observable.__init__`.

        :param event:
            Symbolic identifier of the corresponding event.
        """
        super().__init__(
            symbol,
            name,
            value,
            measurement_symbol,
            regularization_symbol,
            noise_distribution,
        )
        self._event: sp.Symbol = event

    def get_event(self) -> sp.Symbol:
        """
        Get the symbolic identifier of the corresponding event.

        :return: symbolic identifier
        """
        return self._event


class Sigma(ModelQuantity):
    """
    A Standard Deviation Sigma rescales the distance between simulations
    and measurements when computing residuals or objective functions,
    abbreviated by ``sigma{y,z}``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: sp.Expr):
        """
        Create a new Standard Deviation instance.

        :param symbol:
            unique symbol of the Standard Deviation

        :param name:
            individual name of the Standard Deviation (does not need to
            be unique)

        :param value:
            formula
        """
        if self.__class__.__name__ == "Sigma":
            raise RuntimeError(
                "This class is meant to be sub-classed, not used directly."
            )
        super().__init__(symbol, name, value)


class SigmaY(Sigma):
    """
    Standard deviation for observables
    """


class SigmaZ(Sigma):
    """
    Standard deviation for event observables
    """


class Expression(ModelQuantity):
    """
    A derived model variable that summarizes recurring elements in symbolic formulas. Specifying this may yield more
    compact expression which may lead to substantially shorter model compilation times, but may also reduce model
    simulation time. Abbreviated by ``w``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: sp.Expr):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the Expression

        :param name:
            individual name of the Expression (does not need to be unique)

        :param value:
            formula
        """
        super().__init__(symbol, name, value)


class StaticExpression(ModelQuantity):
    """
    A derived model quantity that is evaluated once at the initial time point.

    Static expressions may depend on free and fixed parameters, on time, and
    on other static expressions, but not on states or regular expressions
    (``w``). They are evaluated once at the start of a simulation, i.e., with
    the initial time and the fixed parameters of the first simulation period
    (pre-equilibration or presimulation, if any), and keep their values in
    later periods. Abbreviated by ``ws``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: sp.Expr):
        """
        Create a new StaticExpression instance.

        :param symbol:
            unique symbol of the StaticExpression

        :param name:
            individual name of the StaticExpression (does not need to be
            unique)

        :param value:
            formula
        """
        super().__init__(symbol, name, value)


class FreeParameter(ModelQuantity):
    """
    A model variable with respect to which sensitivities can be computed, abbreviated by ``p``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: numbers.Number):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the Parameter

        :param name:
            individual name of the Parameter (does not need to be
            unique)

        :param value:
            numeric value
        """
        super().__init__(symbol, name, value)


class FixedParameter(ModelQuantity):
    """
    A model variable with respect to which sensitivities cannot be computed, abbreviated by ``k``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: numbers.Number):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the Constant

        :param name:
            individual name of the Constant (does not need to be unique)

        :param value:
            numeric value
        """
        super().__init__(symbol, name, value)


class NoiseParameter(ModelQuantity):
    """
    An input variable for the computation of ``sigma`` that can be specified in a data-point specific manner,
    abbreviated by ``np``. Only used for jax models.
    """

    def __init__(self, symbol: sp.Symbol, name: str):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the NoiseParameter

        :param name:
            individual name of the NoiseParameter (does not need to be
            unique)
        """
        super().__init__(symbol, name, 0.0)


class ObservableParameter(ModelQuantity):
    """
    An input variable for the computation of ``y`` that can be specified in a data-point specific manner, abbreviated
    by ``op``. Only used for jax models.
    """

    def __init__(self, symbol: sp.Symbol, name: str):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the ObservableParameter

        :param name:
            individual name of the ObservableParameter (does not need to be
            unique)
        """
        super().__init__(symbol, name, 0.0)


class LogLikelihood(ModelQuantity):
    """
    Defines the distance between measurements and experiments for a particular observable. The final LogLikelihood value
    in the simulation will be the sum of all specified LogLikelihood instances evaluated at all timepoints, abbreviated
    by ``Jy``.
    """

    def __init__(self, symbol: sp.Symbol, name: str, value: sp.Expr):
        """
        Create a new Expression instance.

        :param symbol:
            unique symbol of the LogLikelihood

        :param name:
            individual name of the LogLikelihood (does not need to be
            unique)

        :param value:
            formula
        """
        if self.__class__.__name__ == "LogLikelihood":
            raise RuntimeError(
                "This class is meant to be sub-classed, not used directly."
            )
        super().__init__(symbol, name, value)


class LogLikelihoodY(LogLikelihood):
    """
    Loglikelihood for observables
    """


class LogLikelihoodZ(LogLikelihood):
    """
    Loglikelihood for event observables
    """


class LogLikelihoodRZ(LogLikelihood):
    """
    Loglikelihood for event observables regularization
    """


class Event(ModelQuantity):
    """
    Defines either a SBML event or a root of the argument of a Heaviside function. The Heaviside functions will be
    tracked via the vector ``h`` during simulation and are needed to inform the solver about a discontinuity in either
    the right-hand side or the states themselves, causing a reinitialization of the solver.
    """

    def __init__(
        self,
        symbol: sp.Symbol,
        name: str,
        value: sp.Expr,
        use_values_from_trigger_time: bool,
        assignments: dict[sp.Symbol, sp.Expr] | None = None,
        initial_value: bool | None = True,
        priority: sp.Basic | None = None,
        is_negative_event: bool = False,
    ):
        """
        Create a new Event instance.

        :param symbol:
            unique symbol of the Event

        :param name:
            individual name of the Event (does not need to be unique)

        :param value:
            formula for the root / trigger function

        :param assignments:
            Dictionary of event assignments: state symbol -> new value.

        :param initial_value:
            initial boolean value of the trigger function at t0. If set to
            `False`, events may trigger at ``t==t0``, otherwise not.

        :param priority: The priority of the event assignment.

        :param is_negative_event:
            Whether this event is a "negative" event, i.e., an event that is
            added to mirror an existing event with inverted trigger condition
            to avoid immediate retriggering of the original event (JAX simulations).

        :param use_values_from_trigger_time:
            Whether the event assignment is evaluated using the state from
            the time point at which the event triggered (True), or at the time
            point at which the event assignment is evaluated (False).
        """
        super().__init__(symbol, name, value)
        # add the Event specific components
        self._assignments = assignments if assignments is not None else {}
        self._initial_value = initial_value

        if priority is not None and not priority.is_Number:
            raise NotImplementedError(
                "Currently, only numeric values are supported as event priority."
            )

        self._priority = priority

        self._use_values_from_trigger_time = use_values_from_trigger_time

        # expression(s) for the timepoint(s) at which the event triggers
        self._t_root = []

        if not contains_periodic_subexpression(
            self.get_val(), amici_time_symbol
        ):
            # `solve` will solve, e.g., sin(t), but will only return [0, pi],
            #  so we better skip any periodic expressions here
            # Min/Max (And/Or-combined) triggers: `sympy.solve` raises
            # NotImplementedError for most of them (sympy<1.15), or returns
            # Heaviside- or Piecewise-based expressions
            t_root = solve_minmax_trigger_for_t(
                self.get_val(), amici_time_symbol
            )
            if t_root is not None:
                self._t_root = [t_root]
            # Triggers with exactly evaluated conditions
            #  (`exact_condition_root`) that `solve_minmax_trigger_for_t`
            #  can't handle are left to root-finding. `solve` doesn't
            #  handle those `Piecewise` leaves reliably.
            elif not any(
                is_exact_condition_root(arg)
                for arg in sp.preorder_traversal(self.get_val())
            ):
                try:
                    t_roots = sp.solve(self.get_val(), amici_time_symbol)
                except NotImplementedError:
                    # the trigger can't be solved for `t`
                    t_roots = []
                # sympy>=1.15 returns, e.g., `Piecewise((5, p < 1/2),
                #  (nan, True))` for `Max(t - 5, p - 1/2)`. A NaN trigger
                #  time would be interpreted as "never triggers", but here,
                #  it only means that there is no unique root (e.g., the
                #  trigger is fulfilled independent of `t`). Leave those to
                #  root-finding.
                if not any(r.has(sp.nan) for r in t_roots):
                    self._t_root = t_roots

        self._is_negative_event = is_negative_event

    def get_state_update(
        self,
        x: sp.Matrix,
        x_eval: sp.Matrix,
        substitute_expressions: Callable[[sp.Expr], sp.Expr] | None = None,
    ) -> sp.Matrix | None:
        """
        Get the state update (bolus) expression for the event assignment.

        :param x: The state vector before the event.
        :param x_eval: The state vector at which the assignments are
            evaluated. Equal to `x` unless ``use_values_from_trigger_time``
            is ``True``.
        :param substitute_expressions: Function replacing expressions (`w`)
            by their definitions in terms of `x`, which is applied before
            substituting `x` by `x_eval`. The state update is evaluated
            without access to `w`.
        :return: State-update matrix or ``None`` if no state update is defined.
        """
        if len(self._assignments) == 0:
            return None

        self.check_assignment_targets(x)

        x_to_x_eval = dict(zip(x, x_eval, strict=True))

        def get_bolus(x_i: sp.Symbol) -> sp.Expr:
            """
            Get the bolus expression for a state variable.

            :param x_i: state variable symbol
            :return: bolus expression
            """
            if (assignment := self._assignments.get(x_i)) is not None:
                if substitute_expressions is not None:
                    assignment = substitute_expressions(assignment)
                # single traversal (`subs` would traverse the expression
                #  once per state)
                return assignment.xreplace(x_to_x_eval) - x_i
            else:
                return sp.Float(0.0)

        return sp.Matrix([get_bolus(x_i) for x_i in x])

    def get_initial_value(self) -> bool:
        """
        Return the initial value for the root function.

        :return:
            initial value formula
        """
        return self._initial_value

    def get_priority(self) -> sp.Basic | None:
        """Return the priority of the event assignment."""
        return self._priority

    def __eq__(self, other):
        """
        Check equality of events at the level of trigger/root functions, as we
        need to collect unique root functions for ``roots.cpp``
        """
        return self.get_val() == other.get_val() and (
            self.get_initial_value() == other.get_initial_value()
        )

    def triggers_at_fixed_timepoint(self) -> bool:
        """Check whether the event triggers at a (single) fixed time-point."""
        if len(self._t_root) != 1:
            return False
        return self._t_root[0].is_Number

    def get_trigger_time(self) -> sp.Float:
        """Get the time at which the event triggers.

        Only for events that trigger at a single fixed time-point.
        """
        if not self.triggers_at_fixed_timepoint():
            raise NotImplementedError(
                "This event does not trigger at a fixed timepoint."
            )
        return self._t_root[0]

    def has_explicit_trigger_times(
        self, allowed_symbols: set[sp.Symbol]
    ) -> bool:
        """Check whether the event has explicit trigger times.

        Explicit trigger times do not require root finding to determine
        the time points at which the event triggers.

        :param allowed_symbols:
            The set of symbols that are allowed in the trigger time
            expressions -- in practice, a model's
            :py:attr:`DEModel.explicit_trigger_symbols`, i.e. symbols that
            do not change between events.
        """
        return len(self._t_root) > 0 and all(
            t.is_Number or t.free_symbols.issubset(allowed_symbols)
            for t in self._t_root
        )

    def _has_implicit_triggers(self, allowed_symbols: set[sp.Symbol]) -> bool:
        """Check whether the trigger uses symbols outside ``allowed_symbols``.

        Unlike :py:meth:`has_explicit_trigger_times`, this looks at the
        trigger expression itself rather than at any solved trigger time,
        so a trigger that cannot be solved for ``t`` (e.g. a periodic one)
        is not implicit as long as its symbols are allowed.

        :param allowed_symbols:
            The set of symbols that are allowed in the trigger expression.
        """
        return not self.get_val().free_symbols.issubset(allowed_symbols)

    def get_trigger_times(self) -> set[sp.Expr]:
        """Get the time points at which the event triggers.

        Returns a set of expressions, which may contain multiple time points
        for events that trigger at multiple time points.

        If the return value is empty, the trigger function cannot be solved
        for `t`. I.e., the event does not explicitly depend on time,
        or sympy is unable to solve the trigger function for `t`.

        If the return value is non-empty, it contains expressions for *all*
        time points at which the event triggers.
        """
        return set(self._t_root)

    @property
    def uses_values_from_trigger_time(self) -> bool:
        """Whether the event assignment is evaluated using the state from
        the time point at which the event triggered (True), or at the time
        point at which the event assignment is evaluated (False).
        """
        return self._use_values_from_trigger_time

    @property
    def updates_state(self) -> bool:
        """Whether the event assignment updates the model state."""
        return bool(self._assignments)

    @property
    def assignment_targets(self) -> set[sp.Symbol]:
        """The symbols of the entities that are assigned by this event."""
        return set(self._assignments)

    def check_assignment_targets(self, x: Iterable[sp.Symbol]) -> None:
        """
        Check that all assignment targets are state variables.

        :param x: The (solver) state variables.
        :raises ValueError: If any assignment target is not in `x`.
        """
        if invalid_targets := self.assignment_targets - set(x):
            raise ValueError(
                f"Event `{self.get_id()}` has assignments to "
                f"{sorted(map(str, invalid_targets))}, which are not "
                "(solver) state variables."
            )


# defines the type of some attributes in DEModel
symbol_to_type = {
    SymbolId.SPECIES: DifferentialState,
    SymbolId.ALGEBRAIC_STATE: AlgebraicState,
    SymbolId.ALGEBRAIC_EQUATION: AlgebraicEquation,
    SymbolId.FREE_PARAMETER: FreeParameter,
    SymbolId.FIXED_PARAMETER: FixedParameter,
    SymbolId.OBSERVABLE: Observable,
    SymbolId.EVENT_OBSERVABLE: EventObservable,
    SymbolId.SIGMAY: SigmaY,
    SymbolId.SIGMAZ: SigmaZ,
    SymbolId.LLHY: LogLikelihoodY,
    SymbolId.LLHZ: LogLikelihoodZ,
    SymbolId.LLHRZ: LogLikelihoodRZ,
    SymbolId.EXPRESSION: Expression,
    SymbolId.EVENT: Event,
    SymbolId.NOISE_PARAMETER: NoiseParameter,
    SymbolId.OBSERVABLE_PARAMETER: ObservableParameter,
}


def components_from_symbols(
    symbols: dict[SymbolId, dict[sp.Symbol, dict[str, Any]]],
) -> Iterator[ModelQuantity]:
    """Create model components from a symbol dictionary.

    :param symbols:
        The symbol dictionary, as created by the model importers: for each
        :class:`SymbolId`, the properties of the respective symbols.
        Each entry becomes a component of the type corresponding to its
        :class:`SymbolId`, see ``symbol_to_type``. Only the properties
        that are arguments of the respective component constructor are
        used; others (e.g., ``dist`` of log-likelihoods) are ignored.
    :returns:
        The model components, in the order of the symbol dictionary.
    """
    for symbol_name in symbols:
        # the constructor arguments other than `symbol`
        args = ["name"]

        if symbol_name == SymbolId.SPECIES:
            args += ["dt", "init"]
        elif symbol_name == SymbolId.ALGEBRAIC_STATE:
            args += ["init"]
        else:
            args += ["value"]

        if symbol_name == SymbolId.EVENT:
            args += [
                "assignments",
                "initial_value",
                "priority",
                "use_values_from_trigger_time",
            ]
        elif symbol_name == SymbolId.OBSERVABLE:
            args += ["noise_distribution", "measurement_symbol"]
        elif symbol_name == SymbolId.EVENT_OBSERVABLE:
            args += [
                "event",
                "measurement_symbol",
                "regularization_symbol",
                "noise_distribution",
            ]

        for var_id, var in symbols[symbol_name].items():
            yield symbol_to_type[symbol_name](
                symbol=var_id, **{k: v for k, v in var.items() if k in args}
            )
