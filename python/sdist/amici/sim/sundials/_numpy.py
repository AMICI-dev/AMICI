"""
C++ object views
----------------
This module provides views on C++ objects for efficient access.
"""

from __future__ import annotations

import collections
import copy
import itertools
from collections.abc import Callable, Iterator
from numbers import Number
from typing import TYPE_CHECKING, Literal, Union

import numpy as np

from . import (
    ExpData,
    ExpDataPtr,
    ReturnData,
    ReturnDataPtr,
    SteadyStateStatus,
    simulation_status_to_str,
)

__all__ = [
    "ReturnDataView",
    "ExpDataView",
    "evaluate",
]

if TYPE_CHECKING:
    import sympy as sp
    import xarray as xr

# SymPy and xarray are imported only when needed,
# to keep `import amici.sim.sundials` cheap.
StrOrExpr = Union[str, "sp.Expr"]


class XArrayFactory:
    """
    Factory class to create xarray DataArrays for fields of a
    SwigPtrView instance.

    Currently, only ReturnDataView is supported.
    """

    def __init__(self, svp: SwigPtrView):
        """
        Constructor

        :param svp: SwigPtrView instance to create DataArrays from.
        """
        self._svp = svp

    def __getattr__(self, name: str) -> xr.DataArray:
        """
        Create xarray DataArray for field name

        :param name: field name

        :returns: xarray DataArray
        """
        if name.startswith("__") or "_svp" not in self.__dict__:
            # e.g., `copy` probing `__setstate__` on an uninitialized instance
            raise AttributeError(name)

        data = getattr(self._svp, name)

        import xarray as xr

        if data is None:
            return xr.DataArray(name=name)

        if isinstance(data, float):
            return xr.DataArray(data, name=name)

        if not isinstance(data, np.ndarray):
            raise TypeError(
                f"Cannot create xarray DataArray for field {name} of type"
                f" {type(data)}"
            )

        dims = None

        match name:
            case "x":
                coords = {
                    "time": self._svp.ts,
                    "state": list(self._svp.state_ids),
                }
            case "x0" | "x_ss":
                coords = {
                    "state": list(self._svp.state_ids),
                }
            case "xdot":
                coords = {
                    "state": list(self._svp.state_ids_solver),
                }
            case "y" | "sigmay":
                coords = {
                    "time": self._svp.ts,
                    "observable": list(self._svp.observable_ids),
                }
            case "sy" | "ssigmay":
                coords = {
                    "time": self._svp.ts,
                    "free_parameter": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ],
                    "observable": list(self._svp.observable_ids),
                }
            case "w":
                coords = {
                    "time": self._svp.ts,
                    "expression": list(self._svp.expression_ids),
                }
            case "sx0":
                coords = {
                    "free_parameter": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ],
                    "state": list(self._svp.state_ids),
                }
            case "sx":
                coords = {
                    "time": self._svp.ts,
                    "free_parameter": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ],
                    "state": list(self._svp.state_ids),
                }
                dims = ("time", "free_parameter", "state")
            case "sllh":
                coords = {
                    "free_parameter": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ]
                }
            case "FIM":
                coords = {
                    "free_parameter_1": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ],
                    "free_parameter_2": [
                        self._svp.free_parameter_ids[i]
                        for i in self._svp.plist
                    ],
                }
            case "J":
                coords = {
                    "state_variable_1": list(self._svp.state_ids_solver),
                    "state_variable_2": list(self._svp.state_ids_solver),
                }
            case _:
                dims = tuple(f"dim_{i}" for i in range(data.ndim))
                coords = {
                    f"dim_{i}": np.arange(dim)
                    for i, dim in enumerate(data.shape)
                }
        arr = xr.DataArray(
            data,
            dims=dims,
            coords=coords,
            name=name,
        )
        return arr

    def __dir__(self):
        return sorted(
            set(
                itertools.chain(
                    dir(super()), self.__dict__, self._svp._field_names
                )
            )
        )


class SwigPtrView(collections.abc.Mapping):
    """
    Interface class to expose ``std::vector<double>`` and scalar members of
    swig wrapped C++ objects as numpy array attributes and fields. This
    class is memory efficient as copies of the underlying C++ objects is
    only created when respective fields are accessed for the first time.
    Cached copies are used for all subsequent calls.

    :ivar _swigptr: pointer to the C++ object
    :ivar _field_names: names of members that will be exposed as numpy arrays
    :ivar _field_dimensions: per-field functions that return the dimensions
        of the field's numpy array, given ``_swigptr``
    :ivar _field_getters: optional per-field accessors for fields that are
        not directly available as an attribute of ``_swigptr`` (e.g.
        because the underlying C++ getter has a different name)
    :ivar _cache: dictionary with cached values
    """

    _swigptr = None
    _field_names: list[str] = []
    _field_dimensions: dict[str, Callable[..., list[int]]] = {}
    _field_getters: dict[str, Callable] = {}

    def __getitem__(self, item: str) -> np.ndarray | float:
        """
        Access to field names, copies data from C++ object into numpy
        array, reshapes according to field dimensions and stores values in
        cache.

        :param item: field name
        :return: value
        """
        if self._swigptr is None:
            raise NotImplementedError("Cannot get items from abstract class.")

        if item == "ptr":
            return self._swigptr

        if item in self._cache:
            return self._cache[item]

        if item in self._field_names:
            value = _field_as_numpy(
                self._field_dimensions,
                item,
                self._swigptr,
                self._field_getters.get(item),
            )
            self._cache[item] = value

            return value

        if not item.startswith("_") and hasattr(self._swigptr, item):
            return getattr(self._swigptr, item)

        self.__missing__(item)

    def __missing__(self, key: str) -> None:
        """
        Default behaviour for missing keys

        :param key: field name
        """
        raise KeyError(f"Unknown field name {key}.")

    def __getattr__(self, item) -> np.ndarray | float:
        """
        Attribute accessor for field names

        :param item: field name

        :returns: value
        """
        try:
            return self.__getitem__(item)
        except KeyError as e:
            raise AttributeError(item) from e

    def __init__(self, swigptr):
        """
        Constructor

        :param swigptr: pointer to the C++ object
        """
        self._swigptr = swigptr
        self._cache = {}

        super().__init__()

    def __len__(self) -> int:
        """
        Returns the number of available keys/fields

        :returns: length of _field_names
        """
        return len(self._field_names)

    def __iter__(self) -> Iterator:
        """
        Create an iterator of the keys/fields

        :returns: iterator over _field_names
        """
        return iter(self._field_names)

    def __copy__(self):
        """
        Create a shallow copy

        :return: SwigPtrView shallow copy
        """
        other = SwigPtrView(self._swigptr)
        other._field_names = self._field_names
        other._field_dimensions = self._field_dimensions
        other._field_getters = self._field_getters
        other._cache = self._cache
        return other

    def __contains__(self, item) -> bool:
        """
        Faster implementation of ``__contains__`` that avoids copy of the field

        :param item: item to check for

        :returns: whether item is available as key
        """
        return item in self._field_names

    def __deepcopy__(self, memo):
        """
        Create a deep copy

        :param memo: dict with id-to-object mapping

        :returns: SwigPtrView deep copy
        """
        # We assume we have a copy-ctor for the swigptr object
        other = self.__class__(copy.deepcopy(self._swigptr))
        other._field_names = copy.deepcopy(self._field_names)
        other._field_dimensions = copy.deepcopy(self._field_dimensions)
        other._cache = copy.deepcopy(self._cache)
        return other

    def __repr__(self):
        """
        String representation of the object

        :returns: string representation
        """
        return f"<{self.__class__.__name__}({self._swigptr})>"

    def __eq__(self, other):
        """
        Equality check

        :param other: other object

        :returns: whether other object is equal to this object
        """
        if not isinstance(other, self.__class__):
            return False
        return self._swigptr == other._swigptr

    def __dir__(self):
        return sorted(
            set(
                itertools.chain(dir(super()), self.__dict__, self._field_names)
            )
        )


class ReturnDataView(SwigPtrView):
    """
    Interface class for C++ :class:`ReturnData` objects that avoids
    possibly costly copies of member data.

    ``quadratic_llh`` tells whether ``res``, ``sres``, ``chi2``, and ``FIM``
    can be computed (see :meth:`Model.is_quadratic_llh`). Whether they are
    computed also depends on the reporting mode and sensitivity settings.
    """

    _field_names = [
        "ts",
        "x",
        "x0",
        "x_ss",
        "sx",
        "sx0",
        "sx_ss",
        "y",
        "sigmay",
        "sy",
        "ssigmay",
        "z",
        "rz",
        "sigmaz",
        "sz",
        "srz",
        "ssigmaz",
        "sllh",
        "s2llh",
        "J",
        "xdot",
        "status",
        "llh",
        "chi2",
        "res",
        "sres",
        "FIM",
        "w",
        "preeq_wrms",
        "preeq_t",
        "preeq_numsteps",
        "preeq_numsteps_b",
        "preeq_status",
        "preeq_cpu_time",
        "preeq_cpu_time_b",
        "posteq_wrms",
        "posteq_t",
        "posteq_numsteps",
        "posteq_numsteps_b",
        "posteq_status",
        "posteq_cpu_time",
        "posteq_cpu_time_b",
        "numsteps",
        "num_rhs_evals",
        "num_err_test_fails",
        "num_non_lin_solv_conv_fails",
        "order",
        "cpu_time",
        "numsteps_b",
        "num_rhs_evals_b",
        "num_err_test_fails_b",
        "num_non_lin_solv_conv_fails_b",
        "cpu_time_b",
        "cpu_time_total",
        "messages",
        "t_last",
    ]
    # Shapes of the array fields as functions of the ``ReturnData``. They are
    # only evaluated when a field is first accessed: reading them through
    # SWIG costs more than the rest of constructing a view.
    _field_dimensions = {
        "ts": lambda rdata: [rdata.nt],
        "x": lambda rdata: [rdata.nt, rdata.nx_rdata],
        "x0": lambda rdata: [rdata.nx_rdata],
        "x_ss": lambda rdata: [rdata.nx_rdata],
        "sx": lambda rdata: [rdata.nt, rdata.nplist, rdata.nx_rdata],
        "sx0": lambda rdata: [rdata.nplist, rdata.nx_rdata],
        "sx_ss": lambda rdata: [rdata.nplist, rdata.nx_rdata],
        # observables
        "y": lambda rdata: [rdata.nt, rdata.ny],
        "sigmay": lambda rdata: [rdata.nt, rdata.ny],
        "sy": lambda rdata: [rdata.nt, rdata.nplist, rdata.ny],
        "ssigmay": lambda rdata: [rdata.nt, rdata.nplist, rdata.ny],
        # event observables
        "z": lambda rdata: [rdata.nmaxevent, rdata.nz],
        "rz": lambda rdata: [rdata.nmaxevent, rdata.nz],
        "sigmaz": lambda rdata: [rdata.nmaxevent, rdata.nz],
        "sz": lambda rdata: [rdata.nmaxevent, rdata.nplist, rdata.nz],
        "srz": lambda rdata: [rdata.nmaxevent, rdata.nplist, rdata.nz],
        "ssigmaz": lambda rdata: [rdata.nmaxevent, rdata.nplist, rdata.nz],
        # objective function
        "sllh": lambda rdata: [rdata.nplist],
        "s2llh": lambda rdata: [rdata.np, rdata.nplist],
        "res": lambda rdata: [
            rdata.nt * rdata.nytrue * (2 if rdata.sigma_res else 1)
        ],
        "sres": lambda rdata: [
            rdata.nt * rdata.nytrue * (2 if rdata.sigma_res else 1),
            rdata.nplist,
        ],
        "FIM": lambda rdata: [rdata.nplist, rdata.nplist],
        # diagnosis
        "J": lambda rdata: [rdata.nx_solver, rdata.nx_solver],
        "w": lambda rdata: [rdata.nt, rdata.nw + rdata.nws],
        "xdot": lambda rdata: [rdata.nx_solver],
        "preeq_numlinsteps": lambda rdata: [rdata.newton_maxsteps, 2],
        "preeq_numsteps": lambda rdata: [3],
        "posteq_numlinsteps": lambda rdata: [rdata.newton_maxsteps, 2],
        "posteq_numsteps": lambda rdata: [3],
        "numsteps": lambda rdata: [rdata.nt],
        "num_rhs_evals": lambda rdata: [rdata.nt],
        "num_err_test_fails": lambda rdata: [rdata.nt],
        "num_non_lin_solv_conv_fails": lambda rdata: [rdata.nt],
        "order": lambda rdata: [rdata.nt],
        "numsteps_b": lambda rdata: [rdata.nt],
        "num_rhs_evals_b": lambda rdata: [rdata.nt],
        "num_err_test_fails_b": lambda rdata: [rdata.nt],
        "num_non_lin_solv_conv_fails_b": lambda rdata: [rdata.nt],
    }

    def __init__(self, rdata: ReturnDataPtr | ReturnData):
        """
        Constructor

        :param rdata: pointer to the ``ReturnData`` instance
        """
        if not isinstance(rdata, (ReturnDataPtr | ReturnData)):
            raise TypeError(
                f"Unsupported pointer {type(rdata)}, must be"
                f"ReturnDataPtr or ReturnData!"
            )
        super().__init__(rdata)

    @property
    def xr(self) -> XArrayFactory:
        """
        Access fields as :class:`xarray.DataArray` with labeled coordinates,
        e.g. ``rdata.xr.x``.

        A new factory is created on each access, so that the factory's
        reference to this view does not form a reference cycle that would
        keep this view and the underlying ``ReturnData`` alive until the
        next cyclic garbage collection.
        """
        return XArrayFactory(self)

    def __dir__(self):
        return sorted(set(super().__dir__()) | {"xr"})

    def __getitem__(
        self, item: str
    ) -> np.ndarray | ReturnDataPtr | ReturnData | float | int | list:
        """
        Access fields by name.

        Custom ``__getitem__`` implementation shim to map ``t`` to ``ts``.

        :param item: field/attribute key

        :returns: self[item]
        """
        if item == "status":
            return int(super().__getitem__(item))

        if item in ("preeq_status", "posteq_status"):
            return list(map(SteadyStateStatus, super().__getitem__(item)))

        if item == "t":
            item = "ts"

        return super().__getitem__(item)

    def __repr__(self):
        status = simulation_status_to_str(self._swigptr.status)
        return f"<{self.__class__.__name__}(id={self._swigptr.id!r}, status={status})>"

    def by_id(
        self,
        entity_id: str,
        field: str = None,
    ) -> np.ndarray:
        """
        Get the value of a given field for a named entity.

        :param entity_id: The ID of the model entity that is to be extracted
            from ``field`` (e.g. a state variable ID).
        :param field: The requested field, e.g. 'x' for model states. This is
            optional if field would be one of ``{'x', 'y', 'w'}``
        """
        if field is None:
            field = _entity_type_from_id(entity_id, self)

        if field in {"x", "x0", "x_ss", "sx", "sx0", "sx_ss"}:
            ids = self._swigptr.state_ids
        elif field in {"w"}:
            ids = self._swigptr.expression_ids
        elif field in {"y", "sy", "sigmay"}:
            ids = self._swigptr.observable_ids
        elif field in {"sllh"}:
            ids = self._swigptr.free_parameter_ids
        else:
            raise NotImplementedError(
                f"Subsetting `{field}` by ID (`{entity_id}`) "
                "is not implemented or not possible."
            )
        col_index = ids.index(entity_id)
        return getattr(self, field)[:, ..., col_index]


class ExpDataView(SwigPtrView):
    """
    Interface class for C++ Exp Data objects that avoids possibly costly
    copies of member data.

    NOTE: Field values are cached on first access (see
    :class:`SwigPtrView`), so this assumes the underlying :class:`ExpData`
    does not change after a field has been read from this view.
    """

    _field_names = [
        "ts",
        "measurements",
        "noise_scales",
        "event_measurements",
        "event_noise_scales",
        "fixed_parameters",
        "fixed_parameters_pre_equilibration",
        "fixed_parameters_presimulation",
    ]
    # Accessors for fields that have no matching attribute on ExpData
    _field_getters = {
        "ts": lambda edata: edata.get_timepoints(),
        "measurements": lambda edata: edata.get_measurements(),
        "noise_scales": lambda edata: edata.get_noise_scales(),
        "event_measurements": lambda edata: edata.get_event_measurements(),
        "event_noise_scales": lambda edata: edata.get_event_noise_scales(),
    }
    # Shapes of the array fields as functions of the ``ExpData``, evaluated
    # when a field is first accessed
    _field_dimensions = {
        "ts": lambda edata: [edata.nt()],
        # observables
        "measurements": lambda edata: [edata.nt(), edata.nytrue()],
        "noise_scales": lambda edata: [edata.nt(), edata.nytrue()],
        # event observables
        "event_measurements": lambda edata: [
            edata.nmaxevent(),
            edata.nztrue(),
        ],
        "event_noise_scales": lambda edata: [
            edata.nmaxevent(),
            edata.nztrue(),
        ],
        # fixed parameters
        "fixed_parameters": lambda edata: [len(edata.fixed_parameters)],
        "fixed_parameters_pre_equilibration": lambda edata: [
            len(edata.fixed_parameters_pre_equilibration)
        ],
        "fixed_parameters_presimulation": lambda edata: [
            len(edata.fixed_parameters_presimulation)
        ],
    }

    def __init__(self, edata: ExpDataPtr | ExpData):
        """
        Constructor

        :param edata: pointer to the ExpData instance
        """
        if not isinstance(edata, (ExpDataPtr | ExpData)):
            raise TypeError(
                f"Unsupported pointer {type(edata)}, must be ExpDataPtr!"
            )
        super().__init__(edata)


def _field_as_numpy(
    field_dimensions: dict[str, Callable[..., list[int]]],
    field: str,
    data: SwigPtrView,
    getter: Callable | None = None,
) -> np.ndarray | float | None:
    """
    Convert data object field to numpy array with dimensions according to
    specified field dimensions

    :param field_dimensions: per-field functions that return the dimensions
        ``[dim1, dim2, ...]`` of the field, given ``data``
    :param data: object with fields
    :param field: Name of field
    :param getter: optional callable to retrieve the field value from
        ``data``; if not given, ``field`` is used as an attribute name

    :returns: Field Data as numpy array with dimensions according to
    specified field dimensions
    """
    attr = getter(data) if getter is not None else getattr(data, field)
    if get_dims := field_dimensions.get(field):
        if len(attr) == 0:
            return None
        return np.array(attr).reshape(get_dims(data))

    if isinstance(attr, Number):
        return float(attr)

    return attr


def _entity_type_from_id(
    entity_id: str,
    rdata: ReturnData | ReturnDataView = None,
) -> Literal["x", "y", "w", "p", "k"]:
    """Guess the type of some entity by its ID."""
    for entity_type, symbol in (
        ("state", "x"),
        ("observable", "y"),
        ("expression", "w"),
        ("free_parameter", "p"),
        ("fixed_parameter", "k"),
    ):
        if entity_id in getattr(
            rdata if isinstance(rdata, ReturnData) else rdata._swigptr,
            f"{entity_type.lower()}_ids",
        ):
            return symbol

    raise KeyError(f"Unknown symbol {entity_id}.")


def evaluate(expr: StrOrExpr, rdata: ReturnDataView) -> np.ndarray:
    """Evaluate a symbolic expression based on the given simulation outputs.

    :param expr:
        A symbolic expression, e.g. a sympy expression or a string
        (see :func:`amici.importers.utils.sympify_str`).
        Can include state variable, expression, and observable IDs, depending on whether
        the respective data is available in the simulation results.
        Parameters are not yet supported.
    :param rdata:
        The simulation results.

    :return:
        The evaluated expression for the simulation output timepoints.
    """
    import sympy as sp
    from sympy.utilities.lambdify import lambdify

    from amici.importers.utils import sympify_str

    if isinstance(expr, str):
        expr = sympify_str(expr)

    if undefined := expr.atoms(sp.core.function.AppliedUndef):
        # lambdify would resolve them to, e.g., numpy functions
        raise ValueError(
            f"Expression `{expr}` contains unsupported functions: "
            f"{', '.join(sorted({f.func.__name__ for f in undefined}))}."
        )

    arg_names = list(sorted(expr.free_symbols, key=lambda x: x.name))
    func = lambdify(arg_names, expr, "numpy")
    args = [rdata.by_id(arg.name) for arg in arg_names]
    return func(*args)
