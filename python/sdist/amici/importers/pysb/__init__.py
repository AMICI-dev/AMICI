"""
PySB Import
------------
This module provides all necessary functionality to import a model specified
in the :class:`pysb.core.Model` format.
"""

from __future__ import annotations

import itertools
import logging
import os
import sys
import warnings
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any

import numpy as np
import pysb
import pysb.bng
import pysb.pattern
import sympy as sp

import amici
from amici._input_hash import NON_HASHED_ARGS, compute_input_hash
from amici._model_dir import reuse_model_dir, set_model_dir_inputs
from amici._symbolic.de_model import DEModel
from amici._symbolic.de_model_components import (
    DifferentialState,
    Event,
    Expression,
    FixedParameter,
    FreeParameter,
    components_from_symbols,
)
from amici._symbolic.sympy_utils import (
    _default_simplify,
    _monkeypatch_sympy,
)
from amici.constants import SymbolId
from amici.logging import get_logger, log_execution_time, set_log_level

from .._observation_model import (
    add_log_likelihoods,
    add_observables,
    get_placeholders,
)
from ..utils import (
    RESERVED_SYMBOLS,
    MeasurementChannel,
    _expr_to_amici,
    _parse_special_functions,
    amici_time_symbol,
    make_name_unique,
    resolve_reserved_symbol_renames,
    symbol_with_assumptions,
    sympify_str,
)

__all__ = [
    "pysb_model_from_path",
    "pysb2amici",
    "pysb2jax",
    "MeasurementChannel",
]

CL_Prototype = dict[str, dict[str, Any]]
ConservationLaw = dict[str, dict | str | sp.Basic]

logger = get_logger(__name__, logging.ERROR)


def _pysb_expr_to_amici(
    expr: sp.Basic | sp.MatrixBase, renames: dict[str, str] | None = None
) -> sp.Basic | sp.MatrixBase:
    """Convert a PySB expression to an AMICI-compatible expression.

    Like :func:`amici.importers.utils._expr_to_amici`, but additionally
    maps PySB's time symbol (:data:`pysb.core.time`) to the AMICI time
    symbol.
    """
    symbol_map = {}
    for s in expr.free_symbols:
        if not isinstance(s, pysb.core.SpecialSymbol):
            continue
        if s.name != "time":
            raise NotImplementedError(
                f"Unsupported PySB special symbol: {s.name}"
            )
        symbol_map[s] = amici_time_symbol
    return _expr_to_amici(expr, renames, symbol_map)


def _warn_pysb_model_has_obs_and_noise(value: bool | None) -> None:
    """Warn if the deprecated `pysb_model_has_obs_and_noise` was passed."""
    if value is not None:
        warnings.warn(
            "`pysb_model_has_obs_and_noise` is deprecated and has no effect.",
            DeprecationWarning,
            # attribute the warning to the first caller outside of amici
            skip_file_prefixes=(str(Path(amici.__file__).parent),),
        )


def pysb2jax(
    model: pysb.Model,
    output_dir: str | Path | None = None,
    *,
    observation_model: list[MeasurementChannel] = None,
    verbose: int | bool = False,
    compute_conservation_laws: bool = True,
    simplify: Callable = _default_simplify,
    # Do not enable by default without testing.
    # See https://github.com/AMICI-dev/AMICI/pull/1672
    cache_simplify: bool = False,
    model_name: str | None = None,
    pysb_model_has_obs_and_noise: bool | None = None,
    skip_if_unchanged: bool = False,
    _parameter_targets: dict[str, sp.Expr] | None = None,
):
    r"""
    Generate AMICI jax files for the provided model.

    .. warning::
        **PySB models with Compartments**

        When importing a PySB model with ``pysb.Compartment``\ s, BioNetGen
        scales reaction fluxes with the compartment size. Instead of using the
        respective symbols, the compartment size Parameter or Expression is
        evaluated when generating equations. This may lead to unexpected
        results if the compartment size parameter is changed for AMICI
        simulations.

    :param model:
        PySB model, :class:`model.name <pysb.core.Model>` will determine the
        name of the generated module.

    :param output_dir:
        The directory where the generated model code is stored.
        Will be created if it does not exist.
        Any previous model import in this directory is removed.
        Directories containing files not created by AMICI are rejected.

    :param observation_model:
        The different measurement channels that make up the observation
        model, see also :class:`amici.importers.utils.MeasurementChannel`.
        If :attr:`MeasurementChannel.formula` is ``None``, the ID must be
        the name of a :class:`pysb.core.Observable` or
        :class:`pysb.core.Expression` in the provided model, which is then
        used as the observable formula. Otherwise, IDs that are ``time`` or
        the name of a model parameter, expression, or observable are
        currently not supported.
        Formulas and ``sigma`` may refer to ``time`` and to the names of
        model parameters, expressions, and observables (except for
        expressions with tags). ``sigma`` may also refer to the channel's
        own ID, but must not depend on the model state other than via the
        channel's observable. Custom noise distributions may refer to the
        names of model parameters and to measurement channel IDs.
        ``sigma`` referring to ``time`` is currently not supported for JAX
        models.
        The observables are ordered as in this list.
        Event-observables are not supported.

    :param verbose: verbosity level for logging, True/False default to
        :attr:`logging.DEBUG`/:attr:`logging.ERROR`

    :param compute_conservation_laws:
        if set to ``True``, conservation laws are automatically computed and
        applied such that the state-jacobian of the ODE right-hand-side has
        full rank. This option should be set to ``True`` when using the Newton
        algorithm to compute steady states.

    :param simplify:
        If not ``None``, this function will be used to simplify symbolic
        derivative expressions. Receives sympy expressions as only argument.
        To apply multiple simplifications, wrap them in a lambda expression.

    :param cache_simplify:
        Whether to cache calls to the simplify method.
        Note that there are possible issues with PySB models:
        https://github.com/AMICI-dev/AMICI/pull/1672

    :param model_name:
        Name for the generated model module.
        If None, :attr:`pysb.core.Model.name` will be used.

    :param pysb_model_has_obs_and_noise:
        Deprecated. Ignored.

    :param skip_if_unchanged:
        If ``True``, and ``output_dir`` contains a complete model that was
        imported from the same inputs, reuse that model instead of importing
        it again. See :ref:`amici_model_reuse` for the inputs considered and
        for limitations.
    """
    call_args = locals().copy()
    model_name = model_name or model.name
    _warn_pysb_model_has_obs_and_noise(pysb_model_has_obs_and_noise)
    set_log_level(logger, verbose)

    from amici.exporters.jax.ode_export import (
        ODEExporter,
        get_default_output_dir,
    )

    output_dir = Path(
        output_dir or get_default_output_dir(model_name)
    ).absolute()
    input_hash, inputs = _compute_input_hash(
        call_args | {"model_name": model_name}, "pysb2jax", build=False
    )
    if (
        skip_if_unchanged
        and reuse_model_dir(
            output_dir,
            model_name,
            input_hash,
            inputs,
            jax=True,
            log=logger,
        )[0]
    ):
        return

    ode_model = ode_model_from_pysb_importer(
        model,
        observation_model=observation_model,
        compute_conservation_laws=compute_conservation_laws,
        simplify=simplify,
        cache_simplify=cache_simplify,
        verbose=verbose,
        jax=True,
        _parameter_targets=_parameter_targets,
    )

    exporter = ODEExporter(
        ode_model,
        output_dir=output_dir,
        model_name=model_name,
        verbose=verbose,
    )
    exporter.generate_model_code()
    set_model_dir_inputs(exporter.model_path, input_hash, inputs)


def pysb2amici(
    model: pysb.Model,
    output_dir: str | Path | None = None,
    *,
    observation_model: list[MeasurementChannel] = None,
    fixed_parameters: list[str] = None,
    verbose: int | bool = False,
    assume_pow_positivity: bool = False,
    compiler: str = None,
    compute_conservation_laws: bool = True,
    compile: bool = True,
    simplify: Callable = _default_simplify,
    # Do not enable by default without testing.
    # See https://github.com/AMICI-dev/AMICI/pull/1672
    cache_simplify: bool = False,
    generate_sensitivity_code: bool = True,
    model_name: str | None = None,
    pysb_model_has_obs_and_noise: bool | None = None,
    _events: list[Event] = None,
    skip_if_unchanged: bool = False,
    _parameter_targets: dict[str, sp.Expr] | None = None,
) -> amici.sim.sundials.Model | None:
    r"""
    Generate AMICI C++ files for the provided model.

    .. warning::
        **PySB models with Compartments**

        When importing a PySB model with ``pysb.core.Compartment``\ s,
        BioNetGen scales reaction fluxes with the compartment size.
        Instead of using the
        respective symbols, the compartment size Parameter or Expression is
        evaluated when generating equations. This may lead to unexpected
        results if the compartment size parameter is changed for AMICI
        simulations.

    :param model:
        PySB model, :class:`model.name <pysb.core.Model>` will determine the
        name of the generated module.

    :param output_dir:
        The directory where the generated model code is stored.
        Will be created if it does not exist.
        Any previous model import in this directory is removed.
        Directories containing files not created by AMICI are rejected.

    :param observation_model:
        The different measurement channels that make up the observation
        model, see also :class:`amici.importers.utils.MeasurementChannel`.
        If :attr:`MeasurementChannel.formula` is ``None``, the ID must be
        the name of a :class:`pysb.core.Observable` or
        :class:`pysb.core.Expression` in the provided model, which is then
        used as the observable formula. Otherwise, IDs that are ``time`` or
        the name of a model parameter, expression, or observable are
        currently not supported.
        Formulas and ``sigma`` may refer to ``time`` and to the names of
        model parameters, expressions, and observables (except for
        expressions with tags). ``sigma`` may also refer to the channel's
        own ID, but must not depend on the model state other than via the
        channel's observable. Custom noise distributions may refer to the
        names of model parameters and to measurement channel IDs.
        The observables are ordered as in this list.
        Event-observables are not supported.

    :param fixed_parameters:
        list of :class:`pysb.core.Parameter` to be excluded from sensitivity
        analysis.

    :param verbose: verbosity level for logging, True/False default to
        :attr:`logging.DEBUG`/:attr:`logging.ERROR`

    :param assume_pow_positivity:
        if set to ``True``, a special pow function is used to avoid problems
        with state variables that may become negative due to numerical
        errors

    :param compiler:
        Absolute path to the compiler executable to be used to build the Python
        extension, e.g. ``/usr/bin/clang``.

    :param compute_conservation_laws:
        if set to ``True``, conservation laws are automatically computed and
        applied such that the state-jacobian of the ODE right-hand-side has
        full rank. This option should be set to ``True`` when using the Newton
        algorithm to compute steady states.
        For models with events, only constant species that are not changed by
        event assignments are eliminated.

    :param compile:
        If ``True``, build the python module for the generated model. If false,
        just generate the source code.

    :param simplify:
        If not ``None``, this function will be used to simplify symbolic
        derivative expressions. Receives sympy expressions as only argument.
        To apply multiple simplifications, wrap them in a lambda expression.

    :param cache_simplify:
        Whether to cache calls to the simplify method.
        Note that there are possible issues with PySB models:
        https://github.com/AMICI-dev/AMICI/pull/1672

    :param generate_sensitivity_code:
        if set to ``False``, code for sensitivity computation will not be
        generated

    :param model_name:
        Name for the generated model module.
        If None, :attr:`pysb.core.Model.name` will be used.

    :param pysb_model_has_obs_and_noise:
        Deprecated. Ignored.

    :param skip_if_unchanged:
        If ``True``, and ``output_dir`` contains a complete model that was
        imported from the same inputs, reuse that model instead of importing
        it again. See :ref:`amici_model_reuse` for the inputs considered and
        for limitations.

    :return:
        If `compile` is `True` and compilation was successful, an instance
        of the generated model class, otherwise `None`.
    """
    call_args = locals().copy()
    if observation_model is None:
        observation_model = []
    if fixed_parameters is None:
        fixed_parameters = []

    model_name = model_name or model.name
    output_dir = Path(output_dir or amici.get_model_dir(model_name)).absolute()
    _warn_pysb_model_has_obs_and_noise(pysb_model_has_obs_and_noise)
    set_log_level(logger, verbose)

    input_hash, inputs = _compute_input_hash(
        call_args | {"model_name": model_name}, "pysb2amici", build=True
    )
    if skip_if_unchanged:
        reused, amici_model = reuse_model_dir(
            output_dir,
            model_name,
            input_hash,
            inputs,
            compile=compile,
            log=logger,
        )
        if reused:
            return amici_model

    ode_model = ode_model_from_pysb_importer(
        model,
        fixed_parameters=fixed_parameters,
        observation_model=observation_model,
        compute_conservation_laws=compute_conservation_laws,
        simplify=simplify,
        cache_simplify=cache_simplify,
        verbose=verbose,
        _events=_events,
        _parameter_targets=_parameter_targets,
    )

    from amici.exporters.sundials.de_export import (
        DEExporter,
    )

    exporter = DEExporter(
        ode_model,
        output_dir=output_dir,
        model_name=model_name,
        verbose=verbose,
        assume_pow_positivity=assume_pow_positivity,
        compiler=compiler,
        generate_sensitivity_code=generate_sensitivity_code,
    )
    # TODO: remove with https://github.com/AMICI-dev/AMICI/issues/3035
    # Sympy code optimizations are incompatible with PySB objects, as
    #  `pysb.Observable` comes with its own `.match` which overrides
    #  `sympy.Basic.match()`, breaking `sympy.codegen.rewriting.optimize`.
    exporter._code_printer._fpoptimizer = None
    exporter.generate_model_code()
    set_model_dir_inputs(exporter.model_path, input_hash, inputs)

    if compile:
        exporter.compile_model()

        from amici import import_model_module

        return import_model_module(
            module_name=model_name, module_path=output_dir
        ).get_model()

    return None


def _compute_input_hash(
    call_args: dict[str, Any], entry_point: str, build: bool
) -> tuple[str | None, dict[str, Any]]:
    """Compute the hash of the inputs of a PySB import.

    See :func:`amici._input_hash.compute_input_hash`.

    :param call_args:
        The arguments of the import function.
    :param entry_point:
        Name of the import function.
    :param build:
        Whether the build configuration is relevant (SUNDIALS models).
    """
    import pysb.export

    options = {
        key: value
        for key, value in call_args.items()
        if key not in NON_HASHED_ARGS and key != "model"
    }
    options["entry_point"] = entry_point
    try:
        model = pysb.export.export(call_args["model"], "pysb_flat")
    except Exception as e:
        logger.debug(f"Cannot hash PySB model: {e}")
        model = None
    return compute_input_hash(
        model,
        options,
        packages=("pysb",),
        build=build,
    )


@_monkeypatch_sympy
@log_execution_time("creating ODE model", logger)
def ode_model_from_pysb_importer(
    model: pysb.Model,
    fixed_parameters: list[str] = None,
    observation_model: list[MeasurementChannel] = None,
    compute_conservation_laws: bool = True,
    simplify: Callable = sp.powsimp,
    # Do not enable by default without testing.
    # See https://github.com/AMICI-dev/AMICI/pull/1672
    cache_simplify: bool = False,
    verbose: int | bool = False,
    jax: bool = False,
    pysb_model_has_obs_and_noise: bool | None = None,
    _events: list[Event] = None,
    _parameter_targets: dict[str, sp.Expr] | None = None,
) -> DEModel:
    """
    Creates an :class:`DEModel` instance from a :class:`pysb.core.Model`
    instance.

    :param model:
        see :func:`amici.importers.pysb.pysb2amici`

    :param fixed_parameters:
        see :func:`amici.importers.pysb.pysb2amici`

    :param observation_model:
        see :func:`amici.importers.pysb.pysb2amici`

    :param compute_conservation_laws:
        see :func:`amici.importers.pysb.pysb2amici`

    :param simplify:
        If not ``None``, this function will be used to simplify symbolic
        derivative expressions. Receives sympy expressions as only argument.
        To apply multiple simplifications, wrap them in a lambda expression.

    :param cache_simplify:
        Whether to cache calls to the simplify method.
        Note that there are possible issues with PySB models:
        https://github.com/AMICI-dev/AMICI/pull/1672

    :param verbose: verbosity level for logging, True/False default to
        :attr:`logging.DEBUG`/:attr:`logging.ERROR`

    :param jax:
        if set to ``True``, the generated model will be compatible with JAX export

    :param pysb_model_has_obs_and_noise:
        Deprecated. Ignored.

    :param _events:
        Events to be added to the model.

    :param _parameter_targets:
        :class:`pysb.Parameter` IDs that are to be replaced by the given
        initial values, e.g., to implement PEtab condition changes.
        Parameters that are assignment targets of ``_events`` are converted
        to constant state variables, all others to expressions.

    :return:
        New DEModel instance according to `model`
    """
    _warn_pysb_model_has_obs_and_noise(pysb_model_has_obs_and_noise)

    ode = DEModel(
        verbose=verbose,
        simplify=simplify,
        cache_simplify=cache_simplify,
    )

    if fixed_parameters is None:
        fixed_parameters = []

    if observation_model is None:
        observation_model = []
    if any(get_placeholders(observation_model)):
        raise NotImplementedError(
            "Placeholder parameters in the observation model are not "
            "supported for PySB models."
        )
    if any(channel.is_event_resolved for channel in observation_model):
        raise NotImplementedError(
            "Event-resolved observables are not supported for PySB models."
        )
    _parameter_targets = _parameter_targets or {}
    event_targets = {
        str(target)
        for event in _events or []
        for target in event.assignment_targets
    }
    if unknown := set(_parameter_targets) - {
        par.name for par in model.parameters
    }:
        raise ValueError(f"Unknown parameter targets: {unknown}")
    if invalid := (
        event_targets & {par.name for par in model.parameters}
    ) - set(_parameter_targets):
        raise ValueError(
            f"Parameters {invalid} are event assignment targets, but are "
            "not included in `_parameter_targets`."
        )
    # parameter targets to be converted to state variables
    state_parameters = {
        par_id: init
        for par_id, init in _parameter_targets.items()
        if par_id in event_targets
    }
    # parameter targets to be converted to expressions
    expression_parameters = {
        par_id: init
        for par_id, init in _parameter_targets.items()
        if par_id not in event_targets
    }
    if size_parameters := _compartment_size_parameters(model) & set(
        _parameter_targets
    ):
        raise NotImplementedError(
            "Compartment size parameters can't be changed: "
            f"{size_parameters}. BioNetGen evaluates compartment sizes "
            "during network generation."
        )

    # As in SBML import, `time` always refers to the simulation time.
    # BioNetGen rejects parameters and expressions named `time` itself.
    if "time" in model.observables.keys():
        raise ValueError(
            "PySB observables must not be named `time`, which is reserved "
            "for the simulation time (`pysb.time`)."
        )

    pysb.bng.generate_equations(model, verbose=verbose)

    # species and conservation-law symbols are synthetically prefixed
    # (__s{ix}, tcl_s{ix}), so they can never literally match a reserved
    # name (`t`); only parameter and expression/observable names need
    # checking
    #
    # `all_names` is threaded through the rest of this import and mutated
    # in place as further names are claimed: besides the reserved-symbol
    # check right below, it's also used to disambiguate every
    # AMICI-internally-derived name (conservation-law totals, observable
    # measurement/sigma/log-likelihood symbols, ...) against everything
    # already in the model, via `amici.importers.utils.make_name_unique`
    # -- see https://github.com/AMICI-dev/AMICI/issues/3240.
    all_names = (
        {par.name for par in model.parameters}
        | {
            expr.name
            for expr in model.expressions_constant(include_derived=True)
            | model.expressions_dynamic(include_derived=True)
        }
        | {obs.name for obs in model.observables}
    )
    renames = resolve_reserved_symbol_renames(all_names)
    ode.reserved_symbol_original_ids = {
        new_name: old_name for old_name, new_name in renames.items()
    }
    all_names |= set(RESERVED_SYMBOLS) | set(renames.values())

    _process_pysb_species(model, ode, renames)
    _process_pysb_parameters(
        model,
        ode,
        fixed_parameters,
        renames,
        state_parameters=state_parameters,
        expression_parameters=expression_parameters,
    )
    # events need to be known before processing conservation laws, as event
    # assignment targets must not be eliminated
    for event in _events or []:
        ode.add_component(event)
    if compute_conservation_laws and _events:
        logger.warning(
            "Conservation laws for non-constant species are currently not "
            "supported for models with events, and will be turned off. "
            "Constant species are still eliminated."
        )
    if compute_conservation_laws:
        _process_pysb_conservation_laws(
            model, ode, all_names, moieties=not _events
        )
    expression_names = _process_pysb_observables(model, ode, renames)
    expression_names |= _process_pysb_expressions(model, ode, renames)
    all_names |= {str(state.get_sym()) for state in ode.states()}
    _process_observation_model(
        model, ode, observation_model, expression_names, renames, all_names
    )

    ode.finalize()

    _process_stoichiometric_matrix(
        model,
        ode,
        fixed_parameters,
        renames,
        state_parameters=set(state_parameters),
        expression_parameters=set(expression_parameters),
    )

    return ode


def _compartment_size_parameters(model: pysb.Model) -> set[str]:
    """Get the IDs of all parameters that compartment sizes depend on."""
    names = set()
    for compartment in model.compartments:
        if isinstance(compartment.size, pysb.Expression):
            names |= {
                sym.name for sym in compartment.size.expand_expr().free_symbols
            }
        elif compartment.size is not None:
            names.add(compartment.size.name)
    return names


@log_execution_time("processing PySB stoich. matrix", logger)
def _process_stoichiometric_matrix(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    fixed_parameters: list[str],
    renames: dict[str, str],
    state_parameters: set[str] | None = None,
    expression_parameters: set[str] | None = None,
) -> None:
    """
    Exploits the PySB stoichiometric matrix to generate xdot derivatives

    :param pysb_model:
        pysb model instance

    :param ode_model:
        DEModel instance

    :param fixed_parameters:
        list of model variables excluded from sensitivity analysis

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`

    :param state_parameters:
        IDs of parameters that were converted to state variables

    :param expression_parameters:
        IDs of parameters that were converted to expressions
    """
    state_parameters = state_parameters or set()
    expression_parameters = expression_parameters or set()

    x = ode_model.sym("x")
    w = list(ode_model.sym("w"))
    p = list(ode_model.sym("p"))
    x_rdata = list(ode_model.sym("x_rdata"))

    n_x = len(x)
    n_w = len(w)
    n_p = len(p)
    n_r = len(pysb_model.reactions)

    solver_index = ode_model.get_solver_indices()
    dflux_dx_dict = {}
    dflux_dw_dict = {}
    dflux_dp_dict = {}

    w_idx = dict()
    p_idx = dict()
    wx_idx = dict()
    x_idx = {}

    def get_cached_index(symbol, sarray, index_cache):
        idx = index_cache.get(symbol, None)
        if idx is not None:
            return idx
        idx = sarray.index(symbol)
        index_cache[symbol] = idx
        return idx

    for ir, rxn in enumerate(pysb_model.reactions):
        for ix in np.unique(rxn["reactants"]):
            idx = solver_index.get(ix, None)
            if idx is not None:
                # species
                values = dflux_dx_dict
            else:
                # conservation law
                idx = get_cached_index(x_rdata[ix], w, wx_idx)
                values = dflux_dw_dict

            values[(ir, idx)] = sp.diff(
                _pysb_expr_to_amici(rxn["rate"], renames), x_rdata[ix]
            )

        # typically <= 3 free symbols in rate, we already account for
        # species above so we only need to account for propensity, which
        # can only be a parameter or expression
        for fs in rxn["rate"].free_symbols:
            # dw
            if isinstance(fs, pysb.Expression) or (
                isinstance(fs, pysb.Parameter)
                and fs.name in expression_parameters
            ):
                var = w
                idx_cache = w_idx
                values = dflux_dw_dict
            # dx (parameters converted to states)
            elif (
                isinstance(fs, pysb.Parameter) and fs.name in state_parameters
            ):
                var = list(x)
                idx_cache = x_idx
                values = dflux_dx_dict
            # dp
            elif isinstance(fs, pysb.Parameter):
                if fs.name in fixed_parameters:
                    continue
                var = p
                idx_cache = p_idx
                values = dflux_dp_dict
            else:
                continue

            idx = get_cached_index(
                symbol_with_assumptions(renames.get(fs.name, fs.name)),
                var,
                idx_cache,
            )
            values[(ir, idx)] = _pysb_expr_to_amici(
                sp.diff(rxn["rate"], fs), renames
            )

    dflux_dx = sp.ImmutableSparseMatrix(n_r, n_x, dflux_dx_dict)
    dflux_dw = sp.ImmutableSparseMatrix(n_r, n_w, dflux_dw_dict)
    dflux_dp = sp.ImmutableSparseMatrix(n_r, n_p, dflux_dp_dict)

    # Rows of the stoichiometric matrix for the species in the solver state.
    #  Any non-species states (converted parameters) come after the species
    #  and have zero rows.
    n_species = len(pysb_model.species)
    species_rows = [ix for ix in solver_index if ix < n_species]
    if any(
        solver_index[ix] >= len(species_rows)
        for ix in solver_index
        if ix < n_species
    ):
        raise AssertionError("Unexpected state order.")
    # use dok format to convert numeric csc to sparse _symbolic
    S = sp.ImmutableSparseMatrix(
        n_x,
        n_r,  # don't use shape here as we are eliminating rows
        pysb_model.stoichiometry_matrix[np.asarray(species_rows), :].todok(),
    )
    # don't use `.dot` since it's awfully slow
    ode_model._set_precomputed("dxdotdx_explicit", S * dflux_dx)
    ode_model._set_precomputed("dxdotdw", S * dflux_dw)
    ode_model._set_precomputed("dxdotdp_explicit", S * dflux_dp)


@log_execution_time("processing PySB species", logger)
def _process_pysb_species(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    renames: dict[str, str],
) -> None:
    """
    Converts pysb Species into States and adds them to the DEModel instance

    :param pysb_model:
        pysb model instance

    :param ode_model:
        DEModel instance

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`
    """
    xdot = sp.Matrix(pysb_model.odes)
    xdot = _pysb_expr_to_amici(xdot, renames)

    for ix, specie in enumerate(pysb_model.species):
        init = sp.Float(0.0)
        for ic in pysb_model.odes.model.initials:
            if pysb.pattern.match_complex_pattern(
                ic.pattern, specie, exact=True
            ):
                # we don't want to allow expressions in initial conditions
                if ic.value in pysb_model.expressions:
                    init = pysb_model.expressions[ic.value.name].expand_expr()
                else:
                    init = ic.value

        init = _pysb_expr_to_amici(init, renames)
        ode_model.add_component(
            DifferentialState(
                symbol_with_assumptions(f"__s{ix}"),
                f"{specie}",
                init,
                xdot[ix],
            )
        )
    logger.debug("Finished Processing PySB species ")


@log_execution_time("processing PySB parameters", logger)
def _process_pysb_parameters(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    fixed_parameters: list[str],
    renames: dict[str, str],
    state_parameters: dict[str, sp.Expr] | None = None,
    expression_parameters: dict[str, sp.Expr] | None = None,
) -> None:
    """
    Converts pysb parameters into Parameters or Constants and adds them to
    the DEModel instance

    :param pysb_model:
        pysb model

    :param fixed_parameters:
       model variables excluded from sensitivity analysis

    :param ode_model:
        DEModel instance

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`

    :param state_parameters:
        Parameters to be converted to constant state variables
        (e.g., to be targets of event assignments), mapped to their
        initial values.

    :param expression_parameters:
        Parameters to be converted to expressions, mapped to their values.
    """
    state_parameters = state_parameters or {}
    expression_parameters = expression_parameters or {}
    # parameter symbol -> value at initialization
    initial_values = {}

    for par in pysb_model.parameters:
        symbol = symbol_with_assumptions(renames.get(par.name, par.name))
        if par.name in state_parameters:
            init = _pysb_expr_to_amici(state_parameters[par.name], renames)
            ode_model.add_component(
                DifferentialState(symbol, par.name, init, sp.Float(0.0))
            )
            initial_values[symbol] = init
            continue
        if par.name in expression_parameters:
            value = _pysb_expr_to_amici(
                expression_parameters[par.name], renames
            )
            ode_model.add_component(Expression(symbol, par.name, value))
            initial_values[symbol] = value
            continue

        args = [symbol, par.name]
        if par.name in fixed_parameters:
            comp = FixedParameter
            args.append(par.value)
        else:
            comp = FreeParameter
            args.append(par.value)

        ode_model.add_component(comp(*args))

    # Species initial values may depend on the converted parameters.
    #  Those must be expressed in terms of parameters only.
    if initial_values:
        for state in ode_model.states():
            if state.get_sym() in initial_values:
                continue
            state.set_val(state.get_val().xreplace(initial_values))


@log_execution_time("processing PySB expressions", logger)
def _process_pysb_expressions(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    renames: dict[str, str],
) -> set[str]:
    """
    Converts pysb expressions into Expressions and adds them to the DEModel
    instance

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`

    :return:
        The names of the added expressions.
    """
    # we no longer expand expressions here. pysb/bng guarantees that
    # they are ordered according to their dependency and we can
    # evaluate them sequentially without reordering. Important to make
    # sure that observables are processed first though.

    # we use _constant and _dynamic functions to get access to derived
    # expressions that are otherwise only accessible as private attribute
    names = set()
    for expr in pysb_model.expressions_constant(
        include_derived=True
    ) | pysb_model.expressions_dynamic(include_derived=True):
        if any(
            isinstance(symbol, pysb.Tag)
            for symbol in expr.expand_expr().free_symbols
        ):
            # we only need explicit instantiations of expressions with tags,
            # which are defined in the derived expressions. The abstract
            # expressions are not needed and lead to compilation errors so
            # we skip them.
            continue
        _add_expression(expr.name, expr.expr, ode_model, renames)
        names.add(expr.name)
    return names


def _add_expression(
    name: str,
    expr: sp.Basic,
    ode_model: DEModel,
    renames: dict[str, str],
):
    """
    Adds an expression to the ODE model

    :param name:
        name of the expression

    :param expr:
        _symbolic expression that the symbol refers to

    :param ode_model:
        see :py:func:`_process_pysb_expressions`

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`
    """
    # `name` stays the original (used as the human-readable label); only the
    # identifier is renamed
    sym_name = renames.get(name, name)
    expr = _parse_special_functions(_pysb_expr_to_amici(expr, renames))
    ode_model.add_component(
        Expression(symbol_with_assumptions(sym_name), name, expr)
    )


@log_execution_time("processing PySB observables", logger)
def _process_pysb_observables(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    renames: dict[str, str],
) -> set[str]:
    """
    Converts :class:`pysb.core.Observable` into
    :class:`DEModel.Expressions` and adds them to the DEModel instance

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`

    :return:
        The names of the added expressions.
    """
    for obs in pysb_model.observables:
        _add_expression(obs.name, obs.expand_obs(), ode_model, renames)
    return {obs.name for obs in pysb_model.observables}


@log_execution_time("processing observation model", logger)
def _process_observation_model(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    observation_model: list[MeasurementChannel],
    expression_names: set[str],
    renames: dict[str, str],
    all_names: set[str],
) -> None:
    """
    Add observables, sigmas, and log-likelihoods to the DEModel instance

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :param observation_model:
        The measurement channels, see :func:`pysb2amici`.

    :param expression_names:
        The names of the PySB observables and expressions added to the
        DEModel instance as expressions.

    :param renames:
        mapping from a PySB-chosen name to a non-colliding replacement, see
        `resolve_reserved_symbol_renames`

    :param all_names:
        names already claimed in the model so far, see `all_names` in
        `ode_model_from_pysb_importer`
    """
    local_syms = {
        name: symbol_with_assumptions(renames.get(name, name))
        for name in expression_names
        | {par.name for par in pysb_model.parameters}
    }
    # PySB components can't be named `time`, see above
    local_syms["time"] = amici_time_symbol

    y_syms = {}
    for channel in observation_model:
        if channel.id in y_syms:
            raise ValueError(
                f"Duplicate measurement channel ID {channel.id!r}."
            )
        if channel.formula is None:
            if channel.id not in expression_names:
                raise ValueError(
                    f"Measurement channel {channel.id!r} has no formula, but "
                    "there is no PySB observable or expression with that "
                    "name."
                )
        elif channel.id in local_syms:
            raise NotImplementedError(
                f"Measurement channel {channel.id!r} has a formula. For such "
                "channels, IDs that are `time` or the name of a PySB "
                "parameter, expression, or observable are currently not "
                "supported."
            )
        # The ID of a channel without formula denotes the referenced model
        #  entity, which keeps its own symbol. The observable then gets a
        #  new symbol, and its original ID is restored for the generated
        #  model.
        y_name = make_name_unique(channel.id, all_names)
        if y_name != channel.id:
            ode_model.reserved_symbol_original_ids[y_name] = channel.id
        y_syms[channel.id] = symbol_with_assumptions(y_name)
        if channel.formula is not None:
            local_syms[channel.id] = y_syms[channel.id]

    # Placeholders, so that names equal to the (renamed) model symbols, but
    #  not in `local_syms`, are not resolved.
    placeholders = {name: sp.Dummy(name) for name in local_syms}
    from_placeholders = {
        placeholders[name]: s for name, s in local_syms.items()
    }

    def sympify(expr: sp.Basic | str | float) -> sp.Expr:
        # Symbols are resolved by name, also in sympy expressions. E.g., a
        #  symbol `t` is not the model time, even if it equals
        #  `amici_time_symbol`.
        if isinstance(expr, str):
            # `t` would otherwise be the model time symbol
            expr = sympify_str(expr, {"t": sp.Symbol("t"), **placeholders})
        else:
            expr = sp.sympify(expr)
            expr = expr.xreplace(
                {
                    s: placeholders[s.name]
                    for s in expr.free_symbols
                    if s.name in placeholders
                }
            )
        unknown = {
            s.name for s in expr.free_symbols - from_placeholders.keys()
        }
        expr = expr.xreplace(from_placeholders)
        if unknown:
            raise ValueError(
                f"Unknown symbols in observation model formula {expr}: "
                f"{', '.join(sorted(unknown))}."
            )
        return _parse_special_functions(expr)

    w_defs = {w.get_sym(): w.get_val() for w in ode_model.expressions()}

    def to_observable(sigma: sp.Expr, ref: sp.Symbol, y: sp.Symbol) -> sp.Expr:
        """Express a sigma in terms of the observable.

        Inlines the PySB expressions that depend on the PySB observable or
        expression `ref` that the observable `y` is equal to, and replaces
        `ref` by `y`. Otherwise, the observable formula would later have to
        be solved for the model states, which fails for non-invertible
        formulas.
        """
        depends = {ref: True}

        def depends_on_ref(sym: sp.Symbol) -> bool:
            if sym not in depends:
                depends[sym] = sym in w_defs and any(
                    map(depends_on_ref, w_defs[sym].free_symbols)
                )
            return depends[sym]

        while subs := {
            sym: w_defs[sym]
            for sym in sigma.free_symbols
            if sym != ref and depends_on_ref(sym)
        }:
            sigma = sigma.xreplace(subs)
        return sigma.xreplace({ref: y})

    # The channels for the shared observation model processing, with
    #  formulas and sigmas already in terms of the model symbols. Converting
    #  them twice would resolve the model symbols by name again, so the
    #  shared code gets `sp.sympify`, which leaves them unchanged.
    channels = []
    for channel in observation_model:
        formula = (
            local_syms[channel.id]
            if channel.formula is None
            else sympify(channel.formula)
        )
        sigma = channel.sigma
        if sigma is not None:
            sigma = sympify(sigma)
            if formula in w_defs:
                sigma = to_observable(sigma, formula, y_syms[channel.id])
        channels.append(
            MeasurementChannel(
                str(y_syms[channel.id]),
                name=channel.name or channel.id,
                formula=formula,
                noise_distribution=channel.noise_distribution,
                sigma=sigma,
            )
        )

    symbols = {SymbolId.EVENT: {}}
    add_observables(symbols, channels, sp.sympify)
    add_log_likelihoods(
        symbols,
        channels,
        sp.sympify,
        lambda name: make_name_unique(name, all_names),
        str_symbols={str(y_syms[c.id]): c.id for c in observation_model},
    )
    _resolve_custom_noise_distributions(
        symbols,
        {y: channel_id for channel_id, y in y_syms.items()},
        {par.name: local_syms[par.name] for par in pysb_model.parameters}
        | y_syms,
    )
    for component in components_from_symbols(symbols):
        ode_model.add_component(component)


def _resolve_custom_noise_distributions(
    symbols: dict[SymbolId, dict[sp.Symbol, dict[str, Any]]],
    channel_ids: dict[sp.Symbol, str],
    llh_locals: dict[str, sp.Symbol],
) -> None:
    """Resolve the names in log-likelihoods from custom noise distributions.

    :param symbols:
        The symbol dictionary with observables, sigmas, and log-likelihoods.
    :param channel_ids:
        The measurement channel IDs by observable symbol.
    :param llh_locals:
        The symbols that names other than the channel's observable,
        measurement, and sigma may refer to, by name.
    """
    for (y, obs), sigma, llh in zip(
        symbols[SymbolId.OBSERVABLE].items(),
        symbols[SymbolId.SIGMAY],
        symbols[SymbolId.LLHY].values(),
        strict=True,
    ):
        if not callable(llh["dist"]):
            continue
        unresolved = llh["value"].free_symbols - {
            y,
            obs["measurement_symbol"],
            sigma,
        }
        if unknown := {s.name for s in unresolved} - llh_locals.keys():
            raise ValueError(
                "The custom noise distribution of measurement channel "
                f"{channel_ids[y]!r} contains symbols that are neither the "
                "channel's observable, measurement, or sigma, nor PySB "
                "parameters or measurement channel IDs: "
                f"{', '.join(sorted(unknown))}."
            )
        llh["value"] = llh["value"].xreplace(
            {s: llh_locals[s.name] for s in unresolved}
        )


@log_execution_time("computing PySB conservation laws", logger)
def _process_pysb_conservation_laws(
    pysb_model: pysb.Model,
    ode_model: DEModel,
    all_names: set[str],
    moieties: bool = True,
) -> None:
    """
    Removes species according to conservation laws to ensure that the
    jacobian has full rank

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :param all_names:
        names already claimed in the model so far, see `all_names` in
        `ode_model_from_pysb_importer`

    :param moieties:
        Whether to compute conservation laws for non-constant species.
        Otherwise, only constant species are eliminated.
    """
    conservation_laws = []
    if moieties:
        monomers_without_conservation_law = set()
        for rule in pysb_model.rules:
            monomers_without_conservation_law |= _get_unconserved_monomers(
                rule, pysb_model
            )

        monomers_without_conservation_law |= (
            _compute_monomers_with_fixed_initial_conditions(pysb_model)
        )

        cl_prototypes = _generate_cl_prototypes(
            monomers_without_conservation_law, pysb_model, ode_model
        )
        conservation_laws = _construct_conservation_from_prototypes(
            cl_prototypes, pysb_model, all_names
        )
    _add_conservation_for_constant_species(
        ode_model, conservation_laws, all_names
    )

    _flatten_conservation_laws(conservation_laws)

    for cl in conservation_laws:
        ode_model.add_conservation_law(**cl)


def _compute_monomers_with_fixed_initial_conditions(
    pysb_model: pysb.Model,
) -> set[str]:
    """
    Computes the set of monomers in a model with species that have fixed
    initial conditions

    :param pysb_model: pysb model

    :return:
        set of monomer names with fixed initial conditions
    """
    monomers_with_fixed_initial_conditions = set()

    for monomer in pysb_model.monomers:
        # check if monomer has an initial condition that is fixed (means
        # that corresponding state is constant and all conservation
        # laws are broken)
        if any(
            [
                ic.fixed  # true or false
                for ic in pysb_model.initials
                if monomer.name in extract_monomers(ic.pattern)
            ]
        ):
            monomers_with_fixed_initial_conditions |= {monomer.name}

    return monomers_with_fixed_initial_conditions


def _generate_cl_prototypes(
    excluded_monomers: Iterable[str],
    pysb_model: pysb.Model,
    ode_model: DEModel,
) -> CL_Prototype:
    """
    Constructs a dict that contains preprocessed information for the
    construction of conservation laws

    :param excluded_monomers:
        list of monomer names for which no prototypes
        should be computed

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :return:
        dict('monomer.name':{'possible_indices': ..., 'target_indices': ...}
    """
    cl_prototypes = dict()

    _compute_possible_indices(
        cl_prototypes, pysb_model, ode_model, excluded_monomers
    )
    _compute_dependency_idx(cl_prototypes)
    _compute_target_index(cl_prototypes, ode_model)

    return cl_prototypes


def _compute_possible_indices(
    cl_prototypes: CL_Prototype,
    pysb_model: pysb.Model,
    ode_model: DEModel,
    excluded_monomers: Iterable[str],
) -> None:
    """
    Computes viable choices for target_index, ie species that could be
    removed and replaced by an algebraic expression according to the
    conservation law

    :param cl_prototypes:
        dict in which possible indices will be written

    :param pysb_model:
        pysb model

    :param ode_model:
        DEModel instance

    :param excluded_monomers:
        monomers for which no conservation laws will be
        computed
    """
    for monomer in pysb_model.monomers:
        if monomer.name not in excluded_monomers:
            compartments = [
                str(mp.compartment)  # string based comparison as
                # compartments are not hashable
                for cp in pysb_model.species
                for mp in cp.monomer_patterns
                if mp.monomer.name == monomer.name
            ]

            if len(set(compartments)) > 1:
                raise ValueError(
                    "Conservation laws involving species in "
                    "multiple compartments are currently not "
                    "supported! Please run pysb2amici with "
                    "compute_conservation_laws=False"
                )
                # TODO: implement this, multiply species by the volume of
                # their respective compartment and allow total_cl to depend
                # on parameters + constants and update the respective _symbolic
                # derivative accordingly

            prototype = dict()
            prototype["possible_indices"] = [
                ix
                for ix, specie in enumerate(pysb_model.species)
                if monomer.name in extract_monomers(specie)
                and not ode_model.state_is_constant(ix)
            ]

            prototype["species_count"] = len(prototype["possible_indices"])

            if prototype["possible_indices"]:
                cl_prototypes[monomer.name] = prototype


def _compute_dependency_idx(cl_prototypes: CL_Prototype) -> None:
    """
    Compute connecting species, this allows us to efficiently compute
    whether the respective conservation law would induce a cyclic dependency.
    Adds a 'dependency_idx' field to the prototype dict that
    itself is a dict where keys correspond to indexes that, when used as
    target index yield dependencies on conservation laws of monomers in
    the respective values

    :param cl_prototypes:
        dict in which possible indices will be written
    """
    #
    for monomer_i, prototype_i in cl_prototypes.items():
        if "dependency_idx" not in prototype_i:
            prototype_i["dependency_idx"] = dict()

        for monomer_j, prototype_j in cl_prototypes.items():
            if monomer_i == monomer_j:
                continue

            if "dependency_idx" not in prototype_j:
                prototype_j["dependency_idx"] = dict()

            idx_overlap = set(prototype_i["possible_indices"]).intersection(
                set(prototype_j["possible_indices"])
            )
            if len(idx_overlap) == 0:
                continue

            for idx in idx_overlap:
                if idx not in prototype_i["dependency_idx"]:
                    prototype_i["dependency_idx"][idx] = set()

                if idx not in prototype_j["dependency_idx"]:
                    prototype_j["dependency_idx"][idx] = set()

                prototype_i["dependency_idx"][idx] |= {monomer_j}
                prototype_j["dependency_idx"][idx] |= {monomer_i}


def _compute_target_index(
    cl_prototypes: CL_Prototype, ode_model: DEModel
) -> None:
    """
    Computes the target index for every monomer

    :param cl_prototypes:
        dict that contains possible indices for every monomer

    :param ode_model:
        DEModel instance
    """
    possible_indices = list(
        set(
            list(
                itertools.chain(
                    *[
                        cl_prototypes[monomer]["possible_indices"]
                        for monomer in cl_prototypes
                    ]
                )
            )
        )
    )

    # Note: currently this function is supposed to also count appearances in
    # expressions. However, expressions are currently still empty as they
    # are also populated from conservation laws. In case there are many
    # state heavy expressions in the model (should not be the case for mass
    # action kinetics). This may lead to suboptimal results and could improved.
    # As this would require substantial code shuffling, this will only be
    # fixed if this becomes an actual problem
    appearance_counts = ode_model.get_appearance_counts(possible_indices)

    # in this initial guess we ignore the cost of having cyclic dependencies
    # between conservation laws
    for monomer in cl_prototypes:
        prototype = cl_prototypes[monomer]
        # extract monomer specific appearance counts
        prototype["appearance_counts"] = [
            appearance_counts[possible_indices.index(idx)]
            for idx in prototype["possible_indices"]
        ]
        # select target index as possible index with minimal appearance count
        if len(prototype["appearance_counts"]) == 0:
            raise RuntimeError(
                f"Failed to compute conservation law for monomer {monomer}"
            )

        idx = np.argmin(prototype["appearance_counts"])

        # remove entries from possible indices and appearance counts so we
        # do not consider them again in later iterations
        prototype["target_index"] = prototype["possible_indices"].pop(idx)
        prototype["appearance_count"] = prototype["appearance_counts"].pop(idx)

        # this is only an approximation as the effective species count
        # of other conservation laws may also be affected by the chosen
        # target index. As long as the number of unique monomers in
        # multimers has a low upper bound and the species count does not
        # vary too much across conservation laws, this approximation
        # should be fine
        prototype["fillin"] = (
            prototype["appearance_count"] * prototype["species_count"]
        )

    # we might end up with the same index for multiple monomers, so loop until
    # we have a set of unique target indices
    while not _cl_prototypes_are_valid(cl_prototypes):
        _greedy_target_index_update(cl_prototypes)


def _cl_prototypes_are_valid(cl_prototypes: CL_Prototype) -> bool:
    """
    Checks consistency of cl_prototypes by asserting that target indices
    are unique and there are no cyclic dependencies

    :param cl_prototypes:
        dict that contains dependency and target indexes for
        every monomer
    """
    # target indices are unique
    if len(cl_prototypes) != len(set(_get_target_indices(cl_prototypes))):
        return False
    # conservation law dependencies are cycle free
    if any(_cl_has_cycle(monomer, cl_prototypes) for monomer in cl_prototypes):
        return False

    return True


def _cl_has_cycle(monomer: str, cl_prototypes: CL_Prototype) -> bool:
    """
    Checks whether monomer has a conservation law that is part of a
    cyclic dependency

    :param monomer:
        name of monomer for which conservation law is to be checked

    :param cl_prototypes:
        dict that contains dependency and target indexes for every monomer

    :return:
        boolean indicating whether the conservation law is cyclic
    """

    prototype = cl_prototypes[monomer]

    if prototype["target_index"] not in prototype["dependency_idx"]:
        return False

    visited = [monomer]
    root = monomer
    return any(
        _is_in_cycle(connecting_monomer, cl_prototypes, visited, root)
        for connecting_monomer in prototype["dependency_idx"][
            prototype["target_index"]
        ]
    )


def _is_in_cycle(
    monomer: str, cl_prototypes: CL_Prototype, visited: list[str], root: str
) -> bool:
    """
    Recursively checks for cycles in conservation law dependencies via
    Depth First Search

    :param monomer:
        current location in cl dependency graph

    :param cl_prototypes:
        dict that contains dependency and target indexes for
        every monomer

    :param visited:
        history of visited monomers with conservation laws

    :param root:
        monomer at which the cycle search was started

    :return:
        boolean indicating whether the specified monomer is part of a cyclic
        conservation law

    """
    if monomer == root:
        return True  # we found a cycle and root is part of it

    if monomer in visited:
        return False  # we found a cycle but root is not part of it

    visited.append(monomer)

    prototype = cl_prototypes[monomer]

    if prototype["target_index"] not in prototype["dependency_idx"]:
        return False

    return any(
        _is_in_cycle(connecting_monomer, cl_prototypes, visited, root)
        for connecting_monomer in prototype["dependency_idx"][
            prototype["target_index"]
        ]
    )


def _greedy_target_index_update(cl_prototypes: CL_Prototype) -> None:
    """
    Computes unique target indices for conservation laws from possible
    indices  such that expected fill in in _symbolic derivatives is minimized

    :param cl_prototypes:
        dict that contains possible indices and non-unique target indices
        for every monomer
    """

    target_indices = _get_target_indices(cl_prototypes)

    for monomer, prototype in cl_prototypes.items():
        if target_indices.count(
            prototype["target_index"]
        ) > 1 or _cl_has_cycle(monomer, cl_prototypes):
            # compute how much fillin the next best target_index would yield

            # we exclude already existing target indices to avoid that
            # updating the target index removes uniqueness from already unique
            # target indices, this may slightly reduce chances of finding a
            # solution but prevents infinite loops
            for target_index in list(set(target_indices)):
                try:
                    local_idx = prototype["possible_indices"].index(
                        target_index
                    )
                except ValueError:
                    local_idx = None

                if local_idx:
                    del prototype["possible_indices"][local_idx]
                    del prototype["appearance_counts"][local_idx]

            if len(prototype["possible_indices"]) == 0:
                prototype["diff_fillin"] = -1
                continue

            idx = np.argmin(prototype["appearance_counts"])

            prototype["local_index"] = idx
            prototype["alternate_target_index"] = prototype[
                "possible_indices"
            ][idx]
            prototype["alternate_appearance_count"] = prototype[
                "appearance_counts"
            ][idx]

            prototype["alternate_fillin"] = (
                prototype["alternate_appearance_count"]
                * prototype["species_count"]
            )

            prototype["diff_fillin"] = (
                prototype["alternate_fillin"] - prototype["fillin"]
            )
        else:
            prototype["diff_fillin"] = -1

    if all(
        prototype["diff_fillin"] == -1 for prototype in cl_prototypes.values()
    ):
        raise RuntimeError(
            "Could not compute a valid set of conservation "
            "laws for this model!"
        )

    # this puts prototypes with high diff_fillin last
    cl_prototypes = sorted(
        cl_prototypes.items(), key=lambda kv: kv[1]["diff_fillin"]
    )
    cl_prototypes = {proto[0]: proto[1] for proto in cl_prototypes}

    for monomer in cl_prototypes:
        prototype = cl_prototypes[monomer]
        # we check that we
        # A) have an alternative index computed, i.e. that
        # that monomer originally had a non-unique target_index
        # B) that the target_index still is not unique or part of a cyclic
        # dependency. due to the sorting, this will always be the monomer
        # with the highest diff_fillin (note that the target index counts
        # are recomputed on the fly)

        if prototype["diff_fillin"] > -1 and (
            _get_target_indices(cl_prototypes).count(prototype["target_index"])
            > 1
            or _cl_has_cycle(monomer, cl_prototypes)
        ):
            prototype["fillin"] = prototype["alternate_fillin"]
            prototype["target_index"] = prototype["alternate_target_index"]
            prototype["appearance_count"] = prototype[
                "alternate_appearance_count"
            ]

            del prototype["possible_indices"][prototype["local_index"]]
            del prototype["appearance_counts"][prototype["local_index"]]


def _get_target_indices(cl_prototypes: CL_Prototype) -> list[list[int]]:
    """
    Computes the list target indices for the current
    conservation law prototype

    :param cl_prototypes:
        dict that contains target indices for every monomer

    :return:
        List of lists of target indices
    """
    return [prototype["target_index"] for prototype in cl_prototypes.values()]


def _construct_conservation_from_prototypes(
    cl_prototypes: CL_Prototype,
    pysb_model: pysb.Model,
    all_names: set[str],
) -> list[ConservationLaw]:
    """
    Computes the algebraic expression for the total amount of a given
    monomer

    :param cl_prototypes:
        see return of :func:`_generate_cl_prototypes`

    :param pysb_model:
        pysb model

    :param all_names:
        names already claimed in the model so far, see `all_names` in
        `ode_model_from_pysb_importer`

    :return:
        list of dicts describing conservation laws
    """
    conservation_laws = []
    for monomer_name in cl_prototypes:
        target_index = cl_prototypes[monomer_name]["target_index"]
        coefficients = dict()

        for ix, specie in enumerate(pysb_model.species):
            count = extract_monomers(specie).count(monomer_name)
            if count > 0:
                coefficients[symbol_with_assumptions(f"__s{ix}")] = count

        conservation_laws.append(
            {
                "state": symbol_with_assumptions(f"__s{target_index}"),
                "total_abundance": symbol_with_assumptions(
                    make_name_unique(f"tcl_s{target_index}", all_names)
                ),
                "coefficients": coefficients,
            }
        )

    return conservation_laws


def _add_conservation_for_constant_species(
    ode_model: DEModel,
    conservation_laws: list[ConservationLaw],
    all_names: set[str],
) -> None:
    """
    Computes the algebraic expression for the total amount of a given
    monomer

    :param ode_model:
        DEModel instance to which the conservation laws will be added

    :param conservation_laws:
        see return of :func:`_construct_conservation_from_prototypes`

    :param all_names:
        names already claimed in the model so far, see `all_names` in
        `ode_model_from_pysb_importer`

    """

    for ix in range(ode_model.num_states_rdata()):
        if ode_model.state_is_eliminable_constant(ix):
            conservation_laws.append(
                {
                    "state": symbol_with_assumptions(f"__s{ix}"),
                    "total_abundance": symbol_with_assumptions(
                        make_name_unique(f"tcl_s{ix}", all_names)
                    ),
                    "coefficients": {
                        symbol_with_assumptions(f"__s{ix}"): sp.Integer(1)
                    },
                }
            )


def _flatten_conservation_laws(
    conservation_laws: list[ConservationLaw],
) -> None:
    """
    Flatten the conservation laws such that the state_expr not longer
    depend on any states that are replaced by conservation laws

    :param conservation_laws:
        see return of :func:`_construct_conservation_from_prototypes`
    """
    conservation_law_subs = _get_conservation_law_subs(conservation_laws)

    while conservation_law_subs:
        for cl in conservation_laws:
            # only update if we changed something
            if any(
                _apply_conseration_law_sub(cl, sub)
                for sub in conservation_law_subs
            ):
                conservation_law_subs = _get_conservation_law_subs(
                    conservation_laws
                )


def _apply_conseration_law_sub(
    cl: ConservationLaw, sub: tuple[sp.Symbol, ConservationLaw]
) -> bool:
    """
    Applies a substitution to a conservation law by replacing the
    coefficient of the state of the

    :param cl:
        conservation law

    :param sub:
        substitution to apply, tuple of (state to be replaced, conservation
        law)

    :return: boolean flag indicating whether the substitution was applied
    """
    if not _state_in_cl_formula(sub[0], cl):
        return False

    coeff = cl["coefficients"].pop(sub[0], 0.0)
    # x_j = T/b_j - sum_{i≠j}(x_i * b_i) / b_j
    # don't need to account for totals here as we can simply
    # absorb that into the new total
    for k, v in sub[1].items():
        if k == sub[0]:
            continue
        update = -coeff * v / sub[1][sub[0]]

        if k in cl["coefficients"]:
            cl["coefficients"][k] += update
        else:
            cl["coefficients"][k] = update

    return True


def _state_in_cl_formula(state: sp.Symbol, cl: ConservationLaw) -> bool:
    """
    Checks whether state appears in the formula the provided cl

    :param state:
        state

    :param cl:
        conservation law

    :return:
        boolean indicator
    """
    if cl["state"] == state:
        return False

    return cl["coefficients"].get(state, 0.0) != 0.0


def _get_conservation_law_subs(
    conservation_laws: list[ConservationLaw],
) -> list[tuple[sp.Symbol, dict[sp.Symbol, sp.Expr]]]:
    """
    Computes a list of (state, coeffs) tuples for conservation laws that still
    appear in other conservation laws

    :param conservation_laws:
        see return of :func:`_flatten_conservation_laws`

    :return:
        list of tuples containing substitution rules to be used with sympy
        subs
    """
    return [
        (cl["state"], cl["coefficients"])
        for cl in conservation_laws
        if any(
            _state_in_cl_formula(cl["state"], other_cl)
            for other_cl in conservation_laws
        )
    ]


def has_fixed_parameter_ic(
    specie: pysb.core.ComplexPattern,
    pysb_model: pysb.Model,
    ode_model: DEModel,
) -> bool:
    """
    Wrapper to interface
    :meth:`de_export.DEModel.state_has_fixed_parameter_initial_condition`
    from a pysb specie/model arguments

    :param specie:
        pysb species

    :param pysb_model:
        pysb model

    :param ode_model:
        ODE model

    :return:
        ``False`` if the species does not have an initial condition at all.
        Otherwise the return value of
        :meth:`de_export.DEModel.state_has_fixed_parameter_initial_condition`
    """
    # ComplexPatterns are not hashable, so we have to compare by string
    ic_index = next(
        (
            ic
            for ic, condition in enumerate(pysb_model.initials)
            if pysb.pattern.match_complex_pattern(
                condition[0], specie, exact=True
            )
        ),
        None,
    )
    if ic_index is None:
        return False
    else:
        return ode_model.state_has_fixed_parameter_initial_condition(ic_index)


def extract_monomers(
    complex_patterns: pysb.ComplexPattern | list[pysb.ComplexPattern],
) -> list[str]:
    """
    Constructs a list of monomer names contained in complex patterns.
    Multiplicity of names corresponds to the stoichiometry in the complex.

    :param complex_patterns:
        (list of) complex pattern(s)

    :return:
        list of monomer names
    """
    if not isinstance(complex_patterns, list):
        complex_patterns = [complex_patterns]
    return [
        mp.monomer.name
        for cp in complex_patterns
        if cp is not None
        for mp in cp.monomer_patterns
    ]


def _get_unconserved_monomers(
    rule: pysb.Rule, pysb_model: pysb.Model
) -> set[str]:
    """
    Constructs the set of monomer names for which the specified rule changes
    the stoichiometry of the monomer in the specified model.

    :param rule:
        the pysb rule

    :param pysb_model:
        pysb model

    :return:
        set of monomer names for which the stoichiometry is not conserved
    """
    unconserved_monomers = set()

    if (
        not rule.delete_molecules
        and len(rule.product_pattern.complex_patterns) == 0
    ):
        # if delete_molecules is not True but we have a degradation rule,
        # we have to actually go through the reactions that are created by
        # the rule
        for reaction in [
            r for r in pysb_model.reactions if rule.name in r["rule"]
        ]:
            unconserved_monomers |= _get_changed_stoichiometries(
                [pysb_model.species[ix] for ix in reaction["reactants"]],
                [pysb_model.species[ix] for ix in reaction["products"]],
            )
    else:
        # otherwise we can simply extract all information for the rule
        # itself, which is computationally much more efficient
        unconserved_monomers |= _get_changed_stoichiometries(
            rule.reactant_pattern.complex_patterns,
            rule.product_pattern.complex_patterns,
        )

    return unconserved_monomers


def _get_changed_stoichiometries(
    reactants: pysb.ComplexPattern | list[pysb.ComplexPattern],
    products: pysb.ComplexPattern | list[pysb.ComplexPattern],
) -> set[str]:
    """
    Constructs the set of monomer names which have different
    stoichiometries in reactants and products.

    :param reactants:
        (list of) complex pattern(s)
    :param products:
        (list of) complex pattern(s)

    :returns:
        set of monomer name for which the stoichiometry changed
    """

    changed_stoichiometries = set()

    reactant_monomers = extract_monomers(reactants)

    product_monomers = extract_monomers(products)

    for monomer in set(reactant_monomers + product_monomers):
        if reactant_monomers.count(monomer) != product_monomers.count(monomer):
            changed_stoichiometries.add(monomer)

    return changed_stoichiometries


def pysb_model_from_path(pysb_model_file: str | Path) -> pysb.Model:
    """
    Load a PySB model module and return the :class:`pysb.core.Model` instance.

    :param pysb_model_file: Full or relative path to the PySB model module
    :return: The pysb Model instance
    """

    pysb_model_module_name = os.path.splitext(
        os.path.split(pysb_model_file)[-1]
    )[0]

    import importlib.util

    spec = importlib.util.spec_from_file_location(
        pysb_model_module_name, pysb_model_file
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[pysb_model_module_name] = module
    spec.loader.exec_module(module)

    return module.model
