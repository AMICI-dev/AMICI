"""
PySB-PEtab Import
-----------------
Import a model in the PySB-adapted :mod:`petab`
(https://github.com/PEtab-dev/PEtab) format into AMICI.

.. deprecated::
    PEtab v1 does not support PySB models. Use the PEtab v2 importer
    (:class:`amici.importers.petab.PetabImporter`) instead.
"""

import logging
import re
import warnings
from pathlib import Path

import petab.v1 as petab
import pysb
import pysb.bng
import sympy as sp
from petab.v1.C import (
    CONDITION_NAME,
    NOISE_FORMULA,
    OBSERVABLE_FORMULA,
)
from petab.v2.math import petab_math_str, sympify_petab
from petab.v2.models.pysb_model import PySBModel

import amici
from amici.importers.utils import MeasurementChannel
from amici.logging import get_logger, log_execution_time, set_log_level

from . import PREEQ_INDICATOR_ID
from ._import_helpers import (
    get_fixed_parameters,
    petab_noise_distribution_to_amici,
)
from ._util import (
    _resolve_mapping_v1,
    _warn_if_mapping_df,
    get_states_in_condition_table,
)

logger = get_logger(__name__, logging.WARNING)


def _add_observation_model(
    pysb_model: pysb.Model, petab_problem: petab.Problem, jax: bool = False
):
    """Extend PySB model by observation model as defined in the PEtab
    observables table"""

    # add any required output parameters
    local_syms = {
        sp.Symbol.__str__(comp): comp
        for comp in pysb_model.components
        if isinstance(comp, sp.Symbol)
    }

    def _sympify(formula: str) -> sp.Expr:
        """Parse a PEtab math expression, resolving any identifiers that
        are already known PySB components to those exact objects (as
        ``sympy.sympify(..., locals=local_syms)`` would)."""
        sym = sympify_petab(formula)
        return sym.subs(
            {
                s: local_syms[s.name]
                for s in sym.free_symbols
                if s.name in local_syms
            }
        )

    obs_df = petab_problem.observable_df.copy()
    for col, placeholder_pattern in (
        (OBSERVABLE_FORMULA, r"^(observableParameter\d+)_\w+$"),
        (NOISE_FORMULA, r"^(noiseParameter\d+)_\w+$"),
    ):
        for ir, formula in petab_problem.observable_df[col].items():
            if not isinstance(formula, str):
                continue

            changed_formula = False
            sym = _sympify(formula)
            # sorted for deterministic parameter order
            for s in sorted(sym.free_symbols, key=str):
                if not isinstance(s, pysb.Component):
                    if jax:
                        name = re.sub(placeholder_pattern, r"\1", str(s))
                    else:
                        name = str(s)
                    p = pysb.Parameter(name, 1.0)
                    pysb_model.add_component(p)

                    # placeholders for multiple observables are mapped to the same symbol, so only add to local_syms
                    # when necessary
                    if name not in local_syms:
                        local_syms[name] = p

                    # replace placeholder with parameter
                    if jax and name != str(s):
                        changed_formula = True
                        sym = sym.subs(s, local_syms[name])

            # update forum
            if jax and changed_formula:
                obs_df.at[ir, col] = (
                    sym.name
                    if isinstance(sym, sp.Symbol)
                    else petab_math_str(sym)
                )

    # add observables and sigmas to pysb model
    for observable_id, observable_formula, noise_formula in zip(
        obs_df.index,
        obs_df[OBSERVABLE_FORMULA],
        obs_df[NOISE_FORMULA],
        strict=True,
    ):
        obs_symbol = _sympify(observable_formula)
        if observable_id in pysb_model.expressions.keys():
            obs_expr = pysb_model.expressions[observable_id]
        else:
            obs_expr = pysb.Expression(observable_id, obs_symbol)
            pysb_model.add_component(obs_expr)
        local_syms[observable_id] = obs_expr

        sigma_id = f"{observable_id}_sigma"
        sigma_symbol = _sympify(noise_formula)
        sigma_expr = pysb.Expression(sigma_id, sigma_symbol)
        pysb_model.add_component(sigma_expr)
        local_syms[sigma_id] = sigma_expr


def _add_initialization_variables(
    pysb_model: pysb.Model, petab_problem: petab.Problem
):
    """Add initialization variables to the PySB model to support initial
    conditions specified in the PEtab condition table.

    To parameterize initial states, we currently need initial assignments.
    If they occur in the condition table, we create a new parameter
    initial_${speciesID}. Feels dirty and should be changed (see also #924).
    """

    initial_states = get_states_in_condition_table(petab_problem)
    fixed_parameters = []
    if initial_states:
        # add preequilibration indicator variable
        # NOTE: would only be required if we actually have preequilibration
        #  adding it anyways. can be optimized-out later
        if PREEQ_INDICATOR_ID in [c.name for c in pysb_model.components]:
            raise AssertionError(
                "Model already has a component with ID "
                f"{PREEQ_INDICATOR_ID}. Cannot handle "
                "species and compartments in condition table "
                "then."
            )
        preeq_indicator = pysb.Parameter(PREEQ_INDICATOR_ID)
        pysb_model.add_component(preeq_indicator)
        # Can only reset parameters after preequilibration if they are fixed.
        fixed_parameters.append(PREEQ_INDICATOR_ID)
        logger.debug(
            f"Adding preequilibration indicator constant {PREEQ_INDICATOR_ID}"
        )
    logger.debug(f"Adding initial assignments for {initial_states.keys()}")

    for assignee_id in initial_states:
        init_par_id_preeq = f"initial_{assignee_id}_preeq"
        init_par_id_sim = f"initial_{assignee_id}_sim"
        for init_par_id in [init_par_id_preeq, init_par_id_sim]:
            if init_par_id in [c.name for c in pysb_model.components]:
                raise ValueError(
                    "Cannot create parameter for initial assignment "
                    f"for {assignee_id} because an entity named "
                    f"{init_par_id} exists already in the model."
                )
            p = pysb.Parameter(init_par_id)
            pysb_model.add_component(p)

        species_idx = int(re.match(r"__s(\d+)$", assignee_id)[1])
        # use original model here since that's what was used to generate
        # the ids in initial_states
        species_pattern = petab_problem.model.model.species[species_idx]

        # species pattern comes from the _original_ model, but we only want
        # to modify pysb_model, so we have to reconstitute the pattern using
        # pysb_model
        for c in pysb_model.components:
            globals()[c.name] = c
        species_pattern = pysb.as_complex_pattern(eval(str(species_pattern)))

        from pysb.pattern import match_complex_pattern

        formula = pysb.Expression(
            f"initial_{assignee_id}_formula",
            preeq_indicator * pysb_model.parameters[init_par_id_preeq]
            + (1 - preeq_indicator) * pysb_model.parameters[init_par_id_sim],
        )
        pysb_model.add_component(formula)

        for initial in pysb_model.initials:
            if match_complex_pattern(
                initial.pattern, species_pattern, exact=True
            ):
                logger.debug(
                    "The PySB model has an initial defined for species "
                    f"{assignee_id}, but this species  also has an initial "
                    "value defined in the PEtab  condition table. The SBML "
                    "initial assignment will be overwritten to handle "
                    "preequilibration and  initial values specified by the "
                    "PEtab problem."
                )
                initial.value = formula
                break
        else:
            # No initial in the pysb model, so add one
            init = pysb.Initial(species_pattern, formula)
            pysb_model.add_component(init)

    return fixed_parameters


@log_execution_time("Importing PEtab model", logger)
def import_model_pysb(
    petab_problem: petab.Problem,
    output_dir: str | Path | None = None,
    verbose: bool | int | None = True,
    model_name: str | None = None,
    jax: bool = False,
    **kwargs,
) -> None:
    """
    Create AMICI model from PySB-PEtab problem

    :param petab_problem:
        PySB PEtab problem

    :param output_dir:
        Directory to write the model code to. Will be created if doesn't
        exist. Defaults to current directory.

    :param verbose:
        Print/log extra information.

    :param model_name:
        Name of the generated model module

    :param jax:
        Whether to generate JAX code instead of C++ code.

    :param kwargs:
        Additional keyword arguments to be passed to
        :func:`amici.importers.pysb.pysb2amici`.

    .. deprecated::
        PEtab v1 does not support PySB models. Use the PEtab v2 importer
        (:class:`amici.importers.petab.PetabImporter`) instead.
    """
    _warn_if_mapping_df(petab_problem)
    warnings.warn(
        "Importing PySB-based PEtab v1 problems is deprecated, since PEtab "
        "v1 does not support PySB models. Use the PEtab v2 importer "
        "(`amici.importers.petab.PetabImporter`) instead.",
        DeprecationWarning,
        # attribute the warning to the first caller outside of amici
        skip_file_prefixes=(str(Path(amici.__file__).parent),),
    )
    set_log_level(logger, verbose)

    logger.info("Importing model ...")

    if not isinstance(petab_problem.model, PySBModel):
        raise ValueError("Not a PySB model")

    # need to create a copy here as we don't want to modify the original
    pysb.SelfExporter.cleanup()
    og_export = pysb.SelfExporter.do_export
    pysb.SelfExporter.do_export = False
    pysb_model = pysb.Model(
        base=petab_problem.model.model,
        name=petab_problem.model.model_id,
    )

    _add_observation_model(pysb_model, petab_problem, jax)
    # generate species for the _original_ model
    pysb.bng.generate_equations(petab_problem.model.model)
    fixed_parameters = _add_initialization_variables(pysb_model, petab_problem)
    pysb.SelfExporter.do_export = og_export

    # check condition table for supported features, important to use pysb_model
    # here, as we want to also cover output parameters
    model_parameters = [p.name for p in pysb_model.parameters]
    condition_species_parameters = get_states_in_condition_table(
        petab_problem, return_patterns=True
    )
    for x in petab_problem.condition_df.columns:
        if x == CONDITION_NAME:
            continue

        x = _resolve_mapping_v1(petab_problem, x)

        # parameters
        if x in model_parameters:
            continue

        # species/pattern
        if x in condition_species_parameters:
            continue

        raise NotImplementedError(
            "For PySB PEtab import, only model parameters and species, but "
            "not compartments are allowed in the condition table. Offending "
            f"column: {x}"
        )

    fixed_parameters = get_fixed_parameters(petab_problem) + fixed_parameters

    if petab_problem.observable_df is None:
        observation_model = []
    else:
        observation_model = [
            MeasurementChannel(
                id_=observable.name,
                sigma=f"{observable.name}_sigma",
                noise_distribution=petab_noise_distribution_to_amici(
                    observable
                ),
            )
            for _, observable in petab_problem.observable_df.iterrows()
        ]

    if jax:
        from amici.importers.pysb import pysb2jax

        pysb2jax(
            model=pysb_model,
            output_dir=output_dir,
            model_name=model_name,
            verbose=True,
            observation_model=observation_model,
            **kwargs,
        )
        return
    else:
        from amici.importers.pysb import pysb2amici

        pysb2amici(
            model=pysb_model,
            output_dir=output_dir,
            model_name=model_name,
            verbose=True,
            fixed_parameters=fixed_parameters,
            observation_model=observation_model,
            **kwargs,
        )
