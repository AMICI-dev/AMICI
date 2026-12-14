"""Various helper functions for working with PEtab problems."""

import os
import re
import warnings
from pathlib import Path
from typing import TYPE_CHECKING

import libsbml
import pandas as pd
import petab.v1 as petab
from petab.v1.C import PREEQUILIBRATION_CONDITION_ID, SIMULATION_CONDITION_ID
from petab.v1.models import MODEL_TYPE_PYSB, MODEL_TYPE_SBML

try:
    # TODO: remove together with support for libpetab-python <= 0.11
    #  (removed in https://github.com/PEtab-dev/libpetab-python/pull/524)
    from petab.v1.mapping import resolve_mapping as _resolve_mapping
except ImportError:
    _resolve_mapping = None

if TYPE_CHECKING:
    pysb = None


def _get_mapping_df(petab_problem: petab.Problem) -> pd.DataFrame | None:
    """Get the mapping table of a PEtab v1 problem, if any.

    Only libpetab-python <= 0.11 sets :attr:`petab.v1.Problem.mapping_df`,
    when loading a PEtab v2 YAML file into a :class:`petab.v1.Problem`.
    Mapping tables are not part of PEtab v1, and their support is deprecated.
    """
    mapping_df = getattr(petab_problem, "mapping_df", None)
    if mapping_df is None:
        return None
    if _resolve_mapping is None:
        raise NotImplementedError(
            "Mapping tables are not supported for PEtab v1 problems with "
            "this libpetab-python version. Use the PEtab v2 import."
        )
    return mapping_df


def _warn_if_mapping_df(petab_problem: petab.Problem) -> None:
    """Warn about the deprecated mapping table support for PEtab v1."""
    if _get_mapping_df(petab_problem) is not None:
        warnings.warn(
            "Support for mapping tables in PEtab v1 problems is deprecated "
            "and will be removed in a future AMICI version, together with "
            "support for libpetab-python <= 0.11. "
            "Use the PEtab v2 import instead.",
            DeprecationWarning,
            # attribute the warning to the first caller outside of amici
            skip_file_prefixes=(str(Path(__file__).parents[3]) + os.sep,),
        )


def _resolve_mapping_v1(petab_problem: petab.Problem, element_id: str) -> str:
    """Resolve a PEtab entity ID via the problem's mapping table, if any."""
    if (mapping_df := _get_mapping_df(petab_problem)) is None:
        return element_id
    return _resolve_mapping(mapping_df, element_id)


def get_states_in_condition_table(
    petab_problem: petab.Problem,
    condition: dict | pd.Series = None,
    return_patterns: bool = False,
) -> dict[str, tuple[float | str | None, float | str | None]]:
    """Get states and their initial condition as specified in the condition table.

    Returns: Dictionary: ``stateId -> (initial condition simulation, initial condition preequilibration)``
    """
    if petab_problem.model.type_id not in (MODEL_TYPE_SBML, MODEL_TYPE_PYSB):
        raise NotImplementedError()

    species_check_fun = {
        MODEL_TYPE_SBML: lambda x: _element_is_sbml_state(
            petab_problem.model.sbml_model, x
        ),
        MODEL_TYPE_PYSB: lambda x: _element_is_pysb_pattern(
            petab_problem.model.model, x
        ),
    }[petab_problem.model.type_id]

    states = {
        _resolve_mapping_v1(petab_problem, col): (None, None)
        if condition is None
        else (
            petab_problem.condition_df.loc[
                condition[SIMULATION_CONDITION_ID], col
            ],
            petab_problem.condition_df.loc[
                condition[PREEQUILIBRATION_CONDITION_ID], col
            ]
            if PREEQUILIBRATION_CONDITION_ID in condition
            else None,
        )
        for col in petab_problem.condition_df.columns
        if species_check_fun(_resolve_mapping_v1(petab_problem, col))
    }

    if petab_problem.model.type_id == MODEL_TYPE_PYSB:
        if return_patterns:
            return states
        import pysb.pattern

        if not petab_problem.model.model.species:
            import pysb.bng

            pysb.bng.generate_equations(petab_problem.model.model)

        try:
            spm = pysb.pattern.SpeciesPatternMatcher(
                model=petab_problem.model.model
            )
        except NotImplementedError:
            raise NotImplementedError(
                "Requires https://github.com/pysb/pysb/pull/570. "
                "To use this functionality, update pysb via "
                "`pip install git+https://github.com/pysb/pysb@master`"
            )

        # expose model components as variables so we can evaluate patterns
        for c in petab_problem.model.model.components:
            globals()[c.name] = c

        states = {
            f"__s{ix}": value
            for pattern, value in states.items()
            for ix in spm.match(eval(pattern), index=True, exact=True)
        }
    return states


def _element_is_pysb_pattern(model: "pysb.Model", element: str) -> bool:
    """Check if element is a pysb pattern"""
    if match := re.match(r"[a-zA-Z_][\w_]*\(", element):
        return match[0][:-1] in [m.name for m in model.monomers]
    return False


def _element_is_sbml_state(sbml_model: libsbml.Model, sbml_id: str) -> bool:
    """Does the element with ID `sbml_id` correspond to a state variable?"""
    if sbml_model.getCompartment(sbml_id) is not None:
        return True
    if sbml_model.getSpecies(sbml_id) is not None:
        return True
    if (
        rule := sbml_model.getRuleByVariable(sbml_id)
    ) is not None and rule.getTypeCode() == libsbml.SBML_RATE_RULE:
        return True

    return False
