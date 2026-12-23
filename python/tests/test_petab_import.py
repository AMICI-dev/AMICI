"""Tests related to amici.petab_import"""

import libsbml
import pandas as pd
import pytest
import sympy as sp
from amici.constants import SymbolId
from amici.importers.antimony import antimony2sbml
from amici.testing import skip_on_valgrind

petab = pytest.importorskip("petab.v1", reason="Missing petab")

from amici.importers.petab.v1 import import_petab_problem
from amici.importers.petab.v1._sbml_import import (
    _get_fixed_parameters_sbml,
    _get_parameters_with_replaced_ia,
    import_model_sbml,
)
from amici.importers.petab.v1._util import (
    _resolve_mapping,
    get_states_in_condition_table,
)
from amici.sim.sundials.petab.v1 import RDATAS, simulate_petab
from amici.sim.sundials.petab.v1._parameter_mapping import (
    create_parameter_mapping,
)
from petab.v1.models.sbml_model import SbmlModel


@pytest.fixture
def simple_sbml_model():
    """Create a basic SBML model for test_get_fixed_parameters"""

    document = libsbml.SBMLDocument(3, 1)
    model = document.createModel()
    model.setId("simple_sbml_model")
    model.setTimeUnits("second")
    model.setExtentUnits("mole")
    model.setSubstanceUnits("mole")

    for par_idx in range(1, 6):
        p = model.createParameter()
        p.setId(f"p{par_idx}")
        p.setValue(par_idx)

    c = model.createCompartment()
    c.setId("c1")

    s = model.createSpecies()
    s.setId("x1")
    s.setConstant(True)
    s.setInitialConcentration(1.0)
    s.setCompartment(c.getId())

    return document, model


@pytest.fixture()
def get_fixed_parameters_model():
    """Create test SBML model for test_get_fixed_parameters"""
    ant_model = """
    p1 = 1
    p2 = 2
    p3 = 3
    p4 = 4
    p5 = 5
    p6 = 3^2
    p7 = p6
    p8 = 8
    p8' = 1
    p9 := p8
    """

    sbml_str = antimony2sbml(ant_model)
    sbml_doc = libsbml.SBMLReader().readSBMLFromString(sbml_str)
    return sbml_doc, sbml_doc.getModel()


@skip_on_valgrind
def test_get_fixed_parameters(get_fixed_parameters_model):
    """Check for correct identification of fixed parameters:

    p1: fixed (via condition table)
    p2: (so far) not fixed (parametric override in condition table)
    p3: fixed (via parameter table `estimate=0`)
    p4: not fixed (via parameter table `estimate=1`)
    p5: fixed (implicitly, because not listed as estimated)
    p6: fixed (implicitly, because not listed as estimated
        initial assignment is a number)
    p7: not fixed (initial assignment is not a number)
    p8: not fixed (rate rule target)
    p9: not fixed (assignment rule target)
    """

    sbml_doc, sbml_model = get_fixed_parameters_model
    condition_df = petab.get_condition_df(
        pd.DataFrame(
            {
                petab.CONDITION_ID: ["condition0"],
                "p1": [1.0],
                "p2": ["p1"],
            }
        )
    )
    parameter_df = petab.get_parameter_df(
        pd.DataFrame(
            {petab.PARAMETER_ID: ["p3", "p4"], petab.ESTIMATE: [0, 1]}
        )
    )
    print(condition_df)
    print(parameter_df)
    petab_problem = petab.Problem(
        model=SbmlModel(sbml_model),
        parameter_df=parameter_df,
        condition_df=condition_df,
    )
    assert set(_get_fixed_parameters_sbml(petab_problem)) == {
        "p1",
        "p3",
        "p5",
        "p6",
    }

    assert set(
        _get_fixed_parameters_sbml(
            petab_problem, non_estimated_parameters_as_constants=False
        )
    ) == {"p1", "p5", "p6"}


@skip_on_valgrind
def test_petab_values_replace_initial_assignments(
    get_fixed_parameters_model, tempdir
):
    """PEtab v1 condition table and parameter table values of parameters
    replace their initial assignments."""
    _, sbml_model = get_fixed_parameters_model
    assert sbml_model.getInitialAssignmentBySymbol("p7") is not None

    def create_problem(condition_df, fixed_parameters=None, **kwargs):
        # `p1` is estimated, `fixed_parameters` maps IDs to nominal values
        fixed_parameters = fixed_parameters or {}
        return petab.Problem(
            model=SbmlModel(sbml_model),
            condition_df=petab.get_condition_df(condition_df),
            parameter_df=petab.get_parameter_df(
                pd.DataFrame(
                    {
                        petab.PARAMETER_ID: ["p1", *fixed_parameters],
                        petab.ESTIMATE: [1] + [0] * len(fixed_parameters),
                        petab.NOMINAL_VALUE: [1.0, *fixed_parameters.values()],
                        petab.PARAMETER_SCALE: petab.LIN,
                        petab.LOWER_BOUND: 0.1,
                        petab.UPPER_BOUND: 10.0,
                    }
                )
            ),
            observable_df=petab.get_observable_df(
                pd.DataFrame(
                    {
                        petab.OBSERVABLE_ID: ["obs_p7"],
                        petab.OBSERVABLE_FORMULA: ["p7"],
                        petab.NOISE_FORMULA: [1.0],
                    }
                )
            ),
            **kwargs,
        )

    # parametric override with an estimated parameter
    problem = create_problem(
        pd.DataFrame({petab.CONDITION_ID: ["c0", "c1"], "p7": [2.0, "p1"]})
    )
    assert _get_parameters_with_replaced_ia(problem) == {"p7": None}
    assert "p7" not in _get_fixed_parameters_sbml(problem)

    # NaN would refer to the model value
    problem = create_problem(
        pd.DataFrame(
            {petab.CONDITION_ID: ["c0", "c1"], "p7": [2.0, float("nan")]}
        )
    )
    with pytest.raises(NotImplementedError, match="p7"):
        _get_parameters_with_replaced_ia(problem)

    # only NaN: the initial assignment applies in all conditions
    problem = create_problem(
        pd.DataFrame(
            {petab.CONDITION_ID: ["c0", "c1"], "p7": [float("nan")] * 2}
        )
    )
    assert _get_parameters_with_replaced_ia(problem) == {}
    assert "p7" not in _get_fixed_parameters_sbml(problem)

    # NaN is fine for numeric initial assignments: they are kept
    problem = create_problem(
        pd.DataFrame(
            {petab.CONDITION_ID: ["c0", "c1"], "p6": [2.0, float("nan")]}
        )
    )
    assert _get_parameters_with_replaced_ia(problem) == {}
    assert "p6" in _get_fixed_parameters_sbml(problem)

    # fixed in the parameter table
    problem = create_problem(
        pd.DataFrame({petab.CONDITION_ID: ["c0"]}),
        fixed_parameters={"p7": 5.0},
    )
    assert _get_parameters_with_replaced_ia(problem) == {"p7": 5.0}
    assert "p7" in _get_fixed_parameters_sbml(problem)

    # numeric condition table overrides are used, and parameter table values
    #  become the model's parameter values
    problem = create_problem(
        pd.DataFrame({petab.CONDITION_ID: ["c0", "c1"], "p7": [2.0, 3.0]}),
        fixed_parameters={"p6": 4.0},
        measurement_df=petab.get_measurement_df(
            pd.DataFrame(
                {
                    petab.OBSERVABLE_ID: ["obs_p7"] * 2,
                    petab.SIMULATION_CONDITION_ID: ["c0", "c1"],
                    petab.TIME: [1.0] * 2,
                    petab.MEASUREMENT: [0.0] * 2,
                }
            )
        ),
    )
    assert _get_parameters_with_replaced_ia(problem) == {"p6": 4.0, "p7": None}
    assert {"p6", "p7"} <= set(_get_fixed_parameters_sbml(problem))
    amici_model = import_petab_problem(
        problem,
        output_dir=tempdir,
        model_name="petab_ia_replaced",
        generate_sensitivity_code=False,
    )
    assert "p7" in amici_model.get_fixed_parameter_ids()
    assert "p7" not in amici_model.get_expression_ids()
    assert amici_model.get_fixed_parameter_by_id("p6") == 4.0
    # the input model is unchanged
    assert sbml_model.getInitialAssignmentBySymbol("p7") is not None
    rdatas = simulate_petab(petab_problem=problem, amici_model=amici_model)[
        RDATAS
    ]
    assert [rdata.y[0, 0] for rdata in rdatas] == [2.0, 3.0]


@skip_on_valgrind
def test_default_output_parameters(simple_sbml_model, tempdir):
    sbml_doc, sbml_model = simple_sbml_model
    condition_df = petab.get_condition_df(
        pd.DataFrame(
            {
                petab.CONDITION_ID: ["condition0"],
            }
        )
    )
    parameter_df = petab.get_parameter_df(
        pd.DataFrame({petab.PARAMETER_ID: [], petab.ESTIMATE: []})
    )
    observable_df = petab.get_observable_df(
        pd.DataFrame(
            {
                petab.OBSERVABLE_ID: ["obs1"],
                petab.OBSERVABLE_FORMULA: ["observableParameter1_obs1"],
                petab.NOISE_FORMULA: [1],
            }
        )
    )
    petab_problem = petab.Problem(
        model=SbmlModel(sbml_model),
        parameter_df=parameter_df,
        condition_df=condition_df,
        observable_df=observable_df,
    )

    sbml_importer = import_model_sbml(
        petab_problem=petab_problem,
        output_parameter_defaults={"observableParameter1_obs1": 1.0},
        compile=False,
        output_dir=tempdir,
    )
    assert (
        1.0
        == sbml_importer.sbml_model.getParameter(
            "observableParameter1_obs1"
        ).getValue()
    )

    with pytest.raises(ValueError):
        import_model_sbml(
            petab_problem=petab_problem,
            output_parameter_defaults={"nonExistentParameter": 1.0},
            compile=False,
            output_dir=tempdir,
        )


@skip_on_valgrind
def test_observable_formula_petab_math(simple_sbml_model, tempdir):
    """Observable formulas are parsed according to PEtab math."""

    _, sbml_model = simple_sbml_model
    petab_problem = petab.Problem(
        model=SbmlModel(sbml_model),
        condition_df=petab.get_condition_df(
            pd.DataFrame({petab.CONDITION_ID: ["condition0"]})
        ),
        parameter_df=petab.get_parameter_df(
            pd.DataFrame({petab.PARAMETER_ID: [], petab.ESTIMATE: []})
        ),
        observable_df=petab.get_observable_df(
            pd.DataFrame(
                {
                    petab.OBSERVABLE_ID: ["obs1", "obs2"],
                    petab.OBSERVABLE_FORMULA: [
                        "piecewise(p1, x1 > 0 && !(x1 > 2), p2)",
                        "inf",
                    ],
                    petab.NOISE_FORMULA: [1, 1],
                }
            )
        ),
    )

    sbml_importer = import_model_sbml(
        petab_problem=petab_problem,
        compile=False,
        output_dir=tempdir,
    )
    observables = {
        str(obs_id): obs["value"]
        for obs_id, obs in sbml_importer._symbols[SymbolId.OBSERVABLE].items()
    }
    (x1,) = sbml_importer._symbols[SymbolId.SPECIES]
    p1, p2 = sp.symbols("p1 p2", real=True)
    assert observables["obs1"].free_symbols == {x1, p1, p2}
    for x1_val, expected in [(-1, p2), (1, p1), (3, p2)]:
        assert observables["obs1"].subs(x1, x1_val) == expected
    assert observables["obs2"] == sp.oo


def test_v1_mapping_table(simple_sbml_model, tempdir):
    """Deprecated mapping tables of PEtab v1 problems (libpetab <= 0.11)."""

    document, sbml_model = simple_sbml_model
    sbml_model.getSpecies("x1").setConstant(False)
    problem = petab.Problem(
        model=SbmlModel(sbml_model, sbml_document=document),
        condition_df=petab.get_condition_df(
            pd.DataFrame({petab.CONDITION_ID: ["c0"], "x1_alias": [2.0]})
        ),
        parameter_df=petab.get_parameter_df(
            pd.DataFrame({petab.PARAMETER_ID: [], petab.ESTIMATE: []})
        ),
        observable_df=petab.get_observable_df(
            pd.DataFrame(
                {
                    petab.OBSERVABLE_ID: ["obs1"],
                    petab.OBSERVABLE_FORMULA: ["x1"],
                    petab.NOISE_FORMULA: [1],
                }
            )
        ),
        measurement_df=petab.get_measurement_df(
            pd.DataFrame(
                {
                    petab.OBSERVABLE_ID: ["obs1"],
                    petab.SIMULATION_CONDITION_ID: ["c0"],
                    petab.TIME: [1.0],
                    petab.MEASUREMENT: [1.0],
                }
            )
        ),
    )
    assert get_states_in_condition_table(problem) == {}

    # as set by libpetab-python <= 0.11 for v2 YAML files
    problem.mapping_df = pd.DataFrame(
        {"petabEntityId": ["x1_alias"], "modelEntityId": ["x1"]}
    ).set_index("petabEntityId")

    if _resolve_mapping is None:
        # libpetab-python > 0.11 never sets `mapping_df`
        with pytest.raises(NotImplementedError, match="libpetab-python"):
            get_states_in_condition_table(problem)
        with pytest.raises(NotImplementedError, match="libpetab-python"):
            create_parameter_mapping(problem, None, scaled_parameters=False)
        return

    assert get_states_in_condition_table(problem) == {"x1": (None, None)}
    with pytest.warns(DeprecationWarning, match="mapping tables"):
        import_model_sbml(
            petab_problem=problem, compile=False, output_dir=tempdir
        )
    with pytest.warns(DeprecationWarning, match="mapping tables"):
        (mapping,) = create_parameter_mapping(
            problem, None, scaled_parameters=False
        )
    assert mapping.map_sim_var["initial_x1_sim"] == 2.0


def test_v1_sciml_rejected():
    """PEtab SciML is only supported for PEtab v2 problems."""

    problem = petab.Problem()
    problem.extensions_config = {"sciml": {}}
    with pytest.raises(NotImplementedError, match="SciML"):
        create_parameter_mapping(problem, None, scaled_parameters=False)
