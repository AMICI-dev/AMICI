"""Test SWIG interface using python/examples/test_model_presimulation_pysb

Test getters, setters, etc.
"""

import copy
import gc
import itertools
import numbers
import pickle
import subprocess
import sys
import weakref
from math import nan

import amici
import numpy as np
import pytest
import xarray
from amici.sim.sundials import (
    AMICI_FIRST_RHSFUNC_ERR,
    AMICI_NOT_RUN,
    AMICI_SUCCESS,
    AMICI_TOO_MUCH_WORK,
    CVodeSolver,
    DoubleVector,
    ExpData,
    ExpDataPtr,
    ExpDataView,
    IDASolver,
    IntVector,
    LinearSolver,
    ModelPtr,
    ParameterScaling,
    RDataReporting,
    ReturnDataView,
    SensitivityMethod,
    SensitivityOrder,
    SolverPtr,
    SteadyStateComputationMode,
    SteadyStateSensitivityMode,
    SteadyStateStatus,
    get_model_settings,
    get_solver_settings,
    parameter_scaling_from_int_vector,
    run_simulation,
    run_simulations,
    set_model_settings,
    set_solver_settings,
)
from amici.testing import skip_on_valgrind
from util import modify_solver_attrs


def test_version_number(pysb_example_presimulation_module):
    model = pysb_example_presimulation_module.get_model()
    assert model.get_amici_version() == amici.__version__
    assert model.get_amici_commit() == amici.__commit__


def test_copy_constructors(pysb_example_presimulation_module):
    model = pysb_example_presimulation_module.get_model()
    solver = model.create_solver()

    for obj in [model, solver]:
        for attr in dir(obj):
            if (
                attr.startswith("__")
                or attr == "this"
                or attr == "thisown"
                or is_callable_but_not_getter(obj, attr)
            ):
                continue

            # objects will be initialized with default values so we
            # can check if the clone routine does the right thing by
            # modifying the value from default, cloning and checking
            # if the change was carried over to the clone
            val = get_val(obj, attr)

            try:
                modval = get_mod_val(val, attr, obj)
            except ValueError:
                # happens for everything that is not bool or scalar
                continue

            try:
                set_val(obj, attr, modval)
            except AttributeError:
                # some attributes cannot be set
                continue

            obj_clone = obj.clone()

            assert get_val(obj, attr) == get_val(obj_clone, attr), (
                f"{obj} - {attr}"
            )


# `None` values are skipped in `test_model_instance_settings`.
# Keys are suffixes of `get[...]` and `set[...]` `amici.Model` methods.
# If either the getter or setter is not named with this pattern, then the key
# is a tuple where the first and second elements are the getter and setter
# methods, respectively.
# Values are lists where the first element is the default value of the test
# model, and the second value is some custom value.
# Default values are based on `pysb_example_presimulation_module`.
model_instance_settings0 = {
    # setting name: [default value, custom value]
    "add_sigma_residuals": [False, True],
    "always_check_finite": [False, True],
    # Skipped due to model dependency in `'InitialStates'`.
    "fixed_parameters": None,
    "initial_state": [
        (10.0, 9.0, 1.0, 0.0, 0.0, 0.0),
        tuple([0.1] * 6),
    ],
    (
        "get_initial_state_sensitivities",
        "set_unscaled_initial_state_sensitivities",
    ): [
        tuple([1.0] + [0.0] * 35),
        tuple([0.1] * 36),
    ],
    "steadystate_mask": [
        (),
        tuple([0] * 3),
    ],
    "minimum_sigma_residuals": [
        50.0,
        60.0,
    ],
    ("n_max_event", "set_n_max_event"): [
        10,
        20,
    ],
    "free_parameters": [(10.0, 0.1, 0.1, 0.1, 0.1, 0.1), tuple([1.0] * 6)],
    # Skipped due to interdependency with `'InitialStateSensitivities'`.
    "parameter_list": None,
    # Skipped due to interdependency with `'InitialStateSensitivities'`.
    "parameter_scale": None,
    # Skipped due to interdependencies with
    # `'ReinitializeFixedParameterInitialStates'`.
    "reinitialization_state_idxs": None,
    # Skipped due to interdependencies with `'ReinitializationStateIdxs'`.
    "reinitialize_fixed_parameter_initial_states": None,
    # Skipped due to conservation laws in the test model
    # `pysb_example_presimulation_module.getModel()`.
    "state_is_non_negative": None,
    "steady_state_computation_mode": [
        SteadyStateComputationMode.integrationOnly,
        SteadyStateComputationMode.integrateIfNewtonFails,
    ],
    "steady_state_sensitivity_mode": [
        SteadyStateSensitivityMode.integrationOnly,
        SteadyStateSensitivityMode.integrateIfNewtonFails,
    ],
    ("t0", "set_t0"): [
        0.0,
        1.0,
    ],
    ("t0_preeq", "set_t0_preeq"): [
        nan,
        -10.0,
    ],
    "timepoints": [
        tuple(),
        (1.0, 2.0, 3.0),
    ],
}


def same_or_nan(a, b):
    """Check if two values are the same or both NaN."""
    return a == b or (isinstance(a, float) and np.isnan(a) and np.isnan(b))


@pytest.mark.filterwarnings(
    "ignore:`Model.set_t0_preeq` is deprecated:DeprecationWarning"
)
def test_model_instance_settings(pysb_example_presimulation_module):
    model0 = pysb_example_presimulation_module.get_model()

    # Indexes of values in the `model_instance_settings0` dictionary.
    i_default = 0
    i_custom = 1

    i_getter = 0
    i_setter = 1

    # the default setting for AlwaysCheckFinite depends on whether the amici
    # extension has been built in debug mode
    model_instance_settings0["always_check_finite"] = [
        model0.get_always_check_finite(),
        not model0.get_always_check_finite(),
    ]

    # All settings are tested.
    assert set(model_instance_settings0) == set(
        amici.sim.sundials._swig_wrappers.model_instance_settings
    )

    # Skip settings with interdependencies.
    model_instance_settings = {
        k: v for k, v in model_instance_settings0.items() if v is not None
    }

    # All custom values are different to default values.
    assert all(
        default != custom
        for name, (default, custom) in model_instance_settings.items()
        if name != "reinitialize_fixed_parameter_initial_states"
    )

    # All default values are as expected.
    for name, (default, custom) in model_instance_settings.items():
        getter = name[i_getter] if isinstance(name, tuple) else f"get_{name}"
        setter = name[i_setter] if isinstance(name, tuple) else f"set_{name}"
        # Default values are as expected.
        assert same_or_nan(getattr(model0, getter)(), default), name
        # Custom value is set correctly.
        getattr(model0, setter)(custom)
        assert getattr(model0, getter)() == custom

    # The grouped getter method works.
    custom_settings = get_model_settings(model0)
    for name in model_instance_settings:
        assert custom_settings[name] == model_instance_settings[name][i_custom]

    # Create a new model for comparison.
    model = pysb_example_presimulation_module.get_model()

    # The new model has the default settings.
    model_default_settings = get_model_settings(model)
    for name in model_instance_settings:
        if (
            name == "initial_state" and not model.has_custom_initial_state()
        ) or (
            name
            == (
                "get_initial_state_sensitivities",
                "set_unscaled_initial_state_sensitivities",
            )
            and not model.has_custom_initial_state_sensitivities()
        ):
            # Here the expected value differs from what the getter would return
            assert model_default_settings[name] == []
        else:
            assert same_or_nan(
                model_default_settings[name],
                model_instance_settings[name][i_default],
            ), name

    # The grouped setter method works.
    custom_settings_not_none = {
        name: value
        for name, value in custom_settings.items()
        if model_instance_settings0[name] is not None
    }
    set_model_settings(model, custom_settings_not_none)
    assert all(
        same_or_nan(value, custom_settings_not_none[name])
        for name, value in get_model_settings(model).items()
        if name in custom_settings_not_none
    )


def test_interdependent_settings(pysb_example_presimulation_module):
    """Test settings that were not tested in `test_model_instance_settings`.

    `StateIsNonNegative` is still skipped, due to conservation laws in the
    test model.
    """
    model = pysb_example_presimulation_module.get_model()

    original_settings = {
        "fixed_parameters": (9.0, 1.0),
        "parameter_list": (0, 1, 2, 3, 4, 5),
        "parameter_scale": [0, 0, 0, 0, 0, 0],
        "reinitialization_state_idxs": tuple(),
        "reinitialize_fixed_parameter_initial_states": False,
        "state_is_non_negative": (False, False, False),
    }

    expected_settings = {
        "fixed_parameters": (8.0, 2.0),
        "parameter_list": (0, 1, 2, 3, 4),
        "parameter_scale": [1, 0, 0, 0, 0, 0],
        "reinitialization_state_idxs": (0,),
        "reinitialize_fixed_parameter_initial_states": True,
        # Skipped due to conservation laws in the test model.
        # 'state_is_non_negative': None,
    }

    # Some values need to be transformed to be tested in Python
    # (e.g. SWIG objects). Default transformer is no transformation
    # (the identity function).
    getter_transformers = {
        setting: (lambda x: x) for setting in original_settings
    }
    getter_transformers.update(
        {
            # Convert from SWIG object.
            "parameter_scale": lambda x: list(x)
        }
    )

    default_settings = get_model_settings(model)
    for original_setting, original_setting_value in original_settings.items():
        test_value = getter_transformers[original_setting](
            default_settings[original_setting],
        )
        # The original model is as expected (to ensure the test is still
        # valid).
        assert test_value == original_setting_value

    for setting, expected_value in expected_settings.items():
        input_settings = {setting: copy.deepcopy(expected_value)}

        set_model_settings(model, input_settings)
        output_settings = get_model_settings(model)
        test_value = getter_transformers[setting](output_settings[setting])
        # The setter works.
        assert test_value == expected_value

        input_settings = {setting: output_settings[setting]}
        set_model_settings(model, input_settings)
        output_settings = get_model_settings(model)
        test_value = getter_transformers[setting](output_settings[setting])
        # (round-trip) The output of the getter can be used as input to the
        # setter, and does not change the value.
        assert test_value == expected_value


def test_unhandled_settings(pysb_example_presimulation_module):
    """Detect possible getters and setters that are not yet handled.

    Currently, only model attributes that begin with `'get'` and `'set'` are
    tested.

    The following getters/setters are untested here, due to unusual naming
    (not prefixed by `'get'` or `'set'`).
    - nMaxEvent
    - t0
    """
    model = pysb_example_presimulation_module.get_model()

    not_handled = [
        "get",
        "get_amici_commit",
        "get_amici_version",
        "get_event_noise_distribution",
        "get_event_noise_distributions",
        "get_explicit_roots",
        "get_expression_ids",
        "get_expression_names",
        "get_fixed_parameter_by_id",
        "get_fixed_parameter_by_name",
        "get_fixed_parameter_ids",
        "get_fixed_parameter_names",
        "get_id_list",
        "get_name",
        "get_noise_distribution",
        "get_noise_distributions",
        "get_observable_ids",
        "get_observable_names",
        "get_observable_scaling",
        "get_free_parameter_by_id",
        "get_free_parameter_by_name",
        "get_free_parameter_ids",
        "get_free_parameter_names",
        "get_second_order_mode",
        "get_solver",
        "get_state_ids",
        "get_state_names",
        "get_state_ids_solver",
        "get_state_names_solver",
        "get_timepoint",
        "get_unscaled_parameters",
        "set_all_states_non_negative",
        "set_fixed_parameter_by_id",
        "set_fixed_parameter_by_name",
        "set_fixed_parameters_by_id_regex",
        "set_fixed_parameters_by_name_regex",
        "set_free_parameter_by_id",
        "set_free_parameter_by_name",
        "set_free_parameters_by_id_regex",
        "set_free_parameters_by_name_regex",
        "set_initial_state_sensitivities",
        "get_trigger_timepoints",
        "get_any_state_nonnegative",
    ]
    from amici.sim.sundials._swig_wrappers import model_instance_settings

    handled = [
        name
        for names in model_instance_settings
        for name in (
            names
            if isinstance(names, tuple)
            else (f"get_{names}", f"set_{names}")
        )
    ]

    for attribute in dir(model):
        if attribute[:3] in ["get", "set"] and attribute not in not_handled:
            assert attribute in handled, attribute


def is_callable_but_not_getter(obj, attr):
    if not callable(getattr(obj, attr)):
        return False

    if attr.startswith("get"):
        return (
            "set" + attr[3:] not in dir(obj)
            or attr.endswith("by_id")
            or attr.endswith("by_name")
        )
    else:
        return True


def get_val(obj, attr):
    if callable(getattr(obj, attr)):
        return getattr(obj, attr)()
    else:
        return getattr(obj, attr)


def get_mod_val(val, attr, obj):
    if attr == "get_return_data_reporting_mode":
        return RDataReporting.likelihood
    elif attr == "get_parameter_list":
        return tuple(reversed(val))
    elif attr == "get_state_is_non_negative":
        raise ValueError("Cannot modify value")
    elif attr == "get_steadystate_mask":
        return [0 for _ in range(obj.nx_solver)]
    elif isinstance(val, bool):
        return not val
    elif isinstance(val, numbers.Number):
        return val + 1
    elif isinstance(val, tuple):
        return tuple(get_mod_val(v, attr, obj) for v in val)

    raise ValueError("Cannot modify value")


def set_val(obj, attr, val):
    if callable(getattr(obj, attr)):
        getattr(obj, "set" + attr[3:])(val)
    else:
        setattr(obj, attr, val)


def test_model_instance_settings_custom_x0(pysb_example_presimulation_module):
    """Check that settings are applied in the correct order, and only if
    required"""

    def assert_same(a: dict, b: dict):
        """Assert that two model settings dictionaries are the same."""
        assert set(a.keys()) == set(b.keys()), a.keys() ^ b.keys()
        for key in a:
            assert same_or_nan(a[key], b[key]), f"{key}: {a[key]} != {b[key]}"

    model = pysb_example_presimulation_module.get_model()

    # ensure no-custom-(s)x0 is restored
    assert not model.has_custom_initial_state()
    assert not model.has_custom_initial_state_sensitivities()
    settings = get_model_settings(model)
    model.set_initial_state(model.get_initial_state())
    model.set_unscaled_initial_state_sensitivities(
        model.get_initial_state_sensitivities()
    )
    set_model_settings(model, settings)
    assert not model.has_custom_initial_state()
    assert not model.has_custom_initial_state_sensitivities()
    # ensure everything was set correctly, and there wasn't any problem
    #  due to, e.g., interactions of different setters
    assert_same(settings, get_model_settings(model))

    # ensure custom (s)x0 is restored
    model.set_initial_state(model.get_initial_state())
    model.set_parameter_scale(ParameterScaling.log10)
    sx0 = model.get_initial_state_sensitivities()
    model.set_unscaled_initial_state_sensitivities(sx0)
    assert model.has_custom_initial_state()
    assert model.has_custom_initial_state_sensitivities()
    settings = get_model_settings(model)
    model2 = pysb_example_presimulation_module.get_model()
    set_model_settings(model2, settings)
    assert model2.has_custom_initial_state()
    assert model2.has_custom_initial_state_sensitivities()
    assert model2.get_initial_state_sensitivities() == sx0
    assert_same(settings, get_model_settings(model2))


def test_expdata_initial_state_restored(sbml_example_presimulation_module):
    """Check that `ExpData` initial states don't remain set in the model.

    See gh-3452.
    """
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([0.0, 1.0])
    solver = model.create_solver()
    x0_default = np.asarray(model.get_initial_state())
    assert not model.has_custom_initial_state()
    assert not model.has_custom_initial_state_sensitivities()

    edata = ExpData(model)
    edata.x0 = 2 * x0_default + 1
    edata.sx0 = np.ones(model.nx_rdata * model.nplist())
    rdata = run_simulation(model, solver, edata)
    assert np.asarray(rdata.x0) == pytest.approx(2 * x0_default + 1)

    assert not model.has_custom_initial_state()
    assert not model.has_custom_initial_state_sensitivities()
    assert np.asarray(model.get_initial_state()) == pytest.approx(x0_default)
    rdata = run_simulation(model, solver)
    assert np.asarray(rdata.x0) == pytest.approx(x0_default)

    # a custom initial state of the model is restored
    x0_custom = x0_default + 3
    model.set_initial_state(x0_custom)
    rdata = run_simulation(model, solver, edata)
    assert np.asarray(rdata.x0) == pytest.approx(2 * x0_default + 1)
    assert model.has_custom_initial_state()
    assert np.asarray(model.get_initial_state()) == pytest.approx(x0_custom)


def test_solver_repr():
    for solver in (CVodeSolver(), IDASolver()):
        solver_ptr = SolverPtr(solver.this)
        for s in (solver, solver_ptr):
            assert "maxsteps" in str(s)
            assert "maxsteps" in repr(s)


def test_edata_repr():
    ny = 1
    nz = 2
    ne = 3
    nt = 4
    edata = ExpData(ny, nz, ne, range(nt))
    edata_ptr = ExpDataPtr(edata.this)
    expected_strs = (
        f"{nt}x{ny} time-resolved datapoints",
        f"{ne}x{nz} event-resolved datapoints",
        f"(0/{ny * nt} measurements",
        f"(0/{nz * ne} measurements",
    )
    for e in [edata, edata_ptr]:
        for expected_str in expected_strs:
            assert expected_str in str(e)
            assert expected_str in repr(e)


def test_edata_equality_operator():
    e1 = ExpData(1, 2, 3, [3])
    e2 = ExpData(1, 2, 3, [3])
    assert e1 == e2
    # check that comparison with other types works
    # this is not implemented by swig by default
    assert e1 != 1


def test_expdata_and_expdataview_are_deepcopyable():
    edata1 = ExpData(3, 2, 3, range(4))
    edata1.set_measurements(np.zeros((3, 4)).flatten())

    # ExpData
    edata2 = copy.deepcopy(edata1)
    assert edata1 == edata2
    assert edata1.this != edata2.this
    edata2.set_timepoints([0])
    assert edata1 != edata2

    # ExpDataView
    ev1 = ExpDataView(edata1)
    ev2 = copy.deepcopy(ev1)
    assert ev2._swigptr.this != ev1._swigptr.this
    assert ev1 == ev2


def test_solvers_are_deepcopyable():
    for solver_type in (CVodeSolver, IDASolver):
        for solver1 in (solver_type(), SolverPtr(solver_type())):
            solver2 = copy.deepcopy(solver1)
            assert solver1.this != solver2.this
            assert (
                solver1.get_relative_tolerance()
                == solver2.get_relative_tolerance()
            )
            solver2.set_relative_tolerance(
                100 * solver2.get_relative_tolerance()
            )
            assert (
                solver1.get_relative_tolerance()
                != solver2.get_relative_tolerance()
            )


def test_model_is_deepcopyable(pysb_example_presimulation_module):
    model_module = pysb_example_presimulation_module
    for model1 in (
        model_module.get_model(),
        ModelPtr(model_module.get_model()),
    ):
        model2 = copy.deepcopy(model1)
        assert model1.this != model2.this
        assert model1.t0() == model2.t0()
        model2.set_t0(100 + model2.t0())
        assert model1.t0() != model2.t0()


def test_rdataview(sbml_example_presimulation_module):
    """Test some SwigPtrView functionality via ReturnDataView."""
    model_module = sbml_example_presimulation_module
    model = model_module.get_model()
    model.set_timepoints([1, 2, 3])
    rdata = run_simulation(model, model.create_solver())
    assert isinstance(rdata, ReturnDataView)

    # check that non-array attributes are looked up in the wrapped object
    assert rdata.ptr.ny == rdata.ny

    # fields are accessible via dot notation and [] operator,
    #  __contains__ and __getattr__ are implemented correctly
    with pytest.raises(AttributeError):
        _ = rdata.nonexisting_attribute

    with pytest.raises(KeyError):
        _ = rdata["nonexisting_attribute"]

    assert not hasattr(rdata, "nonexisting_attribute")
    assert "x" in rdata
    assert (rdata.x == rdata["x"]).all()

    # field names are included by dir()
    assert "x" in dir(rdata)
    assert "xr" in dir(rdata)

    # Test xarray conversion
    xr_x = rdata.xr.x
    assert isinstance(xr_x, xarray.DataArray)
    assert (rdata.x == xr_x).all()
    assert xr_x.dims == ("time", "state")
    assert (xr_x.coords["time"].data == rdata.ts).all()
    assert (xr_x.coords["state"].data == model.get_state_ids()).all()

    # test that generating the xarrays does not fail, without checking
    #  their content any further
    for attr in dir(rdata.xr):
        if not attr.startswith("_"):
            try:
                getattr(rdata.xr, attr)
            except TypeError as e:
                print(str(e))


def test_vector_to_ndarray(monkeypatch, sbml_example_presimulation_module):
    """DoubleVector and IntVector are converted to numpy arrays in C++,
    not element by element via their Python iterators."""

    def no_iter(self):
        raise AssertionError("converted via the Python iterator")

    for vector_type, values, dtype in (
        (DoubleVector, [1.5, -2.0, 3.25], np.float64),
        (IntVector, [1, -2, 3], np.int64),
    ):
        vec = vector_type(values)
        monkeypatch.setattr(vector_type, "__iter__", no_iter)

        for convert in (np.array, np.asarray):
            arr = convert(vec)
            assert isinstance(arr, np.ndarray)
            assert arr.dtype == dtype
            assert arr.shape == (len(values),)
            assert arr.tolist() == values

        # the array is a copy
        arr = np.asarray(vec)
        arr[0] = 0
        assert np.asarray(vec).tolist() == values
        with pytest.raises(ValueError, match="always copied"):
            np.asarray(vec, copy=False)

        assert np.asarray(vec, dtype=np.float32).dtype == np.float32
        assert np.asarray(vector_type()).shape == (0,)
        assert repr(np.asarray(vec)) in repr(vec)

    # ReturnDataView fields
    monkeypatch.undo()
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([1, 2, 3])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    fields = ("x", "sx", "y", "numsteps")
    expected = {field: list(getattr(rdata.ptr, field)) for field in fields}
    monkeypatch.setattr(DoubleVector, "__iter__", no_iter)
    monkeypatch.setattr(IntVector, "__iter__", no_iter)
    assert rdata.x.shape == (rdata.nt, rdata.nx_rdata)
    assert rdata.sx.shape == (rdata.nt, rdata.nplist, rdata.nx_rdata)
    assert rdata.numsteps.dtype == np.int64
    for field in fields:
        assert expected[field]
        assert getattr(rdata, field).flatten().tolist() == expected[field]


def test_vector_indexing():
    """DoubleVector and IntVector can be indexed after libsbml was loaded.

    libsbml registers its own SWIG types for std::vector<double/int>
    (https://github.com/AMICI-dev/AMICI/issues/3511).
    """
    # fresh process to ensure libsbml is loaded before the amici extension
    code = """
import sys
import libsbml
assert "amici._installation._amici" not in sys.modules
from amici.sim.sundials import DoubleVector, IntVector

for vector_type, values in (
    (DoubleVector, [1.5, -2.0, 3.25]),
    (IntVector, [1, -2, 3]),
):
    vec = vector_type(values)
    assert vec[1] == values[1]
    assert vec[-1] == values[-1]
    assert list(vec[0:2]) == values[0:2]
    vec[1] = values[0]
    assert vec[1] == values[0]
"""
    subprocess.run([sys.executable, "-c", code], check=True)


def test_vector_iterator():
    """Vector iterators work without `SwigPyIterator.value()`.

    `value()` is not exposed, since it segfaulted when called from Python
    (https://github.com/AMICI-dev/AMICI/issues/3509).
    """
    vec = DoubleVector([1.5, 2.5])
    it = iter(vec)
    assert not hasattr(it, "value")
    assert next(it) == 1.5
    assert it.previous() == 1.5
    assert list(vec) == [1.5, 2.5]
    assert list(IntVector([1, 2])) == [1, 2]


def test_rdata_ids(sbml_example_presimulation_module):
    """Test that rdata IDs are correctly set."""
    model_module = sbml_example_presimulation_module
    model = model_module.get_model()

    model.set_timepoints([0, 1, 2])
    rdata = model.simulate()

    assert isinstance(rdata.free_parameter_ids, tuple)
    assert rdata.free_parameter_ids == model.get_free_parameter_ids()
    assert rdata.fixed_parameter_ids == model.get_fixed_parameter_ids()
    assert rdata.state_ids == model.get_state_ids()
    assert rdata.state_ids_solver == model.get_state_ids_solver()
    assert rdata.observable_ids == model.get_observable_ids()
    assert rdata.expression_ids == model.get_expression_ids()


def test_rdataview_freed_without_gc(sbml_example_presimulation_module):
    """A ReturnDataView and its ReturnData are freed by reference counting,
    without waiting for the cyclic garbage collector."""
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([1, 2, 3])
    solver = model.create_solver()

    gc_was_enabled = gc.isenabled()
    gc.disable()
    try:
        rdata = run_simulation(model, solver)
        _ = rdata.xr.x
        rdata_ref = weakref.ref(rdata)
        swigptr_ref = weakref.ref(rdata._swigptr)
        del rdata
        assert rdata_ref() is None
        assert swigptr_ref() is None
    finally:
        if gc_was_enabled:
            gc.enable()


def test_python_exceptions(sbml_example_presimulation_module):
    """Test that C++ exceptions are correctly caught and re-raised in Python."""
    from amici.sim.sundials import run_simulation

    # amici-base extension throws and its swig-wrapper catches
    solver = CVodeSolver()
    with pytest.raises(
        RuntimeError, match="maxsteps must be a positive number"
    ):
        solver.set_max_steps(-1)

    # model extension throws and its swig-wrapper catches
    model = sbml_example_presimulation_module.get_model()
    with pytest.raises(RuntimeError, match="Steadystate mask has wrong size"):
        model.set_steadystate_mask([1] * model.nx_solver * 2)

    # amici-base extension throws and its swig-wrapper catches
    edata = ExpData(1, 1, 1, [1])
    # too short sx0
    edata.sx0 = (1, 2)
    with pytest.raises(
        RuntimeError,
        match=r"Number of initial conditions sensitivities \(36\) "
        r"in model does not match ExpData \(2\).",
    ):
        run_simulation(model, solver, edata)

    run_simulations(
        model, solver, [edata, edata], failfast=True, num_threads=1
    )

    # model throws, base catches, swig-exception handling is not involved
    model.set_free_parameters([nan] * model.np())
    model.set_timepoints([1])
    rdata = run_simulation(model, solver)
    assert rdata.status == AMICI_FIRST_RHSFUNC_ERR
    # the error message includes the reason reported by CVODES
    assert any(
        msg.identifier == "FORWARD_FAILURE"
        and "[cvodes:CVode:FIRST_RHSFUNC_ERR] The right-hand side routine "
        "failed at the first call"
        in msg.message
        for msg in rdata.messages
    ), list(rdata.messages)

    edata = ExpData(model)
    rdatas = run_simulations(
        model, solver, [edata, edata], failfast=True, num_threads=1
    )
    assert rdatas[0].status == AMICI_FIRST_RHSFUNC_ERR

    # model throws, base catches, swig-exception handling is involved
    with pytest.raises(
        RuntimeError,
        match="AMICI failed to integrate the forward problem: "
        ".*The right-hand side routine failed at the first call",
    ):
        # rethrow=True
        amici._installation._amici.run_simulation(
            solver, None, model.get(), True
        )


def test_backward_integration_failure_message(
    sbml_example_presimulation_module,
):
    """The backward integration failure message includes the reason reported
    by SUNDIALS.

    The message of the failing inner `CVode` call is reported, not the
    generic one of `CVodeB`.
    """
    from amici.sim.sundials import run_simulation

    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([0, 1e3])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    solver.set_max_steps_backward_problem(1)
    edata = ExpData(model)
    edata.set_measurements(np.ones(edata.nt() * edata.nytrue()))
    edata.set_noise_scales(np.ones(edata.nt() * edata.nytrue()))
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == AMICI_TOO_MUCH_WORK
    failures = [
        msg.message
        for msg in rdata.messages
        if msg.identifier == "BACKWARD_FAILURE"
    ]
    assert len(failures) == 1, list(rdata.messages)
    assert "AMICI failed to integrate the backward problem: " in failures[0]
    assert (
        "[cvodes:CVode:TOO_MUCH_WORK] At t = " in failures[0]
        and "mxstep steps taken before reaching tout" in failures[0]
    )


def test_run_simulations_conditions_independent(
    sbml_example_presimulation_module,
):
    """The results of `run_simulations` don't depend on the conditions
    simulated before by the same worker: they match simulations with fresh
    model copies, for conditions that differ in all condition-specific model
    settings."""
    from amici.sim.sundials import AMICI_SUCCESS

    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints(np.linspace(0, 10, 11))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    p = np.asarray(model.get_free_parameters())
    k = np.asarray(model.get_fixed_parameters())
    edatas = []
    for i in range(6):
        edata = ExpData(model)
        edata.free_parameters = p * (1 + 0.1 * i)
        edata.fixed_parameters = k * (1 + 0.2 * i)
        if i % 2:
            edata.fixed_parameters_presimulation = k * 0.5
            edata.t_presim = 2.0
            edata.reinitialize_fixed_parameter_initial_states = True
        edata.set_timepoints(np.linspace(0, 5 + i, 3 + i))
        edata.plist = list(range(i % model.np(), model.np()))
        edatas.append(edata)

    for num_threads in (1, 2):
        rdatas = run_simulations(
            model, solver, edatas, num_threads=num_threads
        )
        for edata, rdata in zip(edatas, rdatas, strict=True):
            expected = run_simulation(model.clone(), solver, edata)
            assert rdata.status == expected.status == AMICI_SUCCESS
            for field in ("x", "sx", "y", "sy"):
                np.testing.assert_array_equal(rdata[field], expected[field])


@pytest.mark.parametrize("num_threads", [0, 1, 3, 100])
def test_run_simulations_parallel(
    sbml_example_presimulation_module, num_threads
):
    """Parallel simulation matches serial simulation, also with failfast."""
    from amici.sim.sundials import AMICI_NOT_RUN, AMICI_SUCCESS

    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints(np.linspace(0, 10, 11))
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)

    p = np.asarray(model.get_free_parameters())
    edatas = []
    for i in range(8):
        edata = ExpData(model)
        edata.free_parameters = p + 0.05 * i
        edatas.append(edata)

    expected = run_simulations(model, solver, edatas, num_threads=1)
    actual = run_simulations(model, solver, edatas, num_threads=num_threads)
    assert len(actual) == len(edatas)
    for rdata_expected, rdata_actual in zip(expected, actual, strict=True):
        assert rdata_actual.status == AMICI_SUCCESS
        np.testing.assert_array_equal(rdata_actual.x, rdata_expected.x)
        np.testing.assert_array_equal(rdata_actual.sx, rdata_expected.sx)

    # one failing condition
    failing = 2
    edatas[failing].free_parameters = [nan] * model.np()
    rdatas = run_simulations(
        model, solver, edatas, failfast=False, num_threads=num_threads
    )
    assert rdatas[failing].status < 0
    assert all(
        rdata.status == AMICI_SUCCESS
        for i, rdata in enumerate(rdatas)
        if i != failing
    )

    rdatas = run_simulations(
        model, solver, edatas, failfast=True, num_threads=num_threads
    )
    assert rdatas[failing].status < 0
    assert rdatas[failing].status != AMICI_NOT_RUN
    # with failfast, conditions that start after the failure are skipped
    assert all(
        rdata.status in (AMICI_SUCCESS, AMICI_NOT_RUN)
        for i, rdata in enumerate(rdatas)
        if i != failing
    )
    if num_threads <= 1:
        assert all(rdata.status == AMICI_SUCCESS for rdata in rdatas[:failing])
        assert all(
            rdata.status == AMICI_NOT_RUN for rdata in rdatas[failing + 1 :]
        )


def test_compiled_with_openmp_deprecated():
    from amici.sim.sundials import compiled_with_openmp

    with pytest.deprecated_call():
        assert compiled_with_openmp() is False


def test_cpu_timer_uses_thread_clock():
    from amici.sim.sundials import CpuTimer

    # Windows' per-thread CPU clock is too coarse, so std::clock is used
    assert CpuTimer.uses_thread_clock is (sys.platform != "win32")
    timer = CpuTimer()
    assert 0.0 <= timer.elapsed_seconds() < 1.0


def test_run_simulations_failfast_skipped(sbml_example_presimulation_module):
    """Skipped simulations return invalid results matching their ExpData."""
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([0.0, 1.0])
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_return_data_reporting_mode(RDataReporting.full)
    solver.set_max_steps(10)

    edata_fail = ExpData(model)
    edata_fail.set_timepoints([1e8])
    edata_fail.id = "fail"
    edata_skip = ExpData(model)
    edata_skip.set_timepoints([0.0, 1.0, 2.0])
    edata_skip.plist = [1]
    edata_skip.id = "skip"

    rdatas = run_simulations(
        model, solver, [edata_fail, edata_skip], failfast=True
    )
    assert rdatas[0].status < 0
    assert rdatas[1].status == AMICI_NOT_RUN
    assert rdatas[1].id == "skip"
    assert np.array_equal(rdatas[1].ts, edata_skip.get_timepoints())
    assert rdatas[1].sx.shape[1] == 1
    # skipped results must not look like valid outputs or a perfect fit
    assert np.isnan(rdatas[1].llh)
    assert np.isnan(rdatas[1].chi2)
    for field in ("x", "y", "sx", "sy", "res", "sres", "sllh"):
        values = np.asarray(rdatas[1][field])
        assert values.size > 0, field
        assert np.isnan(values).all(), field
    # the model is unchanged
    assert np.array_equal(model.get_timepoints(), [0.0, 1.0])


def test_reporting_mode_obs_llh(sbml_example_presimulation_module):
    model_module = sbml_example_presimulation_module
    model = model_module.get_model()
    solver = model.create_solver()

    solver.set_return_data_reporting_mode(
        RDataReporting.observables_likelihood
    )
    solver.set_sensitivity_order(SensitivityOrder.first)

    for sens_method in (
        SensitivityMethod.none,
        SensitivityMethod.forward,
        SensitivityMethod.adjoint,
    ):
        solver.set_sensitivity_method(sens_method)
        edata = ExpData(model.nytrue, model.nztrue, model.n_max_event(), [1])
        rdata = run_simulation(model, solver, edata)
        assert rdata.status == AMICI_SUCCESS
        assert rdata.rdata_reporting == RDataReporting.observables_likelihood

        assert rdata.y.size > 0
        assert rdata.sigmay.size > 0
        assert rdata.J is None

        match solver.get_sensitivity_method():
            case SensitivityMethod.none:
                assert rdata.sllh is None
            case SensitivityMethod.forward:
                assert rdata.sy.size > 0
                assert rdata.ssigmay.size > 0
                assert rdata.sllh.size > 0
                assert not np.isnan(rdata.sllh).any()
            case SensitivityMethod.adjoint:
                assert rdata.sy is None
                assert rdata.ssigmay is None
                assert rdata.sllh.size > 0
                assert not np.isnan(rdata.sllh).any()


def test_set_state_ordering_after_simulation(
    sbml_example_presimulation_module,
):
    """The KLU state ordering can be changed on a solver that was used."""
    model = sbml_example_presimulation_module.get_model()
    model.set_timepoints([0.0, 1.0])
    edata = ExpData(model)
    solver = model.create_solver()
    solver.set_linear_solver(LinearSolver.KLU)
    ordering = solver.get_state_ordering()

    # no backward linear solver
    assert run_simulation(model, solver).status == AMICI_SUCCESS
    solver.set_state_ordering(ordering + 1)

    # a non-KLU backward linear solver left over from an adjoint simulation
    solver.set_linear_solver(LinearSolver.dense)
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    assert run_simulation(model, solver, edata).status == AMICI_SUCCESS
    solver.set_sensitivity_method(SensitivityMethod.none)
    solver.set_linear_solver(LinearSolver.KLU)
    assert run_simulation(model, solver).status == AMICI_SUCCESS
    solver.set_state_ordering(ordering)
    assert solver.get_state_ordering() == ordering


@skip_on_valgrind
def test_pickle_model(sbml_example_presimulation_module):
    model_module = sbml_example_presimulation_module
    model = model_module.get_model()

    assert (
        model.get_steady_state_sensitivity_mode()
        == SteadyStateSensitivityMode.integrationOnly
    )
    model.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.newtonOnly
    )

    model_pickled = pickle.loads(pickle.dumps(model))
    # ensure it's re-picklable
    model_pickled = pickle.loads(pickle.dumps(model_pickled))
    assert (
        model_pickled.get_steady_state_sensitivity_mode()
        == SteadyStateSensitivityMode.newtonOnly
    )

    model_pickled.set_steady_state_sensitivity_mode(
        SteadyStateSensitivityMode.integrateIfNewtonFails
    )
    assert (
        model.get_steady_state_sensitivity_mode()
        != model_pickled.get_steady_state_sensitivity_mode()
    )

    # ensure we can pickle after clone()
    model_clone = model.clone()
    pickle.loads(pickle.dumps(model_clone))


def test_pickle_model_reinitialization(
    sbml_example_presimulation_module, tempdir
):
    """Pickling preserves the reinitialization settings."""
    from amici.importers.antimony import antimony2amici

    model = sbml_example_presimulation_module.get_model()
    model.set_reinitialization_state_idxs([1])
    model_pickled = pickle.loads(pickle.dumps(model))
    assert tuple(model_pickled.get_reinitialization_state_idxs()) == (1,)
    assert model_pickled.get_reinitialize_fixed_parameter_initial_states()

    # reinitialization of all states
    model.set_reinitialize_fixed_parameter_initial_states(True)
    model_pickled = pickle.loads(pickle.dumps(model))
    assert tuple(model_pickled.get_reinitialization_state_idxs()) == tuple(
        range(model.nx_rdata)
    )
    assert model_pickled.get_reinitialize_fixed_parameter_initial_states()

    # no reinitialization
    model.set_reinitialize_fixed_parameter_initial_states(False)
    model_pickled = pickle.loads(pickle.dumps(model))
    assert tuple(model_pickled.get_reinitialization_state_idxs()) == ()
    assert not model_pickled.get_reinitialize_fixed_parameter_initial_states()

    # reinitialization of all states disabled at import
    model_name = "test_pickle_no_reinit"
    antimony2amici(
        "k1 = 1; x1 = k1; x1' = 0; x2 = 0; x2' = 0",
        model_name=model_name,
        output_dir=tempdir,
        fixed_parameters=["k1"],
        allow_reinit_fixpar_initcond=False,
    )
    model = amici.import_model_module(model_name, tempdir).get_model()
    model.set_reinitialization_state_idxs([0])
    model_pickled = pickle.loads(pickle.dumps(model))
    assert tuple(model_pickled.get_reinitialization_state_idxs()) == (0,)
    assert model_pickled.get_reinitialize_fixed_parameter_initial_states()


def test_pickle_edata():
    ny = 2
    nz = 3
    ne = 4
    nt = 5
    edata = ExpData(ny, nz, ne, range(nt))
    edata.set_measurements(list(np.arange(ny * nt, dtype=float)))
    edata.pscale = parameter_scaling_from_int_vector(
        [ParameterScaling.log10] * 5
    )

    edata_pickled = pickle.loads(pickle.dumps(edata))
    assert edata == edata_pickled


def test_pickle_edata_after_expdataview():
    """`ExpData` must remain picklable after being wrapped in
    `ExpDataView` (regression test for
    https://github.com/ICB-DCM/pyPESTO/issues/1771)."""
    ny = 2
    nz = 3
    ne = 4
    nt = 5
    edata = ExpData(ny, nz, ne, range(nt))
    edata.set_measurements(list(np.arange(ny * nt, dtype=float)))

    # accessing fields via ExpDataView used to monkey-patch attributes
    # onto `edata` itself, which then leaked into `edata`'s pickled state
    view = ExpDataView(edata)
    assert view.ts is not None
    assert view.measurements is not None

    edata_pickled = pickle.loads(pickle.dumps(edata))
    assert edata == edata_pickled


def test_expdataview_shape_at_first_access():
    """Field shapes are read from the `ExpData` when a field is first
    accessed, not when the view is created."""
    edata = ExpData(2, 0, 0, [1.0, 2.0])
    view = ExpDataView(edata)
    edata.set_timepoints([1.0, 2.0, 3.0])

    assert view.measurements.shape == (3, 2)
    assert view.ts.shape == (3,)


def _solver_getters(solver):
    """Names of all settings with a getter and setter on `solver`."""
    return sorted(
        name[4:]
        for name in dir(solver)
        if name.startswith("set_") and hasattr(solver, f"get_{name[4:]}")
    )


def test_solver_settings_complete():
    """`get_solver_settings` covers every setting of a solver."""
    from amici.sim.sundials._swig_wrappers import solver_instance_settings

    for solver in (CVodeSolver(), IDASolver()):
        assert sorted(solver_instance_settings) == _solver_getters(solver)


def test_get_set_solver_settings():
    for solver_cls in (CVodeSolver, IDASolver):
        solver = solver_cls()
        modify_solver_attrs(solver)
        settings = get_solver_settings(solver)

        new_solver = solver_cls()
        for name in _solver_getters(solver):
            assert settings[name] != getattr(new_solver, f"get_{name}")(), name

        set_solver_settings(new_solver, settings)
        assert get_solver_settings(new_solver) == settings

        # a subset of the settings can be set
        set_solver_settings(new_solver, {"max_steps": 1234})
        assert new_solver.get_max_steps() == 1234

        with pytest.raises(ValueError, match="Unknown solver settings"):
            set_solver_settings(new_solver, {"no_such_setting": 1})


def test_pickle_solver():
    for solver in (
        CVodeSolver(),
        IDASolver(),
        SolverPtr(CVodeSolver()),
        SolverPtr(IDASolver()),
    ):
        modify_solver_attrs(solver)
        solver_pickled = pickle.loads(pickle.dumps(solver))
        assert type(solver) is type(solver_pickled)
        assert solver.get_class_name() == solver_pickled.get_class_name()
        assert get_solver_settings(solver_pickled) == get_solver_settings(
            solver
        )


@pytest.mark.parametrize(
    "create_solver",
    [CVodeSolver, IDASolver, lambda: SolverPtr(CVodeSolver())],
    ids=["CVodeSolver", "IDASolver", "SolverPtr"],
)
def test_solver_settings_unset_tolerances(create_solver):
    """Unset tolerances remain derived after pickling and settings copies."""
    solver = create_solver()
    settings = get_solver_settings(solver)
    assert settings["relative_tolerance_fsa"] is None
    assert settings["absolute_tolerance_steady_state"] is None
    # settings of default solvers are comparable
    assert settings == get_solver_settings(create_solver())

    solver_set = create_solver()
    set_solver_settings(solver_set, settings)
    for other in (
        solver.clone(),
        pickle.loads(pickle.dumps(solver)),
        solver_set,
    ):
        other.set_relative_tolerance(1e-4)
        other.set_absolute_tolerance(1e-10)
        assert other.get_relative_tolerance_fsa() == 1e-4
        assert other.get_absolute_tolerance_b() == 1e-10
        assert other.get_relative_tolerance_steady_state() == pytest.approx(
            1e-4 * other.get_steady_state_tolerance_factor()
        )
        assert other.get_absolute_tolerance_steady_state_sensi() == (
            pytest.approx(
                1e-10 * other.get_steady_state_sensi_tolerance_factor()
            )
        )

    # explicitly set tolerances can be reset to "not set"
    solver.set_relative_tolerance_b(1e-3)
    assert get_solver_settings(solver)["relative_tolerance_b"] == 1e-3
    set_solver_settings(solver, {"relative_tolerance_b": None})
    assert np.isnan(solver._get_relative_tolerance_b_raw())
    assert solver.get_relative_tolerance_b() == solver.get_relative_tolerance()


@pytest.mark.parametrize(
    "setter,value",
    [
        ("set_relative_tolerance", np.nan),
        ("set_absolute_tolerance", np.inf),
        ("set_relative_tolerance_fsa", np.inf),
        ("set_absolute_tolerance_steady_state", np.inf),
        ("set_steady_state_tolerance_factor", np.nan),
        ("set_relative_tolerance_quadratures", np.nan),
        ("set_absolute_tolerance_b", -1.0),
    ],
)
def test_invalid_tolerances(setter, value):
    solver = CVodeSolver()
    with pytest.raises(RuntimeError, match="non-negative number"):
        getattr(solver, setter)(value)


def test_set_tolerances(pysb_example_presimulation_module):
    """`Solver.set_tolerances` sets the given tolerances, or none of them."""
    model = pysb_example_presimulation_module.get_model()
    # SolverPtr and Solver
    for solver in (model.create_solver(), CVodeSolver()):
        solver.set_relative_tolerance_b(1e-5)
        solver.set_tolerances(
            rtol=1e-7, atol=1e-9, atol_fsa=1e-10, rtol_quad=1e-11
        )
        assert solver.get_relative_tolerance() == 1e-7
        assert solver.get_absolute_tolerance() == 1e-9
        assert solver.get_absolute_tolerance_fsa() == 1e-10
        assert solver.get_relative_tolerance_quadratures() == 1e-11
        # not passed: unchanged or still derived
        assert solver.get_relative_tolerance_b() == 1e-5
        assert np.isnan(solver._get_relative_tolerance_fsa_raw())
        assert solver.get_relative_tolerance_fsa() == 1e-7

        before = get_solver_settings(solver)
        with pytest.raises(RuntimeError, match="non-negative number"):
            solver.set_tolerances(rtol=1e-3, atol_b=-1.0)
        # rtol_fsa must remain unset
        with pytest.raises(RuntimeError, match="non-negative number"):
            solver.set_tolerances(rtol_fsa=1e-4, atol_quad=-1.0)
        with pytest.raises(ValueError, match="rtol_fsa must not be NaN"):
            solver.set_tolerances(rtol=1e-3, rtol_fsa=nan)
        with pytest.raises(TypeError):
            solver.set_tolerances(1e-3)
        assert get_solver_settings(solver) == before


@skip_on_valgrind
def test_fsa_settings_after_simulation_without_states(tmp_path):
    """Test changing sensitivity settings after a simulation of a model
    without state variables."""
    from amici.importers.antimony import antimony2amici
    from amici.importers.sbml import MeasurementChannel as MC

    model = antimony2amici(
        """
        model test_fsa_settings_no_states
            p1 = 2
            p2 = 3
        end
        """,
        model_name="test_fsa_settings_no_states",
        output_dir=tmp_path,
        observation_model=[MC("obs", formula="p1 * p2")],
    )
    assert model.nx_solver == 0
    model.set_timepoints([0.0, 1.0])
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    solver.set_sensitivity_method(SensitivityMethod.forward)
    solver.set_sensitivity_order(SensitivityOrder.first)

    rdata = run_simulation(model, solver)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS
    np.testing.assert_allclose(rdata.sy[:, :, 0], [[3.0, 2.0]] * 2)

    # there is no sensitivity memory to apply the tolerances to
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_relative_tolerance_fsa(1e-10)

    rdata = run_simulation(model, solver)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS
    np.testing.assert_allclose(rdata.sy[:, :, 0], [[3.0, 2.0]] * 2)

    # with measurements (#3557)
    edata = ExpData(rdata, 1.0, 1.0, 42)
    rdata = run_simulation(model, solver, edata)
    assert rdata.status == amici.sim.sundials.AMICI_SUCCESS
    # normal noise with sigma = 1
    res = np.asarray(edata.get_measurements()).reshape(rdata.y.shape) - rdata.y
    expected_sllh = np.einsum("ty,tpy->p", res, rdata.sy)
    assert np.all(expected_sllh != 0)
    np.testing.assert_allclose(rdata.sllh, expected_sllh)


@skip_on_valgrind
def test_adjoint_without_states(tmp_path):
    """Test adjoint sensitivities for a model without state variables."""
    from amici.importers.antimony import antimony2amici
    from amici.importers.sbml import MeasurementChannel as MC

    model = antimony2amici(
        """
        model test_adjoint_no_states
            k = 2
            y := piecewise(k * time, time > 1.5, k)
        end
        """,
        model_name="test_adjoint_no_states",
        output_dir=tmp_path,
        observation_model=[MC("obs", formula="y")],
    )
    assert model.nx_solver == 0
    # explicit-time events only
    assert model.ne > 0
    assert model.ne_solver == 0

    model.set_timepoints([1.0, 2.0, 3.0])
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    edata = ExpData(run_simulation(model, solver), 1.0, 1.0, 42)
    solver.set_sensitivity_order(SensitivityOrder.first)

    solver.set_sensitivity_method(SensitivityMethod.forward)
    rdata_fsa = run_simulation(model, solver, edata)
    assert rdata_fsa.status == amici.sim.sundials.AMICI_SUCCESS
    np.testing.assert_allclose(rdata_fsa.sy[:, 0, 0], [1.0, 2.0, 3.0])

    solver.set_sensitivity_method(SensitivityMethod.adjoint)
    rdata_asa = run_simulation(model, solver, edata)
    assert rdata_asa.status == amici.sim.sundials.AMICI_SUCCESS
    assert rdata_asa.sllh[0] != 0.0
    np.testing.assert_allclose(rdata_asa.sllh, rdata_fsa.sllh)


@skip_on_valgrind
def test_steadystate_without_states(tmp_path):
    """Test pre- and post-equilibration of a model without state variables."""
    from amici.importers.antimony import antimony2amici
    from amici.importers.sbml import MeasurementChannel as MC

    model = antimony2amici(
        """
        model test_steadystate_no_states
            k = 2
            kf = 1
        end
        """,
        model_name="test_steadystate_no_states",
        output_dir=tmp_path,
        observation_model=[MC("obs", formula="k * kf")],
        fixed_parameters=["kf"],
    )
    assert model.nx_solver == 0
    model.set_parameter_scale(ParameterScaling.none)
    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    solver.set_newton_max_steps(10)

    for (
        equilibration,
        ss_comp_mode,
        ss_sensi_mode,
        sensi_meth,
    ) in itertools.product(
        ("pre", "post"),
        (
            SteadyStateComputationMode.integrationOnly,
            SteadyStateComputationMode.integrateIfNewtonFails,
        ),
        (
            SteadyStateSensitivityMode.newtonOnly,
            SteadyStateSensitivityMode.integrationOnly,
        ),
        (
            SensitivityMethod.none,
            SensitivityMethod.forward,
            SensitivityMethod.adjoint,
        ),
    ):
        msg = f"{equilibration}, {ss_comp_mode!r}, {ss_sensi_mode!r}, {sensi_meth!r}"
        model.set_steady_state_computation_mode(ss_comp_mode)
        model.set_steady_state_sensitivity_mode(ss_sensi_mode)
        solver.set_sensitivity_method(sensi_meth)
        preeq_sensi_meth = (
            SensitivityMethod.adjoint
            if sensi_meth == SensitivityMethod.adjoint
            else SensitivityMethod.forward
        )
        solver.set_sensitivity_method_pre_equilibration(preeq_sensi_meth)
        edata = ExpData(model)
        if equilibration == "pre":
            edata.set_timepoints([1.0, 2.0])
            edata.fixed_parameters_pre_equilibration = [3.0]
        else:
            edata.set_timepoints([1.0, np.inf])
        edata.set_measurements([1.0, 1.0])
        edata.set_noise_scales(1.0)

        rdata = run_simulation(model, solver, edata)

        assert rdata.status == amici.sim.sundials.AMICI_SUCCESS, msg
        # Newton's method is used unless disabled by the settings
        forward_sensi = sensi_meth == SensitivityMethod.forward or (
            equilibration == "pre"
            and preeq_sensi_meth == SensitivityMethod.forward
        )
        use_newton = not (
            ss_comp_mode == SteadyStateComputationMode.integrationOnly
            or (
                ss_sensi_mode == SteadyStateSensitivityMode.integrationOnly
                and forward_sensi
            )
        )
        expected_status = (
            [SteadyStateStatus.success] + [SteadyStateStatus.not_run] * 2
            if use_newton
            else [
                SteadyStateStatus.not_run,
                SteadyStateStatus.success,
                SteadyStateStatus.not_run,
            ]
        )
        if equilibration == "pre":
            ss_status, ss_wrms = rdata.preeq_status, rdata.preeq_wrms
        else:
            ss_status, ss_wrms = rdata.posteq_status, rdata.posteq_wrms
        assert list(ss_status) == expected_status, msg
        assert ss_wrms == 0.0, msg
        np.testing.assert_allclose(rdata.y[:, 0], [2.0, 2.0], err_msg=msg)
        # residuals 1 - 2 at both time points, dy/dk = kf = 1
        np.testing.assert_allclose(
            rdata.llh, -1 - np.log(2 * np.pi), err_msg=msg
        )
        if sensi_meth != SensitivityMethod.none:
            np.testing.assert_allclose(rdata.sllh, [-2.0], err_msg=msg)


def test_get_initial_state_sensitivities(tmp_path):
    """Test computed initial state sensitivities for multiple parameters."""
    from amici import import_model_module
    from amici.importers.antimony import antimony2amici

    ant_model = """
    model test_sx0_getter
        a = 2; b = 3; c = 5
        x1 = a; x2 = b * c
        x1' = -x1
        x2' = -x2
    end
    """
    module_name = "test_sx0_getter"
    antimony2amici(ant_model, model_name=module_name, output_dir=tmp_path)
    model = import_model_module(module_name, tmp_path).get_model()
    model.set_parameter_scale(ParameterScaling.none)
    model.set_timepoints([0.0, 1.0])
    assert model.get_free_parameter_ids() == ("a", "b", "c")

    # d(x1, x2)/da, d(x1, x2)/db, d(x1, x2)/dc
    expected = (1.0, 0.0, 0.0, 5.0, 0.0, 3.0)
    assert model.get_initial_state_sensitivities() == expected

    solver = model.create_solver()
    solver.set_sensitivity_order(SensitivityOrder.first)
    rdata = run_simulation(model, solver)
    assert np.array_equal(rdata.sx0.flatten(), expected)
