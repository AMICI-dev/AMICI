%module solver

// Add necessary symbols to generated header
%{
#include "amici/solver.h"
using namespace amici;
%}

%rename(equals) operator==;

// Only used internally (NaN means not set), hide from the public Python API
%rename(_get_relative_tolerance_fsa_raw) get_relative_tolerance_fsa_raw;
%rename(_get_absolute_tolerance_fsa_raw) get_absolute_tolerance_fsa_raw;
%rename(_get_relative_tolerance_b_raw) get_relative_tolerance_b_raw;
%rename(_get_absolute_tolerance_b_raw) get_absolute_tolerance_b_raw;
%rename(_get_relative_tolerance_steady_state_raw) get_relative_tolerance_steady_state_raw;
%rename(_get_absolute_tolerance_steady_state_raw) get_absolute_tolerance_steady_state_raw;
%rename(_get_relative_tolerance_steady_state_sensi_raw) get_relative_tolerance_steady_state_sensi_raw;
%rename(_get_absolute_tolerance_steady_state_sensi_raw) get_absolute_tolerance_steady_state_sensi_raw;

// remove functions that use AmiVector(Array) since that class anyways cannot
// be exposed in swig
%ignore get_adjoint_quadrature;
%ignore get_quadrature;
%ignore get_derivative_state;
%ignore get_state;
%ignore get_state_sensitivity;
%ignore reinit;
%ignore reinit_b;
%ignore sens_reinit;
%ignore setup;
%ignore setup_b;
%ignore setup_steady_state;
%ignore write_solution;
%ignore write_solution_b;
%ignore calc_ic;
%ignore calc_consistent_state;
%ignore calc_ic_b;
%ignore sens_toggle_off;
%ignore solve_b;
%ignore get_adj_interpolation_time;
%ignore step;
%ignore wrapErrHandlerFn;
%ignore run;
%ignore run_b;
%ignore reset_diagnosis;
%ignore store_diagnosis;
%ignore store_diagnosis_b;
%ignore turn_off_root_finding;
%ignore get_root_info;
%ignore get_root_time_tolerance;
%ignore get_steady_state_options;
%ignore update_and_reinit_states_and_sensitivities;
%ignore get_cpu_time;
%ignore get_cpu_time_b;
%ignore get_last_order;
%ignore get_num_err_test_fails;
%ignore get_num_err_test_fails_b;
%ignore get_num_non_lin_solv_conv_fails;
%ignore get_num_non_lin_solv_conv_fails_b;
%ignore get_num_rhs_evals;
%ignore get_num_rhs_evals_b;
%ignore get_num_steps;
%ignore get_num_steps_b;
%ignore get_t;
%ignore start_timer;
%ignore switch_forward_sensis_off;
%ignore time_exceeded;
%ignore get_adjoint_state;
%ignore get_adjoint_derivative_state;
%ignore reinit_quad_b;
%ignore get_logger;
%ignore set_logger;
%ignore get_sun_context;

// Solver.__repr__
%pythoncode %{
def _solver_repr(self: "Solver"):
    return "\n".join([
        self.this.__repr__()[:-1],
        "  reporting_mode: "
        f"{RDataReporting(self.get_return_data_reporting_mode())!r}",
        f"  sens_meth: {SensitivityMethod(self.get_sensitivity_method())!r}",
        f"  sens_order: {SensitivityOrder(self.get_sensitivity_order())!r}",
        f"  sens_meth_preeq: {SensitivityMethod(self.get_sensitivity_method_pre_equilibration())!r}",
        f"  maxsteps: {self.get_max_steps()}",
        f"  maxtime: {self.get_max_time()}s",
        f"  abs_tol: {self.get_absolute_tolerance()}",
        f"  rel_tol: {self.get_relative_tolerance()}",
        f"  abs_tol_b: {self.get_absolute_tolerance_b()}",
        f"  rel_tol_b: {self.get_relative_tolerance_b()}",
        f"  abs_tol_fsa: {self.get_absolute_tolerance_fsa()}",
        f"  rel_tol_fsa: {self.get_relative_tolerance_fsa()}",
        f"  abs_tol_quad: {self.get_absolute_tolerance_quadratures()}",
        f"  rel_tol_quad: {self.get_relative_tolerance_quadratures()}",
        f"  abs_tol_ss: {self.get_absolute_tolerance_steady_state()}",
        f"  rel_tol_ss: {self.get_relative_tolerance_steady_state()}",
        f"  abs_tol_sss: {self.get_absolute_tolerance_steady_state_sensi()}",
        f"  rel_tol_sss: {self.get_relative_tolerance_steady_state_sensi()}",
        f"  int_sens_meth: {InternalSensitivityMethod(self.get_internal_sensitivity_method())!r}",
        f"  int_type: {InterpolationType(self.get_interpolation_type())!r}",
        f"  linsol: {LinearSolver(self.get_linear_solver())!r}",
        f"  lmm: {LinearMultistepMethod(self.get_linear_multistep_method())!r}",
        f"  newton_damp_mode: {NewtonDampingFactorMode(self.get_newton_damping_factor_mode())!r}",
        f"  newton_damp_lb: {self.get_newton_damping_factor_lower_bound()}",
        f"  newton_maxsteps: {self.get_newton_max_steps()}",
        f"  newton_ss_check: {self.get_newton_step_steady_state_check()}",
        f"  sens_ss_check: {self.get_sensi_steady_state_check()}",
        f"  interpolation_type: {InterpolationType(self.get_interpolation_type())!r}",
        f"  nlsol_iter: {NonlinearSolverIteration(self.get_non_linear_solver_iteration())!r}",
        f"  stability_limit: {self.get_stability_limit_flag()}",
        f"  state_ordering: {self.get_state_ordering()}",
        ">"
    ])

def _solver_reduce(self: "Solver"):
    """Pickle a solver via its settings (see `get_solver_settings`)."""
    from amici.sim.sundials._swig_wrappers import get_solver_settings, restore_solver

    return (
        restore_solver,
        (self.__class__, self.get_class_name(), get_solver_settings(self)),
    )

def _solver_set_tolerances(
    self: "Solver",
    *,
    rtol: float | None = None,
    atol: float | None = None,
    rtol_fsa: float | None = None,
    atol_fsa: float | None = None,
    rtol_b: float | None = None,
    atol_b: float | None = None,
    rtol_quad: float | None = None,
    atol_quad: float | None = None,
):
    """Set integration tolerances.

    Tolerances that are not passed remain unchanged.
    If any value is invalid, none of them is applied.

    Unless set explicitly, the forward sensitivity, backward, and
    steady-state tolerances are derived from ``rtol`` and ``atol``,
    so changing those may also change the others, including the
    steady-state convergence check.

    :param rtol: Relative tolerance for the forward problem
        (:meth:`Solver.set_relative_tolerance`).
    :param atol: Absolute tolerance for the forward problem
        (:meth:`Solver.set_absolute_tolerance`).
    :param rtol_fsa: Relative tolerance for forward sensitivities
        (:meth:`Solver.set_relative_tolerance_fsa`).
    :param atol_fsa: Absolute tolerance for forward sensitivities
        (:meth:`Solver.set_absolute_tolerance_fsa`).
    :param rtol_b: Relative tolerance for the backward problem
        (:meth:`Solver.set_relative_tolerance_b`).
    :param atol_b: Absolute tolerance for the backward problem
        (:meth:`Solver.set_absolute_tolerance_b`).
    :param rtol_quad: Relative tolerance for the quadratures of the
        backward problem (:meth:`Solver.set_relative_tolerance_quadratures`).
    :param atol_quad: Absolute tolerance for the quadratures of the
        backward problem (:meth:`Solver.set_absolute_tolerance_quadratures`).
    """
    import math

    tolerances = {
        "rtol": (rtol, "set_relative_tolerance"),
        "atol": (atol, "set_absolute_tolerance"),
        "rtol_fsa": (rtol_fsa, "set_relative_tolerance_fsa"),
        "atol_fsa": (atol_fsa, "set_absolute_tolerance_fsa"),
        "rtol_b": (rtol_b, "set_relative_tolerance_b"),
        "atol_b": (atol_b, "set_absolute_tolerance_b"),
        "rtol_quad": (rtol_quad, "set_relative_tolerance_quadratures"),
        "atol_quad": (atol_quad, "set_absolute_tolerance_quadratures"),
    }
    setters = {}
    for name, (value, setter) in tolerances.items():
        if value is None:
            continue
        if math.isnan(value):
            raise ValueError(f"{name} must not be NaN.")
        setters[setter] = value

    # previous values (NaN if not set), restored if any value is invalid
    old_values = {}
    for setter in setters:
        name = setter.removeprefix("set_")
        getter = getattr(self, f"_get_{name}_raw", None) or getattr(
            self, f"get_{name}"
        )
        old_values[setter] = getter()
    try:
        for setter, value in setters.items():
            getattr(self, setter)(value)
    except Exception:
        for setter, value in old_values.items():
            getattr(self, setter)(value)
        raise

%}
%extend amici::CVodeSolver {
%pythoncode %{
def __repr__(self):
    return _solver_repr(self)

def __reduce__(self):
    return _solver_reduce(self)

%}
};
%extend amici::IDASolver {
%pythoncode %{
def __repr__(self):
    return _solver_repr(self)

def __reduce__(self):
    return _solver_reduce(self)

%}
};

%extend std::unique_ptr<amici::Solver> {
%pythoncode %{
def __repr__(self):
    return _solver_repr(self)

def __deepcopy__(self, memo):
    return self.clone()

def __reduce__(self):
    return _solver_reduce(self)
%}
};

%extend amici::Solver {
%pythoncode %{
def __deepcopy__(self, memo):
    return self.clone()

def __reduce__(self):
    return _solver_reduce(self)

set_tolerances = _solver_set_tolerances

%}
};

%newobject amici::Solver::clone;
// Process symbols in header
%include "amici/solver.h"

// SolverPtr is defined before _solver_set_tolerances
%pythoncode %{
SolverPtr.set_tolerances = _solver_set_tolerances
%}
