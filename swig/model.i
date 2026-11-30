%module model

// Add necessary symbols to generated header
%{
#include "amici/model.h"
using namespace amici;
%}

%feature("pythonprepend") amici::Model::set_t0_preeq %{
    if not np.isnan(t0_preeq):
        import warnings

        warnings.warn(
            "`Model.set_t0_preeq` is deprecated, set "
            "`ExpData.t_start_preeq` instead.",
            DeprecationWarning,
            stacklevel=2,
        )
%}

%feature("pythonprepend") amici::Model::get_observable_scaling %{
    import warnings

    warnings.warn(
        "`Model.get_observable_scaling` is deprecated, use "
        "`Model.get_noise_distribution` instead.",
        DeprecationWarning,
        stacklevel=2,
    )
%}

%feature("pythonprepend") amici::Model::has_quadratic_llh %{
    import warnings

    warnings.warn(
        "`Model.has_quadratic_llh` is deprecated, use "
        "`Model.is_quadratic_llh` instead.",
        DeprecationWarning,
        stacklevel=2,
    )
%}

// remove functions that use AmiVector(Array) since that class anyways cannot
// be exposed in swig
%ignore add_adjoint_event_time_update;
%ignore get_event_time_derivatives;
%ignore add_adjoint_event_update;
%ignore add_adjoint_state_event_regularization_update;
%ignore add_event_objective;
%ignore add_event_objective_regularization;
%ignore add_event_objective_regularization_sensitivity;
%ignore add_event_objective_sensitivity;
%ignore add_observable_objective;
%ignore add_observable_objective_sensitivity;
%ignore add_partial_event_objective_regularization_sensitivity;
%ignore add_partial_event_objective_sensitivity;
%ignore add_partial_observable_objective_sensitivity;
%ignore add_state_event_update;
%ignore add_state_sensitivity_event_update;
%ignore fdxdt;
%ignore fsx_rdata;
%ignore project_algebraic_objective_derivatives;
%ignore make_algebraic_derivatives_consistent;
%ignore fx_rdata;
%ignore get_adjoint_state_event_update;
%ignore get_event_time_sensitivity;
%ignore get_adjoint_state_observable_update;
%ignore get_event;
%ignore get_event_regularization;
%ignore get_event_regularization_sensitivity;
%ignore get_event_sensitivity;
%ignore get_explicit_roots;
%ignore get_observable;
%ignore get_observable_sensitivity;
%ignore get_expression;
%ignore reinit_events;
%ignore get_h_old;
%ignore set_h_old;
%ignore initialize;
%ignore initialize_b;
%ignore initialize_state_sensitivities;
%ignore initialize_state;
%ignore reinitialize;
%ignore reinitialize_b;
%ignore check_reinitialize_b_supported;
%ignore get_model_state;
%ignore set_model_state;
// fx0, fJrz, fdydx, etc. are declared on AbstractModel and already ignored
// (for all derived classes, including Model) in abstract_model.i.
%ignore get_dxdotdp_full;
%ignore fsdx0;
%ignore update_heaviside;
%ignore restore_trajectory_state;
%ignore get_event_sigma;
%ignore get_event_sigma_sensitivity;
%ignore get_observable_sigma;
%ignore get_observable_sigma_sensitivity;
%ignore initialize_splines;
%ignore initialize_spline_sensitivities;
%ignore initialize_events;
%ignore reinit_explicit_roots;
%ignore add_adjoint_quadrature_event_update;
%ignore check_finite;

%newobject amici::Model::clone;

%rename(create_solver) amici::Model::get_solver;
%rename(_cpp_model_clone) amici::Model::clone;

// Shared implementation for the Model/ModelPtr convenience methods below.
// `amici::Model` and `std::unique_ptr<amici::Model>` are distinct SWIG proxy
// classes (the latter does not inherit from the former), so the methods
// need to be defined on both, but their bodies can be shared here.
%pythoncode %{
def _model_clone_impl(self):
    clone = self._cpp_model_clone()
    try:
        # copy module reference if present
        clone.module = self.module
    except Exception:
        pass

    return clone


def _model_get_noise_distributions_impl(self):
    return [
        NoiseDistribution(self.get_noise_distribution(iy))
        for iy in range(self.ny)
    ]


def _model_get_event_noise_distributions_impl(self):
    return [
        NoiseDistribution(self.get_event_noise_distribution(iz))
        for iz in range(self.nz)
    ]


def _model_reduce_impl(self):
    from amici.sim.sundials._swig_wrappers import restore_model, get_model_settings, file_checksum

    return (
        restore_model,
        (
            self.get_name(),
            Path(self.module.__spec__.origin).parent,
            get_model_settings(self),
            file_checksum(self.module.extension_path),
        ),
        {}
    )


def _model_simulate_impl(
    self,
    *,
    solver=None,
    edata=None,
    failfast=True,
    num_threads=1,
    sensi_method=None,
    sensi_order=None,
):
    from amici.sim.sundials._swig_wrappers import _Model__simulate

    return _Model__simulate(
        self,
        solver=solver,
        edata=edata,
        failfast=failfast,
        num_threads=num_threads,
        sensi_method=sensi_method,
        sensi_order=sensi_order,
    )
%}

%extend amici::Model {
%pythoncode %{
def clone(self):
    """Clone the model instance."""
    return _model_clone_impl(self)

def get_noise_distributions(self) -> list["NoiseDistribution"]:
    """Get the noise distributions of the time-resolved observables.

    ``NoiseDistribution.custom`` denotes a user-provided cost function.
    """
    return _model_get_noise_distributions_impl(self)

def get_event_noise_distributions(self) -> list["NoiseDistribution"]:
    """Get the noise distributions of the event-resolved observables.

    See :meth:`get_noise_distributions`.
    """
    return _model_get_event_noise_distributions_impl(self)

def __deepcopy__(self, memo):
    return self.clone()

def __reduce__(self):
    return _model_reduce_impl(self)

@overload
def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpData | None = None,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> ReturnDataView: ...


@overload
def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpDataVector | None = None,
    failfast: bool = True,
    num_threads: int = 1,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> list[ReturnDataView]: ...


def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpData | AmiciExpDataVector | None = None,
    failfast: bool = True,
    num_threads: int = 1,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> ReturnDataView | list[ReturnDataView]:
    """Simulate model with given solver and experimental data.

    :param solver:
        Solver to use for simulation. Defaults to :meth:`Model.create_solver`.
    :param edata:
        Experimental data to use for simulation.
        A single :class:`ExpData` instance or a sequence of such instances.
        If `None`, no experimental data is used and the model is simulated
        as is.
    :param sensi_method:
        Sensitivity method to use for simulation.
        If `None`, the solver's current sensitivity method is used.
    :param sensi_order:
        Sensitivity order to use for simulation.
        If `None`, the solvers's current sensitivity order is used.
    :param failfast:
        Whether to stop simulations on first failure.
        Only relevant if `edata` is a sequence of :class:`ExpData` instances.
    :param num_threads:
        Number of threads to use for simulation.
        Only relevant if `edata` is a sequence of :class:`ExpData` instances.
    :return:
        A single :class:`ReturnDataView` instance containing the simulation
        results if `edata` is a single :class:`ExpData` instance or `None`.
        If `edata` is a sequence of :class:`ExpData` instances, a list of
        :class:`ReturnDataView` instances is returned.
    """
    return _model_simulate_impl(
        self,
        solver=solver,
        edata=edata,
        failfast=failfast,
        num_threads=num_threads,
        sensi_method=sensi_method,
        sensi_order=sensi_order,
    )
%}
};

%extend std::unique_ptr<amici::Model> {
%pythoncode %{
def clone(self):
    """Clone the model instance."""
    return _model_clone_impl(self)

def get_noise_distributions(self) -> list["NoiseDistribution"]:
    """Get the noise distributions of the time-resolved observables.

    ``NoiseDistribution.custom`` denotes a user-provided cost function.
    """
    return _model_get_noise_distributions_impl(self)

def get_event_noise_distributions(self) -> list["NoiseDistribution"]:
    """Get the noise distributions of the event-resolved observables.

    See :meth:`get_noise_distributions`.
    """
    return _model_get_event_noise_distributions_impl(self)

def __deepcopy__(self, memo):
    return self.clone()

def __reduce__(self):
    return _model_reduce_impl(self)


@overload
def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpData | None = None,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> ReturnDataView: ...


@overload
def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpDataVector | None = None,
    failfast: bool = True,
    num_threads: int = 1,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> list[ReturnDataView]: ...


def simulate(
    self: AmiciModel,
    *,
    solver: Solver | None = None,
    edata: AmiciExpData | AmiciExpDataVector | None = None,
    failfast: bool = True,
    num_threads: int = 1,
    sensi_method: SensitivityMethod | str = None,
    sensi_order: SensitivityOrder | str = None,
) -> ReturnDataView | list[ReturnDataView]:
    """Simulate model with given solver and experimental data.

    :param solver:
        Solver to use for simulation. Defaults to :meth:`Model.create_solver`.
    :param edata:
        Experimental data to use for simulation.
        A single :class:`ExpData` instance or a sequence of such instances.
        If `None`, no experimental data is used and the model is simulated
        as is.
    :param sensi_method:
        Sensitivity method to use for simulation.
        If `None`, the solver's current sensitivity method is used.
    :param sensi_order:
        Sensitivity order to use for simulation.
        If `None`, the solvers's current sensitivity order is used.
    :param failfast:
        Whether to stop simulations on first failure.
        Only relevant if `edata` is a sequence of :class:`ExpData` instances.
    :param num_threads:
        Number of threads to use for simulation.
        Only relevant if `edata` is a sequence of :class:`ExpData` instances.
    :return:
        A single :class:`ReturnDataView` instance containing the simulation
        results if `edata` is a single :class:`ExpData` instance or `None`.
        If `edata` is a sequence of :class:`ExpData` instances, a list of
        :class:`ReturnDataView` instances is returned.
    """
    return _model_simulate_impl(
        self,
        solver=solver,
        edata=edata,
        failfast=failfast,
        num_threads=num_threads,
        sensi_method=sensi_method,
        sensi_order=sensi_order,
    )
%}
};

// Process symbols in header
%include "amici/model.h"
