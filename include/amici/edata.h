#ifndef AMICI_EDATA_H
#define AMICI_EDATA_H

#include "amici/defines.h"
#include "amici/misc.h"
#include "amici/simulation_parameters.h"

#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace amici {

class Model;
class ReturnData;

/**
 * @brief ExpData carries all information about experimental or
 * condition-specific data.
 *
 * Measurements and their noise scales are stored sparsely: for each time
 * point, only those of the observables with a measurement or a noise scale.
 *
 * When simulating with an ExpData, its settings take precedence over the
 * corresponding Model settings as follows:
 *
 * - Free parameters, parameter scales, parameter list, fixed parameters,
 *   initial states, initial state sensitivities, and timepoints: if
 *   non-empty; otherwise, the Model's settings are used.
 * - `t_start` and the reinitialization settings: always.
 * - Pre-equilibration and presimulation are defined only by the ExpData:
 *   pre-equilibration is performed if `fixed_parameters_pre_equilibration`
 *   is non-empty, see `t_start_preeq` for its start time. Presimulation is
 *   performed if `t_presim > 0`, see `t_presim`.
 */
class ExpData : public SimulationParameters {

  public:
    /**
     * @brief Default constructor.
     */
    ExpData() = default;

    /**
     * @brief Copy constructor.
     */
    // needs to be declared to be wrapped by SWIG
    ExpData(ExpData const&) = default;

    /**
     * @brief Constructor that only initializes dimensions.
     *
     * @param nytrue Number of observables
     * @param nztrue Number of event outputs
     * @param nmaxevent Maximal number of events to track
     */
    ExpData(int nytrue, int nztrue, int nmaxevent);

    /**
     * @brief constructor that initializes timepoints from vectors
     *
     * @param nytrue Number of observables
     * @param nztrue Number of event outputs
     * @param nmaxevent Maximal number of events to track
     * @param ts Timepoints (dimension: nt)
     */
    ExpData(int nytrue, int nztrue, int nmaxevent, std::vector<realtype> ts);

    /**
     * @brief constructor that initializes timepoints and fixed parameters from
     * vectors
     *
     * @param nytrue Number of observables
     * @param nztrue Number of event outputs
     * @param nmaxevent Maximal number of events to track
     * @param ts Timepoints (dimension: nt)
     * @param fixed_parameters Model variables excluded from sensitivity
     * analysis (dimension: nk)
     */
    ExpData(
        int nytrue, int nztrue, int nmaxevent, std::vector<realtype> ts,
        std::vector<realtype> fixed_parameters
    );

    /**
     * @brief constructor that initializes timepoints and data from vectors
     *
     * @param nytrue Number of observables
     * @param nztrue Number of event outputs
     * @param nmaxevent Maximal number of events to track
     * @param ts Timepoints (dimension: nt)
     * @param my measurements (dimension: nt x nytrue, row-major)
     * @param sigma_y noise scale of measurements
     * (dimension: nt x nytrue, row-major)
     * @param mz event measurements
     * (dimension: nmaxevents x nztrue, row-major)
     * @param sigma_z noise scale of event measurements
     * (dimension: nmaxevents x nztrue, row-major)
     */
    ExpData(
        int nytrue, int nztrue, int nmaxevent, std::vector<realtype> ts,
        std::vector<realtype> const& my, std::vector<realtype> const& sigma_y,
        std::vector<realtype> const& mz, std::vector<realtype> const& sigma_z
    );

    /**
     * @brief Constructor that initializes from the current Model settings.
     *
     * Copies the dimensions, timepoints, fixed parameters, start time
     * (Model::t0()) and reinitialization settings of `model`.
     * Measurements and noise scales are unset; all other settings are left
     * empty, so that the Model's settings apply at simulation time.
     *
     * @param model Model to take the settings from
     */
    explicit ExpData(Model const& model);

    /**
     * @brief Constructor that initializes with ReturnData, adds normally
     * distributed noise according to specified sigmas.
     *
     * @param rdata return data pointer with stored simulation results
     * @param sigma_y scalar noise scales for all observables
     * @param sigma_z scalar noise scales for all event observables
     * @param seed Seed for the random number generator. If a negative number
     * is passed, a random seed is used.
     */
    ExpData(
        ReturnData const& rdata, realtype sigma_y, realtype sigma_z,
        int seed = -1
    );

    /**
     * @brief Constructor that initializes with ReturnData, adds normally
     * distributed noise according to specified sigmas.
     *
     * @param rdata return data pointer with stored simulation results
     * @param sigma_y vector of noise scales for observables
     * (dimension: nytrue or nt x nytrue, row-major)
     * @param sigma_z vector of noise scales for event observables
     * (dimension: nztrue or nmaxevent x nztrue, row-major)
     * @param seed Seed for the random number generator. If a negative number
     * is passed, a random seed is used.
     */
    ExpData(
        ReturnData const& rdata, std::vector<realtype> sigma_y,
        std::vector<realtype> sigma_z, int seed = -1
    );

    ~ExpData() = default;

    friend inline bool operator==(ExpData const& lhs, ExpData const& rhs);

    /**
     * @brief number of observables of the non-augmented model
     *
     * @return number of observables of the non-augmented model
     */
    int nytrue() const;

    /**
     * @brief number of event observables of the non-augmented model
     *
     * @return number of event observables of the non-augmented model
     */
    int nztrue() const;

    /**
     * @brief maximal number of events to track
     *
     * @return maximal number of events to track
     */
    int nmaxevent() const;

    /**
     * @brief number of timepoints
     *
     * @return number of timepoints
     */
    int nt() const;

    /**
     * @brief Set output ts.
     *
     * If the number of timepoint increases, this will grow the
     * observation/sigma matrices and fill new entries with NaN.
     * If the number of ts decreases, this will shrink the
     * observation/sigma matrices.
     *
     * Note that the mapping from ts to measurements will not be
     * preserved. E.g., say there are measurements at t = 2, and this
     * function is called with [1, 2], then the old measurements will belong to
     * t = 1.
     *
     * @param ts ts
     */
    void set_timepoints(std::vector<realtype> const& ts);

    /**
     * @brief Get output timepoints.
     *
     * @return ExpData::ts
     */
    std::vector<realtype> const& get_timepoints() const;

    /**
     * @brief Get timepoint for a specific index.
     *
     * @param it timepoint index
     *
     * @return timepoint timepoint at index
     */
    realtype get_timepoint(int it) const;

    /**
     * @brief Set all measurements.
     *
     * @param my measurements (dimension: nt x nytrue, row-major; NaN for
     * missing measurements), or empty to clear all measurements
     */
    void set_measurements(std::vector<realtype> const& my);

    /**
     * @brief Set measurements for a specific observable.
     *
     * @param my measurements (dimension: nt)
     * @param iy observable index
     */
    void set_measurements(std::vector<realtype> const& my, int iy);

    /**
     * @brief Check whether a measurement is defined at the given indices.
     *
     * @param it time index
     * @param iy observable index
     *
     * @return true if a value is set for the specified indices; otherwise false
     */
    bool is_set_measurement(int it, int iy) const;

    /**
     * @brief Get all measurements as a dense array.
     *
     * @return measurements (dimension: nt x nytrue, row-major; NaN for
     * missing measurements), or empty if the measurements were cleared with
     * an empty `set_measurements` input
     */
    std::vector<realtype> get_measurements() const;

    /**
     * @brief Set noise scales for all measurements.
     *
     * @param sigma noise scales (dimension: nt x nytrue, row-major; NaN for
     * noise scales not given), or empty to clear all noise scales
     */
    void set_noise_scales(std::vector<realtype> const& sigma);

    /**
     * @brief Set identical noise scales for all observables at all time
     * points, also for those without a measurement.
     *
     * This stores a noise scale for each observable at each time point.
     *
     * @param sigma noise scale (dimension: scalar)
     */
    void set_noise_scales(realtype sigma);

    /**
     * @brief Set measurement noise scales of for a observable.
     *
     * @param sigma noise scales (dimension: nt)
     * @param iy observable index
     */
    void set_noise_scales(std::vector<realtype> const& sigma, int iy);

    /**
     * @brief Set all noise scales for a specific observable to the
     * input value.
     *
     * @param sigma noise scale (dimension: scalar)
     * @param iy observable index
     */
    void set_noise_scales(realtype sigma, int iy);

    /**
     * @brief Check whether a noise scale is defined at the given indices.
     *
     * @param it time index
     * @param iy observable index
     * @return true if a value is set for the specified indices; otherwise false
     */
    bool is_set_noise_scale(int it, int iy) const;

    /**
     * @brief Get measurement noise scales as a dense array.
     *
     * @return noise scales of measurements (dimension: nt x nytrue,
     * row-major; NaN for noise scales not given), or empty if the noise
     * scales were cleared with an empty `set_noise_scales` input
     */
    std::vector<realtype> get_noise_scales() const;

    /**
     * @brief Set all measurements and noise scales from coordinate lists.
     *
     * Replaces all measurements and noise scales; those not given are unset.
     * Entry `i` is the measurement and the noise scale of observable
     * `observable_indices[i]` at time index `time_indices[i]`.
     *
     * @param time_indices time indices
     * @param observable_indices observable indices
     * @param measurements measurements (NaN: no measurement)
     * @param noise_scales noise scales (NaN: no noise scale given)
     */
    void set_sparse_data(
        std::vector<int> const& time_indices,
        std::vector<int> const& observable_indices,
        std::vector<realtype> const& measurements,
        std::vector<realtype> const& noise_scales
    );

    /**
     * @brief Get the observables with a measurement or a noise scale at a
     * time point.
     *
     * @param it time index
     * @return observable indices, in increasing order
     */
    gsl::span<int const> get_data_observables(int it) const;

    /**
     * @brief Get the measurements of the observables returned by
     * `get_data_observables`.
     *
     * @param it time index
     * @return measurements (NaN: no measurement)
     */
    gsl::span<realtype const> get_sparse_measurements(int it) const;

    /**
     * @brief Get the noise scales of the observables returned by
     * `get_data_observables`.
     *
     * @param it time index
     * @return noise scales (NaN: no noise scale given)
     */
    gsl::span<realtype const> get_sparse_noise_scales(int it) const;

    /**
     * @brief Call `f(iy, measurement)` for each observable `iy` with a
     * measurement at a time point, in increasing order of `iy`.
     *
     * @param it time index
     * @param f function
     */
    template <typename F> void for_each_measurement(int it, F&& f) const {
        auto const observables = get_data_observables(it);
        auto const measurements = get_sparse_measurements(it);
        for (std::size_t k = 0; k < observables.size(); ++k) {
            if (!std::isnan(measurements[k]))
                f(observables[k], measurements[k]);
        }
    }

    /**
     * @brief Set event measurements.
     *
     * @param mz event measurements (dimension: nmaxevent x nztrue,
     * row-major)
     */
    void set_event_measurements(std::vector<realtype> const& mz);

    /**
     * @brief Set event measurements for a specific event observable.
     *
     * @param mz event measurements (dimension: nmaxevent)
     * @param iz event observable index
     */
    void set_event_measurements(std::vector<realtype> const& mz, int iz);

    /**
     * @brief Check whether an event measurement is defined at the given
     * indices.
     *
     * @param ie event index
     * @param iz event observable index
     * @return true if a value is set for the specified indices; otherwise false
     */
    bool is_set_event_measurement(int ie, int iz) const;

    /**
     * @brief Get all event measurements.
     *
     * @return event measurements
     */
    std::vector<realtype> const& get_event_measurements() const;

    /**
     * @brief Get pointer to event measurements at ie-th occurrence.
     *
     * @param ie event occurrence
     *
     * @return pointer to event measurements at ie-th occurrence
     */
    realtype const* get_event_measurements_ptr(int ie) const;

    /**
     * @brief Set noise scales of event measurements.
     *
     * @param sigma noise scales of event measurements
     */
    void set_event_noise_scales(std::vector<realtype> const& sigma);

    /**
     * @brief Set noise scales of all event measurements.
     *
     * @param sigma noise scale (dimension: scalar)
     */
    void set_event_noise_scales(realtype sigma);

    /**
     * @brief Set noise scales for a specific event observable.
     *
     * @param sigma noise scales of observed data
     * (dimension: nmaxevent)
     * @param iz event observable index
     */
    void set_event_noise_scales(std::vector<realtype> const& sigma, int iz);

    /**
     * @brief Set all noise scales for a specific event observable.
     *
     * @param sigma noise scale (dimension: scalar)
     * @param iz event observable index
     */
    void set_event_noise_scales(realtype sigma, int iz);

    /**
     * @brief Check whether an event noise scale is defined at the given
     * indices.
     *
     * @param ie event occurence
     * @param iz event observable index
     * @return true if a value is set for the specified indices; otherwise false
     */
    bool is_set_event_noise_scale(int ie, int iz) const;

    /**
     * @brief Get noise scale of observed event data.
     *
     * @return noise scale of observed event data
     */
    std::vector<realtype> const& get_event_noise_scales() const;

    /**
     * @brief Get pointer to noise scale of
     * observed event data at ie-th occurrence.
     *
     * @param ie event occurrence
     *
     * @return pointer to noise scale of observed event data at ie-th
     * occurrence
     */
    realtype const* get_event_noise_scales_ptr(int ie) const;

    /**
     * @brief Set all observations and their noise scales to NaN.
     *
     * Useful, e.g., after calling ExpData::setTimepoints.
     */
    void clear_observations();

    /**
     * @brief Arbitrary (not necessarily unique) identifier.
     */
    std::string id;

  protected:
    /**
     * @brief adapts the storage of measurements and noise scales to `nt`,
     * and resizes event_measurements_ and event_noise_scales_
     */
    void apply_dimensions();

    /**
     * @brief adapts the storage of measurements and noise scales to `nt`:
     * removes the data of dropped time points and adds time points without
     * data
     */
    void apply_data_dimension();

    /**
     * @brief Position of the data of an observable at a time point in
     * `data_observables_`, `measurements_` and `noise_scales_`.
     *
     * @param it time index
     * @param iy observable index
     * @return position, or -1 if there is neither a measurement nor a noise
     * scale
     */
    std::ptrdiff_t data_position(int it, int iy) const;

    /**
     * @brief Replace the measurements or the noise scales of all
     * observables, or of one observable, at all time points.
     *
     * @param noise_scales replace the noise scales (`true`) or the
     * measurements (`false`)
     * @param iy observable index, or -1 for all observables
     * @param value_at new value for a time index and an observable index
     * (NaN: unset)
     */
    void replace_data(
        bool noise_scales, int iy,
        std::function<realtype(int, int)> const& value_at
    );

    /**
     * @brief Throw if an observable index is out of range.
     *
     * @param iy observable index
     */
    void check_observable_index(int iy) const;

    /**
     * @brief resizes event_measurements_ and event_noise_scales_
     */
    void apply_event_dimension();

    /**
     * @brief checker for dimensions of input measurements_ or noise_scales_
     *
     * @param input vector input to be checked
     * @param fieldname name of the input
     */
    void check_data_dimension(
        std::vector<realtype> const& input, char const* fieldname
    ) const;

    /**
     * @brief checker for dimensions of input event_measurements_ or
     * event_noise_scales_
     *
     * @param input vector input to be checked
     * @param fieldname name of the input
     */
    void check_events_dimension(
        std::vector<realtype> const& input, char const* fieldname
    ) const;

    /** @brief number of observables */
    int nytrue_{0};

    /** @brief number of event observables */
    int nztrue_{0};

    /** @brief maximal number of event occurrences */
    int nmaxevent_{0};

    /**
     * @brief Start of the data of each time point in `data_observables_`,
     * `measurements_` and `noise_scales_` (dimension: nt + 1)
     */
    std::vector<int> data_indexptrs_{0};

    /**
     * @brief Observables with a measurement or a noise scale, in increasing
     * order for each time point
     */
    std::vector<int> data_observables_;

    /** @brief Measurements of `data_observables_` (NaN: not set) */
    std::vector<realtype> measurements_;

    /** @brief Noise scales of `data_observables_` (NaN: not set) */
    std::vector<realtype> noise_scales_;

    /** @brief Whether the measurements were cleared by an empty input */
    bool measurements_cleared_{false};

    /** @brief Whether the noise scales were cleared by an empty input */
    bool noise_scales_cleared_{false};

    /**
     * @brief observed events (dimension: nmaxevents x nztrue, row-major)
     */
    std::vector<realtype> event_measurements_;

    /**
     * @brief noise scale of observed events/roots
     * (dimension: nmaxevents x nztrue, row-major)
     */
    std::vector<realtype> event_noise_scales_;
};

/**
 * @brief Equality operator
 *
 * @param lhs some object
 * @param rhs another object
 * @return `true`, if both arguments are equal; `false` otherwise.
 */
inline bool operator==(ExpData const& lhs, ExpData const& rhs) {
    return *dynamic_cast<SimulationParameters const*>(&lhs)
               == *dynamic_cast<SimulationParameters const*>(&rhs)
           && lhs.id == rhs.id && lhs.nytrue_ == rhs.nytrue_
           && lhs.nztrue_ == rhs.nztrue_ && lhs.nmaxevent_ == rhs.nmaxevent_
           && lhs.data_indexptrs_ == rhs.data_indexptrs_
           && lhs.data_observables_ == rhs.data_observables_
           && is_equal(lhs.measurements_, rhs.measurements_)
           && is_equal(lhs.noise_scales_, rhs.noise_scales_)
           && lhs.measurements_cleared_ == rhs.measurements_cleared_
           && lhs.noise_scales_cleared_ == rhs.noise_scales_cleared_
           && is_equal(lhs.event_measurements_, rhs.event_measurements_)
           && is_equal(lhs.event_noise_scales_, rhs.event_noise_scales_);
}

/**
 * @brief checks input vector of sigmas for not strictly positive values
 *
 * @param sigmaVector vector input to be checked
 * @param vectorName name of the input
 */
void check_sigma_positivity(
    std::vector<realtype> const& sigmaVector, char const* vectorName
);

/**
 * @brief checks input scalar sigma for not strictly positive value
 *
 * @param sigma input to be checked
 * @param sigmaName name of the input
 */
void check_sigma_positivity(realtype sigma, char const* sigmaName);

/**
 * @brief The ConditionContext class applies condition-specific amici::Model
 * settings and restores them when going out of scope
 */
class ConditionContext : public ContextManager {
  public:
    /**
     * @brief Apply condition-specific settings from edata to model while
     * keeping a backup of the original values.
     *
     * @param model
     * @param edata
     * @param fpc flag indicating which fixedParameter from edata to apply
     */
    explicit ConditionContext(
        Model* model, ExpData const* edata = nullptr,
        FixedParameterContext fpc = FixedParameterContext::simulation
    );

    ConditionContext& operator=(ConditionContext const& other) = delete;

    ~ConditionContext();

    /**
     * @brief Apply condition-specific settings from edata to the
     * constructor-supplied model, not changing the settings which were
     * backed-up in the constructor call.
     *
     * @param edata
     * @param fpc flag indicating which fixedParameter from edata to apply
     */
    void apply_condition(ExpData const* edata, FixedParameterContext fpc);

    /**
     * @brief Restore original settings on constructor-supplied amici::Model.
     *
     * Will be called during destruction. Explicit call is generally not
     * necessary.
     */
    void restore();

  private:
    Model* model_ = nullptr;
    std::vector<realtype> original_x0_;
    std::vector<realtype> original_sx0_;
    std::vector<realtype> original_parameters_;
    std::vector<realtype> original_fixed_parameters_;
    realtype original_tstart_;
    realtype original_tstart_preeq_;
    std::vector<realtype> original_timepoints_;
    std::vector<int> original_parameter_list_;
    std::vector<ParameterScaling> original_scaling_;
    bool original_reinitialize_fixed_parameter_initial_states_;
    std::vector<int> original_reinitialization_state_idxs;
};

} // namespace amici

#endif /* AMICI_EDATA_H */
