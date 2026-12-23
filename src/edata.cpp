#include "amici/edata.h"
#include "amici/defines.h"
#include "amici/model.h"
#include "amici/rdata.h"
#include "amici/symbolic_functions.h" // get_nan

#include <algorithm>
#include <numeric>
#include <random>
#include <utility>

namespace amici {

using std::isnan;

ExpData::ExpData(int const nytrue, int const nztrue, int const nmaxevent)
    : nytrue_(nytrue)
    , nztrue_(nztrue)
    , nmaxevent_(nmaxevent) {
    apply_dimensions();
}

ExpData::ExpData(
    int const nytrue, int const nztrue, int const nmaxevent,
    std::vector<realtype> ts
)
    : SimulationParameters(ts)
    , nytrue_(nytrue)
    , nztrue_(nztrue)
    , nmaxevent_(nmaxevent) {
    apply_dimensions();
}

ExpData::ExpData(
    int const nytrue, int const nztrue, int const nmaxevent,
    std::vector<realtype> ts, std::vector<realtype> fixed_parameters
)
    : SimulationParameters(ts)
    , nytrue_(nytrue)
    , nztrue_(nztrue)
    , nmaxevent_(nmaxevent) {
    this->fixed_parameters = std::move(fixed_parameters);
    apply_dimensions();
}

ExpData::ExpData(
    int const nytrue, int const nztrue, int const nmaxevent,
    std::vector<realtype> ts, std::vector<realtype> const& my,
    std::vector<realtype> const& sigma_y, std::vector<realtype> const& mz,
    std::vector<realtype> const& sigma_z
)
    : SimulationParameters(ts)
    , nytrue_(nytrue)
    , nztrue_(nztrue)
    , nmaxevent_(nmaxevent) {
    apply_dimensions();
    set_measurements(my);
    set_noise_scales(sigma_y);
    set_event_measurements(mz);
    set_event_noise_scales(sigma_z);
}

ExpData::ExpData(Model const& model)
    : ExpData(
          model.nytrue, model.nztrue, model.n_max_event(),
          model.get_timepoints(), model.get_fixed_parameters()
      ) {
    reinitialize_fixed_parameter_initial_states
        = model.get_reinitialize_fixed_parameter_initial_states()
          && model.get_reinitialization_state_idxs().empty();
    // The model's reinitialization setting applies to the start of both
    // presimulation and the main simulation.
    reinitialization_state_idxs_presim
        = model.get_reinitialization_state_idxs();
    reinitialization_state_idxs_sim = model.get_reinitialization_state_idxs();
}

ExpData::ExpData(
    ReturnData const& rdata, realtype const sigma_y, realtype const sigma_z,
    int const seed
)
    : ExpData(
          rdata, std::vector<realtype>(rdata.nytrue * rdata.nt, sigma_y),
          std::vector<realtype>(rdata.nztrue * rdata.nmaxevent, sigma_z), seed
      ) {}

ExpData::ExpData(
    ReturnData const& rdata, std::vector<realtype> sigma_y,
    std::vector<realtype> sigma_z, int const seed
)
    : ExpData(rdata.nytrue, rdata.nztrue, rdata.nmaxevent, rdata.ts) {
    if (sigma_y.size() != static_cast<unsigned>(nytrue_)
        && sigma_y.size() != static_cast<unsigned>(nytrue_) * nt())
        throw AmiException(
            "Dimension of sigma_y must be %d or %d, was %d", nytrue_,
            nytrue_ * nt(), sigma_y.size()
        );

    if (sigma_z.size() != static_cast<unsigned>(nztrue_)
        && sigma_z.size() != static_cast<unsigned>(nztrue_) * nmaxevent_)
        throw AmiException(
            "Dimension of sigma_z must be %d or %d, was %d", nztrue_,
            nztrue_ * nmaxevent_, sigma_z.size()
        );

    if (rdata.y.size() != static_cast<std::size_t>(rdata.nt) * rdata.ny)
        throw AmiException(
            "ReturnData does not contain the simulated observables `y`, which "
            "are not reported with RDataReporting::likelihood."
        );
    if (rdata.z.size() != static_cast<std::size_t>(rdata.nmaxevent) * rdata.nz)
        throw AmiException(
            "ReturnData does not contain the simulated event observables `z`, "
            "which are only reported with RDataReporting::full."
        );

    std::mt19937 gen{seed < 0 ? std::random_device()() : seed};

    realtype sigma;

    check_sigma_positivity(sigma_y, "sigma_y");
    check_sigma_positivity(sigma_z, "sigma_z");

    std::vector<realtype> measurements(nt() * nytrue_);
    std::vector<realtype> noise_scales(nt() * nytrue_);
    for (int iy = 0; iy < nytrue_; ++iy) {
        for (int it = 0; it < nt(); ++it) {
            sigma = sigma_y.size() == static_cast<unsigned>(nytrue_)
                        ? sigma_y.at(iy)
                        : sigma_y.at(iy + nytrue_ * it);
            std::normal_distribution<> e{0, sigma};
            measurements.at(iy + nytrue_ * it)
                = rdata.y.at(iy + rdata.ny * it) + e(gen);
            noise_scales.at(iy + nytrue_ * it) = sigma;
        }
    }
    set_measurements(measurements);
    set_noise_scales(noise_scales);

    for (int iz = 0; iz < nztrue_; ++iz) {
        for (int ie = 0; ie < nmaxevent_; ++ie) {
            sigma = sigma_z.size() == static_cast<unsigned>(nztrue_)
                        ? sigma_z.at(iz)
                        : sigma_z.at(iz + nztrue_ * ie);
            std::normal_distribution<> e{0, sigma};
            event_measurements_.at(iz + rdata.nztrue * ie)
                = rdata.z.at(iz + rdata.nz * ie) + e(gen);
            event_noise_scales_.at(iz + rdata.nztrue * ie) = sigma;
        }
    }

    id = rdata.id;
}

void ExpData::set_timepoints(std::vector<realtype> const& ts) {
    if (!std::ranges::is_sorted(ts))
        throw AmiException(
            "Encountered non-monotonic timepoints, please order timepoints "
            "such that they are monotonically increasing!"
        );
    timepoints = ts;
    apply_data_dimension();
}

std::vector<realtype> const& ExpData::get_timepoints() const {
    return timepoints;
}

int ExpData::nt() const { return gsl::narrow<int>(timepoints.size()); }

realtype ExpData::get_timepoint(int const it) const {
    return timepoints.at(it);
}

void ExpData::check_observable_index(int const iy) const {
    if (iy < 0 || iy >= nytrue_)
        throw AmiException(
            "Observable index %i out of range [0, %i)", iy, nytrue_
        );
}

std::ptrdiff_t ExpData::data_position(int const it, int const iy) const {
    if (it < 0 || it >= nt())
        throw std::out_of_range("Time index out of range");
    if (iy < 0 || iy >= nytrue_)
        throw std::out_of_range("Observable index out of range");
    auto const first = data_observables_.begin() + data_indexptrs_.at(it);
    auto const last = data_observables_.begin() + data_indexptrs_.at(it + 1);
    auto const pos = std::lower_bound(first, last, iy);
    if (pos == last || *pos != iy)
        return -1;
    return pos - data_observables_.begin();
}

void ExpData::replace_data(
    bool const noise_scales, int const iy,
    std::function<realtype(int, int)> const& value_at
) {
    std::vector<int> indexptrs(nt() + 1, 0);
    std::vector<int> observables;
    std::vector<realtype> measurements;
    std::vector<realtype> sigmas;
    auto const reserve = iy < 0 ? static_cast<std::size_t>(nt()) * nytrue_
                                : data_observables_.size() + nt();
    observables.reserve(reserve);
    measurements.reserve(reserve);
    sigmas.reserve(reserve);

    // append an entry with the new value for the replaced field and the
    // current value of the other one, unless both are unset
    auto append = [&](int const it, int const jy, std::ptrdiff_t const pos) {
        auto measurement = pos < 0 ? get_nan() : measurements_[pos];
        auto sigma = pos < 0 ? get_nan() : noise_scales_[pos];
        (noise_scales ? sigma : measurement) = value_at(it, jy);
        if (isnan(measurement) && isnan(sigma))
            return;
        observables.push_back(jy);
        measurements.push_back(measurement);
        sigmas.push_back(sigma);
    };
    // append an existing entry unchanged
    auto keep = [&](std::ptrdiff_t const pos) {
        observables.push_back(data_observables_[pos]);
        measurements.push_back(measurements_[pos]);
        sigmas.push_back(noise_scales_[pos]);
    };

    for (int it = 0; it < nt(); ++it) {
        auto pos = static_cast<std::ptrdiff_t>(data_indexptrs_.at(it));
        auto const end
            = static_cast<std::ptrdiff_t>(data_indexptrs_.at(it + 1));
        for (int jy = iy < 0 ? 0 : iy; jy < (iy < 0 ? nytrue_ : iy + 1); ++jy) {
            // existing entries of other observables before jy
            for (; pos < end && data_observables_[pos] < jy; ++pos)
                if (iy >= 0)
                    keep(pos);
            if (pos < end && data_observables_[pos] == jy)
                append(it, jy, pos++);
            else
                append(it, jy, -1);
        }
        // existing entries of other observables after iy
        for (; iy >= 0 && pos < end; ++pos)
            keep(pos);
        indexptrs[it + 1] = gsl::narrow<int>(observables.size());
    }

    data_indexptrs_ = std::move(indexptrs);
    data_observables_ = std::move(observables);
    measurements_ = std::move(measurements);
    noise_scales_ = std::move(sigmas);
}

void ExpData::set_measurements(std::vector<realtype> const& measurements) {
    check_data_dimension(measurements, "measurements");
    if (measurements.empty()) {
        replace_data(false, -1, [](int, int) { return get_nan(); });
        measurements_cleared_ = true;
        return;
    }
    replace_data(false, -1, [&](int const it, int const iy) {
        return measurements[it * nytrue_ + iy];
    });
    measurements_cleared_ = false;
}

void ExpData::set_measurements(
    std::vector<realtype> const& measurements, int const iy
) {
    if (measurements.size() != static_cast<unsigned>(nt()))
        throw AmiException(
            "Input measurements did not match dimensions nt (%i), was %i", nt(),
            measurements.size()
        );
    check_observable_index(iy);
    if (measurements_cleared_)
        throw AmiException("Measurements were cleared, set all of them first");
    replace_data(false, iy, [&](int const it, int) {
        return measurements[it];
    });
}

bool ExpData::is_set_measurement(int const it, int const iy) const {
    if (measurements_cleared_)
        return false;
    auto const pos = data_position(it, iy);
    return pos >= 0 && !isnan(measurements_[pos]);
}

std::vector<realtype> ExpData::get_measurements() const {
    if (measurements_cleared_)
        return {};
    std::vector<realtype> dense(nt() * nytrue_, get_nan());
    for (int it = 0; it < nt(); ++it) {
        for (auto pos = data_indexptrs_.at(it);
             pos < data_indexptrs_.at(it + 1); ++pos)
            dense[it * nytrue_ + data_observables_[pos]] = measurements_[pos];
    }
    return dense;
}

void ExpData::set_noise_scales(std::vector<realtype> const& sigma_y) {
    check_data_dimension(sigma_y, "sigma_y");
    check_sigma_positivity(sigma_y, "sigma_y");
    if (sigma_y.empty()) {
        replace_data(true, -1, [](int, int) { return get_nan(); });
        noise_scales_cleared_ = true;
        return;
    }
    replace_data(true, -1, [&](int const it, int const iy) {
        return sigma_y[it * nytrue_ + iy];
    });
    noise_scales_cleared_ = false;
}

void ExpData::set_noise_scales(realtype const sigma) {
    check_sigma_positivity(sigma, "sigma");
    replace_data(true, -1, [sigma](int, int) { return sigma; });
    noise_scales_cleared_ = false;
}

void ExpData::set_noise_scales(
    std::vector<realtype> const& sigma_y, int const iy
) {
    if (sigma_y.size() != static_cast<unsigned>(nt()))
        throw AmiException(
            "Input sigma_y did not match dimensions nt (%i), was %i", nt(),
            sigma_y.size()
        );
    check_sigma_positivity(sigma_y, "sigma_y");
    check_observable_index(iy);
    if (noise_scales_cleared_)
        throw AmiException("Noise scales were cleared, set all of them first");
    replace_data(true, iy, [&](int const it, int) { return sigma_y[it]; });
}

void ExpData::set_noise_scales(realtype const sigma, int const iy) {
    check_sigma_positivity(sigma, "sigma");
    check_observable_index(iy);
    if (noise_scales_cleared_)
        throw AmiException("Noise scales were cleared, set all of them first");
    replace_data(true, iy, [sigma](int, int) { return sigma; });
}

bool ExpData::is_set_noise_scale(int const it, int const iy) const {
    if (noise_scales_cleared_)
        return false;
    auto const pos = data_position(it, iy);
    return pos >= 0 && !isnan(noise_scales_[pos]);
}

std::vector<realtype> ExpData::get_noise_scales() const {
    if (noise_scales_cleared_)
        return {};
    std::vector<realtype> dense(nt() * nytrue_, get_nan());
    for (int it = 0; it < nt(); ++it) {
        for (auto pos = data_indexptrs_.at(it);
             pos < data_indexptrs_.at(it + 1); ++pos)
            dense[it * nytrue_ + data_observables_[pos]] = noise_scales_[pos];
    }
    return dense;
}

void ExpData::set_sparse_data(
    std::vector<int> const& time_indices,
    std::vector<int> const& observable_indices,
    std::vector<realtype> const& measurements,
    std::vector<realtype> const& noise_scales
) {
    auto const n = time_indices.size();
    if (observable_indices.size() != n || measurements.size() != n
        || noise_scales.size() != n)
        throw AmiException(
            "Inputs of set_sparse_data must have the same length, were %i, "
            "%i, %i, %i",
            n, observable_indices.size(), measurements.size(),
            noise_scales.size()
        );
    for (std::size_t i = 0; i < n; ++i) {
        if (time_indices[i] < 0 || time_indices[i] >= nt())
            throw AmiException(
                "Time index %i out of range [0, %i)", time_indices[i], nt()
            );
        check_observable_index(observable_indices[i]);
    }
    check_sigma_positivity(noise_scales, "noise_scales");

    // entries by time and observable
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    auto key = [&](std::size_t const i) {
        return std::pair{time_indices[i], observable_indices[i]};
    };
    std::ranges::sort(order, {}, key);

    // The current data are only replaced once all entries are checked.
    std::vector<int> indexptrs(nt() + 1, 0);
    std::vector<int> sorted_observables;
    std::vector<realtype> sorted_measurements;
    std::vector<realtype> sorted_noise_scales;
    sorted_observables.reserve(n);
    sorted_measurements.reserve(n);
    sorted_noise_scales.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
        auto const i = order[k];
        if (k > 0 && key(order[k - 1]) == key(i))
            throw AmiException(
                "Duplicate data for observable %i at time index %i",
                observable_indices[i], time_indices[i]
            );
        if (isnan(measurements[i]) && isnan(noise_scales[i]))
            continue;
        ++indexptrs[time_indices[i] + 1];
        sorted_observables.push_back(observable_indices[i]);
        sorted_measurements.push_back(measurements[i]);
        sorted_noise_scales.push_back(noise_scales[i]);
    }
    std::partial_sum(indexptrs.begin(), indexptrs.end(), indexptrs.begin());
    data_indexptrs_ = std::move(indexptrs);
    data_observables_ = std::move(sorted_observables);
    measurements_ = std::move(sorted_measurements);
    noise_scales_ = std::move(sorted_noise_scales);
    measurements_cleared_ = false;
    noise_scales_cleared_ = false;
}

gsl::span<int const> ExpData::get_data_observables(int const it) const {
    auto const begin = data_indexptrs_.at(it);
    return gsl::make_span(data_observables_)
        .subspan(begin, data_indexptrs_.at(it + 1) - begin);
}

gsl::span<realtype const> ExpData::get_sparse_measurements(int const it) const {
    auto const begin = data_indexptrs_.at(it);
    return gsl::make_span(measurements_)
        .subspan(begin, data_indexptrs_.at(it + 1) - begin);
}

gsl::span<realtype const> ExpData::get_sparse_noise_scales(int const it) const {
    auto const begin = data_indexptrs_.at(it);
    return gsl::make_span(noise_scales_)
        .subspan(begin, data_indexptrs_.at(it + 1) - begin);
}

void ExpData::set_event_measurements(
    std::vector<realtype> const& event_measurements
) {
    check_events_dimension(event_measurements, "event_measurements");

    if (event_measurements.size()
        == static_cast<unsigned>(nmaxevent_) * nztrue_)
        event_measurements_ = event_measurements;
    else if (event_measurements.empty())
        event_measurements_.clear();
}

void ExpData::set_event_measurements(
    std::vector<realtype> const& event_measurements, int const iz
) {
    if (event_measurements.size() != static_cast<unsigned>(nmaxevent_)) {
        throw AmiException(
            "Input event_measurements did not match dimensions nmaxevent (%i), "
            "was "
            "%i",
            nmaxevent_, event_measurements.size()
        );
    }

    for (int ie = 0; ie < nmaxevent_; ++ie)
        event_measurements_.at(iz + ie * nztrue_) = event_measurements.at(ie);
}

bool ExpData::is_set_event_measurement(int const ie, int const iz) const {
    return !event_measurements_.empty()
           && !isnan(event_measurements_.at(ie * nztrue_ + iz));
}

std::vector<realtype> const& ExpData::get_event_measurements() const {
    return event_measurements_;
}

realtype const* ExpData::get_event_measurements_ptr(int const ie) const {
    if (!event_measurements_.empty())
        return &event_measurements_.at(ie * nztrue_);

    return nullptr;
}

void ExpData::set_event_noise_scales(std::vector<realtype> const& sigma_z) {
    check_events_dimension(sigma_z, "sigma_z");
    check_sigma_positivity(sigma_z, "sigma_z");

    if (sigma_z.size() == (unsigned)nmaxevent_ * nztrue_)
        event_noise_scales_ = sigma_z;
    else if (sigma_z.empty())
        event_noise_scales_.clear();
}

void ExpData::set_event_noise_scales(realtype const sigma) {
    check_sigma_positivity(sigma, "sigma");
    std::ranges::fill(event_noise_scales_, sigma);
}

void ExpData::set_event_noise_scales(
    std::vector<realtype> const& sigma_z, int const iz
) {
    if (sigma_z.size() != (unsigned)nmaxevent_)
        throw AmiException(
            "Input sigma_z did not match dimensions nmaxevent "
            "(%i), was %i",
            nmaxevent_, sigma_z.size()
        );
    check_sigma_positivity(sigma_z, "sigma_z");

    for (int ie = 0; ie < nmaxevent_; ++ie)
        event_noise_scales_.at(iz + ie * nztrue_) = sigma_z.at(ie);
}

void ExpData::set_event_noise_scales(realtype const sigma, int const iz) {
    check_sigma_positivity(sigma, "sigma");

    for (int ie = 0; ie < nmaxevent_; ++ie)
        event_noise_scales_.at(iz + ie * nztrue_) = sigma;
}

bool ExpData::is_set_event_noise_scale(int const ie, int const iz) const {
    if (!event_noise_scales_.empty()) // avoid out of bound memory access
        return !isnan(event_noise_scales_.at(ie * nztrue_ + iz));

    return false;
}

std::vector<realtype> const& ExpData::get_event_noise_scales() const {
    return event_noise_scales_;
}

realtype const* ExpData::get_event_noise_scales_ptr(int const ie) const {
    if (!event_noise_scales_.empty())
        return &event_noise_scales_.at(ie * nztrue_);

    return nullptr;
}

void ExpData::clear_observations() {
    // `measurements_cleared_` and `noise_scales_cleared_` are kept: data
    // that were cleared by an empty input stay cleared, other data are unset
    std::ranges::fill(data_indexptrs_, 0);
    data_observables_.clear();
    measurements_.clear();
    noise_scales_.clear();
    std::ranges::fill(event_measurements_, get_nan());
    std::ranges::fill(event_noise_scales_, get_nan());
}

void ExpData::apply_dimensions() {
    apply_data_dimension();
    apply_event_dimension();
}

void ExpData::apply_data_dimension() {
    // time points without data are added; the data of dropped time points
    // is removed
    data_indexptrs_.resize(nt() + 1, data_indexptrs_.back());
    auto const num_entries = data_indexptrs_.back();
    data_observables_.resize(num_entries);
    measurements_.resize(num_entries);
    noise_scales_.resize(num_entries);
    measurements_cleared_ = false;
    noise_scales_cleared_ = false;
}

void ExpData::apply_event_dimension() {
    event_measurements_.resize(nmaxevent_ * nztrue_, get_nan());
    event_noise_scales_.resize(nmaxevent_ * nztrue_, get_nan());
}

void ExpData::check_data_dimension(
    std::vector<realtype> const& input, char const* fieldname
) const {
    if (input.size() != static_cast<unsigned>(nt()) * nytrue_ && !input.empty())
        throw AmiException(
            "Input %s did not match dimensions nt (%i) x nytrue (%i), was %i",
            fieldname, nt(), nytrue_, input.size()
        );
}

void ExpData::check_events_dimension(
    std::vector<realtype> const& input, char const* fieldname
) const {
    if (input.size() != static_cast<unsigned>(nmaxevent_) * nztrue_
        && !input.empty())
        throw AmiException(
            "Input %s did not match dimensions nt (%i) x nytrue (%i), was %i",
            fieldname, nmaxevent_, nztrue_, input.size()
        );
}

void check_sigma_positivity(
    std::vector<realtype> const& sigmaVector, char const* vectorName
) {
    for (auto&& sigma : sigmaVector)
        check_sigma_positivity(sigma, vectorName);
}

void check_sigma_positivity(realtype const sigma, char const* sigmaName) {
    if (sigma <= 0.0)
        throw AmiException(
            "Encountered sigma <= 0 in %s! value: %f", sigmaName, sigma
        );
}

int ExpData::nytrue() const { return nytrue_; }

int ExpData::nztrue() const { return nztrue_; }

int ExpData::nmaxevent() const { return nmaxevent_; }

ConditionContext::ConditionContext(
    Model* model, ExpData const* edata, FixedParameterContext fpc
)
    : model_(model)
    , original_parameters_(model->get_free_parameters())
    , original_fixed_parameters_(model->get_fixed_parameters())
    , original_tstart_(model->t0())
    , original_tstart_preeq_(model->t0_preeq())
    , original_timepoints_(model->get_timepoints())
    , original_parameter_list_(model->get_parameter_list())
    , original_scaling_(model->get_parameter_scale())
    , original_reinitialize_fixed_parameter_initial_states_(
          model->get_reinitialize_fixed_parameter_initial_states()
          && model->get_reinitialization_state_idxs().empty()
      )
    , original_reinitialization_state_idxs(
          model->get_reinitialization_state_idxs()
      ) {
    if (model->has_custom_initial_state())
        original_x0_ = model->get_initial_state();

    if (model->has_custom_initial_state_sensitivities())
        original_sx0_ = model->get_initial_state_sensitivities();

    apply_condition(edata, fpc);
}

ConditionContext::~ConditionContext() { restore(); }

void ConditionContext::apply_condition(
    ExpData const* edata, FixedParameterContext fpc
) {
    if (!edata)
        return;

    // this needs to go first, otherwise nplist will not have the right
    // dimension for all other fields that depend on Model::nplist
    if (!edata->plist.empty())
        model_->set_parameter_list(edata->plist);

    // this needs to go second as setParameterScale will reset sx0
    if (!edata->pscale.empty()) {
        if (edata->pscale.size() != (unsigned)model_->np())
            throw AmiException(
                "Number of parameters (%d) in model does not"
                " match ExpData (%zd).",
                model_->np(), edata->pscale.size()
            );
        model_->set_parameter_scale(edata->pscale);
    }

    // this needs to be set in the model before handling initial state
    // sensitivities, which may be unscaled using model parameter values
    if (!edata->free_parameters.empty()) {
        if (edata->free_parameters.size() != (unsigned)model_->np())
            throw AmiException(
                "Number of parameters (%d) in model does not"
                " match ExpData (%zd).",
                model_->np(), edata->free_parameters.size()
            );
        model_->set_free_parameters(edata->free_parameters);
    }

    if (!edata->x0.empty()) {
        if (edata->x0.size() != (unsigned)model_->nx_rdata)
            throw AmiException(
                "Number of initial conditions (%d) in model does"
                " not match ExpData (%zd).",
                model_->nx_rdata, edata->x0.size()
            );
        model_->set_initial_state(edata->x0);
    }

    if (!edata->sx0.empty()) {
        if (edata->sx0.size() != (unsigned)model_->nx_rdata * model_->nplist())
            throw AmiException(
                "Number of initial conditions sensitivities (%d)"
                " in model does not match ExpData (%zd).",
                model_->nx_rdata * model_->nplist(), edata->sx0.size()
            );
        model_->set_initial_state_sensitivities(edata->sx0);
    }

    model_->set_reinitialize_fixed_parameter_initial_states(
        edata->reinitialize_fixed_parameter_initial_states
    );

    switch (fpc) {
    case FixedParameterContext::simulation:
        if (!edata->fixed_parameters.empty()) {
            // fixed parameter in model are superseded by those provided in
            // edata
            if (edata->fixed_parameters.size() != (unsigned)model_->nk())
                throw AmiException(
                    "Number of fixed parameters (%d) in model does"
                    "not match ExpData (%zd).",
                    model_->nk(), edata->fixed_parameters.size()
                );
            model_->set_fixed_parameters(edata->fixed_parameters);
        }
        // Applies independently of whether fixed parameters are provided,
        // consistent with `reinitialize_fixed_parameter_initial_states`.
        if (!edata->reinitialize_fixed_parameter_initial_states)
            model_->set_reinitialization_state_idxs(
                edata->reinitialization_state_idxs_sim
            );
        break;
    case FixedParameterContext::preequilibration:
        if (!edata->fixed_parameters_pre_equilibration.empty()) {
            // fixed parameter in model are superseded by those provided in
            // edata
            if (edata->fixed_parameters_pre_equilibration.size()
                != (unsigned)model_->nk())
                throw AmiException(
                    "Number of fixed parameters (%d) in model does"
                    "not match ExpData (preequilibration) (%zd).",
                    model_->nk(),
                    edata->fixed_parameters_pre_equilibration.size()
                );
            model_->set_fixed_parameters(
                edata->fixed_parameters_pre_equilibration
            );
        }
        break;
    case FixedParameterContext::presimulation:
        if (!edata->fixed_parameters_presimulation.empty()) {
            // fixed parameter in model are superseded by those provided in
            // edata
            if (edata->fixed_parameters_presimulation.size()
                != (unsigned)model_->nk())
                throw AmiException(
                    "Number of fixed parameters (%d) in model does"
                    " not match ExpData (presimulation) (%zd).",
                    model_->nk(), edata->fixed_parameters_presimulation.size()
                );
            model_->set_fixed_parameters(edata->fixed_parameters_presimulation);
        }
        // Applies also if presimulation uses the main fixed parameters.
        if (!edata->reinitialize_fixed_parameter_initial_states)
            model_->set_reinitialization_state_idxs(
                edata->reinitialization_state_idxs_presim
            );
        break;
    }

    model_->set_t0(edata->t_start);
    if (!std::isnan(edata->t_start_preeq))
        model_->set_t0_preeq(edata->t_start_preeq);
    if (edata->nt()) {
        // fixed parameter in model are superseded by those provided in edata
        model_->set_timepoints(edata->get_timepoints());
    }
}

void ConditionContext::restore() {
    // parameter list has to be set before initial state sensitivities
    model_->set_parameter_list(original_parameter_list_);
    // parameter scale has to be set before initial state sensitivities
    model_->set_parameter_scale(original_scaling_);

    // empty originals remove initial states and sensitivities set from
    // `ExpData`
    model_->set_initial_state(original_x0_);
    model_->set_unscaled_initial_state_sensitivities(original_sx0_);

    model_->set_free_parameters(original_parameters_);
    model_->set_fixed_parameters(original_fixed_parameters_);
    model_->set_t0(original_tstart_);
    model_->set_t0_preeq(original_tstart_preeq_);
    model_->set_timepoints(original_timepoints_);
    model_->set_reinitialize_fixed_parameter_initial_states(
        original_reinitialize_fixed_parameter_initial_states_
    );
    model_->set_reinitialization_state_idxs(
        original_reinitialization_state_idxs
    );
}

} // namespace amici
