#ifndef AMICI_MODEL_H
#define AMICI_MODEL_H

#include "amici/abstract_model.h"
#include "amici/defines.h"
#include "amici/event.h"
#include "amici/model_dimensions.h"
#include "amici/model_state.h"
#include "amici/simulation_parameters.h"
#include "amici/splinefunctions.h"
#include "amici/sundials_matrix_wrapper.h"

#include <map>
#include <span>
#include <string_view>
#include <vector>

namespace amici {

class ExpData;
class Model;
class Solver;
class Logger;
class AmiVector;
class AmiVectorArray;

} // namespace amici

// for serialization friend in amici::Model
namespace boost::serialization {
template <class Archive>
void serialize(Archive& ar, amici::Model& m, unsigned int version);
} // namespace boost::serialization

namespace amici {

/**
 * @brief Describes the various model quantities
 */
enum class ModelQuantity {
    J,
    JB,
    Jv,
    JvB,
    JDiag,
    sx,
    sy,
    sz,
    srz,
    ssigmay,
    ssigmaz,
    xdot,
    sxdot,
    xBdot,
    x0_rdata,
    x0,
    x_rdata,
    x,
    dwdw,
    ws,
    sws,
    dwdx,
    dwdp,
    y,
    dydp,
    dydx,
    w,
    root,
    qBdot,
    qBdot_ss,
    xBdot_ss,
    JSparseB_ss,
    deltax,
    deltasx,
    deltaxB,
    k,
    p,
    ts,
    dJydy,
    deltaqB,
    dsigmaydp,
    dsigmaydy,
    dsigmazdp,
    dJydsigmay,
    dJydx,
    dzdx,
    dzdp,
    dzdt,
    dJrzdsigmaz,
    dJrzdrz,
    dJrzdx,
    dJzdsigmaz,
    dJzdz,
    dJzdx,
    drzdp,
    drzdx,
    deltaxB_at_trigger,
    stauB,
    dtaudx,
    dtaudp,
};

extern std::map<ModelQuantity, std::string> const model_quantity_to_str;

/**
 * @brief The Model class represents an AMICI ODE/DAE model.
 *
 * The model can compute various model related quantities based on symbolically
 * generated code.
 */
class Model : public AbstractModel, public ModelDimensions {
  public:
    /** Default constructor */
    Model() = default;

    /**
     * @brief Constructor with model dimensions.
     *
     * @param model_dimensions Model dimensions
     * @param simulation_parameters Simulation parameters
     * @param o2mode Second order sensitivity mode
     * @param idlist Indexes indicating algebraic components (DAE only)
     * @param z2event Mapping of event outputs to events
     * @param events Vector of events
     */
    Model(
        ModelDimensions const& model_dimensions,
        SimulationParameters simulation_parameters, SecondOrderMode o2mode,
        std::vector<realtype> idlist, std::vector<int> z2event,
        std::vector<Event> events = {}
    );

    /** Destructor. */
    ~Model() override = default;

    /**
     * @brief Copy assignment is disabled until const members are removed.
     *
     * @param other Object to copy from
     * @return
     */
    Model& operator=(Model const& other) = delete;

    /**
     * @brief Clone this instance.
     *
     * @return The clone
     */
    [[nodiscard]] virtual Model* clone() const = 0;

    /**
     * @brief Serialize Model (see `boost::serialization::serialize`).
     *
     * @param ar Archive to serialize to
     * @param m Data to serialize
     * @param version Version number
     */
    template <class Archive>
    friend void boost::serialization::serialize(
        Archive& ar, Model& m, unsigned int version
    );

    /**
     * @brief Check equality of data members.
     *
     * @param a First model instance
     * @param b Second model instance
     * @return Equality
     */
    friend bool operator==(Model const& a, Model const& b);

    // Overloaded base class methods
    using AbstractModel::fdeltaqB;
    using AbstractModel::fdeltasx;
    using AbstractModel::fdeltax;
    using AbstractModel::fdeltaxB;
    using AbstractModel::fdeltaxB_at_trigger;
    using AbstractModel::fdJrzdrz;
    using AbstractModel::fdJrzdsigmaz;
    using AbstractModel::fdJydsigmay;
    using AbstractModel::fdJydsigmay_colptrs;
    using AbstractModel::fdJydsigmay_rowvals;
    using AbstractModel::fdJydy;
    using AbstractModel::fdJydy_colptrs;
    using AbstractModel::fdJydy_rowvals;
    using AbstractModel::fdJzdsigmaz;
    using AbstractModel::fdJzdz;
    using AbstractModel::fdrootdt_total_or_nan;
    using AbstractModel::fdrootdx;
    using AbstractModel::fdrzdp;
    using AbstractModel::fdrzdx;
    using AbstractModel::fdsigmaydp;
    using AbstractModel::fdsigmaydp_colptrs;
    using AbstractModel::fdsigmaydp_rowvals;
    using AbstractModel::fdsigmaydy;
    using AbstractModel::fdsigmaydy_colptrs;
    using AbstractModel::fdsigmaydy_rowvals;
    using AbstractModel::fdsigmazdp;
    using AbstractModel::fdtaudp;
    using AbstractModel::fdtaudx;
    using AbstractModel::fdtotal_cldp;
    using AbstractModel::fdtotal_cldx_rdata;
    using AbstractModel::fdtotal_cldx_rdata_colptrs;
    using AbstractModel::fdtotal_cldx_rdata_rowvals;
    using AbstractModel::fdwdp;
    using AbstractModel::fdwdp_colptrs;
    using AbstractModel::fdwdp_rowvals;
    using AbstractModel::fdwdw;
    using AbstractModel::fdwdw_colptrs;
    using AbstractModel::fdwdw_rowvals;
    using AbstractModel::fdwdx;
    using AbstractModel::fdwdx_colptrs;
    using AbstractModel::fdwdx_rowvals;
    using AbstractModel::fdx_rdatadp;
    using AbstractModel::fdx_rdatadtcl;
    using AbstractModel::fdx_rdatadtcl_colptrs;
    using AbstractModel::fdx_rdatadtcl_rowvals;
    using AbstractModel::fdx_rdatadx_solver;
    using AbstractModel::fdx_rdatadx_solver_colptrs;
    using AbstractModel::fdx_rdatadx_solver_rowvals;
    using AbstractModel::fdydp;
    using AbstractModel::fdydp_colptrs;
    using AbstractModel::fdydp_rowvals;
    using AbstractModel::fdydx;
    using AbstractModel::fdydx_colptrs;
    using AbstractModel::fdydx_rowvals;
    using AbstractModel::fdzdp;
    using AbstractModel::fdzdt;
    using AbstractModel::fdzdx;
    using AbstractModel::fJrz;
    using AbstractModel::fJy;
    using AbstractModel::fJz;
    using AbstractModel::frz;
    using AbstractModel::fsigmay;
    using AbstractModel::fsigmaz;
    using AbstractModel::fsrz;
    using AbstractModel::fstau;
    using AbstractModel::fstauB;
    using AbstractModel::fsws;
    using AbstractModel::fsx0;
    using AbstractModel::fsx0_fixedParameters;
    using AbstractModel::fsz;
    using AbstractModel::fw;
    using AbstractModel::fws;
    using AbstractModel::fx0;
    using AbstractModel::fx0_fixedParameters;
    using AbstractModel::fy;
    using AbstractModel::fz;

    /**
     * @brief Initialize model properties.
     *
     * @param t Timepoint
     * @param x Reference to state variables
     * @param dx Reference to time derivative of states (DAE only)
     * @param sx Reference to state variable sensitivities
     * @param sdx Reference to time derivative of state sensitivities (DAE only)
     * @param computeSensitivities Flag indicating whether sensitivities are to
     * be computed
     * @param roots_found boolean indicators indicating whether roots were found
     * at t0 by this fun
     */
    void initialize(
        realtype t, AmiVector& x, AmiVector& dx, AmiVectorArray& sx,
        AmiVectorArray& sdx, bool computeSensitivities,
        std::vector<int>& roots_found
    );

    /**
     * @brief Re-initialize model properties after changing simulation context.
     *
     * @param t Timepoint
     * @param x Reference to state variables
     * @param sx Reference to state variable sensitivities
     * @param computeSensitivities Flag indicating whether sensitivities are to
     * be computed
     */
    void reinitialize(
        realtype t, AmiVector& x, AmiVectorArray& sx, bool computeSensitivities
    );

    /**
     * @brief Initialize model properties.
     *
     * @param xB Adjoint state variables
     * @param dxB Time derivative of adjoint states (DAE only)
     * @param xQB Adjoint quadratures
     * @param posteq Flag indicating whether postequilibration was performed
     */
    void initialize_b(
        AmiVector& xB, AmiVector& dxB, AmiVector& xQB, bool posteq
    ) const;

    /**
     * @brief Apply the adjoint of `reinitialize` to the adjoint state.
     *
     * `reinitialize` sets the reinitialized states to `x0(p, k)`, i.e.,
     * `sx <- P sx + dx0/dp`, where `P` zeroes the reinitialized states.
     * Accordingly, this computes `xQB += (dx0/dp)^T xB` and `xB <- P xB`.
     * Must be called with the fixed parameters that were used in
     * `reinitialize`. Requires `check_reinitialize_b_supported`.
     *
     * @param t Timepoint of the reinitialization
     * @param x State variables at the start of the main simulation
     * @param xB Adjoint state variables
     * @param xQB Adjoint quadratures
     */
    void reinitialize_b(
        realtype t, AmiVector const& x, AmiVector& xB, AmiVector& xQB
    );

    /**
     * @brief Check whether `reinitialize_b` is supported.
     *
     * Throws if non-constant states are reinitialized for a DAE model or
     * `nJ != 1`, or if a reinitialized state shares a conservation law with
     * other states.
     */
    void check_reinitialize_b_supported();

    /**
     * @brief Initialize model state.
     *
     * @param t Initial timepoint
     * @param x State vector to be initialized (size: nx_solver).
     */
    void initialize_state(realtype t, AmiVector& x);

    /**
     * @brief Initialize initial state sensitivities.
     *
     * @param t Initial timepoint.
     * @param sx Reference to state variable sensitivities
     * @param x Reference to state variables
     */
    void initialize_state_sensitivities(
        realtype t, AmiVectorArray& sx, AmiVector const& x
    );

    /**
     * @brief Initialization of spline functions
     */
    void initialize_splines();

    /**
     * @brief Initialization of spline sensitivity functions
     */
    void initialize_spline_sensitivities();

    /**
     * @brief Initialize the Heaviside variables `h` at the initial time `t0`.
     *
     * Heaviside variables activate/deactivate on event occurrences.
     *
     * @param t Timepoint
     * @param x Reference to state variables
     * @param dx Reference to time derivative of states (DAE only)
     * @param roots_found boolean indicators indicating whether roots were found
     * at t0 by this fun
     */
    void initialize_events(
        realtype t, AmiVector const& x, AmiVector const& dx,
        std::vector<int>& roots_found
    );

    /**
     * @brief Re-initialize the Heaviside variables `h` at the beginning
     * of the second or subsequent simulation.
     *
     * @param t Timepoint
     * @param x Reference to state variables
     * @param dx Reference to time derivative of states (DAE only)
     * @param h_old Previous values of Heaviside variables
     * @param roots_found boolean indicators indicating whether roots were found
     * at t0 by this fun
     */
    void reinit_events(
        realtype t, AmiVector const& x, AmiVector const& dx,
        std::vector<realtype> const& h_old, std::vector<int>& roots_found
    );

    /**
     * @brief Get the Heaviside variables before the latest (re-)initialization
     * of the events.
     *
     * These are the values at the end of the previous simulation period, or,
     * for the first one, the initial values of the triggers. An event triggers
     * at the initial time if its Heaviside variable changes from 0 to 1
     * relative to these values.
     *
     * @return Heaviside variables (dimension: ne)
     */
    [[nodiscard]] std::vector<realtype> const& get_h_old() const {
        return h_old_;
    }

    /**
     * @brief Set the Heaviside variables before the initial time of a
     * simulation period that does not re-initialize the events.
     *
     * @param h_old Heaviside variables (dimension: ne), see get_h_old()
     */
    void set_h_old(std::vector<realtype> const& h_old) { h_old_ = h_old; }

    /**
     * @brief Re-compute the explicit roots.
     *
     * Re-compute the explicit roots based on the current model parameters
     * and the given state. Must be called whenever any of these changes,
     * as the explicit roots may depend on state variables with zero time
     * derivative that are only changed by events.
     *
     * @param x Reference to state variables
     */
    void reinit_explicit_roots(AmiVector const& x);

    /**
     * @brief Get number of parameters wrt to which sensitivities are computed.
     *
     * @return Length of sensitivity index vector
     */
    int nplist() const;

    /**
     * @brief Get total number of model parameters.
     *
     * @return Length of parameter vector
     */
    int np() const;

    /**
     * @brief Get number of fixed parameters.
     *
     * @return Number of fixed parameters.
     */
    int nk() const;

    /**
     * @brief Get number of conservation laws.
     *
     * @return Number of conservation laws (i.e., difference between `nx_rdata`
     * and `nx_solver`).
     */
    int ncl() const;

    /**
     * @brief Get number of non-constant states subject to reinitialization.
     *
     * @return Model member `nx_reinit`
     */
    int nx_reinit() const;

    /**
     * @brief Get fixed parameters.
     *
     * @return Pointer to constants array
     */
    double const* k() const;

    /**
     * @brief Get maximum number of events that may occur for each type.
     *
     * @return Maximum number of events that may occur for each type
     */
    int n_max_event() const;

    /**
     * @brief Set maximum number of events that may occur for each type.
     *
     * @param nmaxevent Maximum number of events that may occur for each type
     */
    void set_n_max_event(int nmaxevent);

    /**
     * @brief Get number of timepoints.
     *
     * @return Number of timepoints
     */
    int nt() const;

    /**
     * @brief Get parameter scale for each parameter.
     *
     * @return Vector of parameter scales
     */
    std::vector<ParameterScaling> const& get_parameter_scale() const;

    /**
     * @brief Set parameter scale for each parameter.
     *
     * NOTE: Resets initial state sensitivities.
     *
     * @param pscale Scalar parameter scale to be set for all parameters
     */
    void set_parameter_scale(ParameterScaling pscale);

    /**
     * @brief Set parameter scale for each parameter.
     *
     * NOTE: Resets initial state sensitivities.
     *
     * @param pscaleVec Vector of parameter scales
     */
    void set_parameter_scale(std::vector<ParameterScaling> const& pscaleVec);

    /**
     * @brief Get parameters with transformation according to parameter scale
     * applied.
     *
     * @return Unscaled parameters
     */
    std::vector<realtype> const& get_unscaled_parameters() const;

    /**
     * @brief Get parameter vector.
     *
     * @return The user-set parameters (see also `Model::getUnscaledParameters`)
     */
    std::vector<realtype> const& get_free_parameters() const;

    /**
     * @brief Get value of first model parameter with the specified ID.
     *
     * @param par_id Parameter ID
     * @return Parameter value
     */
    realtype get_free_parameter_by_id(std::string const& par_id) const;

    /**
     * @brief Get value of first model parameter with the specified name.
     *
     * @param par_name Parameter name
     * @return Parameter value
     */
    realtype get_free_parameter_by_name(std::string const& par_name) const;

    /**
     * @brief Set the parameter vector.
     *
     * @param p Vector of parameters
     */
    void set_free_parameters(std::vector<realtype> const& p);

    /**
     * @brief Set model parameters according to the parameter IDs and mapped
     * values.
     *
     * @param p Map of parameters IDs and values
     * @param ignoreErrors Ignore errors such as parameter IDs in p which are
     * not model parameters
     */
    void set_free_parameter_by_id(
        std::map<std::string, realtype> const& p, bool ignoreErrors = false
    );

    /**
     * @brief Set value of first model parameter with the specified ID.
     *
     * @param par_id Parameter ID
     * @param value Parameter value
     */
    void set_free_parameter_by_id(std::string const& par_id, realtype value);

    /**
     * @brief Set all values of model parameters with IDs matching the specified
     * regular expression.
     *
     * @param par_id_regex Parameter ID regex
     * @param value Parameter value
     * @return Number of parameter IDs that matched the regex
     */
    int set_free_parameters_by_id_regex(
        std::string const& par_id_regex, realtype value
    );

    /**
     * @brief Set value of first model parameter with the specified name.
     *
     * @param par_name Parameter name
     * @param value Parameter value
     */
    void
    set_free_parameter_by_name(std::string const& par_name, realtype value);

    /**
     * @brief Set model parameters according to the parameter name and mapped
     * values.
     *
     * @param p Map of parameters names and values
     * @param ignoreErrors Ignore errors such as parameter names in p which are
     * not model parameters
     */
    void set_free_parameter_by_name(
        std::map<std::string, realtype> const& p, bool ignoreErrors = false
    );

    /**
     * @brief Set all values of all model parameters with names matching the
     * specified regex.
     *
     * @param par_name_regex Parameter name regex
     * @param value Parameter value
     * @return Number of fixed parameter names that matched the regex
     */
    int set_free_parameters_by_name_regex(
        std::string const& par_name_regex, realtype value
    );

    /**
     * @brief Get values of fixed parameters.
     *
     * @return Vector of fixed parameters with same ordering as in
     * Model::getFixedParameterIds
     */
    std::vector<realtype> const& get_fixed_parameters() const;

    /**
     * @brief Get value of fixed parameter with the specified ID.
     *
     * @param par_id Parameter ID
     * @return Parameter value
     */
    realtype get_fixed_parameter_by_id(std::string const& par_id) const;

    /**
     * @brief Get value of fixed parameter with the specified name.
     *
     * If multiple parameters have the same name, the first parameter with
     * matching name is returned.
     *
     * @param par_name Parameter name
     * @return Parameter value
     */
    realtype get_fixed_parameter_by_name(std::string const& par_name) const;

    /**
     * @brief Set values for constants.
     *
     * @param k Vector of fixed parameters
     */
    void set_fixed_parameters(std::vector<realtype> const& k);

    /**
     * @brief Set value of first fixed parameter with the specified ID.
     *
     * @param par_id Fixed parameter id
     * @param value Fixed parameter value
     */
    void set_fixed_parameter_by_id(std::string const& par_id, realtype value);

    /**
     * @brief Set values of all fixed parameters with the ID matching the
     * specified regex.
     *
     * @param par_id_regex Fixed parameter name regex
     * @param value Fixed parameter value
     * @return Number of fixed parameter IDs that matched the regex
     */
    int set_fixed_parameters_by_id_regex(
        std::string const& par_id_regex, realtype value
    );

    /**
     * @brief Set value of first fixed parameter with the specified name.
     *
     * @param par_name Fixed parameter ID
     * @param value Fixed parameter value
     */
    void
    set_fixed_parameter_by_name(std::string const& par_name, realtype value);

    /**
     * @brief Set value of all fixed parameters with name matching the specified
     * regex.
     *
     * @param par_name_regex Fixed parameter name regex
     * @param value Fixed parameter value
     * @return Number of fixed parameter names that matched the regex
     */
    int set_fixed_parameters_by_name_regex(
        std::string const& par_name_regex, realtype value
    );

    /**
     * @brief Get the model name.
     *
     * @return Model name
     */
    virtual std::string get_name() const;

    /**
     * @brief Report whether the model has free parameter names set.
     *
     * @return Boolean indicating whether free parameter names were set. Also
     * returns `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_free_parameter_names() const;

    /**
     * @brief Get names of the free model parameters.
     *
     * @return The parameter names
     */
    virtual std::span<std::string_view const> get_free_parameter_names() const;

    /**
     * @brief Report whether the model has state names set.
     *
     * @return Boolean indicating whether state names were set. Also returns
     * `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_state_names() const;

    /**
     * @brief Get names of the model states.
     *
     * @return State names
     */
    virtual std::span<std::string_view const> get_state_names() const;

    /**
     * @brief Get names of the solver states.
     *
     * @return State names
     */
    virtual std::span<std::string_view const> get_state_names_solver() const;

    /**
     * @brief Report whether the model has fixed parameter names set.
     *
     * @return Boolean indicating whether fixed parameter names were set. Also
     * returns `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_fixed_parameter_names() const;

    /**
     * @brief Get names of the fixed model parameters.
     *
     * @return Fixed parameter names
     */
    virtual std::span<std::string_view const> get_fixed_parameter_names() const;

    /**
     * @brief Report whether the model has observable names set.
     *
     * @return Boolean indicating whether observable names were set. Also
     * returns `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_observable_names() const;

    /**
     * @brief Get names of the observables.
     *
     * @return Observable names
     */
    virtual std::span<std::string_view const> get_observable_names() const;

    /**
     * @brief Report whether the model has expression names set.
     *
     * @return Boolean indicating whether expression names were set. Also
     * returns `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_expression_names() const;

    /**
     * @brief Get names of the expressions.
     *
     * @return Expression names, those of `w` followed by those of `ws`
     */
    virtual std::span<std::string_view const> get_expression_names() const;

    /**
     * @brief Report whether the model has parameter IDs set.
     *
     * @return Boolean indicating whether parameter IDs were set. Also returns
     * `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_free_parameter_ids() const;

    /**
     * @brief Get IDs of the model parameters.
     *
     * @return Parameter IDs
     */
    virtual std::span<std::string_view const> get_free_parameter_ids() const;

    /**
     * @brief Report whether the model has state IDs set.
     *
     * @return Boolean indicating whether state IDs were set. Also returns
     * `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_state_ids() const;

    /**
     * @brief Get IDs of the model states.
     *
     * @return State IDs
     */
    virtual std::span<std::string_view const> get_state_ids() const;

    /**
     * @brief Get IDs of the solver states.
     *
     * @return State IDs
     */
    virtual std::span<std::string_view const> get_state_ids_solver() const;

    /**
     * @brief Report whether the model has fixed parameter IDs set.
     *
     * @return Boolean indicating whether fixed parameter IDs were set. Also
     * returns `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_fixed_parameter_ids() const;

    /**
     * @brief Get IDs of the fixed model parameters.
     *
     * @return Fixed parameter IDs
     */
    virtual std::span<std::string_view const> get_fixed_parameter_ids() const;

    /**
     * @brief Report whether the model has observable IDs set.
     *
     * @return Boolean indicating whether observable ids were set. Also returns
     * `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_observable_ids() const;

    /**
     * @brief Get IDs of the observables.
     *
     * @return Observable IDs
     */
    virtual std::span<std::string_view const> get_observable_ids() const;

    /**
     * @brief Report whether the model has expression IDs set.
     *
     * @return Boolean indicating whether expression ids were set. Also returns
     * `true` if the number of corresponding variables is just zero.
     */
    virtual bool has_expression_ids() const;

    /**
     * @brief Get IDs of the expression.
     *
     * @return Expression IDs, those of `w` followed by those of `ws`
     */
    virtual std::span<std::string_view const> get_expression_ids() const;

    /**
     * @brief Get the noise distribution of a time-resolved observable.
     *
     * @param iy observable index
     * @return noise distribution
     */
    [[nodiscard]] virtual NoiseDistribution
    get_noise_distribution(int iy) const;

    /**
     * @brief Get the noise distribution of an event-resolved observable.
     *
     * @param iz event observable index
     * @return noise distribution
     */
    [[nodiscard]] virtual NoiseDistribution
    get_event_noise_distribution(int iz) const;

    /**
     * @brief Check whether the residuals cover the full negative
     * log-likelihood for the given data.
     *
     * This is the case if all measured time-resolved observables have
     * (log-/log10-)normal noise, i.e., a negative log-likelihood that is
     * quadratic in the residuals, and there are no event measurements
     * (residuals don't include event data).
     * Without data, all time-resolved observables are checked.
     * Only then, residuals, chi2 values, and the Gauss-Newton approximation of
     * the Fisher information matrix are computed.
     *
     * @param edata Experimental data, or `nullptr`.
     * @return boolean flag
     */
    [[nodiscard]] bool is_quadratic_llh(ExpData const* edata) const;

    /**
     * @brief Check whether all time-resolved observables have
     * (log-/log10-)normal noise.
     *
     * @deprecated Use `is_quadratic_llh` instead.
     *
     * @return boolean flag
     */
    [[nodiscard]] bool has_quadratic_llh() const;

    /**
     * @brief Get the timepoint vector.
     *
     * @return Timepoint vector
     */
    std::vector<realtype> const& get_timepoints() const;

    /**
     * @brief Get simulation timepoint for time index `it`.
     *
     * @param it Time index
     * @return Timepoint
     */
    realtype get_timepoint(int it) const;

    /**
     * @brief Set the timepoint vector.
     *
     * @param ts New timepoint vector
     */
    void set_timepoints(std::vector<realtype> const& ts);

    /**
     * @brief Get simulation start time.
     *
     * @return Simulation start time
     */
    double t0() const;

    /**
     * @brief Set simulation start time.
     *
     * Output timepoints are absolute timepoints, independent of
     * \f$ t_{0} \f$.
     * For output timepoints \f$ t <  t_{0} \f$, the initial state will be
     * returned.

     * @param t0 Simulation start time
     */
    void set_t0(double t0);

    /**
     * @brief Get the initial time to use for pre-equilibration.
     *
     * @deprecated Use ExpData::t_start_preeq.
     *
     * @return Initial time, or NAN if not set.
     */
    double t0_preeq() const;

    /**
     * @brief Set the initial time to use for pre-equilibration.
     *
     * Only used if ExpData::t_start_preeq is NAN.
     *
     * @deprecated Use ExpData::t_start_preeq.
     *
     * @param t0_preeq The initial time for pre-equilibration or NAN to unset.
     */
    void set_t0_preeq(double t0_preeq);

    /**
     * @brief Get flags indicating whether states should be treated as
     * non-negative.
     *
     * @return Vector of flags
     */
    std::vector<bool> const& get_state_is_non_negative() const;

    /**
     * @brief Set flags indicating whether states should be treated as
     * non-negative.
     *
     * @param stateIsNonNegative Vector of flags
     */
    void set_state_is_non_negative(std::vector<bool> const& stateIsNonNegative);

    /**
     * @brief Set flags indicating that all states should be treated as
     * non-negative.
     */
    void set_all_states_non_negative();

    /**
     * @brief Get the current model state.
     *
     * @return Current model state
     */
    ModelState const& get_model_state() const { return state_; }

    /**
     * @brief Set the current model state.
     *
     * @param state Model state
     */
    void set_model_state(ModelState const& state) {
        if (gsl::narrow<int>(state.unscaled_parameters.size()) != np())
            throw AmiException("Mismatch in parameter size");
        if (gsl::narrow<int>(state.fixed_parameters.size()) != nk())
            throw AmiException("Mismatch in fixed parameter size");
        if (gsl::narrow<int>(state.h.size()) != ne)
            throw AmiException("Mismatch in Heaviside size");
        if (gsl::narrow<int>(state.total_cl.size()) != ncl())
            throw AmiException("Mismatch in conservation law size");
        if (gsl::narrow<int>(state.stotal_cl.size()) != ncl() * np())
            throw AmiException("Mismatch in conservation law sensitivity size");
        if (gsl::narrow<int>(state.ws.size()) != nws)
            throw AmiException("Mismatch in static expression size");
        if (gsl::narrow<int>(state.sws.size()) != nws * np())
            throw AmiException(
                "Mismatch in static expression sensitivity size"
            );
        bool const parameters_changed
            = state.fixed_parameters != state_.fixed_parameters
              || state.unscaled_parameters != state_.unscaled_parameters;
        state_ = state;
        if (parameters_changed)
            update_splines();
    }

    /**
     * @brief Sets the estimated lower boundary for sigma_y.
     *
     * When :meth:`set_add_sigma_residuals` is activated, this lower boundary
     * must ensure that log(sigma) + min_sigma > 0.
     *
     * @param min_sigma lower boundary
     */
    void set_minimum_sigma_residuals(double const min_sigma) {
        min_sigma_ = min_sigma;
    }

    /**
     * @brief Gets the specified estimated lower boundary for sigma_y.
     *
     * @return lower boundary
     */
    [[nodiscard]] realtype get_minimum_sigma_residuals() const {
        return min_sigma_;
    }

    /**
     * @brief Specifies whether residuals should be added to account for
     * parameter dependent sigma.
     *
     * If set to true, additional residuals of the form \f$ \sqrt{\log(\sigma) +
     * C} \f$ will be added. This enables least-squares optimization for
     * variables with Gaussian noise assumption and parameter dependent standard
     * deviation sigma. The constant \f$ C \f$ can be set via
     * :meth:`set_minimum_sigma_residuals`.
     *
     * @param sigma_res if true, additional residuals are added
     */
    void set_add_sigma_residuals(bool const sigma_res) {
        sigma_res_ = sigma_res;
    }

    /**
     * @brief Checks whether residuals should be added to account for parameter
     * dependent sigma.
     *
     * @return sigma_res
     */
    bool get_add_sigma_residuals() const { return sigma_res_; }

    /**
     * @brief Get the list of parameters for which sensitivities are computed.
     *
     * @return List of parameter indices
     */
    std::vector<int> const& get_parameter_list() const;

    /**
     * @brief Get entry in parameter list by index.
     *
     * @param pos Index in sensitivity parameter list
     * @return Index in parameter list
     */
    int plist(int pos) const;

    /**
     * @brief Set the list of parameters for which sensitivities are to be
     * computed.
     *
     * NOTE: Resets initial state sensitivities.
     *
     * @param plist List of parameter indices, each at most once
     */
    void set_parameter_list(std::vector<int> const& plist);

    /**
     * @brief Get the initial state.
     *
     * @param t0 Custom t0 for which to get initial states.
     * @return Initial state vector, before any events are executed.
     */
    std::vector<realtype> get_initial_state(realtype t0);

    /**
     * @brief Get the initial state for Model::t0()`.
     *
     * @return Initial state vector, before any events are executed.
     */
    std::vector<realtype> get_initial_state() {
        return get_initial_state(t0());
    }

    /**
     * @brief Set the pre-event initial state.
     *
     * @param x0 Initial state vector
     */
    void set_initial_state(std::vector<realtype> const& x0);

    /**
     * @brief Return whether custom initial state have been set.
     *
     * @return `true` if has custom initial state, otherwise `false`
     */
    [[nodiscard]] bool has_custom_initial_state() const;

    /**
     * @brief Get the initial state sensitivities.
     *
     * Sensitivities are with respect to the unscaled parameters, i.e.,
     * without the chain rule for parameter scaling applied (see
     * set_unscaled_initial_state_sensitivities()).
     *
     * @return vector of initial state sensitivities
     */
    std::vector<realtype> get_initial_state_sensitivities() {
        return get_initial_state_sensitivities(t0());
    }

    /**
     * @brief Get the initial states sensitivities.
     *
     * Sensitivities are with respect to the unscaled parameters, i.e.,
     * without the chain rule for parameter scaling applied (see
     * set_unscaled_initial_state_sensitivities()).
     *
     * @param t0 Custom t0 for which to get initial states.
     * @return vector of initial state sensitivities
     */
    std::vector<realtype> get_initial_state_sensitivities(realtype t0);

    /**
     * @brief Set the initial state sensitivities.
     *
     * @param sx0 vector of initial state sensitivities with chain rule applied.
     * This could be a slice of ReturnData::sx or ReturnData::sx0
     */
    void set_initial_state_sensitivities(std::vector<realtype> const& sx0);

    /**
     * @brief Return whether custom initial state sensitivities have been set.
     *
     * @return `true` if has custom initial state sensitivities, otherwise
     * `false`.
     */
    bool has_custom_initial_state_sensitivities() const;

    /**
     * @brief Set the initial state sensitivities.
     *
     * @param sx0 Vector of initial state sensitivities without chain rule
     * applied. This could be the read-in from a `model.sx0data` saved to HDF5.
     */
    void
    set_unscaled_initial_state_sensitivities(std::vector<realtype> const& sx0);

    /**
     * @brief Set the mode how steady state is computed in the steady state
     * simulation.
     *
     * @param mode Steady state computation mode
     */
    void set_steady_state_computation_mode(SteadyStateComputationMode mode);

    /**
     * @brief Gets the mode how steady state is computed in the steadystate
     * simulation.
     *
     * @return Mode
     */
    SteadyStateComputationMode get_steady_state_computation_mode() const;

    /**
     * @brief Set the mode how sensitivities are computed in the steady-state
     * simulation.
     *
     * @param mode Steady-state sensitivity mode
     */
    void set_steady_state_sensitivity_mode(SteadyStateSensitivityMode mode);

    /**
     * @brief Gets the mode how sensitivities are computed in the steady-state
     * simulation.
     *
     * @return Mode
     */
    [[nodiscard]] SteadyStateSensitivityMode
    get_steady_state_sensitivity_mode() const;

    /**
     * @brief Set whether initial states depending on fixed parameters are to be
     * reinitialized after preequilibration and presimulation.
     *
     * @param flag Fixed parameters reinitialized?
     */
    void set_reinitialize_fixed_parameter_initial_states(bool flag);

    /**
     * @brief Get whether initial states depending on fixedParameters are to be
     * reinitialized after preequilibration and presimulation.
     *
     * @return flag `true` / `false`
     */
    [[nodiscard]] bool get_reinitialize_fixed_parameter_initial_states() const;

    /**
     * @brief Require computation of sensitivities for all parameters p [0..np[
     * in natural order.
     *
     * NOTE: Resets initial state sensitivities.
     */
    void require_sensitivities_for_all_parameters();

    /**
     * @brief Get time-resolved `w`, followed by the static expressions `ws`.
     *
     * @param w Buffer (shape `nw + nws`)
     * @param t Current timepoint
     * @param x Current state
     */
    void get_expression(gsl::span<realtype> w, realtype t, AmiVector const& x);

    /**
     * @brief Get time-resolved observables.
     *
     * @param y Buffer (shape `ny`)
     * @param t Current timepoint
     * @param x Current state
     */
    void get_observable(gsl::span<realtype> y, realtype t, AmiVector const& x);

    /**
     * @brief Get scaling type for observable
     *
     * @deprecated Use `get_noise_distribution` instead.
     *
     * @param iy observable index
     * @return scaling type
     */
    [[nodiscard]] ObservableScaling get_observable_scaling(int iy) const;

    /**
     * @brief Get sensitivity of time-resolved observables.
     *
     * Total derivative \f$ sy = dydx * sx + dydp\f$
     * (only for forward sensitivities).
     *
     * @param sy buffer (shape `ny` x `nplist`, row-major)
     * @param t Timpoint
     * @param x State variables
     * @param sx State sensitivities
     */
    void get_observable_sensitivity(
        gsl::span<realtype> sy, realtype t, AmiVector const& x,
        AmiVectorArray const& sx
    );

    /**
     * @brief Get time-resolved observable standard deviations
     *
     * @param sigmay Buffer (shape `ny`)
     * @param it Timepoint index
     * @param edata Pointer to experimental data instance (optional, pass
     * `nullptr` to ignore)
     */
    void get_observable_sigma(
        gsl::span<realtype> sigmay, int it, ExpData const* edata
    );

    /**
     * @brief Sensitivity of time-resolved observable standard deviation.
     *
     * Total derivative (can be used with both adjoint and forward sensitivity).
     *
     * @param ssigmay Buffer (shape `ny` x `nplist`, row-major)
     * @param sy Sensitivity of time-resolved observables for current timepoint
     * @param it Timepoint index
     * @param edata Pointer to experimental data instance (optional, pass
     * `nullptr` to ignore)
     */
    void get_observable_sigma_sensitivity(
        gsl::span<realtype> ssigmay, gsl::span<realtype const> sy, int it,
        ExpData const* edata
    );

    /**
     * @brief Add time-resolved measurement negative log-likelihood \f$ Jy \f$.
     *
     * @param Jy Buffer (shape 1)
     * @param it Timepoint index
     * @param x State variables
     * @param edata Experimental data
     */
    void add_observable_objective(
        realtype& Jy, int it, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Add sensitivity of time-resolved measurement negative
     * log-likelihood \f$ Jy \f$.
     *
     * @param sllh First-order buffer (shape `nplist`)
     * @param s2llh Second-order buffer (shape `nJ - 1` x `nplist`, row-major)
     * @param it Timepoint index
     * @param x State variables
     * @param sx State sensitivities
     * @param edata Experimental data
     */
    void add_observable_objective_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int it,
        AmiVector const& x, AmiVectorArray const& sx, ExpData const& edata
    );

    /**
     * @brief Add sensitivity of time-resolved measurement negative
     * log-likelihood \f$ Jy \f$.
     *
     * Partial derivative (to be used with adjoint sensitivities).
     *
     * @param sllh First order output buffer (shape `nplist`)
     * @param s2llh Second order output buffer
     * (shape `nJ - 1` x `nplist`, row-major)
     * @param it Timepoint index
     * @param x State variables
     * @param edata Experimental data
     */
    void add_partial_observable_objective_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int it,
        AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Get state sensitivity of the negative log-likelihood \f$ Jy \f$,
     * partial derivative (to be used with adjoint sensitivities).
     *
     * @param dJydx Output buffer (shape `nJ` x `nx_solver`, row-major)
     * @param it Timepoint index
     * @param x State variables
     * @param edata Experimental data instance
     */
    void get_adjoint_state_observable_update(
        gsl::span<realtype> dJydx, int it, AmiVector const& x,
        ExpData const& edata
    );

    /**
     * @brief Map objective derivatives w.r.t. algebraic states to the
     * differential states and parameters.
     *
     * For index-1 DAEs, the algebraic states are functions of the
     * differential states and parameters. This adds the contributions of the
     * derivatives of the objective w.r.t. the algebraic states to the
     * derivatives w.r.t. the differential states and parameters, and sets
     * the former to zero. Only the first-order derivatives are updated.
     * No-op for ODE models.
     *
     * @param t Timepoint
     * @param x State variables
     * @param dJydx State derivative of the objective (shape `nJ` x
     * `nx_solver`), updated in place.
     * @param dJydp Parameter derivative of the objective (shape `nJ` x
     * `nplist`), updated in place. May be empty.
     */
    virtual void project_algebraic_objective_derivatives(
        [[maybe_unused]] realtype t, [[maybe_unused]] AmiVector const& x,
        [[maybe_unused]] gsl::span<realtype> dJydx,
        [[maybe_unused]] gsl::span<realtype> dJydp
    ) {}

    /**
     * @brief Make the algebraic components of the state derivatives and,
     * optionally, of the state sensitivities consistent with the
     * differential components.
     *
     * Sets the algebraic components of `dx` and `sx` to the solutions of
     * the time-differentiated and the parameter-differentiated algebraic
     * equations at `x`, respectively, with the current Heaviside variables.
     * This is required after event assignments: `IDACalcIC` makes the
     * algebraic states consistent, but neither their time derivatives nor
     * their sensitivities.
     * No-op for ODE models.
     *
     * @param t Timepoint
     * @param x State variables with consistent algebraic states
     * @param dx State derivatives, updated in place
     * @param sx State sensitivities, updated in place. May be `nullptr`.
     */
    virtual void make_algebraic_derivatives_consistent(
        [[maybe_unused]] realtype t, [[maybe_unused]] AmiVector const& x,
        [[maybe_unused]] AmiVector& dx, [[maybe_unused]] AmiVectorArray* sx
    ) {}

    /**
     * @brief Get event-resolved observables.
     *
     * @param z Output buffer (shape `nz`)
     * @param ie Event index
     * @param t Timepoint
     * @param x State variables
     */
    void
    get_event(gsl::span<realtype> z, int ie, realtype t, AmiVector const& x);
    /**
     * @brief Get sensitivities of event-resolved observables.
     *
     * Total derivative (only forward sensitivities).
     *
     * @param sz Output buffer (shape `nz x nplist`, row-major)
     * @param ie Event index
     * @param t Timepoint
     * @param x State variables
     * @param sx State sensitivities
     * @param dx Time derivative of the state (DAE only)
     * @param stau Event-time sensitivity (shape `nplist`, see `fstau`)
     */
    void get_event_sensitivity(
        gsl::span<realtype> sz, int ie, realtype t, AmiVector const& x,
        AmiVectorArray const& sx, AmiVector const& dx,
        std::vector<realtype> const& stau
    );

    /**
     * @brief Get regularization for event-resolved observables.
     *
     * For the measured occurrences of an event that did not happen until the
     * last output timepoint, the root function value `rz` at that timepoint
     * enters the likelihood instead of the event observable, compared to 0
     * with the noise model and `sigmaz` of the event observable (`Jrz`).
     * This term is smallest if the root function is zero at that timepoint,
     * i.e., it favors parameters for which the event occurs by then. The
     * objective remains discontinuous where the number of occurrences
     * changes. The `*_regularization*` functions compute this term and its
     * derivatives.
     *
     * @param rz Output buffer (shape `nz`)
     * @param ie Event index
     * @param t Timepoint
     * @param x State variables
     */
    void get_event_regularization(
        gsl::span<realtype> rz, int ie, realtype t, AmiVector const& x
    );

    /**
     * @brief Get sensitivities of regularization for event-resolved
     * observables.
     *
     * Total derivative. Only forward sensitivities.
     *
     * @param srz Output buffer (shape `nz x nplist`, row-major)
     * @param ie Event index
     * @param t Timepoint
     * @param x State variables
     * @param sx State sensitivities
     */
    void get_event_regularization_sensitivity(
        gsl::span<realtype> srz, int ie, realtype t, AmiVector const& x,
        AmiVectorArray const& sx
    );
    /**
     * @brief Get event-resolved observable standard deviations.
     *
     * @param sigmaz Output buffer (shape `nz`)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param edata Pointer to experimental data (optional, pass
     * `nullptr` to ignore)
     */
    void get_event_sigma(
        gsl::span<realtype> sigmaz, int ie, int nroots, realtype t,
        ExpData const* edata
    );

    /**
     * @brief Get sensitivities of event-resolved observable standard
     * deviations.
     *
     * Total derivative (only forward sensitivities).
     *
     * @param ssigmaz Output buffer (shape `nz x nplist`, row-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param edata Pointer to experimental data (optional, pass
     * `nullptr` to ignore)
     */
    void get_event_sigma_sensitivity(
        gsl::span<realtype> ssigmaz, int ie, int nroots, realtype t,
        ExpData const* edata
    );

    /**
     * @brief Add event-resolved observable negative log-likelihood.
     *
     * @param Jz Output buffer (shape 1)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void add_event_objective(
        realtype& Jz, int ie, int nroots, realtype t, AmiVector const& x,
        ExpData const& edata
    );

    /**
     * @brief Add event-resolved observable negative log-likelihood.
     *
     * @param Jrz Output buffer (shape 1)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void add_event_objective_regularization(
        realtype& Jrz, int ie, int nroots, realtype t, AmiVector const& x,
        ExpData const& edata
    );

    /**
     * @brief Add sensitivity of event-resolved measurement negative
     * log-likelihood \f$ Jz \f$.
     *
     * Total derivative (to be used with forward sensitivities).
     *
     * @param sllh First order buffer (shape `nplist`)
     * @param s2llh Second order buffer
     * (shape `nJ-1` x `nplist`, row-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param sx State sensitivities
     * @param dx Time derivative of the state (DAE only)
     * @param stau Event-time sensitivity (shape `nplist`, see `fstau`)
     * @param edata Experimental data
     */
    void add_event_objective_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int ie,
        int nroots, realtype t, AmiVector const& x, AmiVectorArray const& sx,
        AmiVector const& dx, std::vector<realtype> const& stau,
        ExpData const& edata
    );

    /**
     * @brief Add sensitivity of the negative log-likelihood \f$ Jrz \f$ of
     * the root function value of an event that did not occur.
     *
     * Total derivative (to be used with forward sensitivities).
     *
     * @param sllh First order buffer (shape `nplist`)
     * @param s2llh Second order buffer
     * (shape `nJ-1` x `nplist`, row-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param sx State sensitivities
     * @param edata Experimental data
     */
    void add_event_objective_regularization_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int ie,
        int nroots, realtype t, AmiVector const& x, AmiVectorArray const& sx,
        ExpData const& edata
    );

    /**
     * @brief Add sensitivity of event-resolved measurement negative
     * log-likelihood \f$ Jz \f$.
     *
     * Partial derivative (to be used with adjoint sensitivities).
     *
     * @param sllh First order buffer (shape `nplist`)
     * @param s2llh Second order buffer
     * (shape `(nJ-1)` x `nplist`, row-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void add_partial_event_objective_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int ie,
        int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Add sensitivity of the negative log-likelihood \f$ Jrz \f$ of
     * the root function value of an event that did not occur.
     *
     * Partial derivative (to be used with adjoint sensitivities).
     *
     * @param sllh First order buffer (shape `nplist`)
     * @param s2llh Second order buffer
     * (shape `(nJ-1)` x `nplist`, row-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void add_partial_event_objective_regularization_sensitivity(
        std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int ie,
        int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief State sensitivity of the negative log-likelihood \f$ Jz \f$.
     *
     * Partial derivative (to be used with adjoint sensitivities).
     *
     * Also returns the total time derivative of \f$ Jz \f$ along the
     * trajectory, which determines the dependence on the event time.
     *
     * @param dJzdx Output buffer (shape `nJ` x `nx_solver`, column-major)
     * @param dJzdt Output buffer (shape `nJ`, see `fdJzdt`)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param dx Time derivative of the state (DAE only)
     * @param edata Experimental data
     */
    void get_adjoint_state_event_update(
        gsl::span<realtype> dJzdx, gsl::span<realtype> dJzdt, int ie,
        int nroots, realtype t, AmiVector const& x, AmiVector const& dx,
        ExpData const& edata
    );

    /**
     * @brief Add the state sensitivity of the negative log-likelihood
     * \f$ Jrz \f$ of the root function value of an event that did not occur.
     *
     * Partial derivative (to be used with adjoint sensitivities).
     *
     * @param dJrzdx Buffer to add to (shape `nJ` x `nx_solver`,
     * column-major)
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void add_adjoint_state_event_regularization_update(
        gsl::span<realtype> dJrzdx, int ie, int nroots, realtype t,
        AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Sensitivity of event timepoint, total derivative.
     *
     * Only forward sensitivities.
     *
     * @param stau Timepoint sensitivity (shape `nplist`)
     * @param t Timepoint
     * @param ie Event index
     * @param x State variables
     * @param sx State sensitivities
     * @param dx Current derivative of state (DAE only)
     */
    void get_event_time_sensitivity(
        std::vector<realtype>& stau, realtype t, int ie, AmiVector const& x,
        AmiVectorArray const& sx, AmiVector const& dx
    );

    /**
     * @brief Total time derivative of the root functions.
     *
     * The derivative along the right-hand side for the current Heaviside
     * variables. For DAEs, the derivatives of the algebraic states are
     * taken from `dx`. NaN for root functions that depend on the time
     * derivative of a spline.
     *
     * Evaluates the model expressions at `x`, overwriting the model's derived
     * state. The time-independent expressions must have been
     * evaluated before.
     *
     * @param t Timepoint
     * @param x State variables
     * @param dx Current derivative of state (DAE only)
     * @param drootdt Output: time derivatives (shape `ne`)
     */
    void fdrootdt_total_or_nan(
        realtype t, AmiVector const& x, AmiVector const& dx,
        std::vector<realtype>& drootdt
    );

    /**
     * @brief Derivative of the root functions w.r.t. the solver states.
     *
     * Includes the dependence via the model expressions (`w`).
     *
     * Evaluates the model expressions at `x`, overwriting the model's derived
     * state. The time-independent expressions must have been
     * evaluated before.
     *
     * @param t Timepoint
     * @param x State variables
     * @param dx Current derivative of state (DAE only)
     * @param drootdx Output: derivative (row-major, `ne` x `nx_solver`)
     */
    void fdrootdx(
        realtype t, AmiVector const& x, AmiVector const& dx,
        std::vector<realtype>& drootdx
    );

    /**
     * @brief Compute the time derivative of the state vector.
     *
     * For ODE models, this is the right-hand side. For DAE models, the
     * derivatives of the differential states are computed from the residual
     * and `dx`; for the algebraic states, `dx` is returned.
     *
     * @param t Timepoint
     * @param x State
     * @param dx Time derivative of the state (DAE only)
     * @param dxdt Output: time derivative of the state
     */
    virtual void
    fdxdt(realtype t, AmiVector const& x, AmiVector const& dx, AmiVector& dxdt);

    /**
     * @brief Update state variables after event.
     *
     * @param x State before the event (will be overwritten)
     * @param ie Event index
     * @param t Current timepoint
     * @param xdot Current time derivative of the state (see `fdxdt`)
     * @param xdot_eval Time derivative of the state at `x_eval`
     * @param x_eval State at which the event assignments are evaluated
     * @param state The model state at which the event assignments are
     * evaluated
     */
    void add_state_event_update(
        AmiVector& x, int ie, realtype t, AmiVector const& xdot,
        AmiVector const& xdot_eval, AmiVector const& x_eval,
        ModelState const& state
    );

    /**
     * @brief Update state sensitivity after event.
     *
     * For simultaneous events, the state right before this event may differ
     * from the state at which the event assignments are evaluated
     * (`x_eval`).
     *
     * @param sx State sensitivity right before this event (will be
     * overwritten)
     * @param ie Event index
     * @param t Current timepoint
     * @param x State after the event
     * @param x_eval State at which the event assignments are evaluated
     * @param xdot Time derivative of the state after the event
     * @param xdot_eval Time derivative of the state at `x_eval`
     * @param xdot_pre Time derivative of the state right before this event
     * @param sx_eval State sensitivity at `x_eval`
     * @param stau Timepoint sensitivity, to be computed with
     * `Model::getEventTimeSensitivity`
     * @param h_assign Heaviside variables with which the event assignments
     * are evaluated
     */
    void add_state_sensitivity_event_update(
        AmiVectorArray& sx, int ie, realtype t, AmiVector const& x,
        AmiVector const& x_eval, AmiVector const& xdot,
        AmiVector const& xdot_eval, AmiVector const& xdot_pre,
        AmiVectorArray const& sx_eval, std::vector<realtype> const& stau,
        std::vector<realtype> const& h_assign
    );

    /**
     * @brief Update adjoint state and quadratures for undoing one event.
     *
     * Adjoint of `add_state_sensitivity_event_update`, except for the terms
     * depending on the event-time sensitivity, which are accumulated in
     * `stauB` and applied by `add_adjoint_event_time_update` at the trigger
     * state. All updates are computed from the current `xB`. For DAEs, the
     * algebraic components of the updates are mapped to the differential
     * states and parameters.
     *
     * @param xB Adjoint state after the event, updated to the adjoint state
     * right before the event
     * @param xQB Adjoint quadratures (will be updated)
     * @param xB_at_trigger Accumulated adjoint state at the trigger time for
     * events using values from the trigger time (will be updated)
     * @param stauB Accumulated adjoint of the event-time sensitivity
     * (dimension `nJ`, will be updated)
     * @param ie Event index
     * @param t Current timepoint
     * @param x State after the event
     * @param xdot Time derivative of the state after the event
     * @param xdot_eval Time derivative of the state at `x_eval`
     * @param xdot_pre Time derivative of the state right before the event
     * @param x_eval State at which the event assignments are evaluated
     * @param h_assign Heaviside variables with which the event assignments
     * are evaluated
     * @param dx Derivative of the state after the event (DAE only)
     * @param h_eval Heaviside variables at which the algebraic states at
     * `x_eval` are determined (DAE only)
     */
    void add_adjoint_event_update(
        AmiVector& xB, AmiVector& xQB, AmiVector& xB_at_trigger,
        std::vector<realtype>& stauB, int ie, realtype t, AmiVector const& x,
        AmiVector const& xdot, AmiVector const& xdot_eval,
        AmiVector const& xdot_pre, AmiVector const& x_eval,
        std::vector<realtype> const& h_assign, AmiVector const& dx,
        std::vector<realtype> const& h_eval
    );

    /**
     * @brief Apply the event-time terms of the adjoint event updates.
     *
     * Adds `stauB` times the state and parameter derivatives of the event
     * time to the adjoint state and quadratures. The model state (e.g.,
     * Heaviside variables) has to be the one at the trigger state. For DAEs,
     * the algebraic components are mapped to the differential states and
     * parameters.
     *
     * @param xB Adjoint state at the trigger state (will be updated)
     * @param xQB Adjoint quadratures (will be updated)
     * @param stauB Accumulated adjoint of the event-time sensitivity
     * (dimension `nJ`)
     * @param ie Index of the event that defines the event time
     * @param t Event time
     * @param x State at which the discontinuity was reached
     * @param dx Derivative of the state at which the discontinuity was
     * reached (DAE only)
     */
    void add_adjoint_event_time_update(
        AmiVector& xB, AmiVector& xQB, std::vector<realtype> const& stauB,
        int ie, realtype t, AmiVector const& x, AmiVector const& dx
    );

    /**
     * @brief Update the Heaviside variables `h` on event occurrences.
     *
     * @param rootsfound Provides the direction of the zero-crossing, so adding
     * it will give the right update to the Heaviside variables (zero if no root
     * was found)
     */
    void update_heaviside(std::vector<int> const& rootsfound);

    /**
     * @brief Restore the trajectory-dependent parts of a simulation state.
     *
     * Restores the parts of the model state that evolve during a simulation,
     * i.e., the Heaviside variables and the conservation law totals and their
     * sensitivities, and keeps the current parameters and fixed parameters.
     * Re-evaluates the time-independent expressions, which may depend on
     * both.
     *
     * @param state Simulation state to restore from
     */
    void restore_trajectory_state(SimulationState const& state);

    /**
     * @brief Check if the given array has only finite elements.
     *
     * For (1D) spans.
     *
     * @param array
     * @param model_quantity The model quantity `array` corresponds to
     * @param t Current timepoint
     * @return
     */
    int check_finite(
        gsl::span<realtype const> array, ModelQuantity model_quantity,
        realtype t
    ) const;
    /**
     * @brief Check if the given array has only finite elements.
     *
     * For flattened 2D arrays.
     *
     * @param array Flattened matrix
     * @param model_quantity The model quantity `array` corresponds to
     * @param num_cols Number of columns of the non-flattened matrix
     * @param t Current timepoint
     * @return
     */
    int check_finite(
        gsl::span<realtype const> array, ModelQuantity model_quantity,
        size_t num_cols, realtype t
    ) const;

    /**
     * @brief Check if the given array has only finite elements.
     *
     * For SUNMatrix.
     *
     * @param m Matrix to check
     * @param model_quantity The model quantity `m` corresponds to
     * @param t current timepoint
     * @return
     */
    int
    check_finite(SUNMatrix m, ModelQuantity model_quantity, realtype t) const;

    /**
     * @brief Set whether the result of every call to `Model::f*` should be
     * checked for finiteness.
     *
     * @param alwaysCheck
     */
    void set_always_check_finite(bool alwaysCheck);

    /**
     * @brief Get setting of whether the result of every call to `Model::f*`
     * should be checked for finiteness.
     *
     * @return that
     */
    [[nodiscard]] bool get_always_check_finite() const;

    /**
     * @brief Compute/get pre-event initial state.
     *
     * @param t Timepoint.
     * @param x Output buffer (size: nx_solver).
     */
    void fx0(realtype t, AmiVector& x);

    /**
     * @brief Set only those initial states that are specified via
     * fixed parameters.
     *
     * @param t Timepoint.
     * @param x Output buffer.
     */
    void fx0_fixedParameters(realtype t, AmiVector& x);

    /**
     * @brief Compute/get initial value for initial state sensitivities.
     *
     * @param t Timepoint.
     * @param sx Output buffer for state sensitivities
     * @param x State variables
     */
    void fsx0(realtype t, AmiVectorArray& sx, AmiVector const& x);

    /**
     * @brief Get only those initial states sensitivities that are affected
     * from `amici::Model::fx0_fixedParameters`.
     *
     * @param t Timepoint
     * @param sx Output buffer for state sensitivities
     * @param x State variables
     */
    void
    fsx0_fixedParameters(realtype t, AmiVectorArray& sx, AmiVector const& x);

    /**
     * @brief Compute sensitivity of derivative initial states sensitivities
     * `sdx0`.
     *
     * Only necessary for DAEs.
     */
    virtual void fsdx0();

    /**
     * @brief Expand conservation law for states.
     *
     * @param x_rdata Output buffer for state variables with conservation laws
     * expanded (stored in `amici::ReturnData`).
     * @param x_solver State variables with conservation laws applied
     * (solver returns this)
     */
    void fx_rdata(gsl::span<realtype> x_rdata, AmiVector const& x_solver);

    /**
     * @brief Expand conservation law for state sensitivities.
     *
     * @param sx_rdata Output buffer for state variables sensitivities with
     * conservation laws expanded
     * (stored in `amici::ReturnData` shape `nplist` x `nx`, row-major).
     * @param sx_solver State variables sensitivities with conservation laws
     * applied (solver returns this)
     * @param x_solver State variables with conservation laws
     * applied (solver returns this)
     */
    void fsx_rdata(
        gsl::span<realtype> sx_rdata, AmiVectorArray const& sx_solver,
        AmiVector const& x_solver
    );

    /**
     * @brief Set indices of states to be reinitialized based on provided
     * fixed parameters
     *
     * @param idxs Array of state indices
     */
    void set_reinitialization_state_idxs(std::vector<int> const& idxs);

    /**
     * @brief Return indices of states to be reinitialized based on provided
     * fixed parameters
     *
     * @return Those indices.
     */
    [[nodiscard]] std::vector<int> const&
    get_reinitialization_state_idxs() const;

    /**
     * @brief getter for dxdotdp
     *
     * @return dxdotdp
     */
    [[nodiscard]] SUNMatrixWrapper const& get_dxdotdp_full() const;

    /**
     * @brief Get trigger times for events that don't require root-finding.
     *
     * To be called only after Model::initialize. The trigger times may
     * change at events, see Model::reinit_explicit_roots.
     *
     * @return List of unique trigger points for events that don't require
     * root-finding (i.e. that trigger at predetermined timepoints),
     * in ascending order.
     */
    [[nodiscard]] virtual std::vector<double> get_trigger_timepoints() const;

    /**
     * @brief Get steady-state mask as std::vector.
     *
     * See `set_steadystate_mask` for details.
     *
     * @return Steady-state mask
     */
    [[nodiscard]] std::vector<realtype> get_steadystate_mask() const {
        return steadystate_mask_;
    }

    /**
     * @brief Set steady-state mask.
     *
     * The mask is used to exclude certain state variables from the steady-state
     * convergence check. Positive values indicate that the corresponding state
     * variable should be included in the convergence check, while non-positive
     * values indicate that the corresponding state variable should be excluded.
     * An empty mask is interpreted as including all state variables.
     *
     * @param mask Mask of length `nx_solver`.
     */
    void set_steadystate_mask(std::vector<realtype> const& mask);

    /**
     * @brief Get event object for event index.
     *
     * @param ie event index
     * @return The corresponding Event object.
     */
    [[nodiscard]] Event const& get_event(int const ie) const {
        return events_.at(ie);
    }

    /**
     * @brief Whether there is at least one state variable for which
     * non-negativity is to be enforced.
     *
     * @return Vector of all events.
     */
    [[nodiscard]] bool get_any_state_nonnegative() const {
        return any_state_non_negative_;
    }

    [[nodiscard]] std::vector<std::vector<realtype>> fexplicit_roots(
        [[maybe_unused]] realtype const* x, [[maybe_unused]] realtype const* p,
        [[maybe_unused]] realtype const* k, [[maybe_unused]] realtype const* ws,
        [[maybe_unused]] realtype const* w
    ) override {
        if (ne != ne_solver) {
            throw AmiException(
                "ne!=ne_solver, but 'fexplicit_roots' is not implemented for "
                "this model."
            );
        }
        return {};
    }

    /**
     * @brief Get flag array for DAE equations
     *
     * @return Flag array for DAE equations
     */
    std::vector<realtype> const& get_id_list() const { return id_list_; }

    /**
     * @brief Check whether the model has algebraic states.
     *
     * @return `true` if any state is algebraic (DAE models only)
     */
    [[nodiscard]] bool has_algebraic_states() const;

    /**
     * @brief Get second-order sensitivity mode.
     *
     * @return Flag indicating whether for `SensitivityOrder::second`
     * directional or full second order derivative will be computed
     */
    SecondOrderMode get_second_order_mode() const { return o2_mode_; }

    /**
     * @brief Get the logger.
     *
     * @return Logger pointer or nullptr.
     */
    Logger* get_logger() const { return logger_; }

    /**
     * @brief Set the logger.
     *
     * @param logger Logger pointer or nullptr.
     */
    void set_logger(Logger* logger) { logger_ = logger; }

    /**
     * @brief Get map of trigger timepoints to event indices for events that
     * don't require root-finding.
     *
     * @return Map of trigger timepoints to event indices
     */
    std::map<realtype, std::vector<int>> const& get_explicit_roots() const {
        return explicit_roots_;
    }

  protected:
    /**
     * @brief Compute the static expressions for the current parameters.
     *
     * @param t Initial timepoint.
     * @param ws Output buffer, resized to `nws`.
     */
    void fws(realtype t, std::vector<realtype>& ws);

    /**
     * @brief Compute the total derivatives of the static expressions w.r.t.
     * the parameters in `plist`, for the current parameters.
     *
     * @param t Initial timepoint.
     * @param ws Static expressions, see `fws`.
     * @param sws Output buffer, resized to `np` x `nws` (parameter-major);
     * entries for parameters not in `plist` are zero.
     */
    void fsws(
        realtype t, std::vector<realtype> const& ws, std::vector<realtype>& sws
    );

    /**
     * @brief Recompute the splines for the current parameters.
     *
     * Spline nodes and values may depend on the fixed parameters, which
     * change, e.g., between pre-equilibration and the main simulation.
     * This is called when the fixed parameters or the model state are set.
     * Spline sensitivities are only recomputed if they were computed before.
     */
    void update_splines();

    /**
     * @brief Map the algebraic components of an adjoint event update to the
     * differential states and parameters.
     *
     * The algebraic states before the event are determined by the algebraic
     * equations at `x` with the Heaviside variables `h`.
     * No-op for models without algebraic states.
     *
     * @param t Event time
     * @param x State w.r.t. which `deltaxB` is the derivative
     * @param h Heaviside variables before the discontinuity
     * @param deltaxB Update of the adjoint state (shape `nJ` x
     * `nxtrue_solver`), updated in place.
     * @param xQB Adjoint quadratures, to which the parameter derivatives
     * are added
     */
    void project_algebraic_adjoint_event_update(
        realtype t, AmiVector const& x, std::vector<realtype> const& h,
        std::vector<realtype>& deltaxB, AmiVector& xQB
    );

    /**
     * @brief Compute the initial derivatives of the solver states and,
     * optionally, of the state sensitivities.
     *
     * Only relevant for DAEs. The default implementation calls
     * `fdx0` and `fsdx0`.
     *
     * @param t Timepoint
     * @param x Solver states
     * @param dx Output buffer for the state derivatives
     * @param sx Solver state sensitivities
     * @param sdx Output buffer for the state sensitivity derivatives
     * @param computeSensitivities Whether to compute `sdx`
     */
    virtual void initialize_state_derivatives(
        realtype t, AmiVector& x, AmiVector& dx, AmiVectorArray const& sx,
        AmiVectorArray& sdx, bool computeSensitivities
    );

    /**
     * @brief Write part of a slice to a buffer according to indices specified
     * in z2event.
     *
     * @param slice Input data slice
     * @param buffer Output data slice
     * @param ie Event index
     */
    void write_slice_event(
        gsl::span<realtype const> slice, gsl::span<realtype> buffer, int ie
    );

    /**
     * @brief Write part of a sensitivity slice to a buffer according to
     * indices specified in z2event.
     *
     * @param slice source data slice
     * @param buffer output data slice
     * @param ie event index
     */
    void write_sensitivity_slice_event(
        gsl::span<realtype const> slice, gsl::span<realtype> buffer, int ie
    );

    /**
     * @brief Separate first and second order objective sensitivity information
     * and write them into the respective buffers.
     *
     * @param dLLhdp Data with mangled first- and second-order information
     * @param sllh First order buffer
     * @param s2llh Second order buffer
     */
    void write_llh_sensitivity_slice(
        std::vector<realtype> const& dLLhdp, std::vector<realtype>& sllh,
        std::vector<realtype>& s2llh
    );

    /**
     * @brief Verify that the provided buffers have the expected size.
     *
     * @param sllh first order buffer
     * @param s2llh second order buffer
     */
    void check_llh_buffer_size(
        std::vector<realtype> const& sllh, std::vector<realtype> const& s2llh
    ) const;

    /**
     * @brief Set the nplist-dependent vectors to their proper sizes.
     */
    void initialize_vectors();

    /**
     * @brief Compute observables / measurements.
     *
     * @param t Current timepoint
     * @param x Current state
     */
    void fy(realtype t, AmiVector const& x);

    /**
     * @brief Compute the derivative of the given observables \f$ y \f$ w.r.t.
     * the model parameters `p` (the given rows of `dydp`).
     *
     * @param t Current timepoint
     * @param x Current state
     * @param observables observable indices
     */
    void fdydp(
        realtype t, AmiVector const& x,
        gsl::span<sunindextype const> observables
    );

    /**
     * @brief Compute the derivative of the given observables \f$ y \f$ w.r.t.
     * the state variables `x` (the given rows of `dydx`).
     *
     * @param t Current timepoint
     * @param x Current state
     * @param observables observable indices
     */
    void fdydx(
        realtype t, AmiVector const& x,
        gsl::span<sunindextype const> observables
    );

    /**
     * @brief Compute standard deviation of measurements.
     *
     * @param it Timepoint index
     * @param edata Experimental data
     */
    void fsigmay(int it, ExpData const* edata);

    /**
     * @brief Compute partial derivative of the given standard deviations of
     * measurements w.r.t. model parameters (the given rows of `dsigmaydp`).
     *
     * @param it Timepoint index
     * @param edata pointer to `amici::ExpData` data instance holding sigma
     * values
     * @param observables observable (sigma) indices
     */
    void fdsigmaydp(
        int it, ExpData const* edata, gsl::span<sunindextype const> observables
    );

    /**
     * @brief Position of each model parameter in the parameter list
     *
     * @return the position, or -1 if not in the parameter list (dimension:
     * `np`)
     */
    gsl::span<int const> plist_index();

    /**
     * @brief Compute partial derivative of standard deviation of measurements
     * w.r.t. model outputs.
     *
     * @param it Timepoint index
     * @param edata pointer to `amici::ExpData` data instance holding sigma
     * values
     */
    void fdsigmaydy(int it, ExpData const* edata);

    /**
     * @brief Compute partial derivative of time-resolved measurement negative
     * log-likelihood \f$ Jy \f$.
     *
     * @param it timepoint index
     * @param x state variables
     * @param edata Pointer to experimental data
     */
    void fdJydy(int it, AmiVector const& x, ExpData const& edata);

    /**
     * @brief Total observable derivative of the time-resolved measurement
     * negative log-likelihood of one observable, `dJydy + dJydsigmay *
     * dsigmaydy`
     *
     * Requires fdJydy for the current output time point.
     *
     * @param iyt observable index
     * @return the derivative (`nJ` x `ny`), valid until the next call
     */
    SUNMatrixWrapper const& total_dJydy(int iyt);

    /**
     * @brief Measurements of all observables at an output time point, for
     * the generated functions
     *
     * @param it time index
     * @param edata experimental data
     * @return measurements (dimension: `nytrue`, NaN for observables without
     * a measurement), valid until the next call
     */
    realtype const* measurements_at(int it, ExpData const& edata);

    /**
     * @brief Sensitivity of time-resolved measurement negative log-likelihood
     * Jy w.r.t. standard deviation sigmay.
     *
     * @param it timepoint index
     * @param x state variables
     * @param edata pointer to experimental data instance
     */
    void fdJydsigmay(int it, AmiVector const& x, ExpData const& edata);

    /**
     * @brief Compute sensitivity of time-resolved measurement negative
     * log-likelihood \f$ Jy \f$ w.r.t. parameters for the given timepoint.
     *
     * @param it timepoint index
     * @param x state variables
     * @param edata pointer to experimental data instance
     */
    void fdJydp(int it, AmiVector const& x, ExpData const& edata);

    /**
     * @brief Sensitivity of time-resolved measurement negative log-likelihood
     * \f$ Jy \f$ w.r.t. state variables.
     *
     * @param it Timepoint index
     * @param x State variables
     * @param edata Pointer to experimental data instance
     */
    void fdJydx(int it, AmiVector const& x, ExpData const& edata);

    /**
     * @brief Compute event-resolved output.
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     */
    void fz(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute partial derivative of event-resolved output `z` w.r.t.
     * model parameters `p`
     *
     * @param ie event index
     * @param t current timepoint
     * @param x current state
     */
    void fdzdp(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute partial derivative of event-resolved output `z` w.r.t.
     * model states `x`.
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     */
    void fdzdx(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute the total time derivative of event-resolved output `z`
     * along the trajectory.
     *
     * `dz/dt = ∂z/∂t + ∂z/∂x * xdot`, with `xdot` for the current Heaviside
     * variables. With the event-time sensitivity `stau`, the event-time
     * dependence of `z` is `-dzdt * stau` (see `fstau` for the sign
     * convention).
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     * @param dx Time derivative of the state (DAE only)
     */
    void fdzdt(int ie, realtype t, AmiVector const& x, AmiVector const& dx);

    /**
     * @brief Compute event root function of events.
     *
     * Equal to `Model::froot` but does not include non-output events.
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     */
    void frz(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute sensitivity of event-resolved root output w.r.t. model
     * parameters `p`.
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     */
    void fdrzdp(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute sensitivity of event-resolved measurements \f$ rz \f$
     * w.r.t. model states `x`.
     *
     * @param ie Event index
     * @param t Current timepoint
     * @param x Current state
     */
    void fdrzdx(int ie, realtype t, AmiVector const& x);

    /**
     * @brief Compute standard deviation of events.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param edata Experimental data
     */
    void fsigmaz(int ie, int nroots, realtype t, ExpData const* edata);

    /**
     * @brief Compute sensitivity of standard deviation of events measurements
     * w.r.t. model parameters `p`.
     *
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Current timepoint
     * @param edata Pointer to experimental data instance
     */
    void fdsigmazdp(int ie, int nroots, realtype t, ExpData const* edata);

    /**
     * @brief Compute partial derivative of event measurement negative
     * log-likelihood \f$ Jz \f$.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void fdJzdz(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of event measurement negative log-likelihood
     * \f$ Jz \f$ w.r.t. standard deviation sigmaz.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param x State variables
     * @param edata Pointer to experimental data instance
     */
    void fdJzdsigmaz(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of event-resolved measurement negative
     * log-likelihood Jz w.r.t. parameters.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param x State variables
     * @param edata Pointer to experimental data instance
     */
    void fdJzdp(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of the negative log-likelihood Jrz of the
     * root function value of an event that did not occur w.r.t. parameters.
     *
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Current timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void fdJrzdp(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of event-resolved measurement negative
     * log-likelihood Jz w.r.t. state variables.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void fdJzdx(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of the negative log-likelihood Jrz of the
     * root function value of an event that did not occur w.r.t. state
     * variables.
     *
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Current timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void fdJrzdx(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Add the chain-rule terms of the measured event observables of an
     * event occurrence.
     *
     * For each measured event observable `izt` of event `ie`, and for each
     * pair `(dJdo, dodv)` in `terms` in the given order, adds
     * `dJdo[izt] * dodv` to `out`.
     *
     * @param ie Event index
     * @param nroots Event occurrence
     * @param edata Experimental data
     * @param ncols Number of columns of `dodv` and `out`
     * @param terms Pairs of the derivative of the objective w.r.t. an output
     * (`nJ x nz x nztrue`, column-major) and the derivative of that output
     * (`nz x ncols`, column-major)
     * @param out Output buffer (`nJ x ncols`, column-major)
     */
    void add_measured_event_objective_terms(
        int ie, int nroots, ExpData const& edata, int ncols,
        std::initializer_list<std::pair<
            std::vector<realtype> const*, std::vector<realtype> const*>>
            terms,
        std::vector<realtype>& out
    );

    /**
     * @brief Add the state dependence to the event objective sensitivities
     * and add them to `sllh` and `s2llh`.
     *
     * Adds `dJzdx * sx` to `dJzdp` (both in `derived_state_`, overwrites
     * `derived_state_.sx_`), and adds the negated result to `sllh` and
     * `s2llh`.
     *
     * @param sx State sensitivities
     * @param sllh First order buffer (shape `nplist`)
     * @param s2llh Second order buffer (shape `nJ-1` x `nplist`, row-major)
     */
    void write_event_objective_sensitivity(
        AmiVectorArray const& sx, std::vector<realtype>& sllh,
        std::vector<realtype>& s2llh
    );

    /**
     * @brief Compute the total time derivative of the event-resolved
     * measurement negative log-likelihood Jz along the trajectory.
     *
     * @param ie Event index
     * @param nroots Event occurrence
     * @param t Current timepoint
     * @param x State variables
     * @param dx Time derivative of the state (DAE only)
     * @param edata Experimental data
     */
    void fdJzdt(
        int ie, int nroots, realtype t, AmiVector const& x, AmiVector const& dx,
        ExpData const& edata
    );

    /**
     * @brief Compute partial derivative of event measurement negative
     * log-likelihood J.
     *
     * @param ie Event index
     * @param nroots Event index
     * @param t Current timepoint
     * @param x State variables
     * @param edata Experimental data
     */
    void fdJrzdrz(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Compute sensitivity of event measurement negative log-likelihood
     * Jz w.r.t. standard deviation sigmaz
     *
     * @param ie event index
     * @param nroots event index
     * @param t current timepoint
     * @param x state variables
     * @param edata pointer to experimental data instance
     */
    void fdJrzdsigmaz(
        int ie, int nroots, realtype t, AmiVector const& x, ExpData const& edata
    );

    /**
     * @brief Spline functions
     *
     * @param t timepoint
     */
    void fspl(realtype t);

    /**
     * @brief Parametric derivatives of splines functions
     *
     * @param t timepoint
     */
    void fsspl(realtype t);

    /**
     * @brief Compute recurring terms in xdot.
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     * Time-independent expressions are re-evaluated at the start of each
     * simulation period, unlike static expressions (`ws`), which are only
     * evaluated once.
     */
    void fw(realtype t, realtype const* x, bool include_static = true);

    /**
     * @brief Compute parameter derivative for recurring terms in xdot.
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    void fdwdp(realtype t, realtype const* x, bool include_static = true);

    /**
     * @brief Compute `w`, `dwdw`, and the parameter derivative of `w` without
     * the chain rule through `dwdw` (stored in `dwdp_hierarchical_[0]`).
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     */
    void fdwdp_partial(realtype t, realtype const* x, bool include_static);

    /**
     * @brief Add the product of a vector and the parameter derivative of `w`
     * for the parameters in the parameter list: `c += (v^T * dwdp)[plist]`.
     *
     * `dwdp` is the total derivative as computed by fdwdp. It is not formed:
     * the chain rule through `dwdw` is applied to `v` instead, which avoids
     * the sparse matrix-matrix products of fdwdp. Derivatives of expressions
     * that do not contribute (zero entries of `v` and of the chain applied to
     * it) are not used. Requires the values of fdwdp_partial for the current
     * state.
     *
     * @param c Output vector (dimension: `nplist`), values are added
     * @param v Vector (dimension: `nw`), overwritten
     */
    void add_vector_dwdp_product(gsl::span<realtype> c, gsl::span<realtype> v);

    /**
     * @brief Compute `w`, `dwdw`, and the state derivative of `w` without
     * the chain rule through `dwdw` (stored in `dwdx_hierarchical_[0]`).
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     */
    void fdwdx_partial(realtype t, realtype const* x, bool include_static);

    /**
     * @brief Add the product of a vector and the state derivative of `w`:
     * `c += v^T * dwdx`.
     *
     * `dwdx` is the total derivative as computed by fdwdx. It is not formed:
     * the chain rule through `dwdw` is applied to `v` instead (see
     * add_vector_dwdp_product). Requires the values of fdwdx_partial for the
     * current state.
     *
     * @param c Output vector (dimension: `nx_solver`), values are added
     * @param v Vector (dimension: `nw`), overwritten
     */
    void add_vector_dwdx_product(gsl::span<realtype> c, gsl::span<realtype> v);

    /**
     * @brief Apply the chain rule through `dwdw` to a vector:
     * `v = sum_{k=0}^{depth} (dwdw^T)^k * v`.
     *
     * Requires the values of fdwdw for the current state.
     *
     * @param v Vector (dimension: `nw`), overwritten
     * @param depth Length of the longest chain of expressions to follow
     */
    void apply_dwdw_chain_transposed(gsl::span<realtype> v, int depth);

    /**
     * @brief The expressions that `xdot` depends on, directly or through
     * other expressions.
     *
     * In add_vector_dwdp_product and add_vector_dwdx_product, the vector is
     * always zero for all other expressions. The derivatives of those are
     * left out of the products, as they do not enter `dxdot/dp` or the
     * Jacobian. For example, an expression that is only used by an observable
     * may be undefined at some time point.
     *
     * Determined from the sparsity patterns of `dxdotdw` and `dwdw` on first
     * use.
     *
     * @return For each expression, whether `xdot` depends on it (dimension:
     * `nw`). Empty, meaning all expressions, as long as the sparsity
     * patterns are not set.
     */
    gsl::span<char const> w_in_xdot();

    /**
     * @brief Compute state derivative for recurring terms in xdot.
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    void fdwdx(realtype t, realtype const* x, bool include_static = true);

    /**
     * @brief Compute self derivative for recurring terms in xdot.
     *
     * @param t Timepoint
     * @param x Array with the states
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    void fdwdw(realtype t, realtype const* x, bool include_static = true);

    /**
     * @brief Compute fx_rdata.
     *
     * To be implemented by derived class if applicable.
     *
     * @param x_rdata State variables with conservation laws expanded
     * @param x_solver State variables with conservation laws applied
     * @param tcl Total abundances for conservation laws
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     */
    virtual void fx_rdata(
        realtype* x_rdata, realtype const* x_solver, realtype const* tcl,
        realtype const* p, realtype const* k, realtype const* ws
    );

    /**
     * @brief Compute fsx_solver.
     *
     * To be implemented by derived class if applicable.
     *
     * @param sx_rdata State sensitivity variables with conservation laws
     * expanded
     * @param sx_solver State sensitivity variables with conservation laws
     * applied
     * @param stcl Sensitivities of total abundances for conservation laws
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param x_solver State variables with conservation laws applied
     * @param tcl Total abundances for conservation laws
     * @param ip Sensitivity index
     */
    virtual void fsx_rdata(
        realtype* sx_rdata, realtype const* sx_solver, realtype const* stcl,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, realtype const* x_solver, realtype const* tcl,
        int ip
    );

    /**
     * @brief Compute fx_solver.
     *
     * To be implemented by derived class if applicable.
     *
     * @param x_solver State variables with conservation laws applied
     * @param x_rdata State variables with conservation laws expanded
     */
    virtual void fx_solver(realtype* x_solver, realtype const* x_rdata);

    /**
     * @brief Compute fsx_solver.
     *
     * To be implemented by derived class if applicable.
     *
     * @param sx_rdata State sensitivity variables with conservation laws
     * expanded
     * @param sx_solver State sensitivity variables with conservation laws
     * applied
     */
    virtual void fsx_solver(realtype* sx_solver, realtype const* sx_rdata);

    /**
     * @brief Compute ftotal_cl.
     *
     * To be implemented by derived class if applicable.
     *
     * @param total_cl Total abundances of conservation laws
     * @param x_rdata State variables with conservation laws expanded
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     */
    virtual void ftotal_cl(
        realtype* total_cl, realtype const* x_rdata, realtype const* p,
        realtype const* k, realtype const* ws
    );

    /**
     * @brief Compute fstotal_cl
     *
     * To be implemented by derived class if applicable.
     *
     * @param stotal_cl Sensitivities for the total abundances of conservation
     * laws
     * @param sx_rdata State sensitivity variables with conservation laws
     * expanded
     * @param ip Sensitivity index
     * @param x_rdata State variables with conservation laws expanded
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param tcl Total abundances for conservation laws
     */
    virtual void fstotal_cl(
        realtype* stotal_cl, realtype const* sx_rdata, int ip,
        realtype const* x_rdata, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* dwsdp, realtype const* tcl
    );

    /**
     * @brief Compute non-negative state vector.
     *
     * Compute non-negative state vector according to stateIsNonNegative.
     * If anyStateNonNegative is set to `false`, i.e., all entries in
     * stateIsNonNegative are `false`, this function directly returns `x`,
     * otherwise all entries of x are copied in to `amici::Model::x_pos_tmp_`
     * and negative values are replaced by `0` where applicable.
     *
     * @param x State vector possibly containing negative values
     * @return State vector with negative values replaced by `0` according to
     * stateIsNonNegative
     */
    const_N_Vector compute_x_pos(const_N_Vector x);

    /**
     * @brief Compute non-negative state vector.
     *
     * Compute non-negative state vector according to stateIsNonNegative.
     * If anyStateNonNegative is set to `false`, i.e., all entries in
     * stateIsNonNegative are `false`, this function directly returns `x`,
     * otherwise all entries of x are copied in to `amici::Model::x_pos_tmp_`
     * and negative values are replaced by `0` where applicable.
     *
     * @param x State vector possibly containing negative values
     * @return State vector with negative values replaced by `0` according to
     * stateIsNonNegative
     */
    realtype const* compute_x_pos(AmiVector const& x);

    /** All variables necessary for function evaluation */
    ModelState state_;

    /**
     * Storage for model quantities beyond ModelState for the current timepoint
     */
    ModelStateDerived derived_state_;

    /** Storage for splines of the model */
    std::vector<HermiteSpline> splines_;

    /** Whether the sensitivities of `splines_` were computed */
    bool spline_sensitivities_initialized_{false};

    /** index indicating to which event an event output belongs (size nz) */
    std::vector<int> z2event_;

    /** state initialization (size nx_solver) */
    std::vector<realtype> x0data_;

    /** sensitivity initialization (size nx_rdata x nplist, row-major) */
    std::vector<realtype> sx0data_;

    /** vector of bools indicating whether state variables are to be assumed to
     * be positive */
    std::vector<bool> state_is_non_negative_;

    /** boolean indicating whether any entry in stateIsNonNegative is `true` */
    bool any_state_non_negative_{false};

    /** maximal number of events to track */
    int nmaxevent_{10};

    /** method for steady-state computation */
    SteadyStateComputationMode steadystate_computation_mode_{
        SteadyStateComputationMode::integrationOnly
    };

    /** method for steadystate sensitivities computation */
    SteadyStateSensitivityMode steadystate_sensitivity_mode_{
        SteadyStateSensitivityMode::integrationOnly
    };

    /**
     * Indicates whether the result of every call to `Model::f*` should be
     * checked for finiteness
     */
#ifdef NDEBUG
    bool always_check_finite_{false};
#else
    bool always_check_finite_{true};
#endif

    /** indicates whether sigma residuals are to be added for every datapoint */
    bool sigma_res_{false};

    /** offset to ensure positivity of sigma residuals, only has an effect when
     * `sigma_res_` is `true`  */
    realtype min_sigma_{50.0};

  private:
    /**
     * Flag indicating whether for
     * `amici::Solver::sensi_` == `amici::SensitivityOrder::second`
     * directional or full second order derivative will be computed
     */
    SecondOrderMode o2_mode_{SecondOrderMode::none};

    /** Flag array for DAE equations */
    std::vector<realtype> id_list_;

    /** Simulation parameters, initial state, etc. */
    SimulationParameters simulation_parameters_;

    /**
     * Mask for state variables that should be checked for steady state
     * during pre-/post-equilibration. Positive values indicate that the
     * corresponding state variable should be checked for steady state.
     * Negative values indicate that the corresponding state variable should
     * be ignored.
     */
    std::vector<realtype> steadystate_mask_;

    /** The events encoded in this model. */
    std::vector<Event> events_;

    /** Logger */
    Logger* logger_ = nullptr;

    /**
     * @brief Map of trigger timepoints to event indices for events that don't
     * require root-finding.
     */
    std::map<realtype, std::vector<int>> explicit_roots_ = {};

    /**
     * @brief Heaviside variables before the latest (re-)initialization of the
     * events, see get_h_old().
     */
    std::vector<realtype> h_old_;
};

bool operator==(Model const& a, Model const& b);
bool operator==(ModelDimensions const& a, ModelDimensions const& b);

} // namespace amici

#endif // AMICI_MODEL_H
