#ifndef AMICI_MODEL_STATE_H
#define AMICI_MODEL_STATE_H

#include "amici/defines.h"
#include "amici/misc.h"
#include "amici/model_dimensions.h"
#include "amici/sundials_matrix_wrapper.h"

#include <cmath>
#include <vector>

namespace amici {

/**
 * @brief Exchange format to store and transfer the state of the
 * model at a specific timepoint.
 *
 * This is designed to only encompass the minimal
 * number of attributes that need to be transferred.
 */
struct ModelState {
    ModelState() = default;
    /**
     * @brief Constructor from model dimensions.
     * @param dim Model dimensions
     */
    explicit ModelState(ModelDimensions const& dim) {
        h.resize(dim.ne, 0.0);
        total_cl.resize(dim.nx_rdata - dim.nx_solver, 0.0);
        fixed_parameters.resize(dim.nk);
    }

    /**
     * Flag indicating whether a certain Heaviside function should be active or
     * not (dimension: `ne`)
     */
    std::vector<realtype> h;

    /** Total abundances for conservation laws
     (dimension: `nx_rdata - nx_solver`) */
    std::vector<realtype> total_cl;

    /**
     * Sensitivities of total abundances for conservation laws
     * (dimension: `np x (nx_rdata-nx_solver)`, row-major, if sensitivities
     * are computed, otherwise empty; see `Model::initialize`)
     */
    std::vector<realtype> stotal_cl;

    /**
     * Constants (dimension: `nk`).
     *
     * These are the values for the current simulation period
     * (pre-equilibration, pre-simulation, or main simulation).
     */
    std::vector<realtype> fixed_parameters;
};

/**
 * @brief Equality operator for ModelState.
 * @param a First object
 * @param b Second object
 * @return Whether a and b are equal
 */
inline bool operator==(ModelState const& a, ModelState const& b) {
    return is_equal(a.h, b.h) && is_equal(a.total_cl, b.total_cl)
           && is_equal(a.stotal_cl, b.stotal_cl)
           && is_equal(a.fixed_parameters, b.fixed_parameters);
}

/**
 * @brief Condition-specific settings of a `Model`.
 *
 * Parameters, initial states, timepoints, start times, and reinitialization
 * settings. These settings can be overridden per simulation by `ExpData`.
 * The fixed parameters are stored in `ModelState`, as they change between
 * simulation periods.
 */
struct ConditionSettings {
    /** Free parameters, scaled according to `pscale` (dimension: `np`) */
    std::vector<realtype> free_parameters;

    /** Parameter scaling (dimension: `np`) */
    std::vector<ParameterScaling> pscale;

    /**
     * Indexes of parameters w.r.t. which sensitivities are computed
     * (dimension: `nplist`)
     */
    std::vector<int> plist;

    /**
     * Custom initial state (dimension: `nx_rdata`), or empty if the initial
     * state is computed from the model equations
     */
    std::vector<realtype> x0;

    /**
     * Custom initial state sensitivities w.r.t. the unscaled parameters
     * (dimension: `nplist x nx_rdata`, row-major), or empty if they are
     * computed from the model equations
     */
    std::vector<realtype> sx0_unscaled;

    /** Output timepoints (dimension: `nt`) */
    std::vector<realtype> timepoints;

    /** Start time of the main simulation */
    realtype t_start{0.0};

    /** Start time of pre-equilibration (NaN: use `t_start`) */
    realtype t_start_preeq{NAN};

    /**
     * Whether all states depending on fixed parameters are reinitialized
     * when the fixed parameters change between simulation periods
     */
    bool reinitialize_fixed_parameter_initial_states{false};

    /**
     * Indexes of states to be reinitialized at the start of the main
     * simulation
     */
    std::vector<int> reinitialization_state_idxs_sim;
};

/**
 * @brief Equality operator for ConditionSettings.
 *
 * NaN values in the same position are considered equal.
 *
 * @param a First object
 * @param b Second object
 * @return Whether a and b are equal
 */
inline bool operator==(ConditionSettings const& a, ConditionSettings const& b) {
    return is_equal(a.free_parameters, b.free_parameters)
           && a.pscale == b.pscale && a.plist == b.plist && is_equal(a.x0, b.x0)
           && is_equal(a.sx0_unscaled, b.sx0_unscaled)
           && is_equal(a.timepoints, b.timepoints)
           && (a.t_start == b.t_start
               || (std::isnan(a.t_start) && std::isnan(b.t_start)))
           && (a.t_start_preeq == b.t_start_preeq
               || (std::isnan(a.t_start_preeq) && std::isnan(b.t_start_preeq)))
           && a.reinitialize_fixed_parameter_initial_states
                  == b.reinitialize_fixed_parameter_initial_states
           && a.reinitialization_state_idxs_sim
                  == b.reinitialization_state_idxs_sim;
}

/**
 * @brief Inputs for which `ModelStateDerived::w_` was last evaluated.
 *
 * `w` depends on the time, the state, and the constants of the model only.
 * Solvers evaluate it repeatedly for the same inputs, e.g., in each
 * nonlinear-solver iteration of the backward problem, where the forward state
 * is the same, and for the quadratures. See `Model::fw`.
 */
struct WInputs {
    /** whether `ModelStateDerived::w_` was evaluated for these inputs */
    bool valid{false};
    /** time */
    realtype t{0.0};
    /** state (dimension: `nx_solver`) */
    std::vector<realtype> x;
    /** unscaled parameters (dimension: `np`) */
    std::vector<realtype> p;
    /** fixed parameters (dimension: `nk`) */
    std::vector<realtype> k;
    /** Heaviside variables (dimension: `ne`) */
    std::vector<realtype> h;
    /** total quantities of conservation laws (dimension: `ncl`) */
    std::vector<realtype> tcl;
};

/**
 * @brief Storage for `amici::Model` quantities computed based on
 * `amici::ModelState` for a specific timepoint.
 *
 * Serves as workspace for a model simulation to avoid repeated reallocation.
 */
struct ModelStateDerived {
    ModelStateDerived() = default;

    /**
     * @brief Constructor from model dimensions.
     *
     * @param dim Model dimensions
     */
    explicit ModelStateDerived(ModelDimensions const& dim);

    /**
     * @brief Copy constructor
     *
     * @param other ModelStateDerived object to copy
     */
    ModelStateDerived(ModelStateDerived const& other)
        : sunctx_(sundials::Context())
        , J_(other.J_)
        , JB_(other.JB_)
        , dxdotdw_(other.dxdotdw_)
        , dwdx_(other.dwdx_)
        , dwdp_(other.dwdp_)
        , MSparse_(other.MSparse_)
        , dfdx_(other.dfdx_)
        , dxdotdp_full(other.dxdotdp_full)
        , dxdotdp_explicit(other.dxdotdp_explicit)
        , dxdotdp_implicit(other.dxdotdp_implicit)
        , dxdotdx_explicit(other.dxdotdx_explicit)
        , dxdotdx_implicit(other.dxdotdx_implicit)
        , dx_rdatadx_solver(other.dx_rdatadx_solver)
        , dx_rdatadtcl(other.dx_rdatadtcl)
        , dtotal_cldx_rdata(other.dtotal_cldx_rdata)
        , dJydy_(other.dJydy_)
        , dJydsigmay_(other.dJydsigmay_)
        , dJydx_(other.dJydx_)
        , dJydp_(other.dJydp_)
        , dJzdz_(other.dJzdz_)
        , dJzdsigmaz_(other.dJzdsigmaz_)
        , dJrzdrz_(other.dJrzdrz_)
        , dJrzdsigmaz_(other.dJrzdsigmaz_)
        , dJzdx_(other.dJzdx_)
        , dJzdp_(other.dJzdp_)
        , dzdx_(other.dzdx_)
        , dzdp_(other.dzdp_)
        , dzdt_(other.dzdt_)
        , dJzdt_(other.dJzdt_)
        , drzdx_(other.drzdx_)
        , drzdp_(other.drzdp_)
        , dydp_(other.dydp_)
        , dydx_(other.dydx_)
        , w_(other.w_)
        , w_inputs_(other.w_inputs_)
        , sx_(other.sx_)
        , sy_(other.sy_)
        , x_rdata_(other.x_rdata_)
        , sx_rdata_(other.sx_rdata_)
        , y_(other.y_)
        , sigmay_(other.sigmay_)
        , dsigmaydp_(other.dsigmaydp_)
        , dsigmaydy_(other.dsigmaydy_)
        , z_(other.z_)
        , rz_(other.rz_)
        , sigmaz_(other.sigmaz_)
        , dsigmazdp_(other.dsigmazdp_)
        , deltax_(other.deltax_)
        , deltasx_(other.deltasx_)
        , deltaxB_(other.deltaxB_)
        , deltaqB_(other.deltaqB_)
        , sspl_(other.sspl_)
        , x_pos_tmp_(other.x_pos_tmp_)
        , spl_(other.spl_)
        , dwdp_hierarchical_(other.dwdp_hierarchical_)
        , dwdw_(other.dwdw_)
        , dwdx_hierarchical_(other.dwdx_hierarchical_)
        , dJydy_sigma_part_(other.dJydy_sigma_part_)
        , dJydy_total_(other.dJydy_total_)
        , dJydx_observable_(other.dJydx_observable_)
        , dJydp_observable_(other.dJydp_observable_)
        , observable_rows_(other.observable_rows_)
        , my_(other.my_)
        , my_observables_(other.my_observables_)
        , plist_index_(other.plist_index_)
        , plist_index_for_(other.plist_index_for_)
        , all_observables_(other.all_observables_)
        , w_vector_(other.w_vector_)
        , w_vector_tmp_(other.w_vector_tmp_)
        , w_vector_tmp2_(other.w_vector_tmp2_)
        , w_in_xdot_(other.w_in_xdot_) {
        // Update the SUNContext of all SUNDIALS objects
        J_.set_ctx(sunctx_);
        JB_.set_ctx(sunctx_);
        dxdotdw_.set_ctx(sunctx_);
        dwdx_.set_ctx(sunctx_);
        dwdp_.set_ctx(sunctx_);
        MSparse_.set_ctx(sunctx_);
        dfdx_.set_ctx(sunctx_);
        dxdotdp_full.set_ctx(sunctx_);
        dxdotdp_explicit.set_ctx(sunctx_);
        dxdotdp_implicit.set_ctx(sunctx_);
        dxdotdx_explicit.set_ctx(sunctx_);
        dxdotdx_implicit.set_ctx(sunctx_);
        dx_rdatadx_solver.set_ctx(sunctx_);
        dx_rdatadtcl.set_ctx(sunctx_);
        dtotal_cldx_rdata.set_ctx(sunctx_);

        for (auto& dJydy : dJydy_) {
            dJydy.set_ctx(sunctx_);
        }
        for (auto& dwdp : dwdp_hierarchical_) {
            dwdp.set_ctx(sunctx_);
        }
        for (auto& dwdx : dwdx_hierarchical_) {
            dwdx.set_ctx(sunctx_);
        }
        sspl_.set_ctx(sunctx_);
        x_pos_tmp_.set_ctx(sunctx_);
        dwdw_.set_ctx(sunctx_);
        for (auto& dJydsigmay : dJydsigmay_) {
            dJydsigmay.set_ctx(sunctx_);
        }
        dsigmaydy_.set_ctx(sunctx_);
        dJydy_sigma_part_.set_ctx(sunctx_);
        dJydy_total_.set_ctx(sunctx_);
        dJydx_observable_.set_ctx(sunctx_);
        dJydp_observable_.set_ctx(sunctx_);
        dydp_.set_ctx(sunctx_);
        dydx_.set_ctx(sunctx_);
        dsigmaydp_.set_ctx(sunctx_);
    }

    /**
     * SUNDIALS context
     */
    /* Ideally, we'd use the one from solver, but due to the different lifetimes
     * of Model and solver, this is tricky.
     * We could pass the solver's context to the model during initialize() and
     * only create ModelStateDerived there, but this caused issue in tests with
     * FSA for unclear reasons.
     */
    sundials::Context sunctx_;

    /** Sparse Jacobian (dimension: `nx_solver` x `nx_solver`, nnz:
     * `amici::Model::nnz`) */
    SUNMatrixWrapper J_;

    /** Sparse Backwards Jacobian (dimension: `nx_solver` x `nx_solver`,
     * nnz:`amici::Model::nnz`) */
    SUNMatrixWrapper JB_;

    /** Sparse dxdotdw temporary storage (dimension: `nx_solver` x `nw`, nnz:
     * `ndxdotdw`) */
    SUNMatrixWrapper dxdotdw_;

    /** Sparse dwdx temporary storage (dimension: `nw` x `nx_solver`,
     * nnz:`ndwdx`) */
    SUNMatrixWrapper dwdx_;

    /** Sparse dwdp temporary storage (dimension: `nw` x `np`, nnz: `ndwdp`) */
    SUNMatrixWrapper dwdp_;

    /**
     * Sparse Mass matrix, Python-generated-only
     *
     * (dimension: `nx_solver` x `nx_solver`, nnz: `sum(amici::Model::idlist)`)
     */
    SUNMatrixWrapper MSparse_;

    /** JSparse intermediate matrix (dimension: `nx_solver` x `nx_solver`, nnz:
     * dynamic) */
    SUNMatrixWrapper dfdx_;

    /**
     * Temporary storage of `dxdotdp_full` data across functions (Python only)
     * (dimension: `nplist` x `nx_solver`, nnz: dynamic,
     * type `CSC_MAT`)
     */
    SUNMatrixWrapper dxdotdp_full;

    /**
     * Temporary storage of `dxdotdp_explicit` data across functions (Python
     * only) (dimension: `nplist` x `nx_solver`, nnz:  `ndxdotdp_explicit`, type
     * `CSC_MAT`)
     */
    SUNMatrixWrapper dxdotdp_explicit;

    /**
     * Temporary storage of `dxdotdp_implicit` data across functions,
     * Python-only
     * (dimension: `nplist` x `nx_solver`, nnz: dynamic,
     * type `CSC_MAT`)
     */
    SUNMatrixWrapper dxdotdp_implicit;

    /**
     * Temporary storage of `dxdotdx_explicit` data across functions (Python
     * only) (dimension: `nplist` x `nx_solver`, nnz: `nxdotdotdx_explicit`,
     *  type `CSC_MAT`)
     */
    SUNMatrixWrapper dxdotdx_explicit;

    /**
     * Temporary storage of `dxdotdx_implicit` data across functions,
     * Python-only
     * (dimension: `nplist` x `nx_solver`, nnz: dynamic,
     * type `CSC_MAT`)
     */
    SUNMatrixWrapper dxdotdx_implicit;

    /**
     * Temporary storage for `dx_rdatadx_solver`
     * (dimension: `nx_rdata` x `nx_solver`, nnz: `ndxrdatadxsolver`, type:
     * `CSC_MAT`)
     */
    SUNMatrixWrapper dx_rdatadx_solver;

    /**
     * Temporary storage for `dx_rdatadtcl`
     * (dimension: `nx_rdata` x `ncl`, nnz: `ndxrdatadtclr`, type: `CSC_MAT`)
     */
    SUNMatrixWrapper dx_rdatadtcl;

    /**
     * Temporary storage for `dtotal_cldx_rdata`
     * (dimension: `ncl` x `nx_rdata`, nnz: `ndtotal_cldx_rdata`,
     * type: `CSC_MAT`)
     */
    SUNMatrixWrapper dtotal_cldx_rdata;

    /**
     * Sparse observable derivative of data likelihood
     * (dimension `nytrue`, `nJ` x `ny`, nnz: `ndJydy`, type: `CSR_MAT`)
     */
    std::vector<SUNMatrixWrapper> dJydy_;

    /** Observable sigma derivative of data likelihood
     * (dimension `nytrue`, `nJ` x `ny`, nnz: `ndJydsigmay`, type: `CSR_MAT`)
     */
    std::vector<SUNMatrixWrapper> dJydsigmay_;

    /** State derivative of data likelihood
     * (dimension `nJ` x `nx_solver`, row-major)
     */
    std::vector<realtype> dJydx_;

    /** Parameter derivative of data likelihood for current timepoint
     * (dimension: nJ x nplist, row-major)
     */
    std::vector<realtype> dJydp_;

    /** event output derivative of event likelihood
     * (dimension nJ x nz x nztrue, row-major)
     */
    std::vector<realtype> dJzdz_;

    /** event sigma derivative of event likelihood
     * (dimension nJ x nz x nztrue, row-major)
     */
    std::vector<realtype> dJzdsigmaz_;

    /** event output derivative of event likelihood at final timepoint
     * (dimension nJ x nz x nztrue, row-major)
     */
    std::vector<realtype> dJrzdrz_;

    /** event sigma derivative of event likelihood at final timepoint
     * (dimension nJ x nz x nztrue, row-major)
     */
    std::vector<realtype> dJrzdsigmaz_;

    /** state derivative of event likelihood
     * (dimension `nJ` x `nx_solver`, column-major)
     */
    std::vector<realtype> dJzdx_;

    /** parameter derivative of event likelihood for current timepoint
     * (dimension: nJ x nplist, col-major)
     */
    std::vector<realtype> dJzdp_;

    /** state derivative of event output
     * (dimension: nz x `nx_solver`, row-major)
     */
    std::vector<realtype> dzdx_;

    /** parameter derivative of event output
     * (dimension: nz x nplist, row-major)
     */
    std::vector<realtype> dzdp_;

    /** total time derivative of event output along the trajectory
     * (dimension: nz)
     */
    std::vector<realtype> dzdt_;

    /** total time derivative of event likelihood along the trajectory
     * (dimension: nJ)
     */
    std::vector<realtype> dJzdt_;

    /** state derivative of event regularization variable
     * (dimension: `nz` x `nx_solver`, row-major)
     */
    std::vector<realtype> drzdx_;

    /** parameter derivative of event regularization variable
     * (dimension: nz x nplist, row-major)
     */
    std::vector<realtype> drzdp_;

    /** parameter derivative of observable, rows evaluated on demand
     * (dimension: `ny` x `np`, nnz: `ndydp`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dydp_;

    /** state derivative of time-resolved observable, rows evaluated on demand
     * (dimension: `ny` x `nx_solver`, nnz: `ndydx`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dydx_;

    /** temporary storage of w data across functions (dimension: nw) */
    std::vector<realtype> w_;

    /** inputs for which `w_` was last evaluated */
    WInputs w_inputs_;

    /** temporary storage for flattened sx,
     * (dimension: `nx_solver` x `nplist`, row-major)
     */
    std::vector<realtype> sx_;

    /** temporary storage for sy,
     * (dimension: `ny` x `nplist`, row-major)
     */
    std::vector<realtype> sy_;

    /** temporary storage for `x_rdata` (dimension: `nx_rdata`) */
    std::vector<realtype> x_rdata_;

    /** temporary storage for `sx_rdata` slice (dimension: `nx_rdata`) */
    std::vector<realtype> sx_rdata_;

    /** temporary storage for time-resolved observable (dimension: ny) */
    std::vector<realtype> y_;

    /** data standard deviation for current timepoint (dimension: ny) */
    std::vector<realtype> sigmay_;

    /** temporary storage for parameter derivative of data standard
     * deviation, rows evaluated on demand
     * (dimension: `ny` x `np`, nnz: `ndsigmaydp`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dsigmaydp_;

    /** temporary storage for observable derivative of data standard deviation
     * (dimension: `ny` x `ny`, nnz: `ndsigmaydy`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dsigmaydy_;

    /** temporary storage for event-resolved observable (dimension: nz) */
    std::vector<realtype> z_;

    /** temporary storage for event regularization (dimension: nz) */
    std::vector<realtype> rz_;

    /** temporary storage for event standard deviation (dimension: nz) */
    std::vector<realtype> sigmaz_;

    /** temporary storage for  parameter derivative of event standard deviation,
     * (dimension: nz x nplist, row-major)
     */
    std::vector<realtype> dsigmazdp_;

    /** temporary storage for change in x after event (dimension: `nx_solver`)
     */
    std::vector<realtype> deltax_;

    /** temporary storage for change in sx after event
     * (dimension: `nx_solver` x `nplist`, row-major)
     */
    std::vector<realtype> deltasx_;

    /** temporary storage for change in xB after event
     * (dimension: `nxtrue_solver` * `nJ`, row-major)
     */
    std::vector<realtype> deltaxB_;

    /** temporary storage for change in qB after event
     * (dimension: nJ)
     */
    std::vector<realtype> deltaqB_;

    /** temporary storage for sensitivity values of splines */
    SUNMatrixWrapper sspl_;

    /** temporary storage of positified state variables according to
     * stateIsNonNegative (dimension: `nx_solver`) */
    AmiVector x_pos_tmp_;

    /** temporary storage for spline values */
    std::vector<realtype> spl_;

    /** Sparse dwdp implicit temporary storage (shape `ndwdp`) */
    std::vector<SUNMatrixWrapper> dwdp_hierarchical_;

    /** Sparse dwdw temporary storage (shape `ndwdw`) */
    SUNMatrixWrapper dwdw_;

    /** Sparse dwdx implicit temporary storage (shape `ndwdx`) */
    std::vector<SUNMatrixWrapper> dwdx_hierarchical_;

    /**
     * Temporary storage of `dJydsigmay * dsigmaydy` for one observable
     * (dimension: `nJ` x `ny`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dJydy_sigma_part_;

    /**
     * Temporary storage of the total observable derivative of the data
     * likelihood `dJydy + dJydsigmay * dsigmaydy` for one observable
     * (dimension: `nJ` x `ny`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dJydy_total_;

    /**
     * Temporary storage of the state derivative of the data likelihood of one
     * observable (dimension: `nJ` x `nx_solver`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dJydx_observable_;

    /**
     * Temporary storage of the parameter derivative of the data likelihood of
     * one observable (dimension: `nJ` x `np`, type: `CSR_MAT`)
     */
    SUNMatrixWrapper dJydp_observable_;

    /**
     * Temporary storage of the rows (observables) of `dydx`, `dydp` or
     * `dsigmaydp` to evaluate
     */
    std::vector<sunindextype> observable_rows_;

    /**
     * Measurements of one time point (dimension: `nytrue`), NaN except for
     * `my_observables_`; see `Model::measurements_at`
     */
    std::vector<realtype> my_;

    /** Observables with measurements in `my_` */
    std::vector<int> my_observables_;

    /**
     * Position of each model parameter in the parameter list, or -1
     * (dimension: `np`), for the parameter list `plist_index_for_`
     */
    std::vector<int> plist_index_;

    /** Parameter list for which `plist_index_` was computed */
    std::vector<int> plist_index_for_;

    /** Indices of all observables (dimension: `ny`) */
    std::vector<sunindextype> all_observables_;

    /** Temporary storage of a vector-`dxdotdw` product (dimension: `nw`) */
    std::vector<realtype> w_vector_;

    /** Temporary storage for Model::add_vector_dwdp_product (dimension: `nw`)
     */
    std::vector<realtype> w_vector_tmp_;

    /** Temporary storage for Model::add_vector_dwdp_product (dimension: `nw`)
     */
    std::vector<realtype> w_vector_tmp2_;

    /**
     * For each expression, whether `xdot` depends on it, directly or through
     * other expressions (dimension: `nw`, or empty if not determined yet).
     * See Model::w_in_xdot.
     */
    std::vector<char> w_in_xdot_;
};

/**
 * @brief Container for the IVP solution state at a specific timepoint.
 */
struct SolutionState {
    /** timepoint, NaN if not set by a simulation */
    realtype t{NAN};
    /**
     * partial state vector, excluding states eliminated from conservation laws
     */
    AmiVector x;
    /**
     * partial time derivative of state vector, excluding states eliminated
     * from conservation laws
     */
    AmiVector dx;
    /**
     * partial sensitivity state vector array, excluding states eliminated from
     * conservation laws
     */
    AmiVectorArray sx;

    SolutionState() = default;

    /**
     * @brief Constructor.
     *
     * @param t_ Current timepoint.
     * @param nx_solver Number of solver state variables.
     * @param nplist Number of parameter w.r.t. which to compute sensitivities.
     * @param ctx SUNDIALS context.
     */
    SolutionState(
        realtype t_, long int nx_solver, long int nplist, SUNContext ctx
    )
        : t(t_)
        , x(nx_solver, ctx)
        , dx(nx_solver, ctx)
        , sx(nx_solver, nplist, ctx) {}
};

/**
 * @brief implements an exchange format to store and transfer the state of a
 * simulation at a specific timepoint.
 */
struct SimulationState {
    /** Solution state */
    SolutionState sol;

    /** state of the model that was used for simulation */
    ModelState mod;

    /**
     * @brief Whether this state was set by a simulation.
     *
     * This is not the case for the states of a simulation period that failed
     * before it started.
     *
     * @return Whether this state was set by a simulation
     */
    [[nodiscard]] bool has_solution() const { return !std::isnan(sol.t); }
};

} // namespace amici

#endif // AMICI_MODEL_STATE_H
