#ifndef AMICI_RDATA_H
#define AMICI_RDATA_H

#include "amici/defines.h"
#include "amici/logging.h"
#include "amici/misc.h"
#include "amici/model.h"
#include "amici/sundials_matrix_wrapper.h"
#include "amici/vector.h"

#include <span>
#include <string_view>
#include <vector>

namespace amici {
class ReturnData;
class Solver;
class ExpData;
class ForwardProblem;
class BackwardProblem;
class SteadyStateProblem;
class SteadyStateBackwardProblem;
} // namespace amici

namespace boost::serialization {
template <class Archive>
void serialize(Archive& ar, amici::ReturnData& r, unsigned int version);
} // namespace boost::serialization

namespace amici {

/**
 * @brief Stores all data to be returned by amici::run_simulation.
 *
 * NOTE: multi-dimensional arrays are stored in row-major order (C-style)
 */
class ReturnData : public ModelDimensions {
  public:
    /**
     * @brief Default constructor
     */
    ReturnData() = default;

    /**
     * @brief Constructor
     *
     * @param ts_ see amici::SimulationParameters::ts
     * @param model_dimensions_ Model dimensions
     * @param nmaxevent_ see amici::ModelDimensions::nmaxevent
     * @param newton_maxsteps_ see amici::Solver::newton_maxsteps
     * @param plist_ see amici::Model::getParameterList
     * @param pscale_ see amici::SimulationParameters::pscale
     * @param o2mode_ see amici::SimulationParameters::o2mode
     * @param sensi_ see amici::Solver::sensi
     * @param sensi_meth_ see amici::Solver::sensi_meth
     * @param rdrm_ see amici::Solver::rdata_reporting
     * @param quadratic_llh_ whether to compute res, sres, chi2, and FIM
     * (see Model::is_quadratic_llh)
     * @param sigma_res_ indicates whether additional residuals are to be added
     * for each sigma
     * @param sigma_offset_ offset to ensure real-valuedness of sigma residuals
     * @param free_parameter_ids_ IDs of the free parameters
     * @param free_parameter_names_ Names of the free parameters
     * @param fixed_parameter_ids_ IDs of the fixed parameters
     * @param fixed_parameter_names_ Names of the fixed parameters
     * @param state_ids_ IDs of state variables
     * @param state_names_ Names of state variables
     * @param state_ids_solver_ IDs of solver state variables
     * @param state_names_solver_ Names of solver state variables
     * @param observable_ids_ IDs of observables
     * @param observable_names_ Names of observables
     * @param expression_ids_ IDs of expressions
     * @param expression_names_ Names of expressions
     */
    ReturnData(
        std::vector<realtype> ts_, ModelDimensions const& model_dimensions_,
        int nmaxevent_, int newton_maxsteps_, std::vector<int> plist_,
        std::vector<ParameterScaling> pscale_, SecondOrderMode o2mode_,
        SensitivityOrder sensi_, SensitivityMethod sensi_meth_,
        RDataReporting rdrm_, bool quadratic_llh_, bool sigma_res_,
        realtype sigma_offset_,
        std::span<std::string_view const> free_parameter_ids_,
        std::span<std::string_view const> free_parameter_names_,
        std::span<std::string_view const> fixed_parameter_ids_,
        std::span<std::string_view const> fixed_parameter_names_,
        std::span<std::string_view const> state_ids_,
        std::span<std::string_view const> state_names_,
        std::span<std::string_view const> state_ids_solver_,
        std::span<std::string_view const> state_names_solver_,
        std::span<std::string_view const> observable_ids_,
        std::span<std::string_view const> observable_names_,
        std::span<std::string_view const> expression_ids_,
        std::span<std::string_view const> expression_names_
    );

    /**
     * @brief constructor that uses information from model and solver to
     * appropriately initialize fields
     *
     * @param solver solver instance
     * @param model model instance
     * @param edata experimental data, or `nullptr`. Determines whether
     * residuals, chi2, and FIM are computed (see Model::is_quadratic_llh).
     */
    ReturnData(
        Solver const& solver, Model const& model, ExpData const* edata = nullptr
    );

    ~ReturnData() = default;

    /**
     * @brief constructor that uses information from model and solver to
     * appropriately initialize fields
     *
     * @param fwd simulated forward problem, pass `nullptr` to ignore
     * @param bwd simulated backward problem, pass `nullptr` to ignore
     * @param model matching model instance
     * @param solver matching solver instance
     * @param edata matching experimental data
     */
    void process_simulation_objects(
        ForwardProblem const* fwd, BackwardProblem const* bwd, Model& model,
        Solver const& solver, ExpData const* edata
    );

    /**
     * @brief Set likelihood, state variables, outputs and respective
     * sensitivities to NaN (typically after integration failure)
     *
     * Timepoint-resolved quantities are invalidated from `it_start` on,
     * the likelihood, its sensitivities and the FIM entirely.
     * Does nothing if `it_start >= nt`.
     *
     * @param it_start time index at which to start invalidating
     */
    void invalidate(int it_start);

    /**
     * @brief Arbitrary (not necessarily unique) identifier.
     */
    std::string id;

    /**
     * Output or measurement timepoints (shape `nt`)
     */
    std::vector<realtype> ts;

    /** time derivative (shape `nx_solver`) evaluated at `t_last`. */
    std::vector<realtype> xdot;

    /**
     * @brief Jacobian of differential equation right hand side.
     *
     * The Jacobian of differential equation right hand side
     * (shape `nx_solver` x `nx_solver`, row-major) evaluated at `t_last`.
     *
     * The corresponding state variable IDs can be obtained from
     * `state_ids_solver()`.
     */
    std::vector<realtype> J;

    /**
     * @brief Model expression values.
     *
     * Values of model expressions (recurring terms in xdot, for imported SBML
     * models from Python, this contains, e.g., the flux vector)
     * at timepoints `ReturnData::ts` (shape `nt` x `nw`, row major).
     *
     * The corresponding expression IDs can be obtained from
     * `expression_ids`.
     */
    std::vector<realtype> w;

    /** Event output (shape `nmaxevent` x `nz`, row-major) */
    std::vector<realtype> z;

    /**
     * Event output sigma standard deviation (shape `nmaxevent` x `nz`,
     * row-major)
     */
    std::vector<realtype> sigmaz;

    /**
     * Parameter derivative of event output
     * (shape `nmaxevent` x `nplist` x `nz`, row-major)
     */
    std::vector<realtype> sz;

    /**
     * Parameter derivative of event output standard deviation
     * (shape `nmaxevent` x `nplist` x `nz`, row-major)
     */
    std::vector<realtype> ssigmaz;

    /** Event trigger output (shape `nmaxevent` x `nz`, row-major)*/
    std::vector<realtype> rz;

    /**
     * Parameter derivative of event trigger output
     * (shape `nmaxevent` x `nplist` x `nz`, row-major)
     */
    std::vector<realtype> srz;

    /**
     * Second-order parameter derivative of event trigger output (shape
     * `nmaxevent` x `nztrue` x `nplist` x `nplist`, row-major)
     */
    std::vector<realtype> s2rz;

    /**
     * @brief Model state.
     *
     * The model state at timepoints `ReturnData::ts`
     * (shape `nt` x `nx_rdata`, row-major).
     *
     * The corresponding state variable IDs can be obtained from
     * `state_ids`.
     */
    std::vector<realtype> x;

    /**
     * @brief State sensitivities.
     *
     * The derivative of the model state with respect to the chosen parameters
     * (see `Model::getParameterList()` or `ExpData::plist`)
     * at timepoints `ReturnData::ts`
     * (shape `nt` x `nplist` x `nx_rdata`, row-major).
     *
     * The corresponding state variable IDs can be obtained from
     * `state_ids`.
     */
    std::vector<realtype> sx;

    /**
     * @brief Observables.
     *
     * The values of the observables at timepoints `ReturnData::ts`
     * (shape `nt` x `ny`, row-major).
     *
     * The corresponding observable IDs can be obtained from
     * `observable_ids`.
     */
    std::vector<realtype> y;

    /** Observable standard deviation (shape `nt` x `ny`, row-major) */
    std::vector<realtype> sigmay;

    /**
     * @brief Observable sensitivities.
     *
     * The derivative of the observables with respect to the chosen parameters
     * (see `Model::getParameterList()` or `ExpData::plist`)
     * at timepoints `ReturnData::ts`
     * (shape `nt` x `nplist` x `ny`, row-major).
     *
     * The corresponding observable IDs can be obtained from
     * `observable_ids`.
     */
    std::vector<realtype> sy;

    /**
     * Parameter derivative of observable standard deviation
     * (shape `nt` x `nplist` x `ny`, row-major)
     */
    std::vector<realtype> ssigmay;

    /**
     * Residuals (shape `nt*nytrue`, or `2*nt*nytrue` with sigma residuals).
     *
     * Only computed if `quadratic_llh`, and in `RDataReporting::full` or
     * `RDataReporting::residuals` mode. Entries without measurements are 0.
     * Event data is not included.
     */
    std::vector<realtype> res;

    /**
     * Parameter derivative of residual (shape of `res` x `nplist`, row-major).
     *
     * Only computed if `quadratic_llh`, for forward sensitivities, and in
     * `RDataReporting::full` or `RDataReporting::residuals` mode.
     */
    std::vector<realtype> sres;

    /**
     * Gauss-Newton approximation of the Fisher information matrix
     * (shape `nplist` x `nplist`, row-major).
     *
     * Only computed if `quadratic_llh` and for forward sensitivities.
     * Event data is not included.
     */
    std::vector<realtype> FIM;

    /**
     * @brief Number of solver steps for the forward problem.
     *
     * Cumulative number of integration steps for the forward problem for each
     * output timepoint in `ReturnData::ts` (shape `nt`).
     */
    std::vector<int> numsteps;

    /**
     * @brief Number of solver steps for the backward problem.
     *
     * Cumulative number of integration steps for the backward problem for each
     * output timepoint in `ReturnData::ts` (shape `nt`).
     */
    std::vector<int> numsteps_b;

    /** Number of right hand side evaluations forward problem (shape `nt`) */
    std::vector<int> num_rhs_evals;

    /** Number of right hand side evaluations backward problem (shape `nt`) */
    std::vector<int> num_rhs_evals_b;

    /** Number of error test failures forward problem (shape `nt`) */
    std::vector<int> num_err_test_fails;

    /** Number of error test failures backward problem (shape `nt`) */
    std::vector<int> num_err_test_fails_b;

    /**
     * Number of linear solver convergence failures forward problem (shape `nt`)
     */
    std::vector<int> num_non_lin_solv_conv_fails;

    /**
     * Number of linear solver convergence failures backward problem (shape
     * `nt`)
     */
    std::vector<int> num_non_lin_solv_conv_fails_b;

    /** Employed order forward problem (shape `nt`) */
    std::vector<int> order;

    /**
     * @brief Computation time of forward solve [ms]
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double cpu_time = 0.0;

    /**
     * @brief Computation time of backward solve [ms]
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double cpu_time_b = 0.0;

    /**
     * @brief Total CPU time from entering runAmiciSimulation until exiting [ms]
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double cpu_time_total = 0.0;

    /** Flags indicating success of steady-state solver (preequilibration) */
    std::vector<SteadyStateStatus> preeq_status;

    /**
     * @brief Computation time of the steady state solver [ms]
     * (pre-equilibration)
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double preeq_cpu_time = 0.0;

    /**
     * @brief Computation time of the steady state solver of the backward
     * problem [ms] (pre-equilibration)
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double preeq_cpu_time_b = 0.0;

    /** Flags indicating success of steady-state solver  (postequilibration) */
    std::vector<SteadyStateStatus> posteq_status;

    /**
     * @brief Computation time of the steady-state solver [ms]
     * (postequilibration)
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double posteq_cpu_time = 0.0;

    /**
     * @brief Computation time of the steady-state solver of the backward
     * problem [ms] (postequilibration)
     *
     * This is the CPU time of the simulating thread, except on platforms
     * without a precise per-thread CPU clock, such as Windows (see
     * CpuTimer::uses_thread_clock). There, it is measured with std::clock,
     * so in a multi-threaded context, this value may be incorrect.
     *
     */
    double posteq_cpu_time_b = 0.0;

    /**
     * @brief Number of Newton steps for pre-equilibration.
     *
     * [newton, simulation, newton] (length = 3)
     */
    std::vector<int> preeq_numsteps;

    /**
     * Number of simulation steps for adjoint pre-equilibration problem
     * [== 0 if analytical solution worked, > 0 otherwise]
     */
    int preeq_numsteps_b = 0;

    /**
     * Number of Newton steps for post-equilibration
     * [newton, simulation, newton].
     */
    std::vector<int> posteq_numsteps;

    /**
     * Number of simulation steps for the post-equilibration backward simulation
     * [== 0 if analytical solution worked, > 0 otherwise]
     */
    int posteq_numsteps_b = 0;

    /**
     * Model time at which the pre-equilibration steady state was reached via
     * simulation.
     */
    realtype preeq_t = NAN;

    /**
     * Weighted root-mean-square of the rhs at pre-equilibration steady state.
     */
    realtype preeq_wrms = NAN;

    /**
     * Model time at which the post-equilibration steady state was reached via
     * simulation.
     */
    realtype posteq_t = NAN;

    /**
     * Weighted root-mean-square of the rhs at post-equilibration steady state.
     */
    realtype posteq_wrms = NAN;

    /**
     * @brief Initial state of the main simulation (shape `nx_rdata`).
     *
     * The corresponding state variable IDs can be obtained from
     * `state_ids`.
     */
    std::vector<realtype> x0;

    /**
     * @brief Pre-equilibration steady state.
     *
     * The values of the state variables at the pre-equilibration steady state
     * (shape `nx_rdata`).
     * The corresponding state variable IDs can be obtained from
     * `state_ids`.
     */
    std::vector<realtype> x_ss;

    /**
     * @brief Initial state sensitivities for the main simulation.
     *
     * Shape `nplist` x `nx_rdata` (row-major). Empty if pre-equilibration
     * used adjoint sensitivities, in which case these are not computed.
     */
    std::vector<realtype> sx0;

    /**
     * @brief Pre-equilibration steady state sensitivities.

     * Sensitivities of the pre-equilibration steady state with respect to the
     * selected parameters.
     * (shape `nplist` x `nx_rdata`, row-major)
     */
    std::vector<realtype> sx_ss;

    /** Log-likelihood value */
    realtype llh = 0.0;

    /**
     * \f$\chi^2\f$ value.
     *
     * Only computed if `quadratic_llh`, data is provided, and in
     * `RDataReporting::full` or `RDataReporting::residuals` mode,
     * otherwise NaN.
     */
    realtype chi2 = 0.0;

    /** Parameter derivative of log-likelihood (shape `nplist`) */
    std::vector<realtype> sllh;

    /**
     * Second-order parameter derivative of log-likelihood
     * (shape `nJ-1` x `nplist`, row-major)
     */
    std::vector<realtype> s2llh;

    /**
     * @brief Simulation status code.
     *
     * One of:
     *
     * * AMICI_SUCCESS, indicating successful simulation
     * * AMICI_MAX_TIME_EXCEEDED, indicating that the simulation did not finish
     *   within the allowed time (see Solver.{set,get}MaxTime)
     * * AMICI_ERROR, indicating that some error occurred during simulation
     *   (a more detailed error message will have been printed).
     * * AMICI_NOT_RUN, if no simulation was started
     */
    int status = AMICI_NOT_RUN;

    /** Number of parameters w.r.t. which sensitivities were requested */
    int nplist{0};

    /** Maximal number of occurring events (for every event type) */
    int nmaxevent{0};

    /** Number of output timepoints (length of `ReturnData::ts`). */
    int nt{0};

    /** maximal number of newton iterations for steady state calculation */
    int newton_maxsteps{0};

    /** Scaling of model parameters. */
    std::vector<ParameterScaling> pscale;

    /** Flag indicating whether second-order sensitivities were requested. */
    SecondOrderMode o2mode{SecondOrderMode::none};

    /** Sensitivity order. */
    SensitivityOrder sensi{SensitivityOrder::none};

    /** Sensitivity method. */
    SensitivityMethod sensi_meth{SensitivityMethod::none};

    /** Reporting mode. */
    RDataReporting rdata_reporting{RDataReporting::full};

    /**
     * @brief Whether the residuals cover the full negative log-likelihood.
     *
     * Only then, `res`, `sres`, `chi2`, and `FIM` are computed, depending on
     * the reporting mode. See Model::is_quadratic_llh.
     */
    bool quadratic_llh{true};

    /**
     * @brief Serialize ReturnData (see boost::serialization::serialize)
     *
     * @param ar Archive to serialize to
     * @param r Data to serialize
     * @param version Version number
     */
    template <class Archive>
    friend void boost::serialization::serialize(
        Archive& ar, ReturnData& r, unsigned int version
    );

    /**
     * Boolean indicating whether residuals for standard deviations have been
     * added.
     */
    bool sigma_res{false};

    /**
     * Log messages.
     *
     * Repeated messages are limited: per severity, identifier and subject
     * (e.g., `xdot[0]`), the first 10 messages are kept, and further ones are
     * replaced by a single message counting them. At most 1000 messages per
     * severity are kept, plus one message counting further ones. Errors are
     * always kept.
     */
    std::vector<LogItem> messages;

    /** The final internal time of the solver. */
    realtype t_last{std::numeric_limits<realtype>::quiet_NaN()};

    /**
     * @brief Indices of the parameters w.r.t. which sensitivities were
     * computed.
     *
     * The indices refer to parameter IDs in `free_parameter_ids`.
     */
    std::vector<int> plist;

    /** IDs of the free parameters */
    std::span<std::string_view const> free_parameter_ids;

    /** Names of the free parameters */
    std::span<std::string_view const> free_parameter_names;

    /** IDs of the fixed parameters */
    std::span<std::string_view const> fixed_parameter_ids;

    /** Names of the fixed parameters */
    std::span<std::string_view const> fixed_parameter_names;

    /** IDs of state variables */
    std::span<std::string_view const> state_ids;

    /** Names of state variables */
    std::span<std::string_view const> state_names;

    /** IDs of solver state variables */
    std::span<std::string_view const> state_ids_solver;

    /** Names of solver state variables */
    std::span<std::string_view const> state_names_solver;

    /** IDs of observables */
    std::span<std::string_view const> observable_ids;

    /** Names of observables */
    std::span<std::string_view const> observable_names;

    /** IDs of expressions */
    std::span<std::string_view const> expression_ids;

    /** Names of expressions */
    std::span<std::string_view const> expression_names;

  protected:
    /** offset for sigma_residuals */
    realtype sigma_offset{0.0};

    /** array of number of found roots for a certain event type
     * (shape `ne`) */
    std::vector<int> nroots_;

    /**
     * @brief initializes storage for likelihood reporting mode
     *
     * @param quadratic_llh whether res, sres, FIM, and chi2 are to be
     * computed
     */
    void initialize_likelihood_reporting(bool quadratic_llh);

    /**
     * @brief initializes storage for observables + likelihood reporting mode
     *
     * @param quadratic_llh whether res, sres, FIM, and chi2 are to be
     * computed
     */
    void initialize_observables_likelihood_reporting(bool quadratic_llh);

    /**
     * @brief initializes storage for residual reporting mode
     *
     * @param enable_res whether residuals are to be computed
     */
    void initialize_residual_reporting(bool enable_res);

    /**
     * @brief initializes storage for full reporting mode
     *
     * @param enable_fim whether FIM Hessian approximation is to be computed
     */
    void initialize_full_reporting(bool enable_fim);

    /**
     * @brief initialize values for chi2 and llh and derivatives
     *
     * @param enable_chi2 whether chi2 values are to be computed
     */
    void initialize_objective_function(bool enable_chi2);

    /**
     * @brief extracts data from a pre-equilibration SteadystateProblem
     *
     * @param preeq SteadystateProblem for pre-equilibration
     * @param preeq_bwd SteadyStateBackwardProblem from pre-equilibration
     * @param model Model instance to compute return values
     */
    void process_pre_equilibration(
        SteadyStateProblem const& preeq,
        SteadyStateBackwardProblem const* preeq_bwd, Model& model
    );

    /**
     * @brief extracts data from a post-equilibration SteadystateProblem
     *
     * @param posteq SteadystateProblem for post-equilibration
     * @param posteq_bwd SteadyStateBackwardProblem from post-equilibration
     * @param model Model instance to compute return values
     * @param edata ExpData instance containing observable data
     */
    void process_post_equilibration(
        SteadyStateProblem const& posteq,
        SteadyStateBackwardProblem const* posteq_bwd, Model& model,
        ExpData const* edata
    );

    /**
     * @brief extracts results from forward problem
     *
     * @param fwd forward problem
     * @param model model that was used for forward simulation
     * @param edata ExpData instance containing observable data
     * @param store_sx0 whether to compute and store `sx0`
     */
    void process_forward_problem(
        ForwardProblem const& fwd, Model& model, ExpData const* edata,
        bool store_sx0
    );

    /**
     * @brief extracts results from backward problem
     *
     * @param fwd forward problem
     * @param bwd backward problem
     * @param preeq SteadyStateProblem for preequilibration
     * @param preeq_bwd SteadyStateBackwardProblem for preequilibration
     * @param model model that was used for forward/backward simulation
     */
    void process_backward_problem(
        ForwardProblem const& fwd, BackwardProblem const& bwd,
        SteadyStateProblem const* preeq,
        SteadyStateBackwardProblem const* preeq_bwd, Model& model
    );

    /**
     * @brief extracts results from solver
     *
     * @param solver solver that was used for forward/backward simulation
     */
    void process_solver(Solver const& solver);

    /**
     * @brief Evaluates and stores the Jacobian and right hand side at final
     * timepoint
     *
     * @param problem forward problem or steadystate problem
     * @param model model that was used for forward/backward simulation
     */
    template <class T>
    void store_jacobian_and_derivative(T const& problem, Model& model) {
        auto const& simulation_state = problem.get_final_simulation_state();
        if (!simulation_state.has_solution())
            return;
        model.set_model_state(simulation_state.mod);
        auto const& sol = simulation_state.sol;
        sundials::Context sunctx;
        AmiVector xdot(nx_solver, sunctx);
        if (!this->xdot.empty() || !this->J.empty())
            model.fxdot(sol.t, sol.x, sol.dx, xdot);

        if (!this->xdot.empty())
            write_slice(xdot, this->xdot);

        if (!this->J.empty()) {
            SUNMatrixWrapper J(nx_solver, nx_solver, sunctx);
            model.fJ(sol.t, 0.0, sol.x, sol.dx, xdot, J);
            // CVODES uses colmajor, so we need to transform to rowmajor
            for (int ix = 0; ix < model.nx_solver; ix++)
                for (int jx = 0; jx < model.nx_solver; jx++)
                    this->J.at(ix * model.nx_solver + jx)
                        = J.data()[ix + model.nx_solver * jx];
        }
    }

    /**
     * @brief Residual function
     *
     * @param it time index
     * @param model model that was used for forward/backward simulation
     * @param sol Solution state the timepoint `it`
     * @param edata ExpData instance containing observable data
     */
    void
    fres(int it, Model& model, SolutionState const& sol, ExpData const& edata);

    /**
     * @brief Chi-squared function
     *
     * @param it time index
     * @param edata ExpData instance containing observable data
     */
    void fchi2(int it, ExpData const& edata);

    /**
     * @brief Residual sensitivity function
     *
     * @param it time index
     * @param model model that was used for forward/backward simulation
     * @param sol solution state the timepoint `it`
     * @param edata ExpData instance containing observable data
     */
    void
    fsres(int it, Model& model, SolutionState const& sol, ExpData const& edata);

    /**
     * @brief Fisher information matrix function
     *
     * @param it time index
     * @param model model that was used for forward/backward simulation
     * @param sol Solution state the timepoint `it`
     * @param edata ExpData instance containing observable data
     */
    void
    fFIM(int it, Model& model, SolutionState const& sol, ExpData const& edata);

    /**
     * @brief Set likelihood and chi2 to NaN
     * (typically after integration failure)
     */
    void invalidate_llh();

    /**
     * @brief Set likelihood sensitivities to NaN
     * (typically after integration failure)
     */
    void invalidate_sllh();

    /**
     * @brief applies the chain rule to account for parameter transformation in
     * the sensitivities of simulation results
     *
     * @param model Model from which the ReturnData was obtained
     */
    void apply_chain_rule_factor_to_simulation_results(Model const& model);

    /**
     * @brief Checks whether forward sensitivity analysis is performed
     *
     * @return boolean indicator
     */
    [[nodiscard]] bool computing_fsa() const {
        return (
            sensi_meth == SensitivityMethod::forward
            && sensi >= SensitivityOrder::first
        );
    }

    /**
     * @brief Extracts output information for data-points, expects that
     * the model state was set appropriately
     *
     * @param it timepoint index
     * @param model model that was used in forward solve
     * @param sol solution state the timepoint `it`
     * @param edata ExpData instance carrying experimental data
     */
    void get_data_output(
        int it, Model& model, SolutionState const& sol, ExpData const* edata
    );

    /**
     * @brief Extracts data information for forward sensitivity analysis,
     * expects that the model state was set appropriately
     *
     * @param it index of current timepoint
     * @param model model that was used in forward solve
     * @param sol Solution state the timepoint `it`
     * @param edata ExpData instance carrying experimental data
     */
    void get_data_sensis_fsa(
        int it, Model& model, SolutionState const& sol, ExpData const* edata
    );

    /**
     * @brief Extracts output information for events, expects that the model
     * state was set appropriately
     *
     * @param rootidx information about which roots fired
     * (1 indicating fired, 0/-1 for not)
     * @param model model that was used in forward solve
     * @param sol Solution state the timepoint `it`
     * @param stau Event-time sensitivity (forward sensitivities only,
     * see `Discontinuity::stau`)
     * @param edata ExpData instance carrying experimental data
     */
    void get_event_output(
        std::vector<int> const& rootidx, Model& model, SolutionState const& sol,
        std::vector<realtype> const& stau, ExpData const* edata
    );

    /**
     * @brief Extracts the filled-in outputs for an event occurrence that did
     * not happen (see `FilledEventOutputs`), expects that the model state was
     * set appropriately.
     *
     * @param ie Event index
     * @param iroot Occurrence index
     * @param model model that was used in forward solve
     * @param sol Solution state at which the outputs are filled in
     * @param edata ExpData instance carrying experimental data
     */
    void get_filled_event_output(
        int ie, int iroot, Model& model, SolutionState const& sol,
        ExpData const* edata
    );

    /**
     * @brief Extracts event information for forward sensitivity analysis,
     * expects the model state was set appropriately
     *
     * @param ie index of event type
     * @param model model that was used in forward solve
     * @param sol Solution state the timepoint `it`
     * @param stau Event-time sensitivity (see `Discontinuity::stau`)
     * @param edata ExpData instance carrying experimental data
     */
    void get_event_sensis_fsa(
        int ie, Model& model, SolutionState const& sol,
        std::vector<realtype> const& stau, ExpData const* edata
    );

    /**
     * @brief Updates contribution to likelihood from quadratures (xQB),
     * if preequilibration was run in adjoint mode
     *
     * @param model model that was used for forward/backward simulation
     * @param sx0 State sensitivities at pre-equilibration steady state
     * @param xB Adjoint state from pre-equilibration.
     * @param llhS0 contribution to likelihood for initial state sensitivities
     * of preequilibration
     */
    void handle_sx0_backward(
        Model const& model, AmiVectorArray const& sx0, AmiVector const& xB,
        std::vector<realtype>& llhS0
    ) const;

    /**
     * @brief Updates contribution to likelihood for initial state sensitivities
     * (llhS0), if no preequilibration was run or if forward sensitivities were
     * used
     *
     * @param model model that was used for forward/backward simulation
     * @param sol Solution state the timepoint `it`
     * @param llhS0 contribution to likelihood for initial state sensitivities
     * @param xB vector with final adjoint state
     * (excluding conservation laws)
     */
    void handle_sx0_forward(
        Model const& model, SolutionState const& sol,
        std::vector<realtype>& llhS0, AmiVector const& xB
    ) const;
};

/**
 * @brief The ModelContext temporarily stores amici::Model::state
 * and restores it when going out of scope
 */
class ModelContext : public ContextManager {
  public:
    /**
     * @brief initialize backup of the original values.
     *
     * @param model
     */
    explicit ModelContext(Model* model);

    ModelContext& operator=(ModelContext const& other) = delete;

    ~ModelContext() noexcept(false);

    /**
     * @brief Restore original state on constructor-supplied amici::Model.
     * Will be called during destruction. Explicit call is generally not
     * necessary.
     */
    void restore();

  private:
    Model* model_{nullptr};
    ModelState original_state_;
};

} // namespace amici

#endif // AMICI_RDATA_H
