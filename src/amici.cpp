/**
 * @file   amici.cpp
 * @brief  core routines for integration
 */

#include "amici/amici.h"

#include "amici/backwardproblem.h"
#include "amici/forwardproblem.h"
#include "amici/logging.h"
#include "amici/steadystateproblem.h"

#include <sundials/sundials_types.h> //sunrealtype

#include <algorithm>
#include <atomic>
#include <map>
#include <memory>
#include <system_error>
#include <thread>
#include <type_traits>
#include <vector>

static_assert(
    amici::AMICI_SINGULAR_JACOBIAN == SUN_ERR_EXT_FAIL,
    "AMICI_SINGULAR_JACOBIAN != SUN_ERR_EXT_FAIL"
);
static_assert(
    std::is_same_v<amici::realtype, sunrealtype>,
    "Definition of realtype does not match"
);

namespace amici {

std::map<int, std::string> simulation_status_to_str_map = {
    {AMICI_RECOVERABLE_ERROR, "AMICI_RECOVERABLE_ERROR"},
    {AMICI_UNRECOVERABLE_ERROR, "AMICI_UNRECOVERABLE_ERROR"},
    {AMICI_TOO_MUCH_WORK, "AMICI_TOO_MUCH_WORK"},
    {AMICI_TOO_MUCH_ACC, "AMICI_TOO_MUCH_ACC"},
    {AMICI_ERR_FAILURE, "AMICI_ERR_FAILURE"},
    {AMICI_CONV_FAILURE, "AMICI_CONV_FAILURE"},
    {AMICI_FIRST_RHSFUNC_ERR, "AMICI_FIRST_RHSFUNC_ERR"},
    {AMICI_CONSTR_FAIL, "AMICI_CONSTR_FAIL"},
    {AMICI_CVODES_CONSTR_FAIL, "AMICI_CVODES_CONSTR_FAIL"},
    {AMICI_IDAS_CONSTR_FAIL, "AMICI_IDAS_CONSTR_FAIL"},
    {AMICI_RHSFUNC_FAIL, "AMICI_RHSFUNC_FAIL"},
    {AMICI_ILL_INPUT, "AMICI_ILL_INPUT"},
    {AMICI_ERROR, "AMICI_ERROR"},
    {AMICI_NO_STEADY_STATE, "AMICI_NO_STEADY_STATE"},
    {AMICI_DAMPING_FACTOR_ERROR, "AMICI_DAMPING_FACTOR_ERROR"},
    {AMICI_SINGULAR_JACOBIAN, "AMICI_SINGULAR_JACOBIAN"},
    {AMICI_NOT_IMPLEMENTED, "AMICI_NOT_IMPLEMENTED"},
    {AMICI_MAX_TIME_EXCEEDED, "AMICI_MAX_TIME_EXCEEDED"},
    {AMICI_SUCCESS, "AMICI_SUCCESS"},
    {AMICI_NOT_RUN, "AMICI_NOT_RUN"},
    {AMICI_LSETUP_FAIL, "AMICI_LSETUP_FAIL"},
    {AMICI_FIRST_QRHSFUNC_ERR, "AMICI_FIRST_QRHSFUNC_ERR"},
    {AMICI_WARNING, "AMICI_WARNING"},
    {AMICI_BAD_T, "AMICI_BAD_T"},
    {AMICI_BAD_DKY, "AMICI_BAD_DKY"},
    {AMICI_FIRST_SRHSFUNC_ERR, "AMICI_FIRST_SRHSFUNC_ERR"},
    {AMICI_SRHSFUNC_FAIL, "AMICI_SRHSFUNC_FAIL"},
    {AMICI_REPTD_SRHSFUNC_ERR, "AMICI_REPTD_SRHSFUNC_ERR"},
    {AMICI_UNREC_SRHSFUNC_ERR, "AMICI_UNREC_SRHSFUNC_ERR"},
    {AMICI_RTFUNC_FAIL, "AMICI_RTFUNC_FAIL"},
    {AMICI_LINESEARCH_FAIL, "AMICI_LINESEARCH_FAIL"},
    {AMICI_T_OVERFLOW, "AMICI_T_OVERFLOW"},
};

std::unique_ptr<ReturnData> run_simulation(
    Solver& solver, ExpData const* edata, Model& model, bool const rethrow
) {
    // create a temporary logger instance for Solver and Model to capture
    // messages from only this simulation
    Logger logger;
    solver.set_logger(&logger);
    model.set_logger(&logger);
    // prevent dangling pointer
    auto _ = gsl::finally([&solver, &model] {
        solver.set_logger(nullptr);
        model.set_logger(nullptr);
    });

    CpuTimer cpu_timer;
    solver.start_timer();
    // Don't report the diagnostics of the previous simulation if this one
    // fails before the solver is set up.
    solver.reset_diagnosis();

    // Applies condition-specific model settings and restores them when going
    // out of scope. (This also sets `plist`, which is required for initializing
    // ReturnData below.)
    ConditionContext cc1(&model, edata, FixedParameterContext::simulation);

    auto rdata = std::make_unique<ReturnData>(solver, model, edata);
    if (edata) {
        rdata->id = edata->id;
    }

    std::unique_ptr<ForwardProblem> fwd{};
    std::unique_ptr<BackwardProblem> bwd{};
    // tracks whether backwards integration finished without exceptions
    bool bwd_success = true;

    try {
        if (edata
            && (edata->nytrue() != model.nytrue
                || edata->nztrue() != model.nztrue)) {
            throw AmiException(
                "ExpData is for %d observables and %d event observables, but "
                "the model has %d and %d.",
                edata->nytrue(), edata->nztrue(), model.nytrue, model.nztrue
            );
        }

        fwd = std::make_unique<ForwardProblem>(edata, &model, &solver);
        fwd->run();

        if (edata && solver.computing_asa()) {
            bwd_success = false; // NOLINT

            bwd = std::make_unique<BackwardProblem>(*fwd);
            bwd->workBackwardProblem();

            bwd_success = true;
        }

        rdata->status = AMICI_SUCCESS;
    } catch (IntegrationFailure const& ex) {
        if (ex.error_code == AMICI_RHSFUNC_FAIL && solver.time_exceeded()) {
            rdata->status = AMICI_MAX_TIME_EXCEEDED;
            if (rethrow)
                throw;
            logger.log(
                LogSeverity::error, "MAXTIME_EXCEEDED",
                "AMICI forward simulation failed at t = %g: "
                "Maximum time exceeded in forward solve.",
                ex.time
            );
        } else {
            rdata->status = ex.error_code;
            if (rethrow)
                throw;
            logger.log(
                LogSeverity::error, "FORWARD_FAILURE",
                "AMICI forward simulation failed at t = %g: %s", ex.time,
                ex.what()
            );
        }
    } catch (IntegrationFailureB const& ex) {
        if (ex.error_code == AMICI_RHSFUNC_FAIL && solver.time_exceeded()) {
            rdata->status = AMICI_MAX_TIME_EXCEEDED;
            if (rethrow)
                throw;
            logger.log(
                LogSeverity::error, "MAXTIME_EXCEEDED",
                "AMICI backward simulation failed when trying to solve until "
                "t = %g: Maximum time exceeded in backward solve.",
                ex.time
            );

        } else {
            rdata->status = ex.error_code;
            if (rethrow)
                throw;
            logger.log(
                LogSeverity::error, "BACKWARD_FAILURE",
                "AMICI backward simulation failed when trying to solve until t "
                "= %g"
                " (check debug logs for details): %s",
                ex.time, ex.what()
            );
        }
    } catch (AmiException const& ex) {
        rdata->status = AMICI_ERROR;
        if (rethrow)
            throw;
        logger.log(
            LogSeverity::error, "OTHER", "AMICI simulation failed: %s",
            ex.what()
        );
#ifndef NDEBUG
        logger.log(
            LogSeverity::debug, "BACKTRACE",
            "The previous error occurred at:\n%s", ex.getBacktrace()
        );
#endif
    } catch (std::exception const& ex) {
        rdata->status = AMICI_ERROR;
        if (rethrow)
            throw;
        logger.log(
            LogSeverity::error, "OTHER", "AMICI simulation failed: %s",
            ex.what()
        );
    }

    try {
        rdata->process_simulation_objects(
            fwd.get(), bwd_success ? bwd.get() : nullptr, model, solver, edata
        );
    } catch (std::exception const& ex) {
        rdata->status = AMICI_ERROR;
        if (rethrow)
            throw;
        logger.log(
            LogSeverity::error, "OTHER", "AMICI simulation failed: %s",
            ex.what()
        );
    }

    rdata->t_last = solver.get_t();
    rdata->cpu_time_total = cpu_timer.elapsed_milliseconds();

    // verify that reported CPU times are plausible
    gsl_EnsuresDebug(rdata->cpu_time <= rdata->cpu_time_total);
    gsl_EnsuresDebug(rdata->cpu_time_b <= rdata->cpu_time_total);
    gsl_EnsuresDebug(rdata->preeq_cpu_time <= rdata->cpu_time_total);
    gsl_EnsuresDebug(rdata->preeq_cpu_time_b <= rdata->cpu_time_total);
    gsl_EnsuresDebug(rdata->posteq_cpu_time <= rdata->cpu_time_total);
    gsl_EnsuresDebug(rdata->posteq_cpu_time_b <= rdata->cpu_time_total);
    if (fwd && !fwd->get_posteq_problem())
        gsl_EnsuresDebug(
            std::ranges::is_sorted(rdata->numsteps)
            || rdata->status != AMICI_SUCCESS
        );
    if (fwd && !fwd->get_preeq_problem())
        gsl_EnsuresDebug(
            std::ranges::is_sorted(rdata->numsteps_b)
            || rdata->status != AMICI_SUCCESS
        );

    rdata->messages = logger.items;

    return rdata;
}

std::vector<std::unique_ptr<ReturnData>> run_simulations(
    Solver const& solver, std::vector<ExpData*> const& edatas,
    Model const& model, bool const failfast, int const num_threads
) {
    std::vector<std::unique_ptr<ReturnData>> results(edatas.size());
    // Set once a simulation failed and failfast is enabled. Simulations
    // started afterwards only produce empty results. Shared across threads.
    std::atomic<bool> skip_through = false;
    // Index of the next condition to simulate. Shared across threads.
    std::atomic<std::size_t> next_index = 0;

    // `my_model` is the calling worker's model copy. Cloning a large model is
    // expensive (it allocates the derived workspace), so each worker reuses
    // its copy for all its conditions; `run_simulation` restores the
    // condition-specific settings it applies. After an exception the copy is
    // discarded, as it may have been left in an inconsistent state.
    auto simulate_condition = [&](std::size_t const i,
                                  std::unique_ptr<Model>& my_model) {
        // must catch exceptions here, as they must not escape a thread
        try {
            auto my_solver = std::unique_ptr<Solver>(solver.clone());
            if (!my_model)
                my_model = std::unique_ptr<Model>(model.clone());

            // If we fail, we need to write invalid (NaN-filled) ReturnDatas
            // for the Python interface
            if (skip_through) {
                ConditionContext condition_context(my_model.get(), edatas[i]);
                results[i] = std::make_unique<ReturnData>(
                    solver, *my_model, edatas[i]
                );
                results[i]->invalidate(0);
                if (edatas[i])
                    results[i]->id = edatas[i]->id;
            } else {
                results[i] = run_simulation(*my_solver, edatas[i], *my_model);
            }
        } catch (std::exception const& ex) {
            my_model.reset();
            // the condition may be invalid, so we don't apply it here
            results[i] = std::make_unique<ReturnData>(solver, model, edatas[i]);
            results[i]->invalidate(0);
            if (edatas[i])
                results[i]->id = edatas[i]->id;
            results[i]->status = AMICI_ERROR;
            results[i]->messages.emplace_back(
                LogSeverity::error, "OTHER", ex.what()
            );
        }

        if (failfast && results[i]->status < 0)
            skip_through = true;
    };

    // Each worker picks the next unprocessed condition until none is left.
    auto worker = [&]() {
        std::unique_ptr<Model> my_model;
        for (auto i = next_index++; i < edatas.size(); i = next_index++)
            simulate_condition(i, my_model);
    };

    auto const num_workers = std::min(
        static_cast<std::size_t>(std::max(num_threads, 1)), edatas.size()
    );
    // The calling thread is one of the workers.
    std::vector<std::thread> threads;
    if (num_workers > 1)
        threads.reserve(num_workers - 1);
    try {
        for (std::size_t t = 1; t < num_workers; ++t)
            threads.emplace_back(worker);
    } catch (std::system_error const&) {
        // The system could not start more threads. Continue with the
        // threads started so far.
    }
    worker();
    for (auto& thread : threads)
        thread.join();

    return results;
}

std::string simulation_status_to_str(int const status) {
    try {
        return simulation_status_to_str_map.at(status);
    } catch (std::out_of_range const&) {
        // Missing mapping - terminate if this is a debug build,
        // but show the number if non-debug.
        fprintf(stderr, "Unknown simulation status: %d\n", status);
        gsl_ExpectsDebug(false);
        return std::to_string(status);
    }
}

} // namespace amici
