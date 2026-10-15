#ifndef AMICI_ABSTRACT_MODEL_H
#define AMICI_ABSTRACT_MODEL_H

#include "amici/defines.h"

#include <gsl/gsl-lite.hpp>
#include <sundials/sundials_matrix.h>

#include <memory>
#include <vector>

namespace amici {
class Solver;
class HermiteSpline;
class SUNMatrixWrapper;
class AmiVector;

/**
 * @brief Abstract base class of amici::Model defining functions that need to
 * be implemented in an AMICI model.
 *
 * Some functions have empty default implementations or throw.
 * This class shall not have any data members.
 *
 * Output arrays passed to the model functions must not overlap any of their
 * input arrays: the generated code reads inputs while writing outputs.
 */
class AbstractModel {
  public:
    virtual ~AbstractModel() = default;

    /**
     * @brief Creates a solver instance to simulate this model.
     * @return The Solver instance
     */
    virtual std::unique_ptr<Solver> create_solver() = 0;

    /**
     * @brief Root function
     *
     * @param t time
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param root array to which values of the root function will be written
     */
    virtual void froot(
        realtype t, AmiVector const& x, AmiVector const& dx,
        gsl::span<realtype> root
    ) = 0;

    /**
     * @brief Residual function
     *
     * @param t time
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xdot array to which values of the residual function will be
     * written
     */
    virtual void
    fxdot(realtype t, AmiVector const& x, AmiVector const& dx, AmiVector& xdot)
        = 0;

    /**
     * @brief Sensitivity Residual function
     *
     * @param t time
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param ip parameter index
     * @param sx sensitivity state
     * @param sdx time derivative of sensitivity state (DAE only)
     * @param sxdot array to which values of the sensitivity residual function
     * will be written
     */
    virtual void fsxdot(
        realtype t, AmiVector const& x, AmiVector const& dx, int ip,
        AmiVector const& sx, AmiVector const& sdx, AmiVector& sxdot
    ) = 0;

    /**
     * @brief Residual function backward when running in steady state mode
     * @param t time
     * @param xB adjoint state
     * @param dxB time derivative of state (DAE only)
     * @param xBdot array to which values of the residual function will be
     * written
     */
    virtual void fxBdot_ss(
        realtype t, AmiVector const& xB, AmiVector const& dxB, AmiVector& xBdot
    ) = 0;

    /**
     * @brief Sparse Jacobian function backward, steady state case
     * @param JB sparse matrix to which values of the Jacobian will be written
     */
    virtual void fJSparseB_ss(SUNMatrix JB) = 0;

    /**
     * @brief Computes the sparse backward Jacobian for steadystate integration
     * and writes it to the model member
     *
     * @param t timepoint
     * @param cj scalar in Jacobian
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param xBdot Vector with the adjoint state right hand side
     */
    virtual void write_steady_state_JB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot
    ) = 0;

    /**
     * @brief Dense Jacobian function
     *
     * @param t time
     * @param cj scaling factor (inverse of timestep, DAE only)
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xdot values of residual function (unused)
     * @param J dense matrix to which values of the jacobian will be written
     */
    virtual void
    fJ(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
       AmiVector const& xdot, SUNMatrix J)
        = 0;

    /**
     * @brief Dense Jacobian function
     *
     * @param t time
     * @param cj scaling factor (inverse of timestep, DAE only)
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param xBdot Vector with the adjoint right hand side (unused)
     * @param JB dense matrix to which values of the jacobian will be written
     */
    virtual void
    fJB(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB)
        = 0;

    /**
     * @brief Sparse Jacobian function
     *
     * @param t time
     * @param cj scaling factor (inverse of timestep, DAE only)
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xdot values of residual function (unused)
     * @param J sparse matrix to which values of the Jacobian will be written
     */
    virtual void fJSparse(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, SUNMatrix J
    ) = 0;

    /**
     * @brief Sparse Jacobian function
     *
     * @param t time
     * @param cj scaling factor (inverse of timestep, DAE only)
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param xBdot Vector with the adjoint right hand side (unused)
     * @param JB dense matrix to which values of the jacobian will be written
     */
    virtual void fJSparseB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB
    ) = 0;

    /**
     * @brief Diagonal Jacobian function
     *
     * @param t time
     * @param Jdiag array to which the diagonal of the Jacobian will be written
     * @param cj scaling factor (inverse of timestep, DAE only)
     * @param x state
     * @param dx time derivative of state (DAE only)
     */
    virtual void fJDiag(
        realtype t, AmiVector& Jdiag, realtype cj, AmiVector const& x,
        AmiVector const& dx
    ) = 0;

    /**
     * @brief Model-specific sparse implementation of explicit parameter
     * derivative of right hand side
     *
     * @param t time
     * @param x state
     * @param dx time derivative of state (DAE only)
     */
    virtual void fdxdotdp(realtype t, AmiVector const& x, AmiVector const& dx)
        = 0;

    /**
     * @brief Jacobian multiply function
     *
     * @param t time
     * @param x state
     * @param dx time derivative of state (DAE only)
     * @param xdot values of residual function (unused)
     * @param v multiplication vector (unused)
     * @param nJv array to which result of multiplication will be written
     * @param cj scaling factor (inverse of timestep, DAE only)
     */
    virtual void
    fJv(realtype t, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, AmiVector const& v, AmiVector& nJv, realtype cj)
        = 0;

    /**
     * @brief Returns the AMICI version that was used to generate the model
     *
     * @return AMICI version string
     */
    [[nodiscard]] virtual std::string get_amici_version() const;

    /**
     * @brief Returns the AMICI commit that was used to generate the model
     *
     * @return AMICI commit string
     */
    [[nodiscard]] virtual std::string get_amici_commit() const;

    /**
     * @brief Model-specific implementation of fws
     *
     * Static expressions are derived quantities that are evaluated once at
     * the initial time point and may depend on parameters, constants, the
     * initial time, and other static expressions.
     *
     * @param ws static expressions
     * @param t initial time
     * @param p parameter vector
     * @param k constant vector
     */
    virtual void
    fws(realtype* ws, realtype t, realtype const* p, realtype const* k);

    /**
     * @brief Model-specific implementation of fsws
     *
     * Total derivatives of the static expressions w.r.t. a parameter.
     *
     * @param sws total derivatives of the static expressions w.r.t. the
     * parameter `ip` (dimension: `nws`), initialized to zero
     * @param t initial time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param ip parameter index
     */
    virtual void fsws(
        realtype* sws, realtype t, realtype const* p, realtype const* k,
        realtype const* ws, int ip
    );

    /**
     * @brief Model-specific implementation of fx0
     *
     * @param x0 initial state
     * @param t initial time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     */
    virtual void
    fx0(realtype* x0, realtype t, realtype const* p, realtype const* k,
        realtype const* ws);

    /**
     * @brief Function indicating whether reinitialization of states depending
     * on fixed parameters is permissible
     *
     * @return flag indicating whether reinitialization of states depending on
     * fixed parameters is permissible
     */
    [[nodiscard]] virtual bool
    is_fixed_parameter_state_reinitialization_allowed() const;

    /**
     * @brief Whether the model state is independent of a free parameter.
     *
     * Such output parameters only occur in the observation model
     * (observables, event observables, noise models). They occur neither in
     * the differential or algebraic equations, the initial conditions, the
     * event triggers, the event assignments, nor the conservation laws. The
     * state sensitivities with respect to output parameters are zero, unless
     * non-zero initial state sensitivities are provided.
     *
     * @param ip Index of the free parameter.
     * @return Whether the parameter is an output parameter. `false` if this
     * is not known for the model.
     */
    [[nodiscard]] virtual bool is_output_parameter(int ip) const;

    /**
     * @brief Model-specific implementation of fx0_fixedParameters
     *
     * @param x0 initial state
     * @param t initial time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param reinitialization_state_idxs Indices of states to be reinitialized
     * based on provided constants / fixed parameters.
     */
    virtual void fx0_fixedParameters(
        realtype* x0, realtype t, realtype const* p, realtype const* k,
        realtype const* ws, gsl::span<int const> reinitialization_state_idxs
    );

    /**
     * @brief Model-specific implementation of fsx0_fixedParameters
     *
     * @param sx0 initial state sensitivities
     * @param t initial time
     * @param x0 initial state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip sensitivity index
     * @param reinitialization_state_idxs Indices of states to be reinitialized
     * based on provided constants / fixed parameters.
     */
    virtual void fsx0_fixedParameters(
        realtype* sx0, realtype t, realtype const* x0, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp, int ip,
        gsl::span<int const> reinitialization_state_idxs
    );

    /**
     * @brief Model-specific implementation of fsx0
     *
     * @param sx0 initial state sensitivities
     * @param t initial time
     * @param x0 initial state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip sensitivity index
     */
    virtual void fsx0(
        realtype* sx0, realtype t, realtype const* x0, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp, int ip
    );

    /**
     * @brief Initial value for time derivative of states (only necessary for
     * DAEs)
     *
     * @param x0 Vector with the initial states
     * @param dx0 Vector to which the initial derivative states will be written
     * (only DAE)
     */
    virtual void fdx0(AmiVector& x0, AmiVector& dx0);

    /**
     * @brief Model-specific implementation of fstau
     *
     * @param stau total derivative of event timepoint
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances for conservation
     * laws w.r.t. all parameters (dimension: np * ncl)
     * @param sx current state sensitivity
     * @param ip sensitivity index
     * @param ie event index
     */
    virtual void fstau(
        realtype* stau, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* h, realtype const* w, realtype const* dx,
        realtype const* tcl, realtype const* dtcldp, realtype const* sx, int ip,
        int ie
    );

    /**
     * @brief Model-specific implementation of fdrootdt_total_or_nan
     *
     * @param drootdt total time derivative of the root functions, NaN
     * for root functions that depend on the time derivative of a spline
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param spl spline values
     */
    virtual void fdrootdt_total_or_nan(
        realtype* drootdt, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* dx, realtype const* tcl,
        realtype const* spl
    );

    /**
     * @brief Model-specific implementation of fdrootdx
     *
     * @param drootdx derivative of the root functions w.r.t. the solver
     * states, including the dependence via the model expressions
     * (row-major, `ne` x `nx_solver`)
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param spl spline values
     */
    virtual void fdrootdx(
        realtype* drootdx, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* dx, realtype const* tcl,
        realtype const* spl
    );

    /**
     * @brief Model-specific implementation of fy
     *
     * @param y model output at current timepoint
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w repeating elements vector
     */
    virtual void
    fy(realtype* y, realtype t, realtype const* x, realtype const* p,
       realtype const* k, realtype const* ws, realtype const* h,
       realtype const* w);

    /**
     * @brief Model-specific implementation of fdydp: the nonzero entries of
     * one row (observable) of the derivative of the observables w.r.t. the
     * model parameters
     *
     * `dydp` is stored with compressed rows (see fdydp_colptrs).
     *
     * @param dydp nonzero entries of row `iy`
     * @param iy observable index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param w repeating elements vector
     * @param tcl total abundances for conservation laws
     * @param dtcldp Sensitivities of total abundances for conservation laws
     * @param spl spline value vector
     * @param sspl sensitivities of spline values vector w.r.t. parameters \f$ p
     * \f$
     */
    virtual void fdydp(
        realtype* dydp, int iy, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, realtype const* h, realtype const* w,
        realtype const* tcl, realtype const* dtcldp, realtype const* spl,
        realtype const* sspl
    );

    /**
     * @brief Model-specific implementation of fdydp, colptrs part (row
     * pointers of the compressed rows)
     *
     * @param dydp sparse matrix to which colptrs will be written
     */
    virtual void fdydp_colptrs(SUNMatrixWrapper& dydp);

    /**
     * @brief Model-specific implementation of fdydp, rowvals part (column
     * indices of the compressed rows)
     *
     * @param dydp sparse matrix to which rowvals will be written
     */
    virtual void fdydp_rowvals(SUNMatrixWrapper& dydp);

    /**
     * @brief Model-specific implementation of fdydx: the nonzero entries of
     * one row (observable) of the derivative of the observables w.r.t. the
     * model states
     *
     * `dydx` is stored with compressed rows (see fdydx_colptrs).
     *
     * @param dydx nonzero entries of row `iy`
     * @param iy observable index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w repeating elements vector
     */
    virtual void fdydx(
        realtype* dydx, int iy, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* w
    );

    /**
     * @brief Model-specific implementation of fdydx, colptrs part (row
     * pointers of the compressed rows)
     *
     * @param dydx sparse matrix to which colptrs will be written
     */
    virtual void fdydx_colptrs(SUNMatrixWrapper& dydx);

    /**
     * @brief Model-specific implementation of fdydx, rowvals part (column
     * indices of the compressed rows)
     *
     * @param dydx sparse matrix to which rowvals will be written
     */
    virtual void fdydx_rowvals(SUNMatrixWrapper& dydx);

    /**
     * @brief Model-specific implementation of fz
     *
     * @param z value of event output
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     */
    virtual void
    fz(realtype* z, int ie, realtype t, realtype const* x, realtype const* p,
       realtype const* k, realtype const* ws, realtype const* h,
       realtype const* tcl);

    /**
     * @brief Model-specific implementation of fsz
     *
     * @param sz Sensitivity of rz, total derivative
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param h Heaviside vector
     * @param sx current state sensitivity
     * @param ip sensitivity index
     */
    virtual void
    fsz(realtype* sz, int ie, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* sx, int ip);

    /**
     * @brief Model-specific implementation of frz
     *
     * @param rz value of root function at current timepoint (non-output events
     * not included)
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     */
    virtual void
    frz(realtype* rz, int ie, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* tcl);

    /**
     * @brief Model-specific implementation of fsrz
     *
     * @param srz Sensitivity of rz, total derivative
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param sx current state sensitivity
     * @param h Heaviside vector
     * @param ip sensitivity index
     */
    virtual void fsrz(
        realtype* srz, int ie, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* sx, int ip
    );

    /**
     * @brief Model-specific implementation of fdzdp
     *
     * @param dzdp partial derivative of event-resolved output z w.r.t. model
     * parameters p
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances
     * @param ip parameter index w.r.t. which the derivative is requested
     */
    virtual void fdzdp(
        realtype* dzdp, int ie, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, realtype const* h, realtype const* tcl,
        realtype const* dtcldp, int ip
    );

    /**
     * @brief Model-specific implementation of fdzdx
     *
     * @param dzdx partial derivative of event-resolved output z w.r.t. model
     * states x
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     */
    virtual void fdzdx(
        realtype* dzdx, int ie, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdzdt
     *
     * @param dzdt partial derivative of event-resolved output z w.r.t. time
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     */
    virtual void fdzdt(
        realtype* dzdt, int ie, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdrzdp
     *
     * @param drzdp partial derivative of root output rz w.r.t. model parameters
     * p
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances
     * @param ip parameter index w.r.t. which the derivative is requested
     */
    virtual void fdrzdp(
        realtype* drzdp, int ie, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, realtype const* h, realtype const* tcl,
        realtype const* dtcldp, int ip
    );

    /**
     * @brief Model-specific implementation of fdrzdx
     *
     * @param drzdx partial derivative of root output rz w.r.t. model states x
     * @param ie event index
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     */
    virtual void fdrzdx(
        realtype* drzdx, int ie, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdeltax
     *
     * @param deltax state update
     * @param t current time
     * @param x state before the event
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     * @param ie event index
     * @param xdot new model right hand side
     * @param xdot_eval model right hand side at `x_eval`
     * @param x_eval state at which the event assignments are evaluated
     */
    virtual void fdeltax(
        realtype* deltax, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* tcl, int ie, realtype const* xdot,
        realtype const* xdot_eval, realtype const* x_eval
    );

    /**
     * @brief Model-specific implementation of fdeltasx
     *
     * @param deltasx sensitivity update
     * @param t current time
     * @param x state after the event
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param w repeating elements vector
     * @param ip sensitivity index
     * @param ie event index
     * @param xdot new model right hand side
     * @param xdot_eval model right hand side at `x_eval`
     * @param xdot_pre model right hand side right before this event
     * @param sx state sensitivity right before this event
     * @param sx_eval state sensitivity at `x_eval`
     * @param stau event-time sensitivity
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances
     * @param x_eval state at which the event assignments are evaluated
     */
    virtual void fdeltasx(
        realtype* deltasx, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* h, realtype const* w, int ip, int ie,
        realtype const* xdot, realtype const* xdot_eval,
        realtype const* xdot_pre, realtype const* sx, realtype const* sx_eval,
        realtype const* stau, realtype const* tcl, realtype const* dtcldp,
        realtype const* x_eval
    );

    /**
     * @brief Model-specific implementation of fdeltaxB
     *
     * Adjoint state update for the state sensitivity update w.r.t. the
     * state right before the event, without event-time terms
     * (see `fstauB`).
     *
     * @param deltaxB adjoint state update
     * @param t current time
     * @param x state after the event
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx time derivative of state (DAE only)
     * @param ie event index
     * @param x_eval state at which the event assignments are evaluated
     * @param xB current adjoint state
     * @param tcl total abundances for conservation laws
     */
    virtual void fdeltaxB(
        realtype* deltaxB, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* dx, int ie, realtype const* x_eval, realtype const* xB,
        realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdeltaxB_at_trigger
     *
     * Adjoint state update for the state sensitivity update w.r.t. the
     * state at the trigger time, for events using values from the trigger
     * time, without event-time terms (see `fstauB`).
     *
     * @param deltaxB_at_trigger adjoint state update
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx time derivative of state (DAE only)
     * @param ie event index
     * @param x_eval state at which the event assignments are evaluated
     * @param xB current adjoint state
     * @param tcl total abundances for conservation laws
     */
    virtual void fdeltaxB_at_trigger(
        realtype* deltaxB_at_trigger, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* dx, int ie, realtype const* x_eval,
        realtype const* xB, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fstauB
     *
     * Adjoint state times the derivative of the state sensitivity update
     * w.r.t. the event-time sensitivity.
     *
     * @param stauB adjoint of the event-time sensitivity
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx time derivative of state (DAE only)
     * @param ie event index
     * @param xdot model right hand side after the event
     * @param xdot_eval model right hand side at `x_eval`
     * @param xdot_pre model right hand side right before the event
     * @param x_eval state at which the event assignments are evaluated
     * @param xB current adjoint state
     * @param tcl total abundances for conservation laws
     */
    virtual void fstauB(
        realtype* stauB, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* dx, int ie, realtype const* xdot,
        realtype const* xdot_eval, realtype const* xdot_pre,
        realtype const* x_eval, realtype const* xB, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdeltaqB
     *
     * Adjoint quadrature update for the explicit parameter dependence of the
     * state update.
     *
     * @param deltaqB sensitivity update
     * @param t current time
     * @param x state after the event
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances
     * @param ip sensitivity index
     * @param ie event index
     * @param x_eval state at which the event assignments are evaluated
     * @param xB adjoint state
     */
    virtual void fdeltaqB(
        realtype* deltaqB, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* h, realtype const* dx, realtype const* tcl,
        realtype const* dtcldp, int ip, int ie, realtype const* x_eval,
        realtype const* xB
    );

    /**
     * @brief Model-specific implementation of fdtaudx
     *
     * @param dtaudx derivative of the event time w.r.t. the state, with the
     * sign convention of `fstau`
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param ie event index
     */
    virtual void fdtaudx(
        realtype* dtaudx, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* dx, realtype const* tcl, int ie
    );

    /**
     * @brief Model-specific implementation of fdtaudp
     *
     * @param dtaudp derivative of the event time w.r.t. the parameter, with
     * the sign convention of `fstau`
     * @param t current time
     * @param x current state
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx time derivative of state (DAE only)
     * @param tcl total abundances for conservation laws
     * @param dtcldp sensitivities of the total abundances for conservation
     * laws w.r.t. all parameters (dimension: np * ncl)
     * @param ip sensitivity index
     * @param ie event index
     */
    virtual void fdtaudp(
        realtype* dtaudp, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* h, realtype const* w, realtype const* dx,
        realtype const* tcl, realtype const* dtcldp, int ip, int ie
    );

    /**
     * @brief Model-specific implementation of fsigmay
     *
     * @param sigmay standard deviation of measurements
     * @param t current time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param y model output at timepoint t
     */
    virtual void fsigmay(
        realtype* sigmay, realtype t, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* y
    );

    /**
     * @brief Model-specific implementation of fdsigmaydp: the nonzero entries
     * of one row (sigma) of the partial derivative of the standard deviations
     * of the measurements w.r.t. the model parameters
     *
     * `dsigmaydp` is stored with compressed rows (see fdsigmaydp_colptrs).
     *
     * @param dsigmaydp nonzero entries of row `iy`
     * @param iy observable index
     * @param t current time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param y model output at timepoint t
     */
    virtual void fdsigmaydp(
        realtype* dsigmaydp, int iy, realtype t, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* y
    );

    /**
     * @brief Model-specific implementation of fdsigmaydp, colptrs part (row
     * pointers of the compressed rows)
     *
     * @param dsigmaydp sparse matrix to which colptrs will be written
     */
    virtual void fdsigmaydp_colptrs(SUNMatrixWrapper& dsigmaydp);

    /**
     * @brief Model-specific implementation of fdsigmaydp, rowvals part
     * (column indices of the compressed rows)
     *
     * @param dsigmaydp sparse matrix to which rowvals will be written
     */
    virtual void fdsigmaydp_rowvals(SUNMatrixWrapper& dsigmaydp);
    /**
     * @brief Model-specific implementation of fsigmay
     *
     * @param dsigmaydy partial derivative of standard deviation of measurements
     * w.r.t. model outputs
     * @param t current time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param y model output at timepoint t
     */
    virtual void fdsigmaydy(
        realtype* dsigmaydy, realtype t, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* y
    );

    /**
     * @brief Model-specific implementation of fdsigmaydy, colptrs part
     *
     * `dsigmaydy` is stored with compressed rows, so these are the row
     * pointers.
     *
     * @param dsigmaydy sparse matrix to which colptrs will be written
     */
    virtual void fdsigmaydy_colptrs(SUNMatrixWrapper& dsigmaydy);

    /**
     * @brief Model-specific implementation of fdsigmaydy, rowvals part
     *
     * `dsigmaydy` is stored with compressed rows, so these are the column
     * indices.
     *
     * @param dsigmaydy sparse matrix to which rowvals will be written
     */
    virtual void fdsigmaydy_rowvals(SUNMatrixWrapper& dsigmaydy);

    /**
     * @brief Model-specific implementation of fsigmaz
     *
     * @param sigmaz standard deviation of event measurements
     * @param t current time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     */
    virtual void fsigmaz(
        realtype* sigmaz, realtype t, realtype const* p, realtype const* k,
        realtype const* ws
    );

    /**
     * @brief Model-specific implementation of fsigmaz
     *
     * @param dsigmazdp partial derivative of standard deviation of event
     * measurements
     * @param t current time
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip sensitivity index
     */
    virtual void fdsigmazdp(
        realtype* dsigmazdp, realtype t, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* dwsdp, int ip
    );

    /**
     * @brief Model-specific implementation of fJy
     *
     * @param nllh negative log-likelihood for measurements y
     * @param iy output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param y model output at timepoint
     * @param sigmay measurement standard deviation at timepoint
     * @param my measurements at timepoint
     */
    virtual void
    fJy(realtype* nllh, int iy, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* y, realtype const* sigmay,
        realtype const* my);

    /**
     * @brief Model-specific implementation of fJz
     *
     * @param nllh negative log-likelihood for event measurements z
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param z model event output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     * @param mz event measurements at timepoint
     */
    virtual void
    fJz(realtype* nllh, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* z, realtype const* sigmaz,
        realtype const* mz);

    /**
     * @brief Model-specific implementation of fJrz
     *
     * @param nllh regularization for event measurements z
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param z model event output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     */
    virtual void fJrz(
        realtype* nllh, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* z, realtype const* sigmaz
    );

    /**
     * @brief Model-specific implementation of fdJydy
     *
     * @param dJydy partial derivative of time-resolved measurement negative
     * log-likelihood Jy
     * @param iy output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param y model output at timepoint
     * @param sigmay measurement standard deviation at timepoint
     * @param my measurement at timepoint
     */
    virtual void fdJydy(
        realtype* dJydy, int iy, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* y, realtype const* sigmay,
        realtype const* my
    );

    /**
     * @brief Model-specific implementation of fdJydy colptrs
     *
     * @param dJydy sparse matrix to which colptrs will be written
     * @param index ytrue index
     */
    virtual void fdJydy_colptrs(SUNMatrixWrapper& dJydy, int index);

    /**
     * @brief Model-specific implementation of fdJydy rowvals
     *
     * @param dJydy sparse matrix to which rowvals will be written
     * @param index `ytrue` index
     */
    virtual void fdJydy_rowvals(SUNMatrixWrapper& dJydy, int index);

    /**
     * @brief Model-specific implementation of fdJydsigmay
     *
     * @param dJydsigmay Sensitivity of time-resolved measurement negative
     * log-likelihood Jy w.r.t. standard deviation sigmay
     * @param iy output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param y model output at timepoint
     * @param sigmay measurement standard deviation at timepoint
     * @param my measurement at timepoint
     */
    virtual void fdJydsigmay(
        realtype* dJydsigmay, int iy, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* y, realtype const* sigmay,
        realtype const* my
    );

    /**
     * @brief Model-specific implementation of fdJydsigmay colptrs
     *
     * `dJydsigmay` is stored with compressed rows, so these are the row
     * pointers.
     *
     * @param dJydsigmay sparse matrix to which colptrs will be written
     * @param index `ytrue` index
     */
    virtual void fdJydsigmay_colptrs(SUNMatrixWrapper& dJydsigmay, int index);

    /**
     * @brief Model-specific implementation of fdJydsigmay rowvals
     *
     * `dJydsigmay` is stored with compressed rows, so these are the column
     * indices.
     *
     * @param dJydsigmay sparse matrix to which rowvals will be written
     * @param index `ytrue` index
     */
    virtual void fdJydsigmay_rowvals(SUNMatrixWrapper& dJydsigmay, int index);

    /**
     * @brief Model-specific implementation of fdJzdz
     *
     * @param dJzdz partial derivative of event measurement negative
     * log-likelihood Jz
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param z model event output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     * @param mz event measurement at timepoint
     */
    virtual void fdJzdz(
        realtype* dJzdz, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* z, realtype const* sigmaz,
        realtype const* mz
    );

    /**
     * @brief Model-specific implementation of fdJzdsigmaz
     *
     * @param dJzdsigmaz Sensitivity of event measurement negative
     * log-likelihood Jz w.r.t. standard deviation sigmaz
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param z model event output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     * @param mz event measurement at timepoint
     */
    virtual void fdJzdsigmaz(
        realtype* dJzdsigmaz, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* z, realtype const* sigmaz,
        realtype const* mz
    );

    /**
     * @brief Model-specific implementation of fdJrzdrz
     *
     * @param dJrzdrz partial derivative of event penalization Jrz
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param rz model root output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     */
    virtual void fdJrzdrz(
        realtype* dJrzdrz, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* rz, realtype const* sigmaz
    );

    /**
     * @brief Model-specific implementation of fdJrzdsigmaz
     *
     * @param dJrzdsigmaz Sensitivity of event penalization Jrz w.r.t. standard
     * deviation sigmaz
     * @param iz event output index
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param rz model root output at timepoint
     * @param sigmaz event measurement standard deviation at timepoint
     */
    virtual void fdJrzdsigmaz(
        realtype* dJrzdsigmaz, int iz, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* rz, realtype const* sigmaz
    );

    /**
     * @brief Model-specific implementation of fw
     *
     * @param w Recurring terms in xdot
     * @param t timepoint
     * @param x vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param tcl total abundances for conservation laws
     * @param spl spline value vector
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     * Time-independent expressions are re-evaluated at the start of each
     * simulation period, unlike static expressions (`ws`), which are only
     * evaluated once.
     */
    virtual void
    fw(realtype* w, realtype t, realtype const* x, realtype const* p,
       realtype const* k, realtype const* ws, realtype const* h,
       realtype const* tcl, realtype const* spl, bool include_static = true);

    /**
     * @brief Model-specific sparse implementation of dwdp
     *
     * @param dwdp Recurring terms in xdot, parameter derivative
     * @param t timepoint
     * @param x vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param tcl total abundances for conservation laws
     * @param stcl sensitivities of total abundances for conservation laws
     * @param spl spline value vector
     * @param sspl sensitivities of spline values vector w.r.t. parameters \f$ p
     * \f$
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    virtual void fdwdp(
        realtype* dwdp, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp,
        realtype const* h, realtype const* w, realtype const* tcl,
        realtype const* stcl, realtype const* spl, realtype const* sspl,
        bool include_static = true
    );

    /**
     * @brief Model-specific implementation for dwdp, column pointers
     *
     * @param dwdp sparse matrix to which colptrs will be written
     */
    virtual void fdwdp_colptrs(SUNMatrixWrapper& dwdp);

    /**
     * @brief Model-specific implementation for dwdp, row values
     *
     * @param dwdp sparse matrix to which rowvals will be written
     */
    virtual void fdwdp_rowvals(SUNMatrixWrapper& dwdp);

    /**
     * @brief Model-specific implementation of dwdx, data part
     *
     * @param dwdx Recurring terms in xdot, state derivative
     * @param t timepoint
     * @param x vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param tcl total abundances for conservation laws
     * @param spl spline value vector
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    virtual void fdwdx(
        realtype* dwdx, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* tcl, realtype const* spl,
        bool include_static = true
    );

    /**
     * @brief Model-specific implementation for dwdx, column pointers
     *
     * @param dwdx sparse matrix to which colptrs will be written
     */
    virtual void fdwdx_colptrs(SUNMatrixWrapper& dwdx);

    /**
     * @brief Model-specific implementation for dwdx, row values
     *
     * @param dwdx sparse matrix to which rowvals will be written
     */
    virtual void fdwdx_rowvals(SUNMatrixWrapper& dwdx);

    /**
     * @brief Model-specific implementation of fdwdw, no w chainrule
     *
     * @param dwdw partial derivative w wrt w
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param tcl Total abundances for conservation laws
     * @param include_static Whether to (re-)evaluate only dynamic expressions
     * (false) or also time-independent expressions (true).
     * Dynamic expressions are those that depend directly or indirectly on time,
     * time-independent expressions are those that don't.
     */
    virtual void fdwdw(
        realtype* dwdw, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* tcl, bool include_static = true
    );

    /**
     * @brief Model-specific implementation of fdwdw, colptrs part
     *
     * @param dwdw sparse matrix to which colptrs will be written
     */
    virtual void fdwdw_colptrs(SUNMatrixWrapper& dwdw);

    /**
     * @brief Model-specific implementation of fdwdw, rowvals part
     *
     * @param dwdw sparse matrix to which rowvals will be written
     */
    virtual void fdwdw_rowvals(SUNMatrixWrapper& dwdw);

    /**
     * @brief Model-specific implementation of fdwdt, no w chainrule
     *
     * @param dwdt explicit partial derivative of w wrt time
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param tcl Total abundances for conservation laws
     * @param spl spline values
     * @param dspl spline time derivatives
     */
    virtual void fdwdt(
        realtype* dwdt, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* w, realtype const* tcl, realtype const* spl,
        realtype const* dspl
    );

    /**
     * @brief Model-specific implementation of fdxdotdt_explicit
     *
     * Only the components for the algebraic equations of DAEs are set.
     *
     * @param dxdotdt_explicit explicit partial derivative of the
     * right-hand side wrt time
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx Vector with the derivative states
     * @param w vector with helper variables
     */
    virtual void fdxdotdt_explicit(
        realtype* dxdotdt_explicit, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* dx, realtype const* w
    );

    /**
     * @brief Compute dx_rdata / dx_solver
     *
     * @param dx_rdatadx_solver dx_rdata / dx_solver
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param x State variables with conservation laws applied
     * @param tcl Total abundances for conservation laws
     */
    virtual void fdx_rdatadx_solver(
        realtype* dx_rdatadx_solver, realtype const* x, realtype const* tcl,
        realtype const* p, realtype const* k, realtype const* ws
    );

    /**
     * @brief Model-specific implementation of fdx_rdatadx_solver, colptrs part
     *
     * @param dxrdatadxsolver sparse matrix to which colptrs will be written
     */
    virtual void fdx_rdatadx_solver_colptrs(SUNMatrixWrapper& dxrdatadxsolver);

    /**
     * @brief Model-specific implementation of fdx_rdatadx_solver, rowvals part
     *
     * @param dxrdatadxsolver sparse matrix to which rowvals will be written
     */
    virtual void fdx_rdatadx_solver_rowvals(SUNMatrixWrapper& dxrdatadxsolver);

    /**
     * @brief Compute dx_rdata / dp
     *
     * @param dx_rdatadp dx_rdata / dp
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param x State variables with conservation laws applied
     * @param tcl Total abundances for conservation laws
     * @param ip Sensitivity index
     */
    virtual void fdx_rdatadp(
        realtype* dx_rdatadp, realtype const* x, realtype const* tcl,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, int ip
    );

    /**
     * @brief Compute dx_rdata / dtcl
     *
     * @param dx_rdatadtcl dx_rdata / dtcl
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param x State variables with conservation laws applied
     * @param tcl Total abundances for conservation laws
     */
    virtual void fdx_rdatadtcl(
        realtype* dx_rdatadtcl, realtype const* x, realtype const* tcl,
        realtype const* p, realtype const* k, realtype const* ws
    );

    /**
     * @brief Model-specific implementation of fdx_rdatadtcl, colptrs part
     *
     * @param dx_rdatadtcl sparse matrix to which colptrs will be written
     */
    virtual void fdx_rdatadtcl_colptrs(SUNMatrixWrapper& dx_rdatadtcl);

    /**
     * @brief Model-specific implementation of fdx_rdatadtcl, rowvals part
     *
     * @param dx_rdatadtcl sparse matrix to which rowvals will be written
     */
    virtual void fdx_rdatadtcl_rowvals(SUNMatrixWrapper& dx_rdatadtcl);

    /**
     * @brief Compute dtotal_cl / dp
     *
     * @param dtotal_cldp dtotal_cl / dp
     * @param x_rdata State variables with conservation laws applied
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip Sensitivity index
     */
    virtual void fdtotal_cldp(
        realtype* dtotal_cldp, realtype const* x_rdata, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* dwsdp, int ip
    );

    /**
     * @brief Compute dtotal_cl / dx_rdata
     *
     * @param dtotal_cldx_rdata dtotal_cl / dx_rdata
     * @param x_rdata State variables with conservation laws applied
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param tcl Total abundances for conservation laws
     */
    virtual void fdtotal_cldx_rdata(
        realtype* dtotal_cldx_rdata, realtype const* x_rdata, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* tcl
    );

    /**
     * @brief Model-specific implementation of fdtotal_cldx_rdata, colptrs part
     *
     * @param dtotal_cldx_rdata sparse matrix to which colptrs will be written
     */
    virtual void
    fdtotal_cldx_rdata_colptrs(SUNMatrixWrapper& dtotal_cldx_rdata);

    /**
     * @brief Model-specific implementation of fdtotal_cldx_rdata, rowvals part
     *
     * @param dtotal_cldx_rdata sparse matrix to which rowvals will be written
     */
    virtual void
    fdtotal_cldx_rdata_rowvals(SUNMatrixWrapper& dtotal_cldx_rdata);

    /**
     * @brief Model-specific implementation of spline creation
     *
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @return Vector of splines used in the model
     */
    virtual std::vector<HermiteSpline>
    fcreate_splines(realtype const* p, realtype const* k, realtype const* ws);

    /**
     * @brief Model-specific implementation the parametric derivatives
     * of spline node values
     *
     * @param dspline_valuesdp vector to which derivatives will be written
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip Sensitivity index
     */
    virtual void fdspline_valuesdp(
        realtype* dspline_valuesdp, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* dwsdp, int ip
    );

    /**
     * @brief Model-specific implementation the parametric derivatives
     * of slopevalues at spline nodes
     *
     * @param dspline_slopesdp vector to which derivatives will be written
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param dwsdp total derivatives of the static expressions w.r.t. `p`
     * @param ip Sensitivity index
     */
    virtual void fdspline_slopesdp(
        realtype* dspline_slopesdp, realtype const* p, realtype const* k,
        realtype const* ws, realtype const* dwsdp, int ip
    );

    /**
     * @brief Compute explicit roots of the model.
     *
     * The explicit roots may only depend on parameters, constants, static
     * helper variables, and state variables with zero time derivative.
     *
     * @param x state vector
     * @param p parameter vector
     * @param k constant vector
     * @param ws static expressions
     * @param w vector with helper variables
     * @return A vector of length ne - ne_solver, each containing a vector of
     * explicit roots for the corresponding event.
     */
    virtual std::vector<std::vector<realtype>> fexplicit_roots(
        [[maybe_unused]] realtype const* x, [[maybe_unused]] realtype const* p,
        [[maybe_unused]] realtype const* k, [[maybe_unused]] realtype const* ws,
        [[maybe_unused]] realtype const* w
    ) = 0;
};

} // namespace amici

#endif // AMICI_ABSTRACT_MODEL_H
