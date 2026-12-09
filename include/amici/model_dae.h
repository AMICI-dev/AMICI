#ifndef AMICI_MODEL_DAE_H
#define AMICI_MODEL_DAE_H

#include "amici/event.h"
#include "amici/model.h"

#include <numeric>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>
#include <vector>

namespace amici {

class ExpData;
class IDASolver;
class SUNLinSolDense;

/**
 * @brief The Model class represents an AMICI DAE model.
 *
 * The model does not contain any data, but represents the state
 * of the model at a specific time t. The states must not always be
 * in sync, but may be updated asynchronously.
 */
class Model_DAE : public Model {
  public:
    /** default constructor */
    Model_DAE() = default;

    /**
     * @brief Constructor with model dimensions
     *
     * @param model_dimensions Model dimensions
     * @param simulation_parameters Simulation parameters
     * @param o2mode second order sensitivity mode
     * @param idlist indexes indicating algebraic components (DAE only)
     * @param z2event mapping of event outputs to events
     * @param events Vector of events
     */
    Model_DAE(
        ModelDimensions const& model_dimensions,
        SimulationParameters simulation_parameters,
        SecondOrderMode const o2mode, std::vector<realtype> const& idlist,
        std::vector<int> const& z2event, std::vector<Event> events = {}
    )
        : Model(
              model_dimensions, simulation_parameters, o2mode, idlist, z2event,
              events
          ) {
        SUNContext sunctx = derived_state_.sunctx_;
        auto const M_nnz = static_cast<sunindextype>(
            std::reduce(idlist.begin(), idlist.end())
        );
        derived_state_.MSparse_
            = SUNMatrixWrapper(nx_solver, nx_solver, M_nnz, CSC_MAT, sunctx);
        derived_state_.dfdx_
            = SUNMatrixWrapper(nx_solver, nx_solver, 0, CSC_MAT, sunctx);
    }

    void
    fJ(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
       AmiVector const& xdot, SUNMatrix J) override;

    /**
     * @brief Jacobian of xdot with respect to states x
     *
     * @param t timepoint
     * @param cj scaling factor, inverse of the step size
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xdot Vector with the right hand side
     * @param J Matrix to which the Jacobian will be written
     **/
    void
    fJ(realtype t, realtype cj, const_N_Vector x, const_N_Vector dx,
       const_N_Vector xdot, SUNMatrix J);

    void
    fJB(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB) override;

    /**
     * @brief Jacobian of xBdot with respect to adjoint state xB
     *
     * @param t timepoint
     * @param cj scaling factor, inverse of the step size
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param JB Matrix to which the Jacobian will be written
     **/
    void
    fJB(realtype t, realtype cj, const_N_Vector x, const_N_Vector dx,
        const_N_Vector xB, const_N_Vector dxB, SUNMatrix JB);

    void fJSparse(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, SUNMatrix J
    ) override;

    /**
     * @brief J in sparse form (for sparse solvers from the SuiteSparse Package)
     *
     * @param t timepoint
     * @param cj scalar in Jacobian (inverse stepsize)
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param J Matrix to which the Jacobian will be written
     */
    void fJSparse(
        realtype t, realtype cj, const_N_Vector x, const_N_Vector dx,
        SUNMatrix J
    );

    void fJSparseB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB
    ) override;

    /**
     * @brief JB in sparse form (for sparse solvers from the SuiteSparse
     * Package)
     *
     * @param t timepoint
     * @param cj scalar in Jacobian
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param JB Matrix to which the Jacobian will be written
     */
    void fJSparseB(
        realtype t, realtype cj, const_N_Vector x, const_N_Vector dx,
        const_N_Vector xB, const_N_Vector dxB, SUNMatrix JB
    );

    /**
     * @brief Diagonal of the Jacobian (for preconditioning)
     *
     * @param t timepoint
     * @param JDiag Vector to which the Jacobian diagonal will be written
     * @param cj scaling factor, inverse of the step size
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     **/

    void fJDiag(
        realtype t, AmiVector& JDiag, realtype cj, AmiVector const& x,
        AmiVector const& dx
    ) override;

    void
    fJv(realtype t, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, AmiVector const& v, AmiVector& Jv,
        realtype cj) override;

    /**
     * @brief Matrix vector product of J with a vector v (for iterative solvers)
     *
     * @param t timepoint
     * @param cj scaling factor, inverse of the step size
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param v Vector with which the Jacobian is multiplied
     * @param Jv Vector to which the Jacobian vector product will be
     * written
     **/
    void
    fJv(realtype t, const_N_Vector x, const_N_Vector dx, const_N_Vector v,
        N_Vector Jv, realtype cj);

    /**
     * @brief Matrix vector product of JB with a vector v (for iterative
     *solvers)
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param vB Vector with which the Jacobian is multiplied
     * @param JvB Vector to which the Jacobian vector product will be written
     * @param cj scalar in Jacobian (inverse stepsize)
     **/

    void fJvB(
        realtype t, const_N_Vector x, const_N_Vector dx, const_N_Vector xB,
        const_N_Vector dxB, const_N_Vector vB, N_Vector JvB, realtype cj
    );

    void froot(
        realtype t, AmiVector const& x, AmiVector const& dx,
        gsl::span<realtype> root
    ) override;

    /**
     * @brief Event trigger function for events
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param root array with root function values
     */
    void froot(
        realtype t, const_N_Vector x, const_N_Vector dx,
        gsl::span<realtype> root
    );

    void fxdot(
        realtype t, AmiVector const& x, AmiVector const& dx, AmiVector& xdot
    ) override;

    void fdxdt(
        realtype t, AmiVector const& x, AmiVector const& dx, AmiVector& dxdt
    ) override;

    /**
     * @brief Residual function of the DAE
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xdot Vector with the right hand side
     */
    void fxdot(realtype t, const_N_Vector x, const_N_Vector dx, N_Vector xdot);

    /**
     * @brief Right hand side of differential equation for adjoint state xB
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param xBdot Vector with the adjoint right hand side
     */
    void fxBdot(
        realtype t, const_N_Vector x, const_N_Vector dx, const_N_Vector xB,
        const_N_Vector dxB, N_Vector xBdot
    );

    /**
     * @brief Right hand side of integral equation for quadrature states qB
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param qBdot Vector with the adjoint quadrature right hand side
     */
    void fqBdot(
        realtype t, const_N_Vector x, const_N_Vector dx, const_N_Vector xB,
        const_N_Vector dxB, N_Vector qBdot
    );

    void fxBdot_ss(
        realtype t, AmiVector const& xB, AmiVector const& dxB, AmiVector& xBdot
    ) override;

    /**
     * @brief Implementation of fxBdot for steady state case at the N_Vector
     * level
     *
     * @param t timepoint
     * @param xB Vector with the adjoint state
     * @param dxB Vector with the adjoint derivative states
     * @param xBdot Vector with the adjoint right hand side
     */
    void fxBdot_ss(
        realtype t, const_N_Vector xB, const_N_Vector dxB, N_Vector xBdot
    ) const;

    /**
     * @brief Implementation of fqBdot for steady state at the N_Vector level
     *
     * @param t timepoint
     * @param xB Vector with the adjoint states
     * @param dxB Vector with the adjoint derivative states
     * @param qBdot Vector with the adjoint quadrature right hand side
     */
    void fqBdot_ss(
        realtype t, const_N_Vector xB, const_N_Vector dxB, N_Vector qBdot
    ) const;

    /**
     * @brief Sparse Jacobian function backward, steady state case
     * @param JB sparse matrix to which values of the Jacobian will be written
     */
    void fJSparseB_ss(SUNMatrix JB) override;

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
    void write_steady_state_JB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot
    ) override;

    /**
     * @brief Sensitivity of dx/dt wrt model parameters p
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     */
    void fdxdotdp(realtype t, const_N_Vector x, const_N_Vector dx);

    void project_algebraic_objective_derivatives(
        realtype t, AmiVector const& x, gsl::span<realtype> dJydx,
        gsl::span<realtype> dJydp
    ) override;

    void make_algebraic_derivatives_consistent(
        realtype t, AmiVector const& x, AmiVector& dx, AmiVectorArray* sx
    ) override;

    void fdxdotdp(
        realtype const t, AmiVector const& x, AmiVector const& dx
    ) override {
        fdxdotdp(t, x.get_nvector(), dx.get_nvector());
    }

    void fsxdot(
        realtype t, AmiVector const& x, AmiVector const& dx, int ip,
        AmiVector const& sx, AmiVector const& sdx, AmiVector& sxdot
    ) override;
    /**
     * @brief Right hand side of differential equation for state sensitivities
     * sx
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     * @param ip parameter index
     * @param sx Vector with the state sensitivities
     * @param sdx Vector with the derivative state sensitivities
     * @param sxdot Vector with the sensitivity right hand side
     * @param update_derivatives Whether to evaluate the derivatives of the
     * right hand side at the given state. They are shared by all parameters,
     * so this is only required for the first parameter that is processed
     * for a given state.
     */
    void fsxdot(
        realtype t, const_N_Vector x, const_N_Vector dx, int ip,
        const_N_Vector sx, const_N_Vector sdx, N_Vector sxdot,
        bool update_derivatives
    );

    /**
     * @brief Mass matrix for DAE systems
     *
     * @param t timepoint
     * @param x Vector with the states
     */
    void fM(realtype t, const_N_Vector x);

    std::unique_ptr<Solver> create_solver() override;

  protected:
    /**
     * @brief Compute consistent initial derivatives of the differential
     * states and of their sensitivities.
     *
     * These are the right-hand sides of the differential equations at the
     * given states. The derivatives of the algebraic states are set to zero.
     * If the algebraic states are consistent, this saves `IDACalcIC` from
     * correcting the derivatives, which can fail for forward sensitivities
     * at tight sensitivity tolerances.
     *
     * @param t Timepoint
     * @param x Solver states
     * @param dx Output buffer for the state derivatives
     * @param sx Solver state sensitivities
     * @param sdx Output buffer for the state sensitivity derivatives
     * @param computeSensitivities Whether to compute `sdx`
     */
    void initialize_state_derivatives(
        realtype t, AmiVector& x, AmiVector& dx, AmiVectorArray const& sx,
        AmiVectorArray& sdx, bool computeSensitivities
    ) override;

    /**
     * @brief Model specific implementation for fJSparse
     *
     * @param JSparse Matrix to which the Jacobian will be written
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param cj scaling factor, inverse of the step size
     * @param dx Vector with the derivative states
     * @param w vector with helper variables
     * @param dwdx derivative of w wrt x
     **/
    virtual void fJSparse(
        SUNMatrixContent_Sparse JSparse, realtype t, realtype const* x,
        double const* p, double const* k, double const* ws, realtype const* h,
        realtype cj, realtype const* dx, realtype const* w, realtype const* dwdx
    );

    /**
     * @brief Model specific implementation for froot
     *
     * @param root values of the trigger function
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx Vector with the derivative states
     **/
    virtual void froot(
        realtype* root, realtype t, realtype const* x, double const* p,
        double const* k, double const* ws, realtype const* h, realtype const* w,
        realtype const* dx
    );

    /**
     * @brief Model specific implementation for fxdot
     *
     * @param xdot residual function
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dx Vector with the derivative states
     **/
    virtual void fxdot(
        realtype* xdot, realtype t, realtype const* x, double const* p,
        double const* k, double const* ws, realtype const* h,
        realtype const* dx, realtype const* w
    ) = 0;

    /**
     * @brief Model specific implementation of fdxdotdp_explicit, no w chainrule
     *
     * @param dxdotdp_explicit partial derivative xdot wrt p
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param dwsdp sensitivities of the static expressions w.r.t. all
     * parameters (dimension: np * nws)
     * @param h Heaviside vector
     * @param dx Vector with the derivative states
     * @param w vector with helper variables
     */
    virtual void fdxdotdp_explicit(
        realtype* dxdotdp_explicit, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* dwsdp, realtype const* h, realtype const* dx,
        realtype const* w
    );

    /**
     * @brief Model specific implementation of fdxdotdp_explicit, colptrs part
     *
     * @param dxdotdp sparse matrix to which colptrs will be written
     */
    virtual void fdxdotdp_explicit_colptrs(SUNMatrixWrapper& dxdotdp);

    /**
     * @brief Model specific implementation of fdxdotdp_explicit, rowvals part
     *
     * @param dxdotdp sparse matrix to which rowvals will be written
     */
    virtual void fdxdotdp_explicit_rowvals(SUNMatrixWrapper& dxdotdp);

    /**
     * @brief Model specific implementation of fdxdotdx_explicit, no w chainrule
     *
     * @param dxdotdx_explicit partial derivative xdot wrt x
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx Vector with the derivative states
     * @param w vector with helper variables
     */
    virtual void fdxdotdx_explicit(
        realtype* dxdotdx_explicit, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* ws,
        realtype const* h, realtype const* dx, realtype const* w
    );

    /**
     * @brief Model specific implementation of fdxdotdx_explicit, colptrs part
     *
     * @param dxdotdx sparse matrix to which colptrs will be written
     */
    virtual void fdxdotdx_explicit_colptrs(SUNMatrixWrapper& dxdotdx);

    /**
     * @brief Model specific implementation of fdxdotdx_explicit, rowvals part
     *
     * @param dxdotdx sparse matrix to which rowvals will be written
     */
    virtual void fdxdotdx_explicit_rowvals(SUNMatrixWrapper& dxdotdx);

    /**
     * @brief Model specific implementation of fdxdotdw, data part
     *
     * @param dxdotdw partial derivative xdot wrt w
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     * @param h Heaviside vector
     * @param dx Vector with the derivative states
     * @param w vector with helper variables
     */
    virtual void fdxdotdw(
        realtype* dxdotdw, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* ws, realtype const* h,
        realtype const* dx, realtype const* w
    );

    /**
     * @brief Model specific implementation of fdxdotdw, colptrs part
     *
     * @param dxdotdw sparse matrix to which colptrs will be written
     */
    virtual void fdxdotdw_colptrs(SUNMatrixWrapper& dxdotdw);

    /**
     * @brief Model specific implementation of fdxdotdw, rowvals part
     *
     * @param dxdotdw sparse matrix to which rowvals will be written
     */
    virtual void fdxdotdw_rowvals(SUNMatrixWrapper& dxdotdw);

    /**
     * @brief Sensitivity of dx/dt wrt model parameters w
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dx Vector with the derivative states
     */
    void fdxdotdw(realtype t, const_N_Vector x, const_N_Vector dx);

    /**
     * @brief Partial derivative of dx/dt wrt model parameters p, without the
     * chain rule through w (stored in `dxdotdp_explicit`)
     *
     * Requires `w` for the current state.
     *
     * @param t timepoint
     * @param x_pos Vector with the (positified) states
     * @param dx Vector with the derivative states
     */
    void fdxdotdp_explicit(realtype t, const_N_Vector x_pos, const_N_Vector dx);

    /**
     * @brief Model specific implementation of fM
     *
     * @param M mass matrix
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param ws static expressions
     */
    virtual void
    fM(realtype* M, realtype t, realtype const* x, realtype const* p,
       realtype const* k, realtype const* ws);

  private:
    /**
     * @brief Set up a solver for the Jacobian of the algebraic equations
     * w.r.t. the algebraic states.
     *
     * Evaluates the full Jacobian into `derived_state_.J_`.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param alg_pos Position of each state among the algebraic states, or
     * -1 for differential states
     * @param transpose Whether to factorize the transposed Jacobian
     * @param purpose What the solver is used for, for error messages
     * @param linsol Dense solver of the size of the algebraic states
     */
    void setup_algebraic_jacobian_solver(
        realtype t, AmiVector const& x, std::vector<int> const& alg_pos,
        bool transpose, char const* purpose, SUNLinSolDense& linsol
    );

    /**
     * @brief Explicit time derivative of the algebraic equations.
     *
     * Partial derivative with respect to time at fixed states and Heaviside
     * variables, including the time dependence via `w`.
     * The components for the differential equations are zero.
     * Time derivatives of splines are approximated by one-sided finite
     * differences towards larger `t`.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param dxdotdt output vector
     */
    void fdxdotdt(realtype t, AmiVector const& x, AmiVector& dxdotdt);

    /**
     * @brief Time derivatives of the splines.
     *
     * Approximated by one-sided finite differences towards larger `t`,
     * or towards smaller `t` at the last node of a spline without
     * extrapolation.
     *
     * @param t timepoint
     * @return time derivatives of the splines at `t`
     */
    [[nodiscard]] std::vector<realtype>
    spline_time_derivatives(realtype t) const;
};
} // namespace amici

#endif // MODEL_H
