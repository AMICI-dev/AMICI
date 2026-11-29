#ifndef AMICI_MODEL_ODE_H
#define AMICI_MODEL_ODE_H

#include "amici/event.h"
#include "amici/model.h"
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>

#include <vector>

namespace amici {

class CVodeSolver;

/**
 * @brief The Model class represents an AMICI ODE model.
 *
 * The model does not contain any data, but represents the state
 * of the model at a specific time t. The states must not always be
 * in sync, but may be updated asynchronously.
 */
class Model_ODE : public Model {
  public:
    /** default constructor */
    Model_ODE() = default;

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
    Model_ODE(
        ModelDimensions const& model_dimensions,
        SimulationParameters simulation_parameters,
        SecondOrderMode const o2mode, std::vector<realtype> const& idlist,
        std::vector<int> const& z2event, std::vector<Event> events = {}
    )
        : Model(
              model_dimensions, simulation_parameters, o2mode, idlist, z2event,
              events
          ) {}

    void
    fJ(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
       AmiVector const& xdot, SUNMatrix J) override;

    /**
     * @brief Implementation of fJ at the N_Vector level
     *
     * This function provides an
     * interface to the model specific routines for the solver
     * implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xdot Vector with the right hand side
     * @param J Matrix to which the Jacobian will be written
     **/
    void fJ(realtype t, const_N_Vector x, const_N_Vector xdot, SUNMatrix J);

    void
    fJB(realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB) override;

    /**
     * @brief Implementation of fJB at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xB Vector with the adjoint states
     * @param xBdot Vector with the adjoint right hand side
     * @param JB Matrix to which the Jacobian will be written
     **/
    void
    fJB(realtype t, const_N_Vector x, const_N_Vector xB, const_N_Vector xBdot,
        SUNMatrix JB);

    void fJSparse(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, SUNMatrix J
    ) override;

    /**
     * @brief Implementation of fJSparse at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param J Matrix to which the Jacobian will be written
     */
    void fJSparse(realtype t, const_N_Vector x, SUNMatrix J);

    void fJSparseB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot,
        SUNMatrix JB
    ) override;

    /**
     * @brief Implementation of fJSparseB at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xB Vector with the adjoint states
     * @param xBdot Vector with the adjoint right hand side
     * @param JB Matrix to which the Jacobian will be written
     */
    void fJSparseB(
        realtype t, const_N_Vector x, const_N_Vector xB, const_N_Vector xBdot,
        SUNMatrix JB
    );

    /**
     * @brief Implementation of fJDiag at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param JDiag Vector to which the Jacobian diagonal will be written
     * @param x Vector with the states
     **/
    void fJDiag(realtype t, N_Vector JDiag, const_N_Vector x);

    void fJDiag(
        realtype t, AmiVector& JDiag, realtype cj, AmiVector const& x,
        AmiVector const& dx
    ) override;

    void
    fJv(realtype t, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xdot, AmiVector const& v, AmiVector& Jv,
        realtype cj) override;

    /**
     * @brief Implementation of fJv at the N_Vector level.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param v Vector with which the Jacobian is multiplied
     * @param Jv Vector to which the Jacobian vector product will be
     * written
     **/
    void fJv(const_N_Vector v, N_Vector Jv, realtype t, const_N_Vector x);

    /**
     * @brief Implementation of fJvB at the N_Vector level
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xB Vector with the adjoint states
     * @param vB Vector with which the Jacobian is multiplied
     * @param JvB Vector to which the Jacobian vector product will be written
     **/
    void fJvB(
        const_N_Vector vB, N_Vector JvB, realtype t, const_N_Vector x,
        const_N_Vector xB
    );

    void froot(
        realtype t, AmiVector const& x, AmiVector const& dx,
        gsl::span<realtype> root
    ) override;

    /**
     * @brief Implementation of froot at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param root array with root function values
     */
    void froot(realtype t, const_N_Vector x, gsl::span<realtype> root);

    void fxdot(
        realtype t, AmiVector const& x, AmiVector const& dx, AmiVector& xdot
    ) override;

    /**
     * @brief Implementation of fxdot at the N_Vector level.
     *
     * This function provides an interface to the model specific routines for
     * the solver implementation as well as the AmiVector level implementation.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xdot Vector with the right hand side
     */
    void fxdot(realtype t, const_N_Vector x, N_Vector xdot);

    /**
     * @brief Implementation of fxBdot at the N_Vector level
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xB Vector with the adjoint states
     * @param xBdot Vector with the adjoint right hand side
     */
    void fxBdot(realtype t, N_Vector x, N_Vector xB, N_Vector xBdot);

    /**
     * @brief Implementation of fqBdot at the N_Vector level.
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param xB Vector with the adjoint states
     * @param qBdot Vector with the adjoint quadrature right hand side
     */
    void
    fqBdot(realtype t, const_N_Vector x, const_N_Vector xB, N_Vector qBdot);

    void fxBdot_ss(
        realtype t, AmiVector const& xB, AmiVector const& /*dxB*/,
        AmiVector& xBdot
    ) override;

    /**
     * @brief Implementation of fxBdot for steady state at the N_Vector level
     *
     * @param t timepoint
     * @param xB Vector with the states
     * @param xBdot Vector with the adjoint right hand side
     */
    void fxBdot_ss(realtype t, const_N_Vector xB, N_Vector xBdot) const;

    /**
     * @brief Implementation of fqBdot for steady state case at the N_Vector
     * level
     *
     * @param t timepoint
     * @param xB Vector with the adjoint states
     * @param qBdot Vector with the adjoint quadrature right hand side
     */
    void fqBdot_ss(realtype t, N_Vector xB, N_Vector qBdot) const;

    void fJSparseB_ss(SUNMatrix JB) override;

    void write_steady_state_JB(
        realtype t, realtype cj, AmiVector const& x, AmiVector const& dx,
        AmiVector const& xB, AmiVector const& dxB, AmiVector const& xBdot
    ) override;

    void fsxdot(
        realtype t, AmiVector const& x, AmiVector const& dx, int ip,
        AmiVector const& sx, AmiVector const& sdx, AmiVector& sxdot
    ) override;

    /**
     * @brief Implementation of fsxdot at the N_Vector level
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param ip index of the parameter in `plist`
     * @param sx Vector with the state sensitivities
     * @param sxdot Vector with the sensitivity right hand side
     * @param update_derivatives Whether to evaluate the derivatives of the
     * right hand side at the given state. They are shared by all parameters,
     * so this is only required for the first parameter that is processed
     * for a given state.
     */
    void fsxdot(
        realtype t, const_N_Vector x, int ip, const_N_Vector sx, N_Vector sxdot,
        bool update_derivatives
    );

    std::unique_ptr<Solver> create_solver() override;

  protected:
    /**
     * @brief Model specific implementation for fJSparse, data only
     *
     * @param JSparse Matrix to which the Jacobian will be written
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param dwdx total derivative of `w` w.r.t. `x` (see Model::fdwdx())
     **/
    virtual void fJSparse(
        realtype* JSparse, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* w,
        realtype const* dwdx
    );

    /**
     * @brief Model specific implementation for fJSparse, column pointers
     *
     * @param JSparse sparse matrix to which colptrs will be written
     **/
    virtual void fJSparse_colptrs(SUNMatrixWrapper& JSparse);

    /**
     * @brief Model specific implementation for fJSparse, row values
     *
     * @param JSparse sparse matrix to which rowvals will be written
     **/
    virtual void fJSparse_rowvals(SUNMatrixWrapper& JSparse);

    /**
     * @brief Model specific implementation for froot
     *
     * @param root values of the trigger function
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     * @param tcl total abundances for conservation laws
     **/
    virtual void froot(
        realtype* root, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* w,
        realtype const* tcl
    );

    /**
     * @brief Model specific implementation for fxdot
     *
     * @param xdot residual function
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     **/
    virtual void fxdot(
        realtype* xdot, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* w
    ) = 0;

    /**
     * @brief Model specific implementation of fdxdotdp_explicit, without the
     * chain rule through `w`
     *
     * @param dxdotdp_explicit partial derivative of `xdot` w.r.t. `p`
     * (`dxdotdw * dwdp` is added in fdxdotdp() and applied in fqBdot())
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     */
    virtual void fdxdotdp_explicit(
        realtype* dxdotdp_explicit, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* h,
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
     * @brief Model specific implementation of fdxdotdx_explicit, without the
     * chain rule through `w`
     *
     * @param dxdotdx_explicit partial derivative of `xdot` w.r.t. `x`
     * (`dxdotdw * dwdx` is added in fJSparse() and applied in fJBv())
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     */
    virtual void fdxdotdx_explicit(
        realtype* dxdotdx_explicit, realtype t, realtype const* x,
        realtype const* p, realtype const* k, realtype const* h,
        realtype const* w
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
     * @param dxdotdw partial derivative of `xdot` w.r.t. `w`
     * @param t timepoint
     * @param x Vector with the states
     * @param p parameter vector
     * @param k constants vector
     * @param h Heaviside vector
     * @param w vector with helper variables
     */
    virtual void fdxdotdw(
        realtype* dxdotdw, realtype t, realtype const* x, realtype const* p,
        realtype const* k, realtype const* h, realtype const* w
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
     * @brief Partial derivative of `xdot` w.r.t. the model expressions `w`
     *
     * @param t timepoint
     * @param x Vector with the states
     */
    void fdxdotdw(realtype t, const_N_Vector x);

    /**
     * @brief Partial derivative of `xdot` w.r.t. the model parameters `p`,
     * without the chain rule through `w` (stored in `dxdotdp_explicit`)
     *
     * Requires `w` for the current state.
     *
     * @param t timepoint
     * @param x_pos Vector with the (positified) states
     */
    void fdxdotdp_explicit(realtype t, const_N_Vector x_pos);

    /**
     * @brief Partial derivative of `xdot` w.r.t. the state variables,
     * without the chain rule through `w` (stored in `dxdotdx_explicit`)
     *
     * Requires `w` for the current state.
     *
     * @param t timepoint
     * @param x_pos Vector with the (positified) states
     */
    void fdxdotdx_explicit(realtype t, const_N_Vector x_pos);

    /**
     * @brief Product of the Jacobian of the adjoint right-hand side and a
     * vector, `JBv = -J^T * v`, without forming `J`.
     *
     * `J = dxdotdx_explicit + dxdotdw * dwdx` is applied as vector-matrix
     * products (see Model::add_vector_dwdx_product). For augmented models
     * (`nxtrue_solver < nx_solver`), `JB` is formed (see fJSparseB).
     *
     * @param t timepoint
     * @param x Vector with the states
     * @param v Vector to multiply
     * @param JBv Output vector
     */
    void fJBv(realtype t, const_N_Vector x, const_N_Vector v, N_Vector JBv);

    /**
     * @brief Total derivative of `xdot` w.r.t. the model parameters `p`
     *
     * Computes `dxdotdp_explicit + dxdotdw * dwdp`.
     *
     * @param t timepoint
     * @param x Vector with the states
     */
    void fdxdotdp(realtype t, const_N_Vector x);

    void fdxdotdp(realtype t, AmiVector const& x, AmiVector const& dx) override;
};
} // namespace amici

#endif // MODEL_H
