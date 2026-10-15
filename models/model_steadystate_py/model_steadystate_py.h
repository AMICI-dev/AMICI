#ifndef _amici_TPL_MODELNAME_h
#define _amici_TPL_MODELNAME_h
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <gsl/gsl-lite.hpp>

#include "amici/model_ode.h"
#include "amici/splinefunctions.h"
#include "amici/sundials_matrix_wrapper.h"
#include "amici/event.h"

namespace amici {

class Solver;

namespace model_model_steadystate_py {

extern const std::array<std::string_view const, 5> free_parameter_names;
extern const std::array<std::string_view const, 4> fixed_parameter_names;
extern const std::array<std::string_view const, 3> state_names;
extern const std::array<std::string_view const, 3> state_names_solver;
extern const std::array<std::string_view const, 3> observable_names;
extern const std::array<NoiseDistribution const, 3> noise_distributions;
extern const std::array<NoiseDistribution const, 0> event_noise_distributions;
extern const std::array<std::string_view const, 0 + 0> expression_names;
extern const std::array<std::string_view const, 5> free_parameter_ids;
extern const std::array<std::string_view const, 4> fixed_parameter_ids;
extern const std::array<std::string_view const, 3> state_ids;
extern const std::array<std::string_view const, 3> state_ids_solver;
extern const std::array<std::string_view const, 3> observable_ids;
extern const std::array<std::string_view const, 0 + 0> expression_ids;
extern std::array<int, 3> state_idxs_solver;
extern const std::array<int, 0> output_parameter_idxs;

extern void Jy_model_steadystate_py(realtype *Jy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern void dJydsigmay_model_steadystate_py(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern const std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_steadystate_py;
extern const std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_steadystate_py;
extern void dJydy_model_steadystate_py(realtype *dJydy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern const std::array<std::array<sunindextype, 2>, 3> dJydy_colptrs_model_steadystate_py;
extern const std::array<std::array<sunindextype, 1>, 3> dJydy_rowvals_model_steadystate_py;





















extern void dxdotdp_explicit_model_steadystate_py(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 6> dxdotdp_explicit_colptrs_model_steadystate_py;
extern const std::array<sunindextype, 11> dxdotdp_explicit_rowvals_model_steadystate_py;


extern void dxdotdx_explicit_model_steadystate_py(realtype *dxdotdx_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 4> dxdotdx_explicit_colptrs_model_steadystate_py;
extern const std::array<sunindextype, 9> dxdotdx_explicit_rowvals_model_steadystate_py;
extern void dydx_model_steadystate_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 4> dydx_colptrs_model_steadystate_py;
extern const std::array<sunindextype, 3> dydx_rowvals_model_steadystate_py;








extern void sigmay_model_steadystate_py(realtype *sigmay, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y);











extern void x0_model_steadystate_py(realtype *x0, const realtype t, const realtype *p, const realtype *k, const realtype *ws);
extern void x0_fixedParameters_model_steadystate_py(realtype *x0_fixedParameters, const realtype t, const realtype *p, const realtype *k, const realtype *ws, gsl::span<const int> reinitialization_state_idxs);

extern void sx0_fixedParameters_model_steadystate_py(realtype *sx0_fixedParameters, const realtype t, const realtype *x0, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip, gsl::span<const int> reinitialization_state_idxs);
extern void xdot_model_steadystate_py(realtype *xdot, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern void y_model_steadystate_py(realtype *y, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);












extern void x_solver_model_steadystate_py(realtype *x_solver, const realtype *x_rdata);












extern std::vector<HermiteSpline> create_splines_model_steadystate_py(const realtype *p, const realtype *k, const realtype *ws);



/**
 * @brief AMICI-generated model subclass.
 */
class Model_model_steadystate_py : public amici::Model_ODE {
  public:
    /**
     * @brief Default constructor.
     */
    Model_model_steadystate_py()
        : amici::Model_ODE(
              amici::ModelDimensions{
                  .nx_rdata = 3,
                  .nxtrue_rdata = 3,
                  .nx_solver = 3,
                  .nxtrue_solver = 3,
                  .nx_reinit = 3,
                  .np = 5,
                  .nk = 4,
                  .ny = 3,
                  .nytrue = 3,
                  .nz = 0,
                  .nztrue = 0,
                  .ne = 0,
                  .ne_solver = 0,
                  .nspl = 0,
                  .nw = 0,
                  .nws = 0,
                  .ndwdx = 0,
                  .ndwdp = 0,
                  .ndwdw = 0,
                  .ndxdotdw = 0,
                  .ndJydy = std::vector<int>{1, 1, 1},
                  .ndJydsigmay = std::vector<int>{1, 1, 1},
                  .ndsigmaydy = 0,
                  .ndydx = 3,
                  .ndydp = 0,
                  .ndsigmaydp = 0,
                  .ndxrdatadxsolver = 0,
                  .ndxrdatadtcl = 0,
                  .ndtotal_cldx_rdata = 0,
                  .nnz = 0,
                  .nJ = 1,
                  .ubw = 3,
                  .lbw = 3,
                  .ndxdotdp_explicit = 11,
                  .ndxdotdx_explicit = 9,
                  .w_recursion_depth = 0,
                  .w_recursion_depth_dynamic = 0,
              },
              amici::SimulationParameters(
                  std::vector<realtype>{0.10000000000000001, 0.40000000000000002, 0.69999999999999996, 1.0}, // fixedParameters
                  std::vector<realtype>{1.0, 0.5, 0.40000000000000002, 2.0, 0.10000000000000001}        // free parameters
              ),
              amici::SecondOrderMode::none,                                  // o2mode
              std::vector<realtype>{1.0, 1.0, 1.0},   // idlist
              std::vector<int>{},               // z2events
              std::vector<Event>{} // events
          ) {
          }

    /**
     * @brief Clone this model instance.
     * @return A deep copy of this instance.
     */
    amici::Model *clone() const override {
        return new Model_model_steadystate_py(*this);
    }

    void fJrz(realtype *Jrz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fJy(realtype *Jy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        Jy_model_steadystate_py(Jy, iy, p, k, ws, y, sigmay, my);
    }


    void fJz(realtype *Jz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, const realtype *mz) override {}


    void fdJrzdsigmaz(realtype *dJrzdsigmaz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fdJrzdrz(realtype *dJrzdrz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fdJydsigmay(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        dJydsigmay_model_steadystate_py(dJydsigmay, iy, p, k, ws, y, sigmay, my);
    }

    void fdJydsigmay_colptrs(SUNMatrixWrapper &colptrs, int index) override {
        colptrs.set_indexptrs(gsl::make_span(dJydsigmay_colptrs_model_steadystate_py[index]));
    }

    void fdJydsigmay_rowvals(SUNMatrixWrapper &rowvals, int index) override {
        rowvals.set_indexvals(gsl::make_span(dJydsigmay_rowvals_model_steadystate_py[index]));
    }


    void fdJzdsigmaz(realtype *dJzdsigmaz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, const realtype *mz) override {}


    void fdJzdz(realtype *dJzdz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, const double *mz) override {}


    void fdeltax(double *deltax, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl, const int ie, const realtype *xdot, const realtype *xdot_eval, const realtype *x_eval) override {}


    void fdeltasx(realtype *deltasx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const int ip, const int ie, const realtype *xdot, const realtype *xdot_eval, const realtype *xdot_pre, const realtype *sx, const realtype *sx_eval, const realtype *stau, const realtype *tcl, const realtype *dtcldp, const realtype *x_eval) override {}


    void fdeltaxB(realtype *deltaxB, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *dx, const int ie, const realtype *x_eval, const realtype *xB, const realtype *tcl) override {}


    void fdeltaxB_at_trigger(realtype *deltaxB_at_trigger, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *dx, const int ie, const realtype *x_eval, const realtype *xB, const realtype *tcl) override {}


    void fstauB(realtype *stauB, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *dx, const int ie, const realtype *xdot, const realtype *xdot_eval, const realtype *xdot_pre, const realtype *x_eval, const realtype *xB, const realtype *tcl) override {}


    void fdeltaqB(realtype *deltaqB, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *dx, const realtype *tcl, const realtype *dtcldp, const int ip, const int ie, const realtype *x_eval, const realtype *xB) override {}


    void fdtaudx(realtype *dtaudx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const int ie) override {}


    void fdtaudp(realtype *dtaudp, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *dtcldp, const int ip, const int ie) override {}


    void fdrzdp(realtype *drzdp, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *tcl, const realtype *dtcldp, const int ip) override {}


    void fdrzdx(realtype *drzdx, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void fdsigmaydp(realtype *dsigmaydp, const int iy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *y) override {}

    void fdsigmaydp_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdsigmaydp_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdsigmaydy(realtype *dsigmaydy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y) override {}

    void fdsigmaydy_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdsigmaydy_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdsigmazdp(realtype *dsigmazdp, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdJydy(realtype *dJydy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        dJydy_model_steadystate_py(dJydy, iy, p, k, ws, y, sigmay, my);
    }

    void fdJydy_colptrs(SUNMatrixWrapper &colptrs, int index) override {
        colptrs.set_indexptrs(gsl::make_span(dJydy_colptrs_model_steadystate_py[index]));
    }

    void fdJydy_rowvals(SUNMatrixWrapper &rowvals, int index) override {
        rowvals.set_indexvals(gsl::make_span(dJydy_rowvals_model_steadystate_py[index]));
    }


    std::vector<HermiteSpline> fcreate_splines(const realtype *p, const realtype *k, const realtype *ws) override {
        return create_splines_model_steadystate_py(p, k, ws);
    }

    void fdspline_valuesdp(realtype *dspline_valuesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}

    void fdspline_slopesdp(realtype *dspline_slopesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdwdp(realtype *dwdp, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl, bool include_static) override {}

    void fdwdp_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdwdp_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdwdx(realtype *dwdx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, const realtype *spl, bool include_static) override {}

    void fdwdx_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdwdx_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdwdw(realtype *dwdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, bool include_static) override {}

    void fdwdw_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdwdw_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdxdotdw(realtype *dxdotdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {}

    void fdxdotdw_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdxdotdw_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdxdotdp_explicit(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w) override {
        dxdotdp_explicit_model_steadystate_py(dxdotdp_explicit, t, x, p, k, ws, dwsdp, h, w);
    }

    void fdxdotdp_explicit_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dxdotdp_explicit_colptrs_model_steadystate_py));
    }

    void fdxdotdp_explicit_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dxdotdp_explicit_rowvals_model_steadystate_py));
    }


    void fdxdotdt_explicit(realtype *dxdotdt_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *dx, const realtype *w) override {}


    void fdwdt(realtype *dwdt, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, const realtype *spl, const realtype *dspl) override {}


    void fdxdotdx_explicit(realtype *dxdotdx_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        dxdotdx_explicit_model_steadystate_py(dxdotdx_explicit, t, x, p, k, ws, h, w);
    }

    void fdxdotdx_explicit_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dxdotdx_explicit_colptrs_model_steadystate_py));
    }

    void fdxdotdx_explicit_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dxdotdx_explicit_rowvals_model_steadystate_py));
    }


    void fdydx(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        dydx_model_steadystate_py(dydx, iy, t, x, p, k, ws, h, w);
    }

    void fdydx_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dydx_colptrs_model_steadystate_py));
    }

    void fdydx_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dydx_rowvals_model_steadystate_py));
    }


    void fdydp(realtype *dydp, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl) override {}

    void fdydp_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdydp_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdzdp(realtype *dzdp, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *tcl, const realtype *dtcldp, const int ip) override {}


    void fdzdx(realtype *dzdx, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void fdzdt(realtype *dzdt, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void froot(realtype *root, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl) override {}


    void fdrootdt_total_or_nan(realtype *drootdt_total_or_nan, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *spl) override {}


    void fdrootdx(realtype *drootdx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *spl) override {}


    void frz(realtype *rz, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void fsigmay(realtype *sigmay, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y) override {
        sigmay_model_steadystate_py(sigmay, t, p, k, ws, y);
    }


    void fsigmaz(realtype *sigmaz, const realtype t, const realtype *p, const realtype *k, const realtype *ws) override {}


    void fstau(realtype *stau, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *dtcldp, const realtype *sx, const int ip, const int ie) override {}

    void fsx0(realtype *sx0, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}

    void fsx0_fixedParameters(realtype *sx0_fixedParameters, const realtype t, const realtype *x0, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip, gsl::span<const int> reinitialization_state_idxs) override {
        sx0_fixedParameters_model_steadystate_py(sx0_fixedParameters, t, x0, p, k, ws, dwsdp, ip,  reinitialization_state_idxs);
    }


    void fw(realtype *w, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl, const realtype *spl, bool include_static) override {}


    void fws(realtype *ws, const realtype t, const realtype *p, const realtype *k) override {}


    void fsws(realtype *sws, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const int ip) override {}


    void fx0(realtype *x0, const realtype t, const realtype *p, const realtype *k, const realtype *ws) override {
        x0_model_steadystate_py(x0, t, p, k, ws);
    }


    void fx0_fixedParameters(realtype *x0_fixedParameters, const realtype t, const realtype *p, const realtype *k, const realtype *ws, gsl::span<const int> reinitialization_state_idxs) override {
        x0_fixedParameters_model_steadystate_py(x0_fixedParameters, t, p, k, ws,  reinitialization_state_idxs);
    }


    void fxdot(realtype *xdot, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        xdot_model_steadystate_py(xdot, t, x, p, k, ws, h, w);
    }


    void fy(realtype *y, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        y_model_steadystate_py(y, t, x, p, k, ws, h, w);
    }


    void fz(realtype *z, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    

    void fx_solver(realtype *x_solver, const realtype *x_rdata) override {
        x_solver_model_steadystate_py(x_solver, x_rdata);
    }


    void ftotal_cl(realtype *total_cl, const realtype *x_rdata, const realtype *p, const realtype *k, const realtype *ws) override {}


    void fdx_rdatadx_solver(realtype *dx_rdatadx_solver, const realtype *x, const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws) override {}

    void fdx_rdatadx_solver_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdx_rdatadx_solver_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdx_rdatadp(realtype *dx_rdatadp, const realtype *x, const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdx_rdatadtcl(realtype *dx_rdatadtcl, const realtype *x, const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws) override {}

    void fdx_rdatadtcl_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdx_rdatadtcl_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdtotal_cldp(realtype *dtotal_cldp, const realtype *x_rdata, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdtotal_cldx_rdata(realtype *dtotal_cldx_rdata, const realtype *x_rdata, const realtype *p, const realtype *k, const realtype *ws, const realtype *tcl) override {}

    void fdtotal_cldx_rdata_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdtotal_cldx_rdata_rowvals(SUNMatrixWrapper &rowvals) override {}


    std::vector<std::vector<realtype>> fexplicit_roots(const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *w) override { return {}; }


    std::string get_name() const override {
        return "model_steadystate_py";
    }

    /**
     * @brief Get names of the free model parameters
     * @return the names
     */
    std::span<std::string_view const> get_free_parameter_names() const override {
        return free_parameter_names;
    }

    /**
     * @brief Get names of the model states
     * @return the names
     */
    std::span<std::string_view const> get_state_names() const override {
        return state_names;
    }

    /**
     * @brief Get names of the solver states
     * @return the names
     */
    std::span<std::string_view const> get_state_names_solver() const override {
        return state_names_solver;
    }

    /**
     * @brief Get names of the fixed model parameters
     * @return the names
     */
    std::span<std::string_view const> get_fixed_parameter_names() const override {
        return fixed_parameter_names;
    }

    /**
     * @brief Get names of the observables
     * @return the names
     */
    std::span<std::string_view const> get_observable_names() const override {
        return observable_names;
    }

    /**
     * @brief Get names of model expressions
     * @return Expression names
     */
    std::span<std::string_view const> get_expression_names() const override {
        return expression_names;
    }

    /**
     * @brief Get ids of the free model parameters
     * @return the ids
     */
    std::span<std::string_view const> get_free_parameter_ids() const override {
        return free_parameter_ids;
    }

    /**
     * @brief Get ids of the model states
     * @return the ids
     */
    std::span<std::string_view const> get_state_ids() const override {
        return state_ids;
    }

    /**
     * @brief Get ids of the solver states
     * @return the ids
     */
    std::span<std::string_view const> get_state_ids_solver() const override {
        return state_ids_solver;
    }

    /**
     * @brief Get ids of the fixed model parameters
     * @return the ids
     */
    std::span<std::string_view const> get_fixed_parameter_ids() const override {
        return fixed_parameter_ids;
    }

    /**
     * @brief Get ids of the observables
     * @return the ids
     */
    std::span<std::string_view const> get_observable_ids() const override {
        return observable_ids;
    }

    /**
     * @brief Get IDs of model expressions
     * @return Expression IDs
     */
    std::span<std::string_view const> get_expression_ids() const override {
        return expression_ids;
    }

    /**
     * @brief function indicating whether reinitialization of states depending
     * on fixed parameters is permissible
     * @return flag indicating whether reinitialization of states depending on
     * fixed parameters is permissible
     */
    bool is_fixed_parameter_state_reinitialization_allowed() const override {
        return true;
    }

    /**
     * @brief Whether the model state is independent of a free parameter.
     * @param ip Index of the free parameter.
     * @return Whether the parameter only occurs in the observation model.
     */
    bool is_output_parameter(int ip) const override {
        return std::ranges::binary_search(output_parameter_idxs, ip);
    }

    /**
     * @brief returns the AMICI version that was used to generate the model
     * @return AMICI version string
     */
    std::string get_amici_version() const override {
        return "1.3.0";
    }

    /**
     * @brief returns the amici version that was used to generate the model
     * @return AMICI git commit hash
     */
    std::string get_amici_commit() const override {
        return "11736fdba76dceaeefb361c53050782cd4eb92ac";
    }

    NoiseDistribution get_noise_distribution(int iy) const override {
        return noise_distributions.at(iy);
    }

    NoiseDistribution get_event_noise_distribution(int iz) const override {
        return event_noise_distributions.at(iz);
    }
};


} // namespace model_model_steadystate_py

} // namespace amici

#endif /* _amici_TPL_MODELNAME_h */
