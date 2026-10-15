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

namespace model_model_jakstat_adjoint_py {

extern const std::array<std::string_view const, 17> free_parameter_names;
extern const std::array<std::string_view const, 2> fixed_parameter_names;
extern const std::array<std::string_view const, 9> state_names;
extern const std::array<std::string_view const, 9> state_names_solver;
extern const std::array<std::string_view const, 3> observable_names;
extern const std::array<NoiseDistribution const, 3> noise_distributions;
extern const std::array<NoiseDistribution const, 0> event_noise_distributions;
extern const std::array<std::string_view const, 1 + 0> expression_names;
extern const std::array<std::string_view const, 17> free_parameter_ids;
extern const std::array<std::string_view const, 2> fixed_parameter_ids;
extern const std::array<std::string_view const, 9> state_ids;
extern const std::array<std::string_view const, 9> state_ids_solver;
extern const std::array<std::string_view const, 3> observable_ids;
extern const std::array<std::string_view const, 1 + 0> expression_ids;
extern std::array<int, 9> state_idxs_solver;
extern const std::array<int, 7> output_parameter_idxs;

extern void Jy_model_jakstat_adjoint_py(realtype *Jy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern void dJydsigmay_model_jakstat_adjoint_py(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern const std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_jakstat_adjoint_py;
extern const std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_jakstat_adjoint_py;
extern void dJydy_model_jakstat_adjoint_py(realtype *dJydy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my);
extern const std::array<std::array<sunindextype, 2>, 3> dJydy_colptrs_model_jakstat_adjoint_py;
extern const std::array<std::array<sunindextype, 1>, 3> dJydy_rowvals_model_jakstat_adjoint_py;









extern void dwdp_model_jakstat_adjoint_py(realtype *dwdp, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl, bool include_static);
extern const std::array<sunindextype, 18> dwdp_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 5> dwdp_rowvals_model_jakstat_adjoint_py;






extern void dxdotdw_model_jakstat_adjoint_py(realtype *dxdotdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 2> dxdotdw_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 2> dxdotdw_rowvals_model_jakstat_adjoint_py;
extern void dxdotdp_explicit_model_jakstat_adjoint_py(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 18> dxdotdp_explicit_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 13> dxdotdp_explicit_rowvals_model_jakstat_adjoint_py;


extern void dxdotdx_explicit_model_jakstat_adjoint_py(realtype *dxdotdx_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 10> dxdotdx_explicit_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 18> dxdotdx_explicit_rowvals_model_jakstat_adjoint_py;
extern void dydx_model_jakstat_adjoint_py(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern const std::array<sunindextype, 4> dydx_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 5> dydx_rowvals_model_jakstat_adjoint_py;
extern void dydp_model_jakstat_adjoint_py(realtype *dydp, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl);
extern const std::array<sunindextype, 4> dydp_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 11> dydp_rowvals_model_jakstat_adjoint_py;





extern void sigmay_model_jakstat_adjoint_py(realtype *sigmay, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y);

extern void dsigmaydp_model_jakstat_adjoint_py(realtype *dsigmaydp, const int iy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *y);
extern const std::array<sunindextype, 4> dsigmaydp_colptrs_model_jakstat_adjoint_py;
extern const std::array<sunindextype, 3> dsigmaydp_rowvals_model_jakstat_adjoint_py;




extern void w_model_jakstat_adjoint_py(realtype *w, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl, const realtype *spl, bool include_static);


extern void x0_model_jakstat_adjoint_py(realtype *x0, const realtype t, const realtype *p, const realtype *k, const realtype *ws);

extern void sx0_model_jakstat_adjoint_py(realtype *sx0, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip);

extern void xdot_model_jakstat_adjoint_py(realtype *xdot, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);
extern void y_model_jakstat_adjoint_py(realtype *y, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w);












extern void x_solver_model_jakstat_adjoint_py(realtype *x_solver, const realtype *x_rdata);












extern std::vector<HermiteSpline> create_splines_model_jakstat_adjoint_py(const realtype *p, const realtype *k, const realtype *ws);
extern void dspline_valuesdp_model_jakstat_adjoint_py(realtype *dspline_valuesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip);


/**
 * @brief AMICI-generated model subclass.
 */
class Model_model_jakstat_adjoint_py : public amici::Model_ODE {
  public:
    /**
     * @brief Default constructor.
     */
    Model_model_jakstat_adjoint_py()
        : amici::Model_ODE(
              amici::ModelDimensions{
                  .nx_rdata = 9,
                  .nxtrue_rdata = 9,
                  .nx_solver = 9,
                  .nxtrue_solver = 9,
                  .nx_reinit = 0,
                  .np = 17,
                  .nk = 2,
                  .ny = 3,
                  .nytrue = 3,
                  .nz = 0,
                  .nztrue = 0,
                  .ne = 0,
                  .ne_solver = 0,
                  .nspl = 1,
                  .nw = 1,
                  .nws = 0,
                  .ndwdx = 0,
                  .ndwdp = 5,
                  .ndwdw = 0,
                  .ndxdotdw = 2,
                  .ndJydy = std::vector<int>{1, 1, 1},
                  .ndJydsigmay = std::vector<int>{1, 1, 1},
                  .ndsigmaydy = 0,
                  .ndydx = 5,
                  .ndydp = 11,
                  .ndsigmaydp = 3,
                  .ndxrdatadxsolver = 0,
                  .ndxrdatadtcl = 0,
                  .ndtotal_cldx_rdata = 0,
                  .nnz = 0,
                  .nJ = 1,
                  .ubw = 9,
                  .lbw = 9,
                  .ndxdotdp_explicit = 13,
                  .ndxdotdx_explicit = 18,
                  .w_recursion_depth = 0,
                  .w_recursion_depth_dynamic = 0,
              },
              amici::SimulationParameters(
                  std::vector<realtype>{1.3999999999999999, 0.45000000000000001}, // fixedParameters
                  std::vector<realtype>{3.9810717055349727, 1000.0, 0.11220184543019635, 0.98287887300003218, 1.0, 0.0015848931924611134, 0.54954087385762451, 0.84139514164519513, 0.38904514499428061, 9.9999999999999991e-6, 0.18197008586099833, 0.22908676527677729, 0.77624711662869172, 1.0641430182243161, 0.31622776601683794, 1.0, 0.31622776601683794}        // free parameters
              ),
              amici::SecondOrderMode::none,                                  // o2mode
              std::vector<realtype>{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0},   // idlist
              std::vector<int>{},               // z2events
              std::vector<Event>{} // events
          ) {
          }

    /**
     * @brief Clone this model instance.
     * @return A deep copy of this instance.
     */
    amici::Model *clone() const override {
        return new Model_model_jakstat_adjoint_py(*this);
    }

    void fJrz(realtype *Jrz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fJy(realtype *Jy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        Jy_model_jakstat_adjoint_py(Jy, iy, p, k, ws, y, sigmay, my);
    }


    void fJz(realtype *Jz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, const realtype *mz) override {}


    void fdJrzdsigmaz(realtype *dJrzdsigmaz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fdJrzdrz(realtype *dJrzdrz, const int iz, const realtype *p, const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz) override {}


    void fdJydsigmay(realtype *dJydsigmay, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        dJydsigmay_model_jakstat_adjoint_py(dJydsigmay, iy, p, k, ws, y, sigmay, my);
    }

    void fdJydsigmay_colptrs(SUNMatrixWrapper &colptrs, int index) override {
        colptrs.set_indexptrs(gsl::make_span(dJydsigmay_colptrs_model_jakstat_adjoint_py[index]));
    }

    void fdJydsigmay_rowvals(SUNMatrixWrapper &rowvals, int index) override {
        rowvals.set_indexvals(gsl::make_span(dJydsigmay_rowvals_model_jakstat_adjoint_py[index]));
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


    void fdsigmaydp(realtype *dsigmaydp, const int iy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *y) override {
        dsigmaydp_model_jakstat_adjoint_py(dsigmaydp, iy, t, p, k, ws, dwsdp, y);
    }

    void fdsigmaydp_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dsigmaydp_colptrs_model_jakstat_adjoint_py));
    }

    void fdsigmaydp_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dsigmaydp_rowvals_model_jakstat_adjoint_py));
    }


    void fdsigmaydy(realtype *dsigmaydy, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y) override {}

    void fdsigmaydy_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdsigmaydy_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdsigmazdp(realtype *dsigmazdp, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdJydy(realtype *dJydy, const int iy, const realtype *p, const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, const realtype *my) override {
        dJydy_model_jakstat_adjoint_py(dJydy, iy, p, k, ws, y, sigmay, my);
    }

    void fdJydy_colptrs(SUNMatrixWrapper &colptrs, int index) override {
        colptrs.set_indexptrs(gsl::make_span(dJydy_colptrs_model_jakstat_adjoint_py[index]));
    }

    void fdJydy_rowvals(SUNMatrixWrapper &rowvals, int index) override {
        rowvals.set_indexvals(gsl::make_span(dJydy_rowvals_model_jakstat_adjoint_py[index]));
    }


    std::vector<HermiteSpline> fcreate_splines(const realtype *p, const realtype *k, const realtype *ws) override {
        return create_splines_model_jakstat_adjoint_py(p, k, ws);
    }

    void fdspline_valuesdp(realtype *dspline_valuesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {
        dspline_valuesdp_model_jakstat_adjoint_py(dspline_valuesdp, p, k, ws, dwsdp, ip);
    }

    void fdspline_slopesdp(realtype *dspline_slopesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {}


    void fdwdp(realtype *dwdp, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl, bool include_static) override {
        dwdp_model_jakstat_adjoint_py(dwdp, t, x, p, k, ws, dwsdp, h, w, tcl, dtcldp, spl, sspl, include_static);
    }

    void fdwdp_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dwdp_colptrs_model_jakstat_adjoint_py));
    }

    void fdwdp_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dwdp_rowvals_model_jakstat_adjoint_py));
    }


    void fdwdx(realtype *dwdx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, const realtype *spl, bool include_static) override {}

    void fdwdx_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdwdx_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdwdw(realtype *dwdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, bool include_static) override {}

    void fdwdw_colptrs(SUNMatrixWrapper &colptrs) override {}

    void fdwdw_rowvals(SUNMatrixWrapper &rowvals) override {}


    void fdxdotdw(realtype *dxdotdw, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        dxdotdw_model_jakstat_adjoint_py(dxdotdw, t, x, p, k, ws, h, w);
    }

    void fdxdotdw_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dxdotdw_colptrs_model_jakstat_adjoint_py));
    }

    void fdxdotdw_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dxdotdw_rowvals_model_jakstat_adjoint_py));
    }


    void fdxdotdp_explicit(realtype *dxdotdp_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w) override {
        dxdotdp_explicit_model_jakstat_adjoint_py(dxdotdp_explicit, t, x, p, k, ws, dwsdp, h, w);
    }

    void fdxdotdp_explicit_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dxdotdp_explicit_colptrs_model_jakstat_adjoint_py));
    }

    void fdxdotdp_explicit_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dxdotdp_explicit_rowvals_model_jakstat_adjoint_py));
    }


    void fdxdotdt_explicit(realtype *dxdotdt_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *dx, const realtype *w) override {}


    void fdwdt(realtype *dwdt, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl, const realtype *spl, const realtype *dspl) override {}


    void fdxdotdx_explicit(realtype *dxdotdx_explicit, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        dxdotdx_explicit_model_jakstat_adjoint_py(dxdotdx_explicit, t, x, p, k, ws, h, w);
    }

    void fdxdotdx_explicit_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dxdotdx_explicit_colptrs_model_jakstat_adjoint_py));
    }

    void fdxdotdx_explicit_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dxdotdx_explicit_rowvals_model_jakstat_adjoint_py));
    }


    void fdydx(realtype *dydx, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        dydx_model_jakstat_adjoint_py(dydx, iy, t, x, p, k, ws, h, w);
    }

    void fdydx_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dydx_colptrs_model_jakstat_adjoint_py));
    }

    void fdydx_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dydx_rowvals_model_jakstat_adjoint_py));
    }


    void fdydp(realtype *dydp, const int iy, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *tcl, const realtype *dtcldp, const realtype *spl, const realtype *sspl) override {
        dydp_model_jakstat_adjoint_py(dydp, iy, t, x, p, k, ws, dwsdp, h, w, tcl, dtcldp, spl, sspl);
    }

    void fdydp_colptrs(SUNMatrixWrapper &colptrs) override {
        colptrs.set_indexptrs(gsl::make_span(dydp_colptrs_model_jakstat_adjoint_py));
    }

    void fdydp_rowvals(SUNMatrixWrapper &rowvals) override {
        rowvals.set_indexvals(gsl::make_span(dydp_rowvals_model_jakstat_adjoint_py));
    }


    void fdzdp(realtype *dzdp, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *tcl, const realtype *dtcldp, const int ip) override {}


    void fdzdx(realtype *dzdx, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void fdzdt(realtype *dzdt, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void froot(realtype *root, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *tcl) override {}


    void fdrootdt_total_or_nan(realtype *drootdt_total_or_nan, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *spl) override {}


    void fdrootdx(realtype *drootdx, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *spl) override {}


    void frz(realtype *rz, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    void fsigmay(realtype *sigmay, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const realtype *y) override {
        sigmay_model_jakstat_adjoint_py(sigmay, t, p, k, ws, y);
    }


    void fsigmaz(realtype *sigmaz, const realtype t, const realtype *p, const realtype *k, const realtype *ws) override {}


    void fstau(realtype *stau, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, const realtype *w, const realtype *dx, const realtype *tcl, const realtype *dtcldp, const realtype *sx, const int ip, const int ie) override {}

    void fsx0(realtype *sx0, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip) override {
        sx0_model_jakstat_adjoint_py(sx0, t, x, p, k, ws, dwsdp, ip);
    }

    void fsx0_fixedParameters(realtype *sx0_fixedParameters, const realtype t, const realtype *x0, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip, gsl::span<const int> reinitialization_state_idxs) override {}


    void fw(realtype *w, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl, const realtype *spl, bool include_static) override {
        w_model_jakstat_adjoint_py(w, t, x, p, k, ws, h, tcl, spl, include_static);
    }


    void fws(realtype *ws, const realtype t, const realtype *p, const realtype *k) override {}


    void fsws(realtype *sws, const realtype t, const realtype *p, const realtype *k, const realtype *ws, const int ip) override {}


    void fx0(realtype *x0, const realtype t, const realtype *p, const realtype *k, const realtype *ws) override {
        x0_model_jakstat_adjoint_py(x0, t, p, k, ws);
    }


    void fx0_fixedParameters(realtype *x0_fixedParameters, const realtype t, const realtype *p, const realtype *k, const realtype *ws, gsl::span<const int> reinitialization_state_idxs) override {}


    void fxdot(realtype *xdot, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        xdot_model_jakstat_adjoint_py(xdot, t, x, p, k, ws, h, w);
    }


    void fy(realtype *y, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *w) override {
        y_model_jakstat_adjoint_py(y, t, x, p, k, ws, h, w);
    }


    void fz(realtype *z, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl) override {}


    

    void fx_solver(realtype *x_solver, const realtype *x_rdata) override {
        x_solver_model_jakstat_adjoint_py(x_solver, x_rdata);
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
        return "model_jakstat_adjoint_py";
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


} // namespace model_model_jakstat_adjoint_py

} // namespace amici

#endif /* _amici_TPL_MODELNAME_h */
