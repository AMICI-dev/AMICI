#include "testfunctions.h"

#include <amici/amici.h>
#include <amici/forwardproblem.h>
#include <amici/generic_model.h>
#include <amici/logging.h>
#include <amici/misc.h>
#include <amici/model_ode.h>
#include <amici/solver_cvodes.h>
#include <amici/solver_idas.h>
#include <amici/symbolic_functions.h>

#include <cmath>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <thread>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

namespace amici {
namespace generic_model {

std::unique_ptr<Model> get_model() { return std::make_unique<Model_Test>(); }

} // namespace generic_model
} // namespace amici

using namespace amici;

namespace {

void testSolverGetterSetters(
    CVodeSolver solver, SensitivityMethod sensi_meth, SensitivityOrder sensi,
    InternalSensitivityMethod ism, InterpolationType interp,
    NonlinearSolverIteration iter, LinearMultistepMethod lmm, int steps,
    int badsteps, double tol, double badtol
);

class ModelTest : public ::testing::Test {
  protected:
    int nx = 1, ny = 2, nz = 3, nmaxevent = 0;
    std::vector<realtype> p{1.0};
    std::vector<realtype> k{0.5, 0.4, 0.7};
    std::vector<int> plist{1};
    std::vector<realtype> idlist{0};
    std::vector<int> z2event{0, 0, 0};
    Model_Test model = Model_Test(
        ModelDimensions{
            .nx_rdata = nx,
            .nxtrue_rdata = nx,
            .nx_solver = nx,
            .nxtrue_solver = nx,
            .nx_reinit = 0,
            .np = static_cast<int>(p.size()),
            .nk = static_cast<int>(k.size()),
            .ny = ny,
            .nytrue = ny,
            .nz = nz,
            .nztrue = nz,
            .ne = nmaxevent,
            .ne_solver = 0,
            .nspl = 0,
            .nw = 0,
            .ndwdx = 0,
            .ndwdp = 0,
            .ndwdw = 0,
            .ndxdotdw = 0,
            .ndJydy = {0, 0},
            .ndJydsigmay = {0, 0},
            .ndxrdatadxsolver = 0,
            .ndxrdatadtcl = 0,
            .ndtotal_cldx_rdata = 0,
            .nnz = 0,
            .nJ = 0,
            .ubw = 0,
            .lbw = 0
        },
        SimulationParameters(k, p, plist), SecondOrderMode::none, idlist,
        z2event, {}
    );
    std::vector<double> unscaled{NAN};
};

TEST_F(ModelTest, LinScaledParameterIsNotTransformed) {
    model.set_parameter_scale(ParameterScaling::none);

    ASSERT_EQ(p[0], model.get_free_parameters()[0]);
}

TEST_F(ModelTest, LogScaledParameterIsTransformed) {
    model.set_parameter_scale(ParameterScaling::ln);

    ASSERT_NEAR(std::log(p[0]), model.get_free_parameters()[0], 1e-16);
}

TEST_F(ModelTest, Log10ScaledParameterIsTransformed) {
    model.set_parameter_scale(ParameterScaling::log10);

    ASSERT_NEAR(std::log10(p[0]), model.get_free_parameters()[0], 1e-16);
}

TEST_F(ModelTest, ParameterScaleTooShort) {
    std::vector<ParameterScaling> pscale(p.size() - 1, ParameterScaling::log10);
    ASSERT_THROW(model.set_parameter_scale(pscale), AmiException);
}

TEST_F(ModelTest, ParameterScaleTooLong) {
    std::vector<ParameterScaling> pscale(p.size() + 1, ParameterScaling::log10);
    ASSERT_THROW(model.set_parameter_scale(pscale), AmiException);
}

TEST_F(ModelTest, ParameterListIsChecked) {
    model.set_parameter_list({});
    ASSERT_EQ(model.nplist(), 0);
    model.set_parameter_list({0});
    ASSERT_EQ(model.nplist(), 1);
    ASSERT_THROW(model.set_parameter_list({1}), AmiException);
    ASSERT_THROW(model.set_parameter_list({-1}), AmiException);
    ASSERT_THROW(model.set_parameter_list({0, 0}), AmiException);
    // unchanged by the rejected lists
    ASSERT_EQ(model.get_parameter_list(), std::vector<int>{0});
}

TEST_F(ModelTest, UnsortedTimepointsThrow) {
    ASSERT_THROW(
        model.set_timepoints(std::vector<realtype>{0.0, 1.0, 0.5}), AmiException
    );
}

TEST_F(ModelTest, ParameterNameIdGetterSetter) {
    model.set_free_parameter_by_id("p0", 3.0);
    ASSERT_NEAR(model.get_free_parameter_by_id("p0"), 3.0, 1e-16);
    ASSERT_THROW(model.get_free_parameter_by_id("p1"), AmiException);
    ASSERT_NEAR(
        model.set_free_parameters_by_id_regex("p[\\d]+", 5.0), p.size(), 1e-16
    );
    for (auto const& ip : model.get_free_parameters())
        ASSERT_NEAR(ip, 5.0, 1e-16);
    ASSERT_THROW(
        model.set_free_parameters_by_id_regex("k[\\d]+", 5.0), AmiException
    );

    model.set_free_parameter_by_name("p0", 3.0);
    ASSERT_NEAR(model.get_free_parameter_by_name("p0"), 3.0, 1e-16);
    ASSERT_THROW(model.get_free_parameter_by_name("p1"), AmiException);
    ASSERT_NEAR(
        model.set_free_parameters_by_name_regex("p[\\d]+", 5.0), p.size(), 1e-16
    );
    for (auto const& ip : model.get_free_parameters())
        ASSERT_NEAR(ip, 5.0, 1e-16);
    ASSERT_THROW(
        model.set_free_parameters_by_name_regex("k[\\d]+", 5.0), AmiException
    );

    model.set_fixed_parameter_by_id("k0", 3.0);
    ASSERT_NEAR(model.get_fixed_parameter_by_id("k0"), 3.0, 1e-16);
    ASSERT_THROW(model.get_fixed_parameter_by_id("k4"), AmiException);
    ASSERT_NEAR(
        model.set_fixed_parameters_by_id_regex("k[\\d]+", 5.0), k.size(), 1e-16
    );
    for (auto const& ik : model.get_fixed_parameters())
        ASSERT_NEAR(ik, 5.0, 1e-16);
    ASSERT_THROW(
        model.set_fixed_parameters_by_id_regex("p[\\d]+", 5.0), AmiException
    );

    model.set_fixed_parameter_by_name("k0", 3.0);
    ASSERT_NEAR(model.get_fixed_parameter_by_name("k0"), 3.0, 1e-16);
    ASSERT_THROW(model.get_fixed_parameter_by_name("k4"), AmiException);
    ASSERT_NEAR(
        model.set_fixed_parameters_by_name_regex("k[\\d]+", 5.0), k.size(),
        1e-16
    );
    for (auto const& ik : model.get_fixed_parameters())
        ASSERT_NEAR(ik, 5.0, 1e-16);
    ASSERT_THROW(
        model.set_fixed_parameters_by_name_regex("p[\\d]+", 5.0), AmiException
    );
}

TEST_F(ModelTest, ReinitializeFixedParameterInitialStates) {
    ASSERT_THROW(
        model.set_reinitialize_fixed_parameter_initial_states(true),
        AmiException
    );
    model.set_reinitialize_fixed_parameter_initial_states(false);
    ASSERT_TRUE(!model.get_reinitialize_fixed_parameter_initial_states());
    sundials::Context sunctx;
    AmiVector x(nx, sunctx);
    AmiVectorArray sx(model.np(), nx, sunctx);
}

TEST_F(ModelTest, CheckFiniteSparseMatrix) {
    // a Jacobian with one entry, and storage for another one
    sundials::Context sunctx;
    SUNMatrixWrapper J(nx, nx, 2, CSC_MAT, sunctx);
    J.set_indexptr(0, 0);
    J.set_indexptr(1, 1);
    J.set_indexval(0, 0);
    J.set_data(0, 1.0);
    J.set_data(1, NAN);
    EXPECT_EQ(
        model.check_finite(J.get(), ModelQuantity::J, 0.0), AMICI_SUCCESS
    );

    J.set_data(0, NAN);
    EXPECT_EQ(
        model.check_finite(J.get(), ModelQuantity::J, 0.0),
        AMICI_RECOVERABLE_ERROR
    );
}

TEST(SymbolicFunctionsTest, Sign) {
    ASSERT_EQ(-1, sign(-2));
    ASSERT_EQ(0, sign(0));
    ASSERT_EQ(1, sign(2));
}

TEST(SymbolicFunctionsTest, Heaviside) {
    ASSERT_EQ(0, heaviside(-1, 0.5));
    ASSERT_EQ(0.5, heaviside(0, 0.5));
    ASSERT_EQ(1, heaviside(1, 0.5));
}

TEST(SymbolicFunctionsTest, pos_pow) {
    ASSERT_EQ(0, pos_pow(-0.1, 3));
    ASSERT_EQ(pow(0.1, 3), pos_pow(0.1, 3));
}

TEST(SolverTestBasic, Equality) {
    IDASolver i1, i2;
    CVodeSolver c1, c2;

    ASSERT_EQ(i1, i2);
    ASSERT_EQ(c1, c2);
    ASSERT_FALSE(i1 == c1);
}

TEST(SolverTestBasic, Clone) {
    IDASolver i1;
    std::unique_ptr<Solver> i2(i1.clone());
    ASSERT_EQ(i1, *i2);

    CVodeSolver c1;
    std::unique_ptr<Solver> c2(c1.clone());
    ASSERT_TRUE(c1 == *c2);
    ASSERT_FALSE(*i2 == *c2);
}

TEST(SolverIdasTest, DefaultConstructableAndNotLeaky) { IDASolver solver; }

TEST(SolverIdasTest, CopyCtor) {
    IDASolver solver1;
    IDASolver solver2(solver1);
}

TEST(SolverIdasTest, Staggered1NotSupported) {
    IDASolver solver;
    ASSERT_THROW(
        solver.set_internal_sensitivity_method(
            InternalSensitivityMethod::staggered1
        ),
        AmiException
    );
    ASSERT_EQ(
        solver.get_internal_sensitivity_method(),
        InternalSensitivityMethod::simultaneous
    );
    solver.set_internal_sensitivity_method(
        InternalSensitivityMethod::staggered
    );
    ASSERT_EQ(
        solver.get_internal_sensitivity_method(),
        InternalSensitivityMethod::staggered
    );
}

class SolverTest : public ::testing::Test {
  protected:
    void SetUp() override {
        tol = 0.01;
        badtol = -0.01;
        sensi_meth = SensitivityMethod::adjoint;
        sensi = SensitivityOrder::first;
        steps = 1000;
        badsteps = -1;
        lmm = LinearMultistepMethod::adams;
        iter = NonlinearSolverIteration::fixedpoint;
        ism = InternalSensitivityMethod::staggered1;
        interp = InterpolationType::polynomial;
    }

    int nx = 1, ny = 2, nz = 3, ne = 0;
    double tol, badtol;
    std::vector<realtype> timepoints = {1, 2, 3, 4};

    std::unique_ptr<Model> model = generic_model::get_model();
    SensitivityMethod sensi_meth;
    SensitivityOrder sensi;
    int steps, badsteps;
    LinearMultistepMethod lmm;
    NonlinearSolverIteration iter;
    InternalSensitivityMethod ism;
    InterpolationType interp;

    Model_Test testModel = Model_Test(
        ModelDimensions{
            .nx_rdata = nx,
            .nxtrue_rdata = nx,
            .nx_solver = nx,
            .nxtrue_solver = nx,
            .nx_reinit = 0,
            .np = 1,
            .nk = 3,
            .ny = ny,
            .nytrue = ny,
            .nz = nz,
            .nztrue = nz,
            .ne = ne,
            .ne_solver = 0,
            .nspl = 0,
            .nw = 0,
            .ndwdx = 0,
            .ndwdp = 0,
            .ndwdw = 0,
            .ndxdotdw = 0,
            .ndJydy = {0, 0},
            .ndJydsigmay = {0, 0},
            .ndxrdatadxsolver = 0,
            .ndxrdatadtcl = 0,
            .ndtotal_cldx_rdata = 0,
            .nnz = 1,
            .nJ = 0,
            .ubw = 0,
            .lbw = 0
        },

        SimulationParameters(
            std::vector<realtype>(3, 0.0), std::vector<realtype>(1, 0.0),
            std::vector<int>(2, 1)
        ),
        SecondOrderMode::none, std::vector<realtype>(0, 0.0),
        std::vector<int>(), {}
    );

    CVodeSolver solver = CVodeSolver();
};

TEST_F(SolverTest, SettersGettersNoSetup) {
    testSolverGetterSetters(
        solver, sensi_meth, sensi, ism, interp, iter, lmm, steps, badsteps, tol,
        badtol
    );
}

TEST_F(SolverTest, SettersGettersWithSetup) {
    solver.set_sensitivity_method(sensi_meth);
    ASSERT_EQ(
        static_cast<int>(solver.get_sensitivity_method()),
        static_cast<int>(sensi_meth)
    );

    auto rdata = std::make_unique<ReturnData>(solver, testModel);
    AmiVector x(nx, solver.get_sun_context()), dx(nx, solver.get_sun_context());
    AmiVectorArray sx(nx, 1, solver.get_sun_context()),
        sdx(nx, 1, solver.get_sun_context());

    testModel.set_initial_state(std::vector<realtype>{0});

    solver.setup(0, &testModel, x, dx, sx, sdx);

    testSolverGetterSetters(
        solver, sensi_meth, sensi, ism, interp, iter, lmm, steps, badsteps, tol,
        badtol
    );
}

void testSolverGetterSetters(
    CVodeSolver solver, SensitivityMethod sensi_meth, SensitivityOrder sensi,
    InternalSensitivityMethod ism, InterpolationType interp,
    NonlinearSolverIteration iter, LinearMultistepMethod lmm, int steps,
    int badsteps, double tol, double badtol
) {

    solver.set_sensitivity_method(sensi_meth);
    ASSERT_EQ(
        static_cast<int>(solver.get_sensitivity_method()),
        static_cast<int>(sensi_meth)
    );

    solver.set_sensitivity_order(sensi);
    ASSERT_EQ(
        static_cast<int>(solver.get_sensitivity_order()),
        static_cast<int>(sensi)
    );

    solver.set_internal_sensitivity_method(ism);
    ASSERT_EQ(
        static_cast<int>(solver.get_internal_sensitivity_method()),
        static_cast<int>(ism)
    );

    solver.set_interpolation_type(interp);
    ASSERT_EQ(
        static_cast<int>(solver.get_interpolation_type()),
        static_cast<int>(interp)
    );

    solver.set_non_linear_solver_iteration(iter);
    ASSERT_EQ(
        static_cast<int>(solver.get_non_linear_solver_iteration()),
        static_cast<int>(iter)
    );

    solver.set_linear_multistep_method(lmm);
    ASSERT_EQ(
        static_cast<int>(solver.get_linear_multistep_method()),
        static_cast<int>(lmm)
    );

    solver.set_stability_limit_flag(true);
    ASSERT_EQ(solver.get_stability_limit_flag(), true);

    ASSERT_THROW(solver.set_newton_max_steps(badsteps), AmiException);
    solver.set_newton_max_steps(steps);
    ASSERT_EQ(solver.get_newton_max_steps(), steps);

    ASSERT_THROW(solver.set_max_steps(badsteps), AmiException);
    solver.set_max_steps(steps);
    ASSERT_EQ(solver.get_max_steps(), steps);

    ASSERT_THROW(solver.set_max_steps_backward_problem(badsteps), AmiException);
    solver.set_max_steps_backward_problem(steps);
    ASSERT_EQ(solver.get_max_steps_backward_problem(), steps);

    ASSERT_THROW(solver.set_relative_tolerance(badtol), AmiException);
    solver.set_relative_tolerance(tol);
    ASSERT_EQ(solver.get_relative_tolerance(), tol);

    ASSERT_THROW(solver.set_absolute_tolerance(badtol), AmiException);
    solver.set_absolute_tolerance(tol);
    ASSERT_EQ(solver.get_absolute_tolerance(), tol);

    ASSERT_THROW(
        solver.set_relative_tolerance_quadratures(badtol), AmiException
    );
    solver.set_relative_tolerance_quadratures(tol);
    ASSERT_EQ(solver.get_relative_tolerance_quadratures(), tol);

    ASSERT_THROW(
        solver.set_absolute_tolerance_quadratures(badtol), AmiException
    );
    solver.set_absolute_tolerance_quadratures(tol);
    ASSERT_EQ(solver.get_absolute_tolerance_quadratures(), tol);

    ASSERT_THROW(
        solver.set_relative_tolerance_steady_state(badtol), AmiException
    );
    solver.set_relative_tolerance_steady_state(tol);
    ASSERT_EQ(solver.get_relative_tolerance_steady_state(), tol);

    ASSERT_THROW(
        solver.set_absolute_tolerance_steady_state(badtol), AmiException
    );
    solver.set_absolute_tolerance_steady_state(tol);
    ASSERT_EQ(solver.get_absolute_tolerance_steady_state(), tol);
}

TEST_F(SolverTest, SteadyStateToleranceFactor) {
    CVodeSolver s;
    // test with unset steadystate tolerances
    ASSERT_DOUBLE_EQ(
        s.get_relative_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_DOUBLE_EQ(
        s.get_absolute_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_absolute_tolerance()
    );
    ASSERT_DOUBLE_EQ(
        s.get_relative_tolerance_steady_state_sensi(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_DOUBLE_EQ(
        s.get_absolute_tolerance_steady_state(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_absolute_tolerance()
    );

    // test with changed steadystate tolerance factor
    s.set_steady_state_tolerance_factor(5);
    ASSERT_DOUBLE_EQ(
        s.get_relative_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_DOUBLE_EQ(
        s.get_absolute_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_absolute_tolerance()
    );
    s.set_steady_state_sensi_tolerance_factor(5);
    ASSERT_DOUBLE_EQ(
        s.get_relative_tolerance_steady_state_sensi(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_DOUBLE_EQ(
        s.get_absolute_tolerance_steady_state(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_absolute_tolerance()
    );

    // test with steadystate tolerance override tolerance factor
    s.set_relative_tolerance_steady_state(2);
    ASSERT_NE(
        s.get_relative_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_EQ(s.get_relative_tolerance_steady_state(), 2);
    s.set_absolute_tolerance_steady_state(3);
    ASSERT_NE(
        s.get_absolute_tolerance_steady_state(),
        s.get_steady_state_tolerance_factor() * s.get_absolute_tolerance()
    );
    ASSERT_EQ(s.get_absolute_tolerance_steady_state(), 3);
    s.set_relative_tolerance_steady_state_sensi(4);
    ASSERT_NE(
        s.get_relative_tolerance_steady_state_sensi(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_relative_tolerance()
    );
    ASSERT_EQ(s.get_relative_tolerance_steady_state_sensi(), 4);
    s.set_absolute_tolerance_steady_state_sensi(5);
    ASSERT_NE(
        s.get_absolute_tolerance_steady_state_sensi(),
        s.get_steady_state_sensi_tolerance_factor() * s.get_absolute_tolerance()
    );
    ASSERT_EQ(s.get_absolute_tolerance_steady_state_sensi(), 5);
}

TEST_F(SolverTest, ToleranceValidation) {
    using Setter = void (Solver::*)(double);
    using Getter = double (Solver::*)() const;
    auto const nan = std::numeric_limits<double>::quiet_NaN();
    auto const inf = std::numeric_limits<double>::infinity();

    CVodeSolver s;
    s.set_relative_tolerance(1e-5);
    s.set_absolute_tolerance(1e-9);

    // finite values only
    for (Setter setter :
         {&Solver::set_relative_tolerance, &Solver::set_absolute_tolerance,
          &Solver::set_steady_state_tolerance_factor,
          &Solver::set_steady_state_sensi_tolerance_factor}) {
        ASSERT_THROW((s.*setter)(nan), AmiException);
        ASSERT_THROW((s.*setter)(inf), AmiException);
        ASSERT_THROW((s.*setter)(-1.0), AmiException);
    }

    // finite values or NaN (not set)
    struct Derived {
        Setter set;
        Getter get;
        Getter get_raw;
        double expected_if_unset;
    };
    for (auto const& [set, get, get_raw, expected_if_unset] :
         std::initializer_list<Derived>{
             {&Solver::set_relative_tolerance_fsa,
              &Solver::get_relative_tolerance_fsa,
              &Solver::get_relative_tolerance_fsa_raw, 1e-5},
             {&Solver::set_absolute_tolerance_fsa,
              &Solver::get_absolute_tolerance_fsa,
              &Solver::get_absolute_tolerance_fsa_raw, 1e-9},
             {&Solver::set_relative_tolerance_b,
              &Solver::get_relative_tolerance_b,
              &Solver::get_relative_tolerance_b_raw, 1e-5},
             {&Solver::set_absolute_tolerance_b,
              &Solver::get_absolute_tolerance_b,
              &Solver::get_absolute_tolerance_b_raw, 1e-9},
             {&Solver::set_relative_tolerance_steady_state,
              &Solver::get_relative_tolerance_steady_state,
              &Solver::get_relative_tolerance_steady_state_raw,
              1e-5 * s.get_steady_state_tolerance_factor()},
             {&Solver::set_absolute_tolerance_steady_state,
              &Solver::get_absolute_tolerance_steady_state,
              &Solver::get_absolute_tolerance_steady_state_raw,
              1e-9 * s.get_steady_state_tolerance_factor()},
             {&Solver::set_relative_tolerance_steady_state_sensi,
              &Solver::get_relative_tolerance_steady_state_sensi,
              &Solver::get_relative_tolerance_steady_state_sensi_raw,
              1e-5 * s.get_steady_state_sensi_tolerance_factor()},
             {&Solver::set_absolute_tolerance_steady_state_sensi,
              &Solver::get_absolute_tolerance_steady_state_sensi,
              &Solver::get_absolute_tolerance_steady_state_sensi_raw,
              1e-9 * s.get_steady_state_sensi_tolerance_factor()},
         }) {
        ASSERT_TRUE(std::isnan((s.*get_raw)()));
        ASSERT_DOUBLE_EQ((s.*get)(), expected_if_unset);

        ASSERT_THROW((s.*set)(inf), AmiException);
        ASSERT_THROW((s.*set)(-1.0), AmiException);

        (s.*set)(0.5);
        ASSERT_EQ((s.*get)(), 0.5);
        ASSERT_EQ((s.*get_raw)(), 0.5);

        (s.*set)(nan);
        ASSERT_TRUE(std::isnan((s.*get_raw)()));
        ASSERT_DOUBLE_EQ((s.*get)(), expected_if_unset);
    }

    // non-negative values, including infinity
    for (auto const& [set, get] :
         std::initializer_list<std::pair<Setter, Getter>>{
             {&Solver::set_relative_tolerance_quadratures,
              &Solver::get_relative_tolerance_quadratures},
             {&Solver::set_absolute_tolerance_quadratures,
              &Solver::get_absolute_tolerance_quadratures},
         }) {
        ASSERT_THROW((s.*set)(nan), AmiException);
        ASSERT_THROW((s.*set)(-1.0), AmiException);
        (s.*set)(inf);
        ASSERT_EQ((s.*get)(), inf);
    }
}

TEST_F(SolverTest, EqualityOfUnsetTolerances) {
    CVodeSolver a;
    ASSERT_TRUE(a == *std::unique_ptr<Solver>(a.clone()));

    // setting a tolerance explicitly to its current derived value changes
    // its behavior when the forward tolerance changes
    CVodeSolver b;
    b.set_relative_tolerance_steady_state(
        a.get_relative_tolerance_steady_state()
    );
    ASSERT_FALSE(a == b);
    b.set_relative_tolerance_steady_state(std::nan(""));
    ASSERT_TRUE(a == b);

    b.set_steady_state_tolerance_factor(
        2 * a.get_steady_state_tolerance_factor()
    );
    ASSERT_FALSE(a == b);
}

class AmiVectorTest : public ::testing::Test {
  protected:
    std::vector<double> vec1{1, 2, 4, 3};
    std::vector<double> vec2{4, 1, 2, 3};
    std::vector<double> vec3{4, 4, 2, 1};
};

TEST_F(AmiVectorTest, Vector) {
    sundials::Context sunctx;
    AmiVector av(vec1, sunctx);
    N_Vector nvec = av.get_nvector();
    AmiVector av2(nvec);
    ASSERT_NE(av.data(), av2.data());

    for (int i = 0; i < av.size(); ++i) {
        ASSERT_EQ(av.at(i), NV_Ith_S(nvec, i));
        ASSERT_EQ(av.at(i), av2.at(i));
    }

    std::stringstream ss;
    ss << av;
    ASSERT_EQ(ss.str(), "[1, 2, 4, 3]");
}

TEST_F(AmiVectorTest, AssignEmpty) {
    sundials::Context sunctx;
    AmiVector av(vec1, sunctx);
    av = AmiVector();
    ASSERT_EQ(av.size(), 0);
    ASSERT_EQ(av.get_nvector(), nullptr);
}

static_assert(std::is_nothrow_move_constructible_v<SimulationState>);
static_assert(std::is_nothrow_move_assignable_v<SimulationState>);

TEST_F(AmiVectorTest, Move) {
    sundials::Context sunctx;
    AmiVector av(vec1, sunctx);
    auto const* const data = av.data();

    AmiVector moved(std::move(av));
    ASSERT_EQ(moved.data(), data);
    ASSERT_EQ(N_VGetArrayPointer(moved.get_nvector()), moved.data());
    ASSERT_EQ(N_VGetLength(moved.get_nvector()), moved.size());
    ASSERT_EQ(av.get_nvector(), nullptr);

    AmiVector target(vec2, sunctx);
    target = std::move(moved);
    ASSERT_EQ(target.data(), data);
    ASSERT_EQ(N_VGetArrayPointer(target.get_nvector()), target.data());
    ASSERT_EQ(moved.get_nvector(), nullptr);
    ASSERT_EQ(target.at(2), 4);

    // moved-from object can be reassigned
    moved = target;
    ASSERT_EQ(N_VGetArrayPointer(moved.get_nvector()), moved.data());
    ASSERT_EQ(moved.at(2), 4);
}

TEST_F(AmiVectorTest, VectorArrayMove) {
    sundials::Context sunctx;
    AmiVectorArray ava(4, 3, sunctx);
    ava.data(1)[2] = 42.0;
    auto const* const data1 = ava.data(1);
    N_Vector const nvec1 = ava.get_nvector(1);

    AmiVectorArray moved(std::move(ava));
    ASSERT_EQ(moved.data(1), data1);
    ASSERT_EQ(moved.get_nvector(1), nvec1);

    AmiVectorArray target(2, 1, sunctx);
    target = std::move(moved);
    ASSERT_EQ(target.size(), 3);
    ASSERT_EQ(target.data(1), data1);
    ASSERT_EQ(target.data(1)[2], 42.0);
    for (int i = 0; i < target.size(); ++i) {
        ASSERT_EQ(N_VGetArrayPointer(target.get_nvector(i)), target.data(i));
        ASSERT_EQ(target.get_nvector_array()[i], target[i].get_nvector());
    }
}

TEST_F(AmiVectorTest, VectorArray) {
    sundials::Context sunctx;
    AmiVectorArray ava(4, 3, sunctx);
    AmiVector av1(vec1, sunctx), av2(vec2, sunctx), av3(vec3, sunctx);
    std::vector<AmiVector> avs{av1, av2, av3};
    for (int i = 0; i < ava.size(); ++i)
        ava[i] = avs.at(i);

    std::vector<double> badLengthVector(13, 0.0);
    std::vector<double> flattened(12, 0.0);

    ASSERT_THROW(ava.flatten_to_vector(badLengthVector), AmiException);
    ava.flatten_to_vector(flattened);
    for (int i = 0; i < ava.size(); ++i) {
        AmiVector const av = ava[i];
        for (int j = 0; j < av.size(); ++j)
            ASSERT_EQ(flattened.at(i * av.size() + j), av.at(j));
    }

    std::stringstream ss;
    ss << ava;
    ASSERT_EQ(ss.str(), "[[1, 2, 4, 3], [4, 1, 2, 3], [4, 4, 2, 1]]");
}

class SunMatrixWrapperTest : public ::testing::Test {
  protected:
    void SetUp() override {
        A.set_data(0, 0, 0.69);
        A.set_data(1, 0, 0.32);
        A.set_data(2, 0, 0.95);
        A.set_data(0, 1, 0.03);
        A.set_data(1, 1, 0.44);
        A.set_data(2, 1, 0.38);

        B.set_indexptr(0, 0);
        B.set_indexptr(1, 2);
        B.set_indexptr(2, 4);
        B.set_indexptr(3, 5);
        B.set_indexptr(4, 7);
        B.set_data(0, 3);
        B.set_data(1, 1);
        B.set_data(2, 3);
        B.set_data(3, 7);
        B.set_data(4, 1);
        B.set_data(5, 2);
        B.set_data(6, 9);
        B.set_indexval(0, 1);
        B.set_indexval(1, 3);
        B.set_indexval(2, 0);
        B.set_indexval(3, 2);
        B.set_indexval(4, 0);
        B.set_indexval(5, 1);
        B.set_indexval(6, 3);
    }

    sundials::Context sunctx;
    // inputs
    std::vector<double> a{0.82, 0.91, 0.13};
    std::vector<double> b{0.77, 0.80};
    SUNMatrixWrapper A = SUNMatrixWrapper(3, 2, sunctx);
    SUNMatrixWrapper B = SUNMatrixWrapper(4, 4, 7, CSC_MAT, sunctx);
    // result
    std::vector<double> d{1.3753, 1.5084, 1.1655};
};

TEST_F(SunMatrixWrapperTest, SparseMultiply) {

    auto A_sparse = SUNMatrixWrapper(A, 0.0, CSC_MAT);
    auto c(a); // copy c
    A_sparse.multiply(c, b);
    checkEqualArray(d, c, TEST_ATOL, TEST_RTOL, "multiply");

    // c = a + alpha * A b
    c = a;
    A_sparse.multiply(c, b, -2.0);
    std::vector<double> d_alpha(a.size());
    for (std::size_t i = 0; i < a.size(); ++i)
        d_alpha[i] = a[i] - 2.0 * (d[i] - a[i]);
    checkEqualArray(d_alpha, c, TEST_ATOL, TEST_RTOL, "multiply alpha");

    auto A_csr = SUNMatrixWrapper(A, 0.0, CSR_MAT);
    c = a;
    A_csr.multiply(c, b);
    checkEqualArray(d, c, TEST_ATOL, TEST_RTOL, "multiply CSR");
}

TEST_F(SunMatrixWrapperTest, SparseMultiplyEmpty) {
    // Ensure empty Matrix vector multiplication succeeds
    sundials::Context sunctx;
    auto A_sparse = SUNMatrixWrapper(1, 1, 0, CSR_MAT, sunctx);
    std::vector<double> b{0.1};
    std::vector<double> c{0.1};
    A_sparse.multiply(c, b);
    ASSERT_TRUE(c[0] == 0.1);

    A_sparse = SUNMatrixWrapper(1, 1, 0, CSC_MAT, sunctx);
    A_sparse.multiply(c, b);
    ASSERT_TRUE(c[0] == 0.1);
}

TEST_F(SunMatrixWrapperTest, DenseMultiply) {
    auto c(a); // copy c
    A.multiply(c, b);
    checkEqualArray(d, c, TEST_ATOL, TEST_RTOL, "multiply");
}

TEST_F(SunMatrixWrapperTest, TransposeMultiply) {
    auto A_sparse = SUNMatrixWrapper(A, 0.0, CSC_MAT);

    // c = b + A^T a
    auto c(b);
    A_sparse.transpose_multiply(c, a);
    checkEqualArray({1.7505, 1.2744}, c, TEST_ATOL, TEST_RTOL, "all columns");

    // c = b[::-1] + A[:, {1, 0}]^T a
    std::vector<double> c_reordered{b[1], b[0]};
    std::vector<int> const cols{1, 0};
    A_sparse.transpose_multiply(c_reordered, a, cols);
    checkEqualArray(
        {1.2744, 1.7505}, c_reordered, TEST_ATOL, TEST_RTOL, "columns"
    );

    // all entries are used, also where the vector is zero: the infinite
    // entry in the last row of the first column gives a non-finite result
    A_sparse.set_data(2, std::numeric_limits<double>::infinity());
    std::vector<double> c_nan{0.0, 0.0};
    std::vector<double> const a_zero{0.82, 0.91, 0.0};
    A_sparse.transpose_multiply(c_nan, a_zero);
    ASSERT_TRUE(std::isnan(c_nan[0]));
    ASSERT_NEAR(0.03 * 0.82 + 0.44 * 0.91, c_nan[1], TEST_ATOL);

    // rows that are not used are left out, whatever the vector is there
    std::vector<char> const use_rows{1, 1, 0};
    for (auto const& vec : {a_zero, a}) {
        std::vector<double> c_used{0.0, 0.0};
        A_sparse.transpose_multiply(c_used, vec, {}, use_rows);
        checkEqualArray(
            {0.69 * 0.82 + 0.32 * 0.91, 0.03 * 0.82 + 0.44 * 0.91}, c_used,
            TEST_ATOL, TEST_RTOL, "unused rows left out"
        );
    }

    // dense matrices are not supported
    ASSERT_THROW(A.transpose_multiply(c, a), std::domain_error);
}

/**
 * @brief Dense column-major representation of a matrix
 */
static std::vector<double> to_dense(SUNMatrixWrapper const& A) {
    auto const nrows = gsl::narrow<std::size_t>(A.rows());
    auto const ncols = gsl::narrow<std::size_t>(A.columns());
    std::vector<double> dense(nrows * ncols, 0.0);
    std::vector<double> unit(ncols, 0.0);
    for (std::size_t j = 0; j < ncols; ++j) {
        unit[j] = 1.0;
        A.multiply(gsl::make_span(dense).subspan(j * nrows, nrows), unit);
        unit[j] = 0.0;
    }
    return dense;
}

/**
 * @brief Sparse matrix in the given format from a dense column-major matrix
 */
static SUNMatrixWrapper to_sparse(
    std::vector<double> const& dense, sunindextype nrows, sunindextype ncols,
    int sparsetype, SUNContext sunctx
) {
    SUNMatrixWrapper D(nrows, ncols, sunctx);
    for (sunindextype j = 0; j < ncols; ++j)
        for (sunindextype i = 0; i < nrows; ++i)
            D.set_data(i, j, dense[i + j * nrows]);
    return SUNMatrixWrapper(D, 0.0, sparsetype);
}

TEST_F(SunMatrixWrapperTest, SparseMultiplyAndAdd) {
    auto const n = B.rows();
    auto const b = to_dense(B);
    // another pattern: B with its first row and last column removed
    auto e = b;
    for (sunindextype j = 0; j < n; ++j) {
        e[0 + j * n] = 0.0;
        e[j + (n - 1) * n] = 0.0;
    }
    auto dense_product = [n](auto const& x, auto const& y) {
        std::vector<double> z(n * n, 0.0);
        for (sunindextype j = 0; j < n; ++j)
            for (sunindextype k = 0; k < n; ++k)
                for (sunindextype i = 0; i < n; ++i)
                    z[i + j * n] += x[i + k * n] * y[k + j * n];
        return z;
    };
    auto const bb = dense_product(b, b);
    auto const eb = dense_product(e, b);
    std::vector<double> sum(n * n);
    for (sunindextype i = 0; i < n * n; ++i)
        sum[i] = 2.0 * b[i] - eb[i];

    for (int sparsetype : {CSC_MAT, CSR_MAT}) {
        auto const name = std::string(sparsetype == CSC_MAT ? "CSC" : "CSR");
        auto Bs = to_sparse(b, n, n, sparsetype, sunctx);
        auto Es = to_sparse(e, n, n, sparsetype, sunctx);
        // outputs without capacity; reused with different patterns
        SUNMatrixWrapper C(n, n, 0, sparsetype, sunctx);
        SUNMatrixWrapper D(n, n, 0, sparsetype, sunctx);

        Bs.sparse_multiply(C, Bs);
        checkEqualArray(bb, to_dense(C), TEST_ATOL, TEST_RTOL, name + " B*B");
        Es.sparse_multiply(C, Bs);
        checkEqualArray(eb, to_dense(C), TEST_ATOL, TEST_RTOL, name + " E*B");
        Bs.sparse_multiply(C, Bs);
        checkEqualArray(bb, to_dense(C), TEST_ATOL, TEST_RTOL, name + " B*B");

        Es.sparse_multiply(C, Bs);
        D.sparse_add(Bs, 2.0, C, -1.0);
        checkEqualArray(sum, to_dense(D), TEST_ATOL, TEST_RTOL, name + " add");
        D.sparse_add(Bs, 1.0, Es, 0.0);
        checkEqualArray(b, to_dense(D), TEST_ATOL, TEST_RTOL, name + " add");
    }
}

TEST_F(SunMatrixWrapperTest, AddToDense) {
    // 3 x 4 matrix (column-major) with an empty column
    sunindextype const nrows = 3;
    sunindextype const ncols = 4;
    std::vector<double> const d{
        3.0, 0.0, 1.0, // column 0
        0.0, 0.0, 0.0, // column 1
        0.0, 7.0, 2.0, // column 2
        5.0, 0.0, 0.0, // column 3
    };
    for (int sparsetype : {CSC_MAT, CSR_MAT}) {
        auto const name = std::string(sparsetype == CSC_MAT ? "CSC" : "CSR");
        auto const Ds = to_sparse(d, nrows, ncols, sparsetype, sunctx);

        // dense += D
        std::vector<double> dense(nrows * ncols, 1.0);
        Ds.add_to_dense(dense);
        auto expected = d;
        for (auto& value : expected)
            value += 1.0;
        checkEqualArray(expected, dense, TEST_ATOL, TEST_RTOL, name);

        // dense[:, {1, -, 0, -}] += D: columns 0 and 2 to columns 1 and 0
        std::vector<int> const column_map{1, -1, 0, -1};
        std::vector<double> mapped(nrows * 2, 0.0);
        Ds.add_to_dense(mapped, column_map);
        std::vector<double> expected_mapped(nrows * 2);
        for (sunindextype i = 0; i < nrows; ++i) {
            expected_mapped[i] = d[i + 2 * nrows];
            expected_mapped[i + nrows] = d[i];
        }
        checkEqualArray(
            expected_mapped, mapped, TEST_ATOL, TEST_RTOL, name + " mapped"
        );
    }

    // only for sparse matrices
    std::vector<double> dense(A.rows() * A.columns(), 0.0);
    EXPECT_THROW(A.add_to_dense(dense), std::domain_error);
}

TEST_F(SunMatrixWrapperTest, ZeroResetsNonzeros) {
    // a product without entries, after one with entries in the same matrix
    SUNMatrixWrapper C(4, 4, 0, CSC_MAT, sunctx);
    SUNMatrixWrapper const empty(4, 4, 0, CSC_MAT, sunctx);
    B.sparse_multiply(C, B);
    ASSERT_GT(C.num_nonzeros(), 0);
    B.sparse_multiply(C, empty);
    EXPECT_EQ(C.num_nonzeros(), 0);
    std::vector<double> dense(16, 1.0);
    C.add_to_dense(dense);
    EXPECT_EQ(dense, std::vector<double>(16, 1.0));

    ASSERT_EQ(B.num_nonzeros(), 7);
    B.zero();
    EXPECT_EQ(B.num_nonzeros(), 0);
}

TEST_F(SunMatrixWrapperTest, CopiesKeepNonzeros) {
    ASSERT_EQ(B.num_nonzeros(), 7);

    SUNMatrixWrapper copy(B);
    EXPECT_EQ(copy.num_nonzeros(), 7);

    SUNMatrixWrapper assigned(4, 4, 0, CSC_MAT, sunctx);
    assigned = B;
    EXPECT_EQ(assigned.num_nonzeros(), 7);

    SUNMatrixWrapper moved(std::move(copy));
    EXPECT_EQ(moved.num_nonzeros(), 7);

    SUNMatrixWrapper empty(4, 4, 0, CSC_MAT, sunctx);
    assigned = empty;
    EXPECT_EQ(assigned.num_nonzeros(), 0);

    // not owning the matrix
    SUNMatrixWrapper const view(B.get());
    EXPECT_EQ(view.num_nonzeros(), 7);
}

TEST_F(SunMatrixWrapperTest, StdVectorCtor) {
    sundials::Context sunctx;
    auto b_amivector = AmiVector(b, sunctx);
    auto a_amivector = AmiVector(a, sunctx);
}

TEST_F(SunMatrixWrapperTest, TransformThrows) {
    sundials::Context sunctx;
    ASSERT_THROW(SUNMatrixWrapper(A, 0.0, 13), std::invalid_argument);
    auto A_sparse = SUNMatrixWrapper(A, 0.0, CSR_MAT);
    ASSERT_THROW(
        SUNMatrixWrapper(A_sparse, 0.0, CSR_MAT), std::invalid_argument
    );
}

TEST_F(SunMatrixWrapperTest, BlockTranspose) {
    sundials::Context sunctx;
    SUNMatrixWrapper B_sparse(4, 4, 7, CSR_MAT, sunctx);
    ASSERT_THROW(B.transpose(B_sparse, 1.0, 4), std::domain_error);

    B_sparse = SUNMatrixWrapper(4, 4, 7, CSC_MAT, sunctx);
    B.transpose(B_sparse, -1.0, 2);
    ASSERT_EQ(B_sparse.num_nonzeros(), 7);
    for (int idx = 0; idx < 7; idx++) {
        ASSERT_EQ(
            SM_INDEXVALS_S(B.get())[idx], SM_INDEXVALS_S(B_sparse.get())[idx]
        );
        if (idx == 1) {
            ASSERT_EQ(SM_DATA_S(B.get())[idx], -SM_DATA_S(B_sparse.get())[3]);
        } else if (idx == 3) {
            ASSERT_EQ(SM_DATA_S(B.get())[idx], -SM_DATA_S(B_sparse.get())[1]);
        } else {
            ASSERT_EQ(SM_DATA_S(B.get())[idx], -SM_DATA_S(B_sparse.get())[idx]);
        }
    }
    for (int icol = 0; icol <= 4; icol++)
        ASSERT_EQ(
            SM_INDEXPTRS_S(B.get())[icol], SM_INDEXPTRS_S(B_sparse.get())[icol]
        );
}

TEST_F(SunMatrixWrapperTest, TestPrint) {
    std::stringstream ss;
    ss << A;
    EXPECT_EQ(ss.str(), "[[0.69, 0.03], [0.32, 0.44], [0.95, 0.38]]");
    ss.str("");
    ss << B;
    EXPECT_EQ(
        ss.str(), "[[0, 3, 1, 0], [3, 0, 0, 2], [0, 7, 0, 0], [1, 0, 0, 9]]"
    );
}

TEST_F(SunMatrixWrapperTest, SetIndexvalsAfterGrowth) {
    // The sequence of `Model::fdJydy`: the static sparsity pattern is set in
    //  every pass, and adding a matrix with other nonzero entries extends it.
    std::array<sunindextype, 2> const indexptrs{0, 1};
    std::array<sunindextype, 1> const indexvals{1};
    SUNMatrixWrapper S(1, 2, 1, CSR_MAT, sunctx);

    SUNMatrixWrapper D(1, 2, sunctx);
    D.set_data(0, 0, 2.0);
    auto D_sparse = SUNMatrixWrapper(D, 0.0, CSR_MAT);

    for (int pass = 0; pass < 2; ++pass) {
        S.zero();
        S.set_indexptrs(gsl::make_span(indexptrs));
        S.set_indexvals(gsl::make_span(indexvals));
        ASSERT_EQ(S.num_nonzeros(), 1);
        EXPECT_EQ(S.get_indexval(0), 1);
        S.set_data(0, 1.0);

        ASSERT_EQ(SUNMatScaleAdd(1.0, S, D_sparse), SUN_SUCCESS);
        S.refresh();
        // there is storage for more entries than the static pattern has
        ASSERT_GT(S.capacity(), gsl::narrow<sunindextype>(indexvals.size()));
        ASSERT_EQ(S.num_nonzeros(), 2);
        EXPECT_EQ(S.get_indexval(0), 0);
        EXPECT_EQ(S.get_indexval(1), 1);
        EXPECT_EQ(S.get_data(0), 2.0);
        EXPECT_EQ(S.get_data(1), 1.0);
    }
}

TEST_F(SunMatrixWrapperTest, SetIndexvalsLength) {
    // Only the index values of the nonzero entries are set, the others are
    //  ignored, e.g., the padding of index values that are stored in a
    //  common array for several matrices.
    std::array<sunindextype, 2> const indexptrs{0, 1};
    std::array<sunindextype, 3> const indexvals_padded{2, 0, 0};
    SUNMatrixWrapper S(1, 3, 1, CSR_MAT, sunctx);
    S.set_indexptrs(gsl::make_span(indexptrs));
    S.set_indexvals(gsl::make_span(indexvals_padded));
    EXPECT_EQ(S.get_indexval(0), 2);

    // an index value is required for every nonzero entry
    std::array<sunindextype, 2> const indexptrs_two{0, 2};
    SUNMatrixWrapper T(1, 3, 2, CSR_MAT, sunctx);
    T.set_indexptrs(gsl::make_span(indexptrs_two));
    EXPECT_THROW(
        T.set_indexvals(gsl::make_span(indexvals_padded).first(1)),
        std::invalid_argument
    );
}

TEST_F(SunMatrixWrapperTest, SparseAddKeepsCapacity) {
    // Summands whose patterns partially overlap, also in the last row and
    //  in the last column.
    sunindextype const n = 4;
    std::vector<double> a(n * n, 0.0);
    std::vector<double> e(n * n, 0.0);
    a[0 + 0 * n] = 1.0;
    a[0 + 3 * n] = 2.0;
    a[1 + 3 * n] = 3.0;
    a[3 + 0 * n] = 4.0;
    a[3 + 1 * n] = 5.0;
    e[1 + 3 * n] = 6.0;
    e[2 + 3 * n] = 7.0;
    e[3 + 1 * n] = 8.0;
    e[3 + 2 * n] = 9.0;
    std::vector<double> sum(n * n);
    for (sunindextype i = 0; i < n * n; ++i)
        sum[i] = a[i] + 2.0 * e[i];

    for (int sparsetype : {CSC_MAT, CSR_MAT}) {
        auto const name = std::string(sparsetype == CSC_MAT ? "CSC" : "CSR");
        auto As = to_sparse(a, n, n, sparsetype, sunctx);
        auto Es = to_sparse(e, n, n, sparsetype, sunctx);
        // output without capacity, like the Jacobian of the linear solver
        SUNMatrixWrapper C(n, n, 0, sparsetype, sunctx);
        for (int call = 0; call < 3; ++call) {
            C.sparse_add(As, 1.0, Es, 2.0);
            checkEqualArray(
                sum, to_dense(C), TEST_ATOL, TEST_RTOL, name + " add"
            );
            EXPECT_EQ(C.num_nonzeros(), 7);
            // no storage beyond the entries of the sum, which would not be
            //  initialized
            EXPECT_EQ(C.capacity(), C.num_nonzeros());
        }
    }
}

TEST(UnravelIndex, UnravelIndex) {
    EXPECT_EQ(unravel_index(0, 2), std::make_pair((size_t)0, (size_t)0));
    EXPECT_EQ(unravel_index(1, 2), std::make_pair((size_t)0, (size_t)1));
    EXPECT_EQ(unravel_index(2, 2), std::make_pair((size_t)1, (size_t)0));
    EXPECT_EQ(unravel_index(3, 2), std::make_pair((size_t)1, (size_t)1));
    EXPECT_EQ(unravel_index(4, 2), std::make_pair((size_t)2, (size_t)0));
    EXPECT_EQ(unravel_index(5, 2), std::make_pair((size_t)2, (size_t)1));
    EXPECT_EQ(unravel_index(6, 2), std::make_pair((size_t)3, (size_t)0));
}

TEST(UnravelIndex, UnravelIndexSunMatDense) {
    sundials::Context sunctx;
    SUNMatrixWrapper A = SUNMatrixWrapper(3, 2, sunctx);

    A.set_data(0, 0, 0);
    A.set_data(1, 0, 1);
    A.set_data(2, 0, 2);
    A.set_data(0, 1, 3);
    A.set_data(1, 1, 4);
    A.set_data(2, 1, 5);

    for (int i = 0; i < 6; ++i) {
        auto idx = unravel_index(i, A);
        EXPECT_EQ(A.get_data(idx.first, idx.second), i);
    }
}

TEST(UnravelIndex, UnravelIndexSunMatSparse) {
    sundials::Context sunctx;
    SUNMatrixWrapper D = SUNMatrixWrapper(4, 2, sunctx);

    // [0, 3]
    // [0, 0]
    // [1, 0]
    // [2, 0]
    // data [1, 2, 3]
    // colptrs [0, 2, 3]
    // rowidxs [2, 3, 0]
    D.set_data(0, 0, 0);
    D.set_data(1, 0, 0);
    D.set_data(2, 0, 1);
    D.set_data(3, 0, 2);
    D.set_data(0, 1, 3);
    D.set_data(1, 1, 0);
    D.set_data(2, 1, 0);
    D.set_data(3, 1, 0);

    auto S = SUNSparseFromDenseMatrix(D, 1e-15, CSC_MAT);

    EXPECT_EQ(
        unravel_index(0, S), std::make_pair((sunindextype)2, (sunindextype)0)
    );
    EXPECT_EQ(
        unravel_index(1, S), std::make_pair((sunindextype)3, (sunindextype)0)
    );
    EXPECT_EQ(
        unravel_index(2, S), std::make_pair((sunindextype)0, (sunindextype)1)
    );

    SUNMatDestroy(S);

    // compressed rows: data [3, 1, 2]
    auto R = SUNSparseFromDenseMatrix(D, 1e-15, CSR_MAT);
    EXPECT_EQ(
        unravel_index(0, R), std::make_pair((sunindextype)0, (sunindextype)1)
    );
    EXPECT_EQ(
        unravel_index(1, R), std::make_pair((sunindextype)2, (sunindextype)0)
    );
    EXPECT_EQ(
        unravel_index(2, R), std::make_pair((sunindextype)3, (sunindextype)0)
    );

    SUNMatDestroy(R);
}

TEST(UnravelIndex, UnravelIndexSunMatSparseMissingIndices) {
    sundials::Context sunctx;
    // Sparse matrix without any indices set
    SUNMatrixWrapper mat = SUNMatrixWrapper(2, 3, 2, CSC_MAT, sunctx);
    EXPECT_EQ(
        unravel_index(0, mat),
        std::make_pair((sunindextype)-1, (sunindextype)-1)
    );
    EXPECT_EQ(
        unravel_index(1, mat),
        std::make_pair((sunindextype)-1, (sunindextype)-1)
    );
}

TEST(ReturnCodeToStr, ReturnCodeToStr) {
    EXPECT_EQ("AMICI_SUCCESS", simulation_status_to_str(AMICI_SUCCESS));
    EXPECT_EQ(
        "AMICI_UNRECOVERABLE_ERROR",
        simulation_status_to_str(AMICI_UNRECOVERABLE_ERROR)
    );
}

TEST(SpanEqual, SpanEqual) {
    std::vector<realtype> a{1, 2, 3};
    std::vector<realtype> b{1, 2, NAN};

    EXPECT_TRUE(is_equal(a, a));
    EXPECT_TRUE(is_equal(b, b));
    EXPECT_FALSE(is_equal(a, b));
}

TEST(CpuTimer, CpuTimer) {
    amici::CpuTimer timer;
    auto elapsed = timer.elapsed_seconds();
    EXPECT_LE(0.0, elapsed);
    EXPECT_GT(1.0, elapsed);

    elapsed = timer.elapsed_milliseconds();
    EXPECT_LT(0.0, elapsed);
    EXPECT_GT(1000.0, elapsed);
}

TEST(CpuTimer, IgnoresOtherThreads) {
    if (!amici::CpuTimer::uses_thread_clock)
        GTEST_SKIP() << "No precise per-thread CPU clock on this platform";

    amici::CpuTimer timer;
    // Burn CPU time in another thread while this thread sleeps.
    std::thread busy([]() {
        amici::CpuTimer busy_timer;
        volatile double x = 0.0;
        while (busy_timer.elapsed_seconds() < 0.2)
            x = x + 1.0;
    });
    busy.join();

    EXPECT_GT(0.1, timer.elapsed_seconds());
}

TEST(Logger, LimitsRepeatedMessages) {
    constexpr int n_max = Logger::max_repeated_messages;
    Logger logger;
    for (int i = 0; i < n_max + 5; ++i) {
        logger.log_with_subject(
            LogSeverity::warning, "AMICI:NaN", "xdot[0]", "msg %d", i
        );
        // different subject, same identifier
        logger.log_with_subject(
            LogSeverity::warning, "AMICI:NaN", "xdot[1]", "other %d", i
        );
        // no subject
        logger.log(LogSeverity::debug, "SOME_ID", "debug %d", i);
    }
    // errors are never suppressed
    for (int i = 0; i < n_max + 5; ++i) {
        logger.log(LogSeverity::error, "SOME_ERROR", "error %d", i);
    }

    // per key: n_max messages + 1 summary
    ASSERT_EQ(logger.items.size(), std::size_t{3 * (n_max + 1) + n_max + 5});
    auto count = [&logger](std::string const& prefix) {
        return std::ranges::count_if(logger.items, [&](LogItem const& item) {
            return item.message.starts_with(prefix);
        });
    };
    EXPECT_EQ(count("msg "), n_max);
    EXPECT_EQ(count("other "), n_max);
    EXPECT_EQ(count("debug "), n_max);
    EXPECT_EQ(count("error "), n_max + 5);

    // order is kept; the summary item is updated in place
    EXPECT_EQ(logger.items[0].message, "msg 0");
    EXPECT_EQ(logger.items[1].message, "other 0");
    EXPECT_EQ(logger.items[2].message, "debug 0");
    auto const& summary = logger.items[3 * n_max];
    EXPECT_EQ(summary.identifier, "AMICI:NaN");
    EXPECT_EQ(summary.severity, LogSeverity::warning);
    EXPECT_EQ(
        summary.message, "5 similar message(s) suppressed. Last one: msg "
                             + std::to_string(n_max + 4)
    );
    auto const& debug_summary = logger.items[3 * n_max + 2];
    EXPECT_EQ(debug_summary.identifier, "SOME_ID");
    EXPECT_EQ(debug_summary.severity, LogSeverity::debug);
    EXPECT_EQ(
        debug_summary.message,
        "5 similar message(s) suppressed. Last one: debug "
            + std::to_string(n_max + 4)
    );
    EXPECT_EQ(
        logger.items.back().message, "error " + std::to_string(n_max + 4)
    );
}

TEST(Logger, LimitsTotalNumberOfMessages) {
    constexpr int n_max = Logger::max_repeated_messages;
    constexpr int n_total = Logger::max_limited_messages;
    Logger logger;
    // a key with a summary item, and one below the per-key limit
    for (int i = 0; i < n_max + 1; ++i) {
        logger.log(LogSeverity::warning, "SUMMARIZED", "summarized %d", i);
    }
    logger.log(LogSeverity::warning, "BELOW_LIMIT", "below limit 0");
    // distinct subjects, each below the per-key limit
    int const n_distinct = n_total - (n_max + 2);
    for (int i = 0; i < n_distinct + 3; ++i) {
        logger.log_with_subject(
            LogSeverity::warning, "AMICI:NaN", std::to_string(i), "msg %d", i
        );
    }
    ASSERT_EQ(logger.items.size(), std::size_t{n_total + 1});
    EXPECT_EQ(
        logger.items[n_total - 1].message,
        "msg " + std::to_string(n_distinct - 1)
    );
    auto const& summary = logger.items[n_total];
    EXPECT_EQ(summary.identifier, Logger::limit_reached_identifier);
    EXPECT_EQ(summary.severity, LogSeverity::warning);

    // the existing summary is still updated
    logger.log(LogSeverity::warning, "SUMMARIZED", "summarized last");
    EXPECT_EQ(
        logger.items[n_max].message,
        "2 similar message(s) suppressed. Last one: summarized last"
    );
    // a key below its limit is subject to the total limit once reached
    logger.log(LogSeverity::warning, "BELOW_LIMIT", "below limit 1");
    // errors and messages of other severities are still stored
    logger.log(LogSeverity::error, "SOME_ERROR", "error");
    logger.log(LogSeverity::debug, "BELOW_LIMIT", "debug");

    ASSERT_EQ(logger.items.size(), std::size_t{n_total + 3});
    EXPECT_EQ(
        logger.items[n_total].message,
        "4 further message(s) suppressed after reaching the limit of "
            + std::to_string(n_total)
            + " messages of this severity. Last one: [BELOW_LIMIT] below "
              "limit 1"
    );
    EXPECT_EQ(logger.items[n_total + 1].message, "error");
    EXPECT_EQ(logger.items[n_total + 2].message, "debug");
    EXPECT_EQ(logger.items[n_total + 2].severity, LogSeverity::debug);
}

} // namespace
