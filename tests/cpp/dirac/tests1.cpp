#include <testfunctions.h>

#include <amici/generic_model.h>
#include <cstring>

#include <gtest/gtest.h>


TEST(ExampleDirac, Simulation)
{
    amici::simulateVerifyWrite("/model_dirac/nosensi/");
}

TEST(ExampleDirac, SensitivityForward)
{
    amici::simulateVerifyWrite("/model_dirac/sensiforward/");
}

TEST(ExampleDirac, HasAlgebraicStates)
{
    auto model = amici::generic_model::get_model();
    ASSERT_FALSE(model->has_algebraic_states());
}
