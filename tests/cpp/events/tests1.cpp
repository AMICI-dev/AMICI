#include "testfunctions.h"

#include <amici/generic_model.h>
#include <cstring>

#include <gtest/gtest.h>

TEST(ExampleEvents, Default)
{
    amici::simulateWithDefaultOptions();
}

TEST(ExampleEvents, Simulation)
{
    amici::simulateVerifyWrite("/model_events/nosensi/");
}

TEST(ExampleEvents, SensitivityForward)
{
    amici::simulateVerifyWrite("/model_events/sensiforward/");
}
