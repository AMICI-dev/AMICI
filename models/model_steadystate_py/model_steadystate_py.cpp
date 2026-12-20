#include <amici/defines.h>
#include <sundials/sundials_types.h>
#include <array>
#include <string_view>

namespace amici::model_model_steadystate_py {

// clang-format off

extern const std::array<std::string_view const, 5> free_parameter_names = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
"p5", // p[4]
};

extern const std::array<std::string_view const, 4> fixed_parameter_names = {
    "k1", // k[0]
"k2", // k[1]
"k3", // k[2]
"k4", // k[3]
};

extern const std::array<std::string_view const, 3> state_names = {
    "x1", // x_rdata[0]
"x2", // x_rdata[1]
"x3", // x_rdata[2]
};

extern const std::array<std::string_view const, 3> state_names_solver = {
    "x1", // x_solver[0]
"x2", // x_solver[1]
"x3", // x_solver[2]
};

extern const std::array<std::string_view const, 3> observable_names = {
    "y0", // y[0]
"y1", // y[1]
"y2", // y[2]
};

extern const std::array<NoiseDistribution const, 3> noise_distributions = {
    NoiseDistribution::normal, // y[0]
NoiseDistribution::normal, // y[1]
NoiseDistribution::normal, // y[2]
};

extern const std::array<NoiseDistribution const, 0> event_noise_distributions = {
    
};

extern const std::array<std::string_view const, 0> expression_names = {
    
};

extern const std::array<std::string_view const, 5> free_parameter_ids = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
"p5", // p[4]
};

extern const std::array<std::string_view const, 4> fixed_parameter_ids = {
    "k1", // k[0]
"k2", // k[1]
"k3", // k[2]
"k4", // k[3]
};

extern const std::array<std::string_view const, 3> state_ids = {
    "x1", // x_rdata[0]
"x2", // x_rdata[1]
"x3", // x_rdata[2]
};

extern const std::array<std::string_view const, 3> state_ids_solver = {
    "x1", // x_solver[0]
"x2", // x_solver[1]
"x3", // x_solver[2]
};

extern const std::array<std::string_view const, 3> observable_ids = {
    "obs_x1", // y[0]
"obs_x2", // y[1]
"obs_x3", // y[2]
};

extern const std::array<std::string_view const, 0> expression_ids = {
    
};

std::array<int, 3> state_idxs_solver = {
    0, 1, 2
};

// sorted in ascending order
extern const std::array<int, 0> output_parameter_idxs = {
    
};

// sorted in ascending order
extern const std::array<int, 0>
    total_cl_sensitivity_idxs = {};

extern const std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_steadystate_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_steadystate_py = {{
    {0},
    {1},
    {2},
}};

extern const std::array<std::array<sunindextype, 2>, 3> dJydy_colptrs_model_steadystate_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 3> dJydy_rowvals_model_steadystate_py = {{
    {0},
    {1},
    {2},
}};

extern const std::array<sunindextype, 4> dxdotdx_explicit_colptrs_model_steadystate_py = {
    0, 3, 6, 9
};

extern const std::array<sunindextype, 9> dxdotdx_explicit_rowvals_model_steadystate_py = {
    0, 1, 2, 0, 1, 2, 0, 1, 2
};

extern const std::array<sunindextype, 6> dxdotdp_explicit_colptrs_model_steadystate_py = {
    0, 2, 5, 7, 10, 11
};

extern const std::array<sunindextype, 11> dxdotdp_explicit_rowvals_model_steadystate_py = {
    0, 1, 0, 1, 2, 0, 1, 0, 1, 2, 0
};

extern const std::array<sunindextype, 4> dydx_colptrs_model_steadystate_py = {
    0, 1, 2, 3
};

extern const std::array<sunindextype, 3> dydx_rowvals_model_steadystate_py = {
    0, 1, 2
};

// clang-format on

} // namespace amici::model_model_steadystate_py
