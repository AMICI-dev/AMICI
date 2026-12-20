#include <amici/defines.h>
#include <sundials/sundials_types.h>
#include <array>
#include <string_view>

namespace amici::model_model_dirac_py {

// clang-format off

extern const std::array<std::string_view const, 4> free_parameter_names = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
};

extern const std::array<std::string_view const, 0> fixed_parameter_names = {
    
};

extern const std::array<std::string_view const, 2> state_names = {
    "x1", // x_rdata[0]
"x2", // x_rdata[1]
};

extern const std::array<std::string_view const, 2> state_names_solver = {
    "x1", // x_solver[0]
"x2", // x_solver[1]
};

extern const std::array<std::string_view const, 1> observable_names = {
    "y0", // y[0]
};

extern const std::array<NoiseDistribution const, 1> noise_distributions = {
    NoiseDistribution::normal, // y[0]
};

extern const std::array<NoiseDistribution const, 0> event_noise_distributions = {
    
};

extern const std::array<std::string_view const, 0> expression_names = {
    
};

extern const std::array<std::string_view const, 4> free_parameter_ids = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
};

extern const std::array<std::string_view const, 0> fixed_parameter_ids = {
    
};

extern const std::array<std::string_view const, 2> state_ids = {
    "x1", // x_rdata[0]
"x2", // x_rdata[1]
};

extern const std::array<std::string_view const, 2> state_ids_solver = {
    "x1", // x_solver[0]
"x2", // x_solver[1]
};

extern const std::array<std::string_view const, 1> observable_ids = {
    "obs_x2", // y[0]
};

extern const std::array<std::string_view const, 0> expression_ids = {
    
};

std::array<int, 2> state_idxs_solver = {
    0, 1
};

// sorted in ascending order
extern const std::array<int, 0> output_parameter_idxs = {
    
};

// sorted in ascending order
extern const std::array<int, 0>
    total_cl_sensitivity_idxs = {};

extern const std::array<std::array<sunindextype, 2>, 1> dJydsigmay_colptrs_model_dirac_py = {{
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 1> dJydsigmay_rowvals_model_dirac_py = {{
    {0},
}};

extern const std::array<std::array<sunindextype, 2>, 1> dJydy_colptrs_model_dirac_py = {{
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 1> dJydy_rowvals_model_dirac_py = {{
    {0},
}};

extern const std::array<sunindextype, 3> dxdotdx_explicit_colptrs_model_dirac_py = {
    0, 2, 3
};

extern const std::array<sunindextype, 3> dxdotdx_explicit_rowvals_model_dirac_py = {
    0, 1, 1
};

extern const std::array<sunindextype, 5> dxdotdp_explicit_colptrs_model_dirac_py = {
    0, 1, 1, 2, 3
};

extern const std::array<sunindextype, 3> dxdotdp_explicit_rowvals_model_dirac_py = {
    0, 1, 1
};

extern const std::array<sunindextype, 2> dydx_colptrs_model_dirac_py = {
    0, 1
};

extern const std::array<sunindextype, 1> dydx_rowvals_model_dirac_py = {
    1
};

// clang-format on

} // namespace amici::model_model_dirac_py
