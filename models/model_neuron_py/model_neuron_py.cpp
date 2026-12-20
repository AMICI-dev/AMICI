#include <amici/defines.h>
#include <sundials/sundials_types.h>
#include <array>
#include <string_view>

namespace amici::model_model_neuron_py {

// clang-format off

extern const std::array<std::string_view const, 4> free_parameter_names = {
    "a", // p[0]
"b", // p[1]
"c", // p[2]
"d", // p[3]
};

extern const std::array<std::string_view const, 2> fixed_parameter_names = {
    "v0", // k[0]
"I0", // k[1]
};

extern const std::array<std::string_view const, 2> state_names = {
    "v", // x_rdata[0]
"u", // x_rdata[1]
};

extern const std::array<std::string_view const, 2> state_names_solver = {
    "v", // x_solver[0]
"u", // x_solver[1]
};

extern const std::array<std::string_view const, 1> observable_names = {
    "v", // y[0]
};

extern const std::array<NoiseDistribution const, 1> noise_distributions = {
    NoiseDistribution::normal, // y[0]
};

extern const std::array<NoiseDistribution const, 1> event_noise_distributions = {
    NoiseDistribution::normal, // z[0]
};

extern const std::array<std::string_view const, 0> expression_names = {
    
};

extern const std::array<std::string_view const, 4> free_parameter_ids = {
    "a", // p[0]
"b", // p[1]
"c", // p[2]
"d", // p[3]
};

extern const std::array<std::string_view const, 2> fixed_parameter_ids = {
    "v0", // k[0]
"I0", // k[1]
};

extern const std::array<std::string_view const, 2> state_ids = {
    "v", // x_rdata[0]
"u", // x_rdata[1]
};

extern const std::array<std::string_view const, 2> state_ids_solver = {
    "v", // x_solver[0]
"u", // x_solver[1]
};

extern const std::array<std::string_view const, 1> observable_ids = {
    "y1", // y[0]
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

extern const std::array<std::array<sunindextype, 2>, 1> dJydsigmay_colptrs_model_neuron_py = {{
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 1> dJydsigmay_rowvals_model_neuron_py = {{
    {0},
}};

extern const std::array<std::array<sunindextype, 2>, 1> dJydy_colptrs_model_neuron_py = {{
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 1> dJydy_rowvals_model_neuron_py = {{
    {0},
}};

extern const std::array<sunindextype, 3> dxdotdx_explicit_colptrs_model_neuron_py = {
    0, 2, 4
};

extern const std::array<sunindextype, 4> dxdotdx_explicit_rowvals_model_neuron_py = {
    0, 1, 0, 1
};

extern const std::array<sunindextype, 5> dxdotdp_explicit_colptrs_model_neuron_py = {
    0, 1, 2, 2, 2
};

extern const std::array<sunindextype, 2> dxdotdp_explicit_rowvals_model_neuron_py = {
    1, 1
};

extern const std::array<sunindextype, 2> dydx_colptrs_model_neuron_py = {
    0, 1
};

extern const std::array<sunindextype, 1> dydx_rowvals_model_neuron_py = {
    0
};

// clang-format on

} // namespace amici::model_model_neuron_py
