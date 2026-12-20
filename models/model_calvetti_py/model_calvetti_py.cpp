#include <amici/defines.h>
#include <sundials/sundials_types.h>
#include <array>
#include <string_view>

namespace amici::model_model_calvetti_py {

// clang-format off

extern const std::array<std::string_view const, 0> free_parameter_names = {
    
};

extern const std::array<std::string_view const, 6> fixed_parameter_names = {
    "V1ss", // k[0]
"R1ss", // k[1]
"V2ss", // k[2]
"R2ss", // k[3]
"V3ss", // k[4]
"R3ss", // k[5]
};

extern const std::array<std::string_view const, 6> state_names = {
    "V1", // x_rdata[0]
"V2", // x_rdata[1]
"V3", // x_rdata[2]
"f1", // x_rdata[3]
"f2", // x_rdata[4]
"f3", // x_rdata[5]
};

extern const std::array<std::string_view const, 6> state_names_solver = {
    "V1", // x_solver[0]
"V2", // x_solver[1]
"V3", // x_solver[2]
"f1", // x_solver[3]
"f2", // x_solver[4]
"f3", // x_solver[5]
};

extern const std::array<std::string_view const, 6> observable_names = {
    "y0", // y[0]
"y1", // y[1]
"y2", // y[2]
"y3", // y[3]
"y4", // y[4]
"y5", // y[5]
};

extern const std::array<NoiseDistribution const, 6> noise_distributions = {
    NoiseDistribution::normal, // y[0]
NoiseDistribution::normal, // y[1]
NoiseDistribution::normal, // y[2]
NoiseDistribution::normal, // y[3]
NoiseDistribution::normal, // y[4]
NoiseDistribution::normal, // y[5]
};

extern const std::array<NoiseDistribution const, 0> event_noise_distributions = {
    
};

extern const std::array<std::string_view const, 16> expression_names = {
    "C1ss", // w[0]
"L1", // w[1]
"L2", // w[2]
"L3", // w[3]
"p2", // w[4]
"p3", // w[5]
"s", // w[6]
"C2ss", // w[7]
"C3ss", // w[8]
"R1", // w[9]
"R2", // w[10]
"R3", // w[11]
"f0", // w[12]
"rate_of_V1", // w[13]
"rate_of_V2", // w[14]
"rate_of_V3", // w[15]
};

extern const std::array<std::string_view const, 0> free_parameter_ids = {
    
};

extern const std::array<std::string_view const, 6> fixed_parameter_ids = {
    "V1ss", // k[0]
"R1ss", // k[1]
"V2ss", // k[2]
"R2ss", // k[3]
"V3ss", // k[4]
"R3ss", // k[5]
};

extern const std::array<std::string_view const, 6> state_ids = {
    "V1", // x_rdata[0]
"V2", // x_rdata[1]
"V3", // x_rdata[2]
"f1", // x_rdata[3]
"f2", // x_rdata[4]
"f3", // x_rdata[5]
};

extern const std::array<std::string_view const, 6> state_ids_solver = {
    "V1", // x_solver[0]
"V2", // x_solver[1]
"V3", // x_solver[2]
"f1", // x_solver[3]
"f2", // x_solver[4]
"f3", // x_solver[5]
};

extern const std::array<std::string_view const, 6> observable_ids = {
    "obs_V1", // y[0]
"obs_V2", // y[1]
"obs_V3", // y[2]
"obs_f0", // y[3]
"obs_f1", // y[4]
"obs_f2", // y[5]
};

extern const std::array<std::string_view const, 16> expression_ids = {
    "C1ss", // w[0]
"L1", // w[1]
"L2", // w[2]
"L3", // w[3]
"p2", // w[4]
"p3", // w[5]
"s", // w[6]
"C2ss", // w[7]
"C3ss", // w[8]
"R1", // w[9]
"R2", // w[10]
"R3", // w[11]
"f0", // w[12]
"rate_of_V1", // w[13]
"rate_of_V2", // w[14]
"rate_of_V3", // w[15]
};

std::array<int, 6> state_idxs_solver = {
    0, 1, 2, 3, 4, 5
};

// sorted in ascending order
extern const std::array<int, 0> output_parameter_idxs = {
    
};

// sorted in ascending order
extern const std::array<int, 0>
    total_cl_sensitivity_idxs = {};

extern const std::array<std::array<sunindextype, 2>, 6> dJydsigmay_colptrs_model_calvetti_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 6> dJydsigmay_rowvals_model_calvetti_py = {{
    {0},
    {1},
    {2},
    {3},
    {4},
    {5},
}};

extern const std::array<std::array<sunindextype, 2>, 6> dJydy_colptrs_model_calvetti_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 6> dJydy_rowvals_model_calvetti_py = {{
    {0},
    {1},
    {2},
    {3},
    {4},
    {5},
}};

extern const std::array<sunindextype, 7> dwdx_colptrs_model_calvetti_py = {
    0, 2, 4, 6, 8, 11, 15
};

extern const std::array<sunindextype, 15> dwdx_rowvals_model_calvetti_py = {
    9, 13, 10, 14, 11, 15, 12, 13, 12, 13, 14, 12, 13, 14, 15
};

extern const std::array<sunindextype, 17> dwdw_colptrs_model_calvetti_py = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 14, 18, 18, 18, 18, 18
};

extern const std::array<sunindextype, 18> dwdw_rowvals_model_calvetti_py = {
    13, 9, 10, 11, 7, 8, 13, 14, 15, 12, 13, 12, 13, 14, 12, 13, 14, 15
};

extern const std::array<sunindextype, 17> dxdotdw_colptrs_model_calvetti_py = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 5, 7
};

extern const std::array<sunindextype, 7> dxdotdw_rowvals_model_calvetti_py = {
    3, 0, 3, 1, 4, 2, 5
};

extern const std::array<sunindextype, 7> dxdotdx_explicit_colptrs_model_calvetti_py = {
    0, 0, 0, 0, 2, 4, 5
};

extern const std::array<sunindextype, 5> dxdotdx_explicit_rowvals_model_calvetti_py = {
    3, 4, 4, 5, 5
};

extern const std::array<sunindextype, 7> dydx_colptrs_model_calvetti_py = {
    0, 1, 2, 3, 9, 10, 11
};

extern const std::array<sunindextype, 11> dydx_rowvals_model_calvetti_py = {
    0, 1, 2, 0, 1, 2, 3, 4, 5, 3, 4
};

// clang-format on

} // namespace amici::model_model_calvetti_py
