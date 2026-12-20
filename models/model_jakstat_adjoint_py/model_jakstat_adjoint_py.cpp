#include <amici/defines.h>
#include <sundials/sundials_types.h>
#include <array>
#include <string_view>

namespace amici::model_model_jakstat_adjoint_py {

// clang-format off

extern const std::array<std::string_view const, 17> free_parameter_names = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
"init_STAT", // p[4]
"sp1", // p[5]
"sp2", // p[6]
"sp3", // p[7]
"sp4", // p[8]
"sp5", // p[9]
"offset_tSTAT", // p[10]
"offset_pSTAT", // p[11]
"scale_tSTAT", // p[12]
"scale_pSTAT", // p[13]
"sigma_pSTAT", // p[14]
"sigma_tSTAT", // p[15]
"sigma_pEpoR", // p[16]
};

extern const std::array<std::string_view const, 2> fixed_parameter_names = {
    "Omega_cyt", // k[0]
"Omega_nuc", // k[1]
};

extern const std::array<std::string_view const, 9> state_names = {
    "STAT", // x_rdata[0]
"pSTAT", // x_rdata[1]
"pSTAT_pSTAT", // x_rdata[2]
"npSTAT_npSTAT", // x_rdata[3]
"nSTAT1", // x_rdata[4]
"nSTAT2", // x_rdata[5]
"nSTAT3", // x_rdata[6]
"nSTAT4", // x_rdata[7]
"nSTAT5", // x_rdata[8]
};

extern const std::array<std::string_view const, 9> state_names_solver = {
    "STAT", // x_solver[0]
"pSTAT", // x_solver[1]
"pSTAT_pSTAT", // x_solver[2]
"npSTAT_npSTAT", // x_solver[3]
"nSTAT1", // x_solver[4]
"nSTAT2", // x_solver[5]
"nSTAT3", // x_solver[6]
"nSTAT4", // x_solver[7]
"nSTAT5", // x_solver[8]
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

extern const std::array<std::string_view const, 1> expression_names = {
    "u", // w[0]
};

extern const std::array<std::string_view const, 17> free_parameter_ids = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
"init_STAT", // p[4]
"sp1", // p[5]
"sp2", // p[6]
"sp3", // p[7]
"sp4", // p[8]
"sp5", // p[9]
"offset_tSTAT", // p[10]
"offset_pSTAT", // p[11]
"scale_tSTAT", // p[12]
"scale_pSTAT", // p[13]
"sigma_pSTAT", // p[14]
"sigma_tSTAT", // p[15]
"sigma_pEpoR", // p[16]
};

extern const std::array<std::string_view const, 2> fixed_parameter_ids = {
    "Omega_cyt", // k[0]
"Omega_nuc", // k[1]
};

extern const std::array<std::string_view const, 9> state_ids = {
    "STAT", // x_rdata[0]
"pSTAT", // x_rdata[1]
"pSTAT_pSTAT", // x_rdata[2]
"npSTAT_npSTAT", // x_rdata[3]
"nSTAT1", // x_rdata[4]
"nSTAT2", // x_rdata[5]
"nSTAT3", // x_rdata[6]
"nSTAT4", // x_rdata[7]
"nSTAT5", // x_rdata[8]
};

extern const std::array<std::string_view const, 9> state_ids_solver = {
    "STAT", // x_solver[0]
"pSTAT", // x_solver[1]
"pSTAT_pSTAT", // x_solver[2]
"npSTAT_npSTAT", // x_solver[3]
"nSTAT1", // x_solver[4]
"nSTAT2", // x_solver[5]
"nSTAT3", // x_solver[6]
"nSTAT4", // x_solver[7]
"nSTAT5", // x_solver[8]
};

extern const std::array<std::string_view const, 3> observable_ids = {
    "obs_pSTAT", // y[0]
"obs_tSTAT", // y[1]
"obs_spline", // y[2]
};

extern const std::array<std::string_view const, 1> expression_ids = {
    "u", // w[0]
};

std::array<int, 9> state_idxs_solver = {
    0, 1, 2, 3, 4, 5, 6, 7, 8
};

// sorted in ascending order
extern const std::array<int, 7> output_parameter_idxs = {
    10, 11, 12, 13, 14, 15, 16
};

// sorted in ascending order
extern const std::array<int, 0>
    total_cl_sensitivity_idxs = {};

extern const std::array<std::array<sunindextype, 2>, 3> dJydsigmay_colptrs_model_jakstat_adjoint_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 3> dJydsigmay_rowvals_model_jakstat_adjoint_py = {{
    {0},
    {1},
    {2},
}};

extern const std::array<std::array<sunindextype, 2>, 3> dJydy_colptrs_model_jakstat_adjoint_py = {{
    {0, 1},
    {0, 1},
    {0, 1},
}};

extern const std::array<std::array<sunindextype, 1>, 3> dJydy_rowvals_model_jakstat_adjoint_py = {{
    {0},
    {1},
    {2},
}};

extern const std::array<sunindextype, 18> dwdp_colptrs_model_jakstat_adjoint_py = {
    0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 5, 5, 5, 5, 5, 5, 5
};

extern const std::array<sunindextype, 5> dwdp_rowvals_model_jakstat_adjoint_py = {
    0, 0, 0, 0, 0
};

extern const std::array<sunindextype, 2> dxdotdw_colptrs_model_jakstat_adjoint_py = {
    0, 2
};

extern const std::array<sunindextype, 2> dxdotdw_rowvals_model_jakstat_adjoint_py = {
    0, 1
};

extern const std::array<sunindextype, 10> dxdotdx_explicit_colptrs_model_jakstat_adjoint_py = {
    0, 2, 4, 6, 8, 10, 12, 14, 16, 18
};

extern const std::array<sunindextype, 18> dxdotdx_explicit_rowvals_model_jakstat_adjoint_py = {
    0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 0, 8
};

extern const std::array<sunindextype, 18> dxdotdp_explicit_colptrs_model_jakstat_adjoint_py = {
    0, 2, 4, 6, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13
};

extern const std::array<sunindextype, 13> dxdotdp_explicit_rowvals_model_jakstat_adjoint_py = {
    0, 1, 1, 2, 2, 3, 0, 3, 4, 5, 6, 7, 8
};

extern const std::array<sunindextype, 4> dydx_colptrs_model_jakstat_adjoint_py = {
    0, 2, 5, 5
};

extern const std::array<sunindextype, 5> dydx_rowvals_model_jakstat_adjoint_py = {
    1, 2, 0, 1, 2
};

extern const std::array<sunindextype, 4> dydp_colptrs_model_jakstat_adjoint_py = {
    0, 3, 6, 11
};

extern const std::array<sunindextype, 11> dydp_rowvals_model_jakstat_adjoint_py = {
    4, 11, 13, 4, 10, 12, 5, 6, 7, 8, 9
};

extern const std::array<sunindextype, 4> dsigmaydp_colptrs_model_jakstat_adjoint_py = {
    0, 1, 2, 3
};

extern const std::array<sunindextype, 3> dsigmaydp_rowvals_model_jakstat_adjoint_py = {
    14, 15, 16
};

// clang-format on

} // namespace amici::model_model_jakstat_adjoint_py
