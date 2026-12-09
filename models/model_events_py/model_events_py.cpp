#include <amici/defines.h>
#include <array>
#include <string_view>

namespace amici::model_model_events_py {

// clang-format off

extern const std::array<std::string_view const, 4> free_parameter_names = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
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

extern const std::array<std::string_view const, 1> observable_names = {
    "y1", // y[0]
};

extern const std::array<NoiseDistribution const, 1> noise_distributions = {
    NoiseDistribution::normal, // y[0]
};

extern const std::array<NoiseDistribution const, 2> event_noise_distributions = {
    NoiseDistribution::normal, // z[0]
NoiseDistribution::normal, // z[1]
};

extern const std::array<std::string_view const, 0 + 0> expression_names = {
    
};

extern const std::array<std::string_view const, 4> free_parameter_ids = {
    "p1", // p[0]
"p2", // p[1]
"p3", // p[2]
"p4", // p[3]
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

extern const std::array<std::string_view const, 1> observable_ids = {
    "y1", // y[0]
};

extern const std::array<std::string_view const, 0 + 0> expression_ids = {
    
};

std::array<int, 3> state_idxs_solver = {
    0, 1, 2
};

// sorted in ascending order
extern const std::array<int, 0> output_parameter_idxs = {
    
};

// clang-format on

} // namespace amici::model_model_events_py
