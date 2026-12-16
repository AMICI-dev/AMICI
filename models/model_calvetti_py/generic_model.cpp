// Separate from the other model sources, so that multiple model libraries can
// be linked into one program if this function is not used.
#include "model_calvetti_py.h"
#include <amici/generic_model.h>

namespace amici::generic_model {

std::unique_ptr<amici::Model> get_model() {
    return std::make_unique<amici::model_model_calvetti_py::Model_model_calvetti_py>();
}

} // namespace amici::generic_model
