// Separate from the other model sources, so that multiple model libraries can
// be linked into one program if this function is not used.
#include "TPL_MODELNAME.h"
#include <amici/generic_model.h>

namespace amici::generic_model {

std::unique_ptr<amici::Model> get_model() {
    return std::make_unique<amici::model_TPL_MODELNAME::Model_TPL_MODELNAME>();
}

} // namespace amici::generic_model
