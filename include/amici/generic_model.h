#ifndef AMICI_GENERIC_MODEL_H
#define AMICI_GENERIC_MODEL_H

#include "amici/model.h"

#include <memory>

namespace amici::generic_model {

/**
 * @brief Create an instance of the linked model.
 *
 * Defined by each generated model library. This allows using a model without
 * knowing its name at compile time. If this function is used, only one model
 * library can be linked into a program.
 *
 * @return Model instance
 */
std::unique_ptr<amici::Model> get_model();

} // namespace amici::generic_model

#endif // AMICI_GENERIC_MODEL_H
