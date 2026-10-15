#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_nested_events_py {

void sx0_model_nested_events_py(realtype *sx0, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip){
    switch(ip) {
        case 0:
            sx0[0] = 1;
            break;
    }
}

} // namespace model_model_nested_events_py
} // namespace amici
