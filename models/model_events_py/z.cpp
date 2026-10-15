#include "amici/symbolic_functions.h"
#include "amici/defines.h"

#include <algorithm>

namespace amici {
namespace model_model_events_py {

void z_model_events_py(realtype *z, const int ie, const realtype t, const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *h, const realtype *tcl){
    switch(ie) {
        case 0:
            z[0] = t;
            break;
        case 1:
            z[1] = t;
            break;
    }
}

} // namespace model_model_events_py
} // namespace amici
