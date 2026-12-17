#include "amici/abstract_model.h"
#include "amici/exception.h"
#include "amici/splinefunctions.h"

namespace amici {

std::string AbstractModel::get_amici_version() const {
    throw AmiException("Version not set during code generation");
}

std::string AbstractModel::get_amici_commit() const {
    throw AmiException("Commit not set during code generation");
}

void AbstractModel::
    fx0(realtype* /*x0*/, realtype const /*t*/, realtype const* /*p*/,
        realtype const* /*k*/, realtype const* /*ws*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fws(
    realtype* /*ws*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fsws(
    realtype* /*sws*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

bool AbstractModel::is_fixed_parameter_state_reinitialization_allowed() const {
    return false;
}

bool AbstractModel::is_output_parameter(int const /*ip*/) const {
    return false;
}

void AbstractModel::fx0_fixedParameters(
    realtype* /*x0*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/,
    gsl::span<int const> /*reinitialization_state_idxs*/
) {
    // no-op default implementation
}

void AbstractModel::fsx0_fixedParameters(
    realtype* /*sx0*/, realtype const /*t*/, realtype const* /*x0*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, int const /*ip*/,
    gsl::span<int const> /*reinitialization_state_idxs*/
) {
    // no-op default implementation
}

void AbstractModel::fsx0(
    realtype* /*sx0*/, realtype const /*t*/, realtype const* /*x0*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx0(AmiVector& /*x0*/, AmiVector& /*dx0*/) {
    // no-op default implementation
}

void AbstractModel::fstau(
    realtype* /*stau*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*w*/,
    realtype const* /*dx*/, realtype const* /*tcl*/, realtype const* /*dtcldp*/,
    realtype const* /*sx*/, int const /*ip*/, int const /*ie*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdrootdt_total_or_nan(
    realtype* /*drootdt*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*dx*/,
    realtype const* /*tcl*/, realtype const* /*spl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdrootdx(
    realtype* /*drootdx*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*dx*/,
    realtype const* /*tcl*/, realtype const* /*spl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fy(realtype* /*y*/, realtype const /*t*/, realtype const* /*x*/,
       realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
       realtype const* /*h*/, realtype const* /*w*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydp(
    realtype* /*dydp*/, int /*iy*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*w*/,
    realtype const* /*tcl*/, realtype const* /*dtcldp*/,
    realtype const* /*spl*/, realtype const* /*sspl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydp_colptrs(SUNMatrixWrapper& /*dydp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydp_rowvals(SUNMatrixWrapper& /*dydp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydx_colptrs(SUNMatrixWrapper& /*dydx*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydx_rowvals(SUNMatrixWrapper& /*dydx*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdydx(
    realtype* /*dydx*/, int /*iy*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fz(realtype* /*z*/, int const /*ie*/, realtype const /*t*/,
       realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
       realtype const* /*ws*/, realtype const* /*h*/, realtype const* /*tcl*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fsz(realtype* /*sz*/, int const /*ie*/, realtype const /*t*/,
        realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
        realtype const* /*h*/, realtype const* /*sx*/, int const /*ip*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    frz(realtype* /*rz*/, int const /*ie*/, realtype const /*t*/,
        realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
        realtype const* /*ws*/, realtype const* /*h*/,
        realtype const* /*tcl*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fsrz(
    realtype* /*srz*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*h*/, realtype const* /*sx*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdzdp(
    realtype* /*dzdp*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*dwsdp*/, realtype const* /*h*/,
    realtype const* /*tcl*/, realtype const* /*dtcldp*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdzdx(
    realtype* /*dzdx*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*h*/, realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdzdt(
    realtype* /*dzdt*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*h*/, realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdrzdp(
    realtype* /*drzdp*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*dwsdp*/, realtype const* /*h*/,
    realtype const* /*tcl*/, realtype const* /*dtcldp*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdrzdx(
    realtype* /*drzdx*/, int const /*ie*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*h*/, realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdeltax(
    realtype* /*deltax*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*tcl*/, int const /*ie*/,
    realtype const* /*xdot*/, realtype const* /*xdot_eval*/,
    realtype const* /*x_eval*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdeltasx(
    realtype* /*deltasx*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*w*/,
    int const /*ip*/, int const /*ie*/, realtype const* /*xdot*/,
    realtype const* /*xdot_eval*/, realtype const* /*xdot_pre*/,
    realtype const* /*sx*/, realtype const* /*sx_eval*/,
    realtype const* /*stau*/, realtype const* /*tcl*/,
    realtype const* /*dtcldp*/, realtype const* /*x_eval*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdeltaxB(
    realtype* /*deltaxB*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*dx*/, int const /*ie*/,
    realtype const* /*x_eval*/, realtype const* /*xB*/, realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdeltaxB_at_trigger(
    realtype* /*deltaxB_at_trigger*/, realtype const /*t*/,
    realtype const* /*x*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/, realtype const* /*h*/, realtype const* /*dx*/,
    int const /*ie*/, realtype const* /*x_eval*/, realtype const* /*xB*/,
    realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fstauB(
    realtype* /*stauB*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*dx*/, int const /*ie*/,
    realtype const* /*xdot*/, realtype const* /*xdot_eval*/,
    realtype const* /*xdot_pre*/, realtype const* /*x_eval*/,
    realtype const* /*xB*/, realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdeltaqB(
    realtype* /*deltaqB*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*dx*/,
    realtype const* /*tcl*/, realtype const* /*dtcldp*/, int const /*ip*/,
    int const /*ie*/, realtype const* /*x_eval*/, realtype const* /*xB*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdtaudx(
    realtype* /*dtaudx*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*dx*/,
    realtype const* /*tcl*/, int const /*ie*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdtaudp(
    realtype* /*dtaudp*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*w*/,
    realtype const* /*dx*/, realtype const* /*tcl*/, realtype const* /*dtcldp*/,
    int const /*ip*/, int const /*ie*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fsigmay(
    realtype* /*sigmay*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*y*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydp_colptrs(SUNMatrixWrapper& /*dsigmaydp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydp_rowvals(SUNMatrixWrapper& /*dsigmaydp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydp(
    realtype* /*dsigmaydp*/, int /*iy*/, realtype const /*t*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*y*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydy(
    realtype* /*dsigmaydy*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*y*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fsigmaz(
    realtype* /*sigmaz*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmazdp(
    realtype* /*dsigmazdp*/, realtype const /*t*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*dwsdp*/,
    int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fJy(realtype* /*nllh*/, int const /*iy*/, realtype const* /*p*/,
        realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*y*/,
        realtype const* /*sigmay*/, realtype const* /*my*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fJz(realtype* /*nllh*/, int const /*iz*/, realtype const* /*p*/,
        realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*z*/,
        realtype const* /*sigmaz*/, realtype const* /*mz*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fJrz(
    realtype* /*nllh*/, int const /*iz*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*z*/,
    realtype const* /*sigmaz*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJydy(
    realtype* /*dJydy*/, int const /*iy*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*y*/,
    realtype const* /*sigmay*/, realtype const* /*my*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fdJydy_colptrs(SUNMatrixWrapper& /*indexptrs*/, int /*index*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fdJydy_rowvals(SUNMatrixWrapper& /*indexptrs*/, int /*index*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJydsigmay(
    realtype* /*dJydsigmay*/, int const /*iy*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*y*/,
    realtype const* /*sigmay*/, realtype const* /*my*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJydsigmay_colptrs(
    SUNMatrixWrapper& /*indexptrs*/, int /*index*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJydsigmay_rowvals(
    SUNMatrixWrapper& /*indexptrs*/, int /*index*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydy_colptrs(SUNMatrixWrapper& /*indexptrs*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdsigmaydy_rowvals(SUNMatrixWrapper& /*indexptrs*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJzdz(
    realtype* /*dJzdz*/, int const /*iz*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*z*/,
    realtype const* /*sigmaz*/, realtype const* /*mz*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJzdsigmaz(
    realtype* /*dJzdsigmaz*/, int const /*iz*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*z*/,
    realtype const* /*sigmaz*/, realtype const* /*mz*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJrzdrz(
    realtype* /*dJrzdrz*/, int const /*iz*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*rz*/,
    realtype const* /*sigmaz*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdJrzdsigmaz(
    realtype* /*dJrzdsigmaz*/, int const /*iz*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*rz*/,
    realtype const* /*sigmaz*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fw(
    realtype* /*w*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*tcl*/, realtype const* /*spl*/,
    bool /*include_static*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdp(
    realtype* /*dwdp*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, realtype const* /*h*/, realtype const* /*w*/,
    realtype const* /*tcl*/, realtype const* /*stcl*/, realtype const* /*spl*/,
    realtype const* /*sspl*/, bool /*include_static*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdp_colptrs(SUNMatrixWrapper& /*dwdp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdp_rowvals(SUNMatrixWrapper& /*dwdp*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdx(
    realtype* /*dwdx*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*tcl*/,
    realtype const* /*spl*/, bool /*include_static*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdx_colptrs(SUNMatrixWrapper& /*dwdx*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdx_rowvals(SUNMatrixWrapper& /*dwdx*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdw(
    realtype* /*dwdw*/, realtype /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*tcl*/,
    bool /*include_static*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s "
        "is not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdw_colptrs(SUNMatrixWrapper& /*dwdw*/) {
    throw AmiException(
        "Requested functionality is not supported as %s "
        "is not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdw_rowvals(SUNMatrixWrapper& /*dwdw*/) {
    throw AmiException(
        "Requested functionality is not supported as %s "
        "is not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdwdt(
    realtype* /*dwdt*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*w*/, realtype const* /*tcl*/,
    realtype const* /*spl*/, realtype const* /*dspl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s "
        "is not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdxdotdt_explicit(
    realtype* /*dxdotdt_explicit*/, realtype const /*t*/, realtype const* /*x*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*h*/, realtype const* /*dx*/, realtype const* /*w*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s "
        "is not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadx_solver(
    realtype* /*dx_rdatadx_solver*/, realtype const* /*x*/,
    realtype const* /*tcl*/, realtype const* /*p*/, realtype const* /*k*/,
    realtype const* /*ws*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadx_solver_rowvals(SUNMatrixWrapper& /*dxrdxs*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadx_solver_colptrs(SUNMatrixWrapper& /*dxrdxs*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadp(
    realtype* /*dx_rdatadp*/, realtype const* /*x*/, realtype const* /*tcl*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadtcl(
    realtype* /*dx_rdatadtcl*/, realtype const* /*x*/, realtype const* /*tcl*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadtcl_rowvals(SUNMatrixWrapper& /*dxrdtcl*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdx_rdatadtcl_colptrs(SUNMatrixWrapper& /*dxrdtcl*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdtotal_cldp(
    realtype* /*dtotal_cldp*/, realtype const* /*x_rdata*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*dwsdp*/, int const /*ip*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::fdtotal_cldx_rdata(
    realtype* /*dtotal_cldx_rdata*/, realtype const* /*x_rdata*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/,
    realtype const* /*tcl*/
) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fdtotal_cldx_rdata_colptrs(SUNMatrixWrapper& /*dtotal_cldx_rdata*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

void AbstractModel::
    fdtotal_cldx_rdata_rowvals(SUNMatrixWrapper& /*dtotal_cldx_rdata*/) {
    throw AmiException(
        "Requested functionality is not supported as %s is "
        "not implemented for this model!",
        __func__
    );
}

std::vector<HermiteSpline> AbstractModel::fcreate_splines(
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/
) {
    return {};
}

void AbstractModel::fdspline_valuesdp(
    realtype* /*dspline_valuesdp*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*dwsdp*/,
    int const /*ip*/
) {
    // no-op default implementation
}

void AbstractModel::fdspline_slopesdp(
    realtype* /*dspline_slopesdp*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/, realtype const* /*dwsdp*/,
    int const /*ip*/
) {
    // no-op default implementation
}

} // namespace amici
