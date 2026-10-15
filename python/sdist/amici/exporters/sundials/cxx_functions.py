"""Info about C++ functions in the generated model code."""

from __future__ import annotations

import re
from dataclasses import dataclass, field


@dataclass
class _FunctionInfo:
    """Information on a model-specific generated C++ function

    :ivar ode_arguments: argument list of the ODE function.
        input variables should be ``const``.
    :ivar dae_arguments: argument list of the DAE function, if different from
        ODE function. input variables should be ``const``.
    :ivar return_type: the return type of the function
    :ivar assume_pow_positivity:
        identifies the functions on which ``assume_pow_positivity`` will have
        an effect when specified during model generation. generally these are
        functions that are used for solving the ODE, where negative values may
        negatively affect convergence of the integration algorithm
    :ivar sparse:
        specifies whether the result of this function will be stored in sparse
        format. sparse format means that the function will only return an
        array of nonzero values and not a full matrix.
    :ivar column_major:
        specifies whether the C++ code expects the result, a dense matrix, in
        column-major instead of row-major order.
    :ivar generate_body:
        indicates whether a model-specific implementation is to be generated
    :ivar body:
        the actual function body. will be filled later
    :ivar default_return_value:
        The value to return if the function does not generate a body.
    :ivar header:
        List of header lines to include in the generated C++ file for this
        function such as `#include` statements.
    """

    ode_arguments: str = ""
    dae_arguments: str = ""
    return_type: str = "void"
    assume_pow_positivity: bool = False
    sparse: bool = False
    column_major: bool = False
    generate_body: bool = True
    body: str = ""
    default_return_value: str = ""
    header: list[str] = field(default_factory=list)

    def __post_init__(self):
        if self.sparse and self.column_major:
            raise ValueError("Sparse functions can't be column-major.")

        common_header = [
            '#include "amici/symbolic_functions.h"',
            '#include "amici/defines.h"',
            "",
            # std::{min,find}
            "#include <algorithm>",
        ]

        self.header = common_header + self.header

    def arguments(self, ode: bool = True) -> str:
        """Get the arguments for the ODE or DAE function"""
        if ode or not self.dae_arguments:
            return self.ode_arguments
        return self.dae_arguments

    def get_deps(self, ode: bool) -> list[str]:
        """Get the variables this function depends on.

        :param ode: whether to get the ODE (``True``) or DAE (``False``)
            dependencies.
        :return: list of variable names this function depends on
        """
        return re.findall(
            r"const (?:realtype|double) \*(\w+)0?(?:,|\s*$)",
            self.arguments(ode=ode),
        )

    def var_in_signature(self, varname: str, ode: bool = True) -> bool:
        """
        Check if a variable is in the function signature as input (``const``).

        :param varname: name of the variable to check
        :param ode: whether to check the ODE (``True``) or DAE (``False``)
            signature.
        :return: ``True`` if the variable is in the function signature,
            ``False`` otherwise
        """
        return (
            re.search(
                rf"const (?:realtype|double) \*{varname}0?(?:,|\s*$)+",
                self.arguments(ode=ode),
            )
            is not None
        )


# Information on a model-specific generated C++ function
# prototype for generated C++ functions, keys are the names of functions
functions = {
    "Jy": _FunctionInfo(
        "realtype *Jy, const int iy, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, "
        "const realtype *my"
    ),
    "dJydsigmay": _FunctionInfo(
        "realtype *dJydsigmay, const int iy, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *y, const realtype *sigmay, "
        "const realtype *my",
        sparse=True,
    ),
    "dJydy": _FunctionInfo(
        "realtype *dJydy, const int iy, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *y, "
        "const realtype *sigmay, const realtype *my",
        sparse=True,
    ),
    "Jz": _FunctionInfo(
        "realtype *Jz, const int iz, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *z, const realtype *sigmaz, const realtype *mz"
    ),
    "dJzdsigmaz": _FunctionInfo(
        "realtype *dJzdsigmaz, const int iz, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, "
        "const realtype *mz"
    ),
    "dJzdz": _FunctionInfo(
        "realtype *dJzdz, const int iz, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *z, const realtype *sigmaz, "
        "const double *mz",
    ),
    "Jrz": _FunctionInfo(
        "realtype *Jrz, const int iz, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz"
    ),
    "dJrzdsigmaz": _FunctionInfo(
        "realtype *dJrzdsigmaz, const int iz, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz"
    ),
    "dJrzdrz": _FunctionInfo(
        "realtype *dJrzdrz, const int iz, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *rz, const realtype *sigmaz",
    ),
    "root": _FunctionInfo(
        "realtype *root, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w, const realtype *tcl"
    ),
    "dwdp": _FunctionInfo(
        "realtype *dwdp, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, "
        "const realtype *w, const realtype *tcl, const realtype *dtcldp, "
        "const realtype *spl, const realtype *sspl, bool include_static",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "dwdx": _FunctionInfo(
        "realtype *dwdx, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w, const realtype *tcl, const realtype *spl, "
        "bool include_static",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "create_splines": _FunctionInfo(
        "const realtype *p, const realtype *k, const realtype *ws",
        return_type="std::vector<HermiteSpline>",
        header=[
            '#include "amici/splinefunctions.h"',
            "#include <vector>",
        ],
    ),
    "spl": _FunctionInfo(generate_body=False),
    "sspl": _FunctionInfo(generate_body=False),
    "spline_values": _FunctionInfo(
        "const realtype *p, const realtype *k, const realtype *ws",
        generate_body=False,
    ),
    "spline_slopes": _FunctionInfo(
        "const realtype *p, const realtype *k, const realtype *ws",
        generate_body=False,
    ),
    "dspline_valuesdp": _FunctionInfo(
        "realtype *dspline_valuesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const int ip"
    ),
    "dspline_slopesdp": _FunctionInfo(
        "realtype *dspline_slopesdp, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const int ip"
    ),
    "dwdw": _FunctionInfo(
        "realtype *dwdw, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w, const realtype *tcl, bool include_static",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "dxdotdw": _FunctionInfo(
        "realtype *dxdotdw, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w",
        "realtype *dxdotdw, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *dx, const realtype *w",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "dxdotdx_explicit": _FunctionInfo(
        "realtype *dxdotdx_explicit, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *w",
        "realtype *dxdotdx_explicit, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *dx, const realtype *w",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "dxdotdp_explicit": _FunctionInfo(
        "realtype *dxdotdp_explicit, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const realtype *h, const realtype *w",
        "realtype *dxdotdp_explicit, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const realtype *h, const realtype *dx, const realtype *w",
        assume_pow_positivity=True,
        sparse=True,
    ),
    "dxdotdt_explicit": _FunctionInfo(
        "realtype *dxdotdt_explicit, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *dx, const realtype *w",
        assume_pow_positivity=True,
    ),
    "dwdt": _FunctionInfo(
        "realtype *dwdt, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w, const realtype *tcl, const realtype *spl, "
        "const realtype *dspl",
        assume_pow_positivity=True,
    ),
    "dydx": _FunctionInfo(
        "realtype *dydx, const int iy, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *w",
        sparse=True,
    ),
    "dydp": _FunctionInfo(
        "realtype *dydp, const int iy, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *dwsdp, const realtype *h, "
        "const realtype *w, const realtype *tcl, "
        "const realtype *dtcldp, const realtype *spl, const realtype *sspl",
        sparse=True,
    ),
    "dzdx": _FunctionInfo(
        "realtype *dzdx, const int ie, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, "
        "const realtype *ws, "
        "const realtype *h, const realtype *tcl",
        column_major=True,
    ),
    "dzdt": _FunctionInfo(
        "realtype *dzdt, const int ie, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, "
        "const realtype *ws, "
        "const realtype *h, const realtype *tcl",
    ),
    "dzdp": _FunctionInfo(
        "realtype *dzdp, const int ie, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, "
        "const realtype *ws, const realtype *dwsdp, "
        "const realtype *h, const realtype *tcl, const realtype *dtcldp, "
        "const int ip",
    ),
    "drzdx": _FunctionInfo(
        "realtype *drzdx, const int ie, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, "
        "const realtype *ws, "
        "const realtype *h, const realtype *tcl",
        column_major=True,
    ),
    "drzdp": _FunctionInfo(
        "realtype *drzdp, const int ie, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, "
        "const realtype *ws, const realtype *dwsdp, "
        "const realtype *h, const realtype *tcl, const realtype *dtcldp, "
        "const int ip",
    ),
    "dsigmaydy": _FunctionInfo(
        "realtype *dsigmaydy, const realtype t, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *y",
        sparse=True,
    ),
    "dsigmaydp": _FunctionInfo(
        "realtype *dsigmaydp, const int iy, const realtype t, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *dwsdp, const realtype *y",
        sparse=True,
    ),
    "sigmay": _FunctionInfo(
        "realtype *sigmay, const realtype t, const realtype *p, "
        "const realtype *k, const realtype *ws, const realtype *y",
    ),
    "dsigmazdp": _FunctionInfo(
        "realtype *dsigmazdp, const realtype t, const realtype *p,"
        " const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip",
    ),
    "sigmaz": _FunctionInfo(
        "realtype *sigmaz, const realtype t, const realtype *p, "
        "const realtype *k, const realtype *ws",
    ),
    "drootdt": _FunctionInfo(generate_body=False),
    "drootdt_total": _FunctionInfo(generate_body=False),
    "drootdp": _FunctionInfo(generate_body=False),
    "drootdx": _FunctionInfo(
        "realtype *drootdx, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *w, const realtype *dx, "
        "const realtype *tcl, const realtype *spl"
    ),
    "drootdt_total_or_nan": _FunctionInfo(
        "realtype *drootdt_total_or_nan, const realtype t, "
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *w, const realtype *dx, "
        "const realtype *tcl, const realtype *spl"
    ),
    "stau": _FunctionInfo(
        "realtype *stau, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, "
        "const realtype *w, const realtype *dx, "
        "const realtype *tcl, const realtype *dtcldp, const realtype *sx, "
        "const int ip, const int ie"
    ),
    "deltax": _FunctionInfo(
        "double *deltax, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, "
        "const realtype *tcl, const int ie, const realtype *xdot, "
        "const realtype *xdot_eval, const realtype *x_eval"
    ),
    "ddeltaxdx": _FunctionInfo(generate_body=False),
    "ddeltaxdx_eval": _FunctionInfo(generate_body=False),
    "ddeltaxdt": _FunctionInfo(generate_body=False),
    "ddeltaxdp": _FunctionInfo(generate_body=False),
    "deltasx": _FunctionInfo(
        "realtype *deltasx, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, "
        "const realtype *w, const int ip, const int ie, "
        "const realtype *xdot, const realtype *xdot_eval, "
        "const realtype *xdot_pre, const realtype *sx, "
        "const realtype *sx_eval, const realtype *stau, const realtype *tcl, "
        "const realtype *dtcldp, const realtype *x_eval"
    ),
    "deltaxB": _FunctionInfo(
        "realtype *deltaxB, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *dx, const int ie, const realtype *x_eval, "
        "const realtype *xB, const realtype *tcl"
    ),
    "deltaxB_at_trigger": _FunctionInfo(
        "realtype *deltaxB_at_trigger, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *dx, const int ie, const realtype *x_eval, "
        "const realtype *xB, const realtype *tcl"
    ),
    "stauB": _FunctionInfo(
        "realtype *stauB, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *dx, const int ie, const realtype *xdot, "
        "const realtype *xdot_eval, const realtype *xdot_pre, "
        "const realtype *x_eval, const realtype *xB, const realtype *tcl"
    ),
    "deltaqB": _FunctionInfo(
        "realtype *deltaqB, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *dwsdp, const realtype *h, "
        "const realtype *dx, const realtype *tcl, const realtype *dtcldp, "
        "const int ip, const int ie, const realtype *x_eval, "
        "const realtype *xB"
    ),
    "dtaudx": _FunctionInfo(
        "realtype *dtaudx, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w, const realtype *dx, const realtype *tcl, "
        "const int ie"
    ),
    "dtaudp": _FunctionInfo(
        "realtype *dtaudp, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const realtype *h, "
        "const realtype *w, const realtype *dx, const realtype *tcl, "
        "const realtype *dtcldp, const int ip, const int ie"
    ),
    "w": _FunctionInfo(
        "realtype *w, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *tcl, const realtype *spl, "
        "bool include_static",
        assume_pow_positivity=True,
    ),
    "ws": _FunctionInfo(
        "realtype *ws, const realtype t, const realtype *p, const realtype *k",
        assume_pow_positivity=True,
    ),
    "sws": _FunctionInfo(
        "realtype *sws, const realtype t, const realtype *p, "
        "const realtype *k, const realtype *ws, const int ip",
        assume_pow_positivity=True,
    ),
    "x0": _FunctionInfo(
        "realtype *x0, const realtype t, const realtype *p, const realtype *k, "
        "const realtype *ws"
    ),
    "x0_fixedParameters": _FunctionInfo(
        "realtype *x0_fixedParameters, const realtype t, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "gsl::span<const int> reinitialization_state_idxs",
        header=["#include <gsl/gsl-lite.hpp>"],
    ),
    "sx0": _FunctionInfo(
        "realtype *sx0, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip",
    ),
    "sx0_fixedParameters": _FunctionInfo(
        "realtype *sx0_fixedParameters, const realtype t, "
        "const realtype *x0, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const int ip, gsl::span<const int> reinitialization_state_idxs",
        header=["#include <gsl/gsl-lite.hpp>"],
    ),
    "xdot": _FunctionInfo(
        "realtype *xdot, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *w",
        "realtype *xdot, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *h, "
        "const realtype *dx, const realtype *w",
        assume_pow_positivity=True,
    ),
    "xdot_eval": _FunctionInfo(generate_body=False),
    "xdot_pre": _FunctionInfo(generate_body=False),
    "y": _FunctionInfo(
        "realtype *y, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, const realtype *w",
    ),
    "x_rdata": _FunctionInfo(
        "realtype *x_rdata, const realtype *x, const realtype *tcl, "
        "const realtype *p, const realtype *k, const realtype *ws"
    ),
    "total_cl": _FunctionInfo(
        "realtype *total_cl, const realtype *x_rdata, "
        "const realtype *p, const realtype *k, const realtype *ws"
    ),
    "dtotal_cldp": _FunctionInfo(
        "realtype *dtotal_cldp, const realtype *x_rdata, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, const int ip"
    ),
    "dtotal_cldx_rdata": _FunctionInfo(
        "realtype *dtotal_cldx_rdata, const realtype *x_rdata, "
        "const realtype *p, const realtype *k, const realtype *ws, const realtype *tcl",
        sparse=True,
    ),
    "x_solver": _FunctionInfo("realtype *x_solver, const realtype *x_rdata"),
    "dx_rdatadx_solver": _FunctionInfo(
        "realtype *dx_rdatadx_solver, const realtype *x, "
        "const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws",
        sparse=True,
    ),
    "dx_rdatadp": _FunctionInfo(
        "realtype *dx_rdatadp, const realtype *x, "
        "const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws, const realtype *dwsdp, "
        "const int ip"
    ),
    "dx_rdatadtcl": _FunctionInfo(
        "realtype *dx_rdatadtcl, const realtype *x, "
        "const realtype *tcl, const realtype *p, const realtype *k, const realtype *ws",
        sparse=True,
    ),
    "z": _FunctionInfo(
        "realtype *z, const int ie, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, "
        "const realtype *tcl"
    ),
    "rz": _FunctionInfo(
        "realtype *rz, const int ie, const realtype t, const realtype *x, "
        "const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *h, "
        "const realtype *tcl"
    ),
    "explicit_roots": _FunctionInfo(
        "const realtype *x, const realtype *p, const realtype *k, const realtype *ws, "
        "const realtype *w",
        return_type="std::vector<std::vector<realtype>>",
        default_return_value="{}",
        header=[
            "#include <vector>",
        ],
    ),
}

#: list of sparse functions
sparse_functions = [
    func_name for func_name, func_info in functions.items() if func_info.sparse
]

#: list of nobody functions
nobody_functions = [
    func_name
    for func_name, func_info in functions.items()
    if not func_info.generate_body
]

#: list of sensitivity functions
sensi_functions = [
    func_name
    for func_name, func_info in functions.items()
    if "const int ip" in func_info.arguments()
] + [
    "deltaxB",
    "deltaxB_at_trigger",
    "stauB",
    "dtaudx",
    "dzdx",
    "dzdt",
    "drzdx",
]

#: list of sparse sensitivity functions
sparse_sensi_functions = [
    func_name
    for func_name, func_info in functions.items()
    if "const int ip" not in func_info.arguments()
    and func_name.endswith("dp")
    or func_name.endswith("dp_explicit")
]

#: list of event functions
event_functions = [
    func_name
    for func_name, func_info in functions.items()
    if "const int ie" in func_info.arguments()
    and "const int ip" not in func_info.arguments()
]

#: list of event sensitivity functions
#  (really only those that take `ie` and `ip` as arguments)
event_sensi_functions = [
    func_name
    for func_name, func_info in functions.items()
    if "const int ie" in func_info.arguments()
    and "const int ip" in func_info.arguments()
]

#: list of sparse functions with one sparsity pattern for all observables
#: (rows), whose values are evaluated per observable (``const int iy``)
row_functions = ["dydx", "dydp", "dsigmaydp"]

#: list of multiobs functions
multiobs_functions = [
    func_name
    for func_name, func_info in functions.items()
    if (
        "const int iy" in func_info.arguments()
        or "const int iz" in func_info.arguments()
    )
    and func_name not in row_functions
]


def var_in_function_signature(name: str, varname: str, ode: bool) -> bool:
    """
    Checks if the values for a symbolic variable are passed in the signature
    of a function

    :param name:
        name of the function
    :param varname:
        name of the symbolic variable
    :param ode:
        whether to check the ODE or DAE signature

    :return:
        boolean indicating whether the variable occurs in the function
        signature as ``const`` input.
    """
    return name in functions and functions[name].var_in_signature(varname, ode)
