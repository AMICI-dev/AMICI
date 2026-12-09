"""
C++ Export
----------
This module provides all necessary functionality to specify a differential
equation model and generate executable C++ simulation code.
The user generally won't have to directly call any function from this module
as this will be done by
:py:func:`amici.importers.pysb.pysb2amici`,
:py:meth:`amici.importers.sbml.SbmlImporter.sbml2amici` and
:py:func:`amici.petab_import.import_model`.
"""

from __future__ import annotations

import copy
import logging
import os
import re
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import (
    Literal,
)

import sympy as sp

from amici._symbolic import *

from ... import (
    __commit__,
    __version__,
    get_model_dir,
)
from ..._model_dir import (
    ModelDirStatus,
    prepare_model_dir,
    set_model_dir_status,
)
from ...importers.sbml import splines
from ...logging import get_logger, log_execution_time, set_log_level
from ..template import apply_template
from .compile import build_model_extension
from .cxx_functions import (
    _FunctionInfo,
    event_functions,
    event_sensi_functions,
    functions,
    multiobs_functions,
    nobody_functions,
    row_functions,
    sensi_functions,
    sparse_functions,
    sparse_sensi_functions,
)
from .cxxcodeprinter import (
    AmiciCxxCodePrinter,
    get_initializer_list,
    get_switch_statement,
)
from .model_class import (
    get_function_extern_declaration,
    get_model_override_implementation,
    get_sunindex_extern_declaration,
    get_sunindex_override_implementation,
)

TEMPLATE_DIR = Path(__file__).parent / "templates"
# Template for model simulation main.cpp file
CXX_MAIN_TEMPLATE_FILE = TEMPLATE_DIR / "main.template.cpp"
# Template for model/swig/CMakeLists.txt
SWIG_CMAKE_TEMPLATE_FILE = TEMPLATE_DIR / "CMakeLists_model.cmake"
# Template for model/CMakeLists.txt
MODEL_CMAKE_TEMPLATE_FILE = TEMPLATE_DIR / "CMakeLists.template.cmake"

IDENTIFIER_PATTERN = re.compile(r"^[a-zA-Z_]\w*$")

#: list of equations that have ids which may not be unique
non_unique_id_symbols = ["x_rdata", "y"]

#: custom c++ function replacements
CUSTOM_FUNCTIONS = [
    {
        "sympy": "polygamma",
        "c++": "boost::math::polygamma",
        "include": "#include <boost/math/special_functions/polygamma.hpp>",
        "build_hint": "Using polygamma requires libboost-math header files.",
    },
    {"sympy": "Heaviside", "c++": "amici::heaviside"},
    {"sympy": "DiracDelta", "c++": "amici::dirac"},
]

#: python log manager
logger = get_logger(__name__, logging.ERROR)


class DEExporter:
    """
    The DEExporter class generates AMICI C++ files for a model as
    defined in symbolic expressions.

    :ivar model:
        DE definition

    :ivar verbose:
        more verbose output if True

    :ivar assume_pow_positivity:
        if set to true, a special pow function is
        used to avoid problems with state variables that may become negative
        due to numerical errors

    :ivar compiler:
        Absolute path to the compiler executable to be used to build the Python
        extension, e.g. ``/usr/bin/clang``.

    :ivar functions:
        carries C++ function signatures and other specifications

    :ivar model_name:
        name of the model that will be used for compilation

    :ivar model_path:
        path to the generated model specific files

    :ivar model_swig_path:
        path to the generated swig files

    :ivar allow_reinit_fixpar_initcond:
        Indicates whether reinitialization of initial states depending on
         fixed parameters is allowed for this model.

    :ivar _build_hints:
        If the given model uses special functions, this set contains hints for
        model building.

    :ivar _code_printer:
        Code printer to generate C++ code

    :ivar generate_sensitivity_code:
        Specifies whether code for sensitivity computation is to be generated

    .. note::
        When importing large models (several hundreds of species or
        parameters), import time can potentially be reduced by using multiple
        CPU cores. This is controlled by setting the ``AMICI_IMPORT_NPROCS``
        environment variable to the number of parallel processes that are to be
        used (default: 1). Note that for small models this may (slightly)
        increase import times.
    """

    def __init__(
        self,
        de_model: DEModel,
        output_dir: Path | str | None = None,
        verbose: bool | int | None = False,
        assume_pow_positivity: bool | None = False,
        compiler: str | None = None,
        allow_reinit_fixpar_initcond: bool | None = True,
        generate_sensitivity_code: bool | None = True,
        model_name: str | None = "model",
        hybridization: dict | None = None,
    ):
        """
        Generate AMICI C++ files for the DE provided to the constructor.

        :param de_model:
            DE model definition

        :param output_dir:
            see :meth:`amici.de_export.DEExporter.set_paths`

        :param verbose:
            verbosity level for logging, ``True``/``False`` default to
            :data:`logging.Error`/:data:`logging.DEBUG`

        :param assume_pow_positivity:
            if set to true, a special pow function is
            used to avoid problems with state variables that may become
            negative due to numerical errors

        :param compiler: Absolute path to the compiler executable to be used
            to build the Python extension, e.g. ``/usr/bin/clang``.

        :param allow_reinit_fixpar_initcond:
            see :class:`amici.de_export.DEExporter`

        :param generate_sensitivity_code:
            specifies whether code required for sensitivity computation will be
            generated

        :param model_name:
            name of the model to be used during code generation

        :param hybridization:
            dict representation of the hybridization information in the PEtab YAML file, see
            https://petab-sciml.readthedocs.io/latest/format.html#problem-yaml-file
        """
        set_log_level(logger, verbose)

        self.verbose: bool = logger.getEffectiveLevel() <= logging.DEBUG
        self.assume_pow_positivity: bool = assume_pow_positivity
        self.compiler: str = compiler

        self.model_path: str = ""
        self.model_swig_path: str = ""

        if (
            de_model.num_states_solver() == 0
            and de_model.num_events_solver() > 0
        ):
            raise NotImplementedError(
                "Root-finding for models without differential states is "
                "currently not supported."
            )

        self.set_name(model_name)
        self.set_paths(output_dir)

        self._code_printer = AmiciCxxCodePrinter()
        for fun in CUSTOM_FUNCTIONS:
            self._code_printer.known_functions[fun["sympy"]] = fun["c++"]

        # Signatures and properties of generated model functions (see
        # include/amici/model.h for details)
        self.model: DEModel = de_model

        # To only generate a subset of functions, apply subselection here
        self.functions: dict[str, _FunctionInfo] = copy.deepcopy(functions)

        self.allow_reinit_fixpar_initcond: bool = allow_reinit_fixpar_initcond
        self._build_hints = set()
        self.generate_sensitivity_code: bool = generate_sensitivity_code
        self.hybridisation = hybridization

    @_monkeypatch_sympy
    @log_execution_time("generating cpp code", logger)
    def generate_model_code(self) -> None:
        """
        Generates the model code (Python package + C++ extension).
        """
        self._prepare_model_folder()
        self._generate_c_code()
        set_model_dir_status(self.model_path, ModelDirStatus.GENERATED)

    @log_execution_time("compiling cpp code", logger)
    def compile_model(self) -> None:
        """
        Compiles the generated code it into a simulatable module
        """
        build_model_extension(
            package_dir=self.model_path,
            compiler=self.compiler,
            verbose=self.verbose,
            extra_msg="\n".join(self._build_hints),
        )

    def _prepare_model_folder(self) -> None:
        """
        Create the model directory, or remove a previous import from it.

        :raises FileExistsError:
            If the directory contains files not created by AMICI.
        """
        prepare_model_dir(self.model_path, self.model_name)

    def _generate_c_code(self) -> None:
        """
        Create C++ code files for the model based on
        :attribute:`DEExporter.model`.
        """
        for func_name, func_info in self.functions.items():
            if (
                func_name in sensi_functions + sparse_sensi_functions
                and not self.generate_sensitivity_code
            ):
                continue

            # only required for sensitivities of DAE models
            if func_name in ("dxdotdt_explicit", "dwdt") and (
                self.model.is_ode() or not self.generate_sensitivity_code
            ):
                continue

            if func_info.generate_body:
                dec = log_execution_time(f"writing {func_name}.cpp", logger)
                try:
                    dec(self._write_function_file)(func_name)
                except Exception as e:
                    e.add_note(
                        f"Error while generating function '{func_name}'"
                    )
                    raise

        self._write_wrapfunctions_cpp()
        self._write_wrapfunctions_header()
        self._write_model_header_cpp()
        self._write_c_make_file()
        self._write_swig_files()
        self._write_module_setup()
        _write_gitignore(Path(self.model_path))

        shutil.copy(
            CXX_MAIN_TEMPLATE_FILE, os.path.join(self.model_path, "main.cpp")
        )

    def _get_local_declarations(
        self, name: str, is_used: Callable[[str], bool] | None = None
    ) -> list[str]:
        """
        Declare a local alias for every entry of symbolic array ``name``
        that the current function's generated code actually references.

        :param name:
            key in ``self.model._syms`` for which declarations should be
            generated
        :param is_used:
            called with a candidate entry's mangled name; entries for which
            this returns ``False`` are skipped. If ``None``, a declaration
            is generated for every (non-zero) entry. Usage is checked
            against the printed code rather than the symbolic equations:
            ``"create_splines"``/``"explicit_roots"`` bodies aren't backed
            by a single symbolic equations matrix at all (they're built
            directly from ``AbstractSpline``/event objects), so there is no
            uniform ``equations.free_symbols`` set to check against for
            every function this is called for -- matching against the
            printed text works uniformly across all of them.
        """
        if name not in self.model.sym_names():
            raise ValueError(f"Unknown symbolic array: {name}")

        symbols = (
            self.model.sparsesym(name)
            if name in sparse_functions
            else self.model.sym(name).T
        )
        if not len(symbols):
            return []

        # flatten multiobs
        if isinstance(next(iter(symbols), None), list):
            symbols = [symbol for obs in symbols for symbol in obs]

        lines = []
        for index, symbol in enumerate(symbols):
            if symbol.is_zero:
                continue
            if str(symbol.name) == "":
                raise ValueError(f'{name} contains a symbol called ""')
            mangled = self._code_printer.mangle_identifier(symbol)
            if is_used is not None and not is_used(mangled):
                continue
            lines.append(f"    const realtype {mangled} = {name}[{index}];")

        return lines

    def _write_function_file(self, function: str) -> None:
        """
        Generate equations and write the C++ code for the function
        ``function``.

        :param function:
            name of the function to be written (see ``self.functions``)
        """

        # first generate the equations to make sure we have everything we
        # need in subsequent steps
        if function in sparse_functions:
            equations = self.model.sparseeq(function)
        elif (
            not self.allow_reinit_fixpar_initcond
            and function == "sx0_fixedParameters"
        ):
            # Not required. Will create empty function body.
            equations = sp.Matrix()
        elif function in ("create_splines", "explicit_roots"):
            # nothing to do
            pass
        else:
            equations = self.model.eq(function)

        # function body
        if function == "create_splines":
            body = self._get_create_splines_body()
        elif function == "explicit_roots":
            body = self._get_explicit_roots_body()
        else:
            body = self._get_function_body(function, equations)
        if not body:
            return

        # whether a dependency's mangled name is referenced by the printed
        # body, to skip declaring unused aliases below. Checked against the
        # printed code rather than the symbolic equations -- see
        # `_get_local_declarations`. Tokenized once per function rather than
        # re-scanning the whole body per candidate, which used to make this
        # O(num_candidates * len(body_text)) and dominated codegen time for
        # functions with both a large body and a large dependency array
        # (e.g. `w`, `xdot`, and the `w`-Jacobians).
        body_text = "\n".join(body)
        used_identifiers = set(re.findall(r"\b\w+\b", body_text))

        def is_used(mangled_name: str) -> bool:
            return mangled_name in used_identifiers

        # colptrs / rowvals for sparse matrices
        if function in sparse_functions:
            lines = self._generate_function_index(function, "colptrs")
            lines.extend(self._generate_function_index(function, "rowvals"))
            lines.append("\n\n")
        else:
            lines = []

        func_info = self.functions[function]

        # function header
        lines.extend(func_info.header)

        # local declarations aliasing every array this function reads from.
        # Skip arrays that won't be generated. Unfortunately we cannot check
        # for `self.functions[sym].body` here since it may not have been
        # generated yet.
        local_decls = []
        for sym in func_info.get_deps(ode=self.model.is_ode()):
            if sym not in self.model.sym_names():
                continue

            if len(self.model.sym(sym)) == 0:
                continue

            if sym in sparse_functions:
                iszero = smart_is_zero_matrix(self.model.sparseeq(sym))
            elif sym in self.functions:
                iszero = smart_is_zero_matrix(self.model.eq(sym))
            else:
                iszero = False

            if (
                iszero
                and function
                not in ("deltaxB", "deltaxB_at_trigger", "stauB", "deltaqB")
                and not (
                    (sym == "y" and "Jy" in function)
                    # used for events triggered by event assignments,
                    # even if `stau` is zero for all events
                    or (sym == "stau" and function == "deltasx")
                    # even if all (static) expressions are zero, they may be
                    # referenced, e.g., in root functions
                    or sym in ("w", "ws")
                )
            ):
                continue

            local_decls.extend(self._get_local_declarations(sym, is_used))

        lines.extend(
            [
                "",
                "namespace amici {",
                f"namespace model_{self.model_name} {{",
                "",
                f"{func_info.return_type} {function}_{self.model_name}"
                f"({func_info.arguments(self.model.is_ode())}){{",
            ]
        )
        lines += local_decls
        if local_decls:
            lines.append("")

        if self.assume_pow_positivity and func_info.assume_pow_positivity:
            pow_rx = re.compile(r"(^|\W)std::pow\(")
            body = [
                # execute this twice to catch cases where the ending '(' would
                #  be the starting (^|\W) for the following match
                pow_rx.sub(
                    r"\1amici::pos_pow(",
                    pow_rx.sub(r"\1amici::pos_pow(", line),
                )
                for line in body
            ]

        self.functions[function].body = body

        lines += body
        lines.extend(
            [
                "}",
                "",
                f"}} // namespace model_{self.model_name}",
                "} // namespace amici\n",
            ]
        )

        # check custom functions
        for fun in CUSTOM_FUNCTIONS:
            if "include" in fun and any(fun["c++"] in line for line in lines):
                if "build_hint" in fun:
                    self._build_hints.add(fun["build_hint"])
                lines.insert(0, fun["include"])

        # if not body is None:
        filename = os.path.join(self.model_path, f"{function}.cpp")
        with open(filename, "w") as fileout:
            fileout.write("\n".join(lines))

    def _generate_function_index(
        self, function: str, indextype: Literal["colptrs", "rowvals"]
    ) -> list[str]:
        """
        Generate equations and C++ code for the function ``function``.

        :param function:
            name of the function to be written (see ``self.functions``)

        :param indextype:
            type of index {'colptrs', 'rowvals'}

        :returns:
            The code lines for the respective function index file
        """
        if indextype == "colptrs":
            values = self.model.colptrs(function)
            setter = "indexptrs"
        elif indextype == "rowvals":
            values = self.model.rowvals(function)
            setter = "indexvals"
        else:
            raise ValueError(
                "Invalid value for indextype, must be colptrs or "
                f"rowvals: {indextype}"
            )

        # function signature
        if function in multiobs_functions:
            signature = f"(SUNMatrixWrapper &{function}, int index)"
        else:
            signature = f"(SUNMatrixWrapper &{function})"

        lines = [
            '#include "amici/sundials_matrix_wrapper.h"',
            '#include "sundials/sundials_types.h"',
            "",
            "#include <array>",
            "#include <algorithm>",
            "",
            "namespace amici {",
            f"namespace model_{self.model_name} {{",
            "",
        ]

        # Generate static array with indices
        if len(values):
            static_array_name = f"{function}_{indextype}_{self.model_name}_"
            if function in multiobs_functions:
                # list of index vectors, zero-padded to the same length
                lines.append(
                    "static constexpr std::array<std::array<sunindextype, "
                    f"{max(map(len, values))}>, {len(values)}> "
                    f"{static_array_name} = {{{{"
                )
                lines.extend(
                    f"    {get_initializer_list(index_vector)}, "
                    for index_vector in values
                )
                lines.append("}};")
            else:
                # single index vector
                lines.extend(
                    [
                        "static constexpr std::array<sunindextype, "
                        f"{len(values)}> {static_array_name} = {{",
                        "    " + ", ".join(map(str, values)),
                        "};",
                    ]
                )

        lines.extend(
            [
                "",
                f"void {function}_{indextype}_{self.model_name}{signature}{{",
            ]
        )

        if len(values):
            if function in multiobs_functions:
                lines.append(
                    f"    {function}.set_{setter}"
                    f"(gsl::make_span({static_array_name}[index]));"
                )
            else:
                lines.append(
                    f"    {function}.set_{setter}"
                    f"(gsl::make_span({static_array_name}));"
                )

        lines.extend(
            [
                "}",
                f"}} // namespace model_{self.model_name}",
                "} // namespace amici\n",
            ]
        )

        return lines

    def _get_function_body(
        self, function: str, equations: sp.Matrix
    ) -> list[str]:
        """
        Generate C++ code for body of function ``function``.

        :param function:
            name of the function to be written (see ``self.functions``)

        :param equations:
            symbolic definition of the function body

        :return:
            generated C++ code
        """
        lines = []

        if len(equations) == 0 or (
            isinstance(equations, sp.Matrix | sp.ImmutableDenseMatrix)
            and min(equations.shape) == 0
        ):
            # dJydy is a list
            return lines

        if not self.allow_reinit_fixpar_initcond and function in {
            "sx0_fixedParameters",
            "x0_fixedParameters",
        }:
            return lines

        if function == "sx0_fixedParameters":
            # here we only want to overwrite values where x0_fixedParameters
            # was applied

            lines.extend(
                [
                    # Keep list of indices of fixed parameters occurring in x0
                    "    static const std::array<int, "
                    + str(len(self.model._x0_fixedParameters_idx))
                    + "> _x0_fixedParameters_idxs = {",
                    "        "
                    + ", ".join(
                        str(x) for x in self.model._x0_fixedParameters_idx
                    ),
                    "    };",
                    "",
                    # Set all parameters that are to be reset to 0, so that the
                    #  switch statement below only needs to handle non-zero entries
                    #  (which usually reduces file size and speeds up
                    #  compilation significantly).
                    "    for(auto idx: reinitialization_state_idxs) {",
                    "        if(std::find(_x0_fixedParameters_idxs.cbegin(), "
                    "_x0_fixedParameters_idxs.cend(), idx) != "
                    "_x0_fixedParameters_idxs.cend())\n"
                    "            sx0_fixedParameters[idx] = 0.0;",
                    "    }",
                ]
            )

            cases = {}
            for ipar in range(self.model.num_par()):
                expressions = []
                for index, formula in zip(
                    self.model._x0_fixedParameters_idx,
                    equations[:, ipar],
                    strict=True,
                ):
                    if not formula.is_zero:
                        expressions.extend(
                            [
                                f"if(std::find("
                                "reinitialization_state_idxs.cbegin(), "
                                f"reinitialization_state_idxs.cend(), {index}) != "
                                "reinitialization_state_idxs.cend()) {",
                                *self._code_printer._get_sym_lines_array(
                                    equations=sp.Matrix([formula]),
                                    indices=[index],
                                    variable=function,
                                    indent_level=4,
                                ),
                                "}",
                            ]
                        )
                cases[ipar] = expressions
            lines.extend(get_switch_statement("ip", cases, 1))

        elif function == "x0_fixedParameters":
            for index, formula in zip(
                self.model._x0_fixedParameters_idx, equations, strict=True
            ):
                lines.append(
                    f"    if(std::find(reinitialization_state_idxs.cbegin(), "
                    f"reinitialization_state_idxs.cend(), {index}) != "
                    "reinitialization_state_idxs.cend())\n        "
                    f"{function}[{index}] = "
                    f"{self._code_printer.doprint(formula)};"
                )

        elif function == "sws":
            # Forward substitution in topological order: each entry refers to
            #  the total derivatives of the preceding entries via the `dwsdp`
            #  symbols, which are bound to the output.
            dwsdp = self.model.sym("dwsdp")
            cases = {}
            for ipar in range(self.model.num_par()):
                nonzero = []
                for iws in range(dwsdp.shape[0]):
                    if not dwsdp[iws, ipar].is_zero:
                        nonzero.append(iws)
                    elif not equations[iws, ipar].is_zero:
                        raise AssertionError(
                            "Structurally zero static expression sensitivity "
                            f"{iws}, {ipar} has non-zero equation "
                            f"{equations[iws, ipar]}."
                        )
                if not nonzero:
                    continue
                symbols = sp.Matrix([dwsdp[iws, ipar] for iws in nonzero])
                cases[ipar] = [
                    "{",
                    *self._code_printer._get_output_declarations(
                        symbols, function, 4, nonzero
                    ),
                    *self._code_printer._get_sym_lines_symbols(
                        symbols,
                        sp.Matrix([equations[iws, ipar] for iws in nonzero]),
                        function,
                        4,
                        nonzero,
                    ),
                    "}",
                ]
            lines.extend(get_switch_statement("ip", cases, 1))

        elif function in event_functions:
            cases = {
                ie: self._code_printer._get_sym_lines_array(
                    equations[ie], function, 0
                )
                for ie in range(self.model.num_events())
                if not smart_is_zero_matrix(equations[ie])
            }
            lines.extend(get_switch_statement("ie", cases, 1))

        elif function in ("stau", "deltasx"):
            # Per event, `equations` holds the terms that are the same for
            #  all parameters. The explicit parameter dependence is added for
            #  those parameters that have one.
            explicit_equations = self.model.eq(
                "stau_explicit" if function == "stau" else "ddeltaxdp"
            )
            outer_cases = {}
            for ie, (shared, explicit) in enumerate(
                zip(equations, explicit_equations, strict=True)
            ):
                inner_lines = self._code_printer._get_sym_lines_array(
                    shared, function, 0
                )
                explicit_by_par: dict[int, dict[int, sp.Expr]] = {}
                for (index, ipar), formula in explicit.todok().items():
                    explicit_by_par.setdefault(ipar, {})[index] = formula
                inner_cases = {
                    ipar: self._code_printer._get_sym_lines_array(
                        sp.Matrix([formulas[i] for i in sorted(formulas)]),
                        function,
                        0,
                        indices=sorted(formulas),
                        accumulate=True,
                    )
                    for ipar, formulas in sorted(explicit_by_par.items())
                }
                inner_lines.extend(get_switch_statement("ip", inner_cases, 0))
                outer_cases[ie] = inner_lines
            lines.extend(get_switch_statement("ie", outer_cases, 1))

        elif function in event_sensi_functions:
            outer_cases = {}
            for ie, inner_equations in enumerate(equations):
                inner_lines = []
                inner_cases = {
                    ipar: self._code_printer._get_sym_lines_array(
                        inner_equations[:, ipar], function, 0
                    )
                    for ipar in range(self.model.num_par())
                    if not smart_is_zero_matrix(inner_equations[:, ipar])
                }
                inner_lines.extend(get_switch_statement("ip", inner_cases, 0))
                outer_cases[ie] = copy.copy(inner_lines)
            lines.extend(get_switch_statement("ie", outer_cases, 1))

        elif function in row_functions:
            # one case per row (observable), assigning the entries of that
            #  row, with indices relative to the start of the row
            row_ptrs = self.model.colptrs(function)
            cases = {
                iy: self._code_printer._get_sym_lines_array(
                    equations[row_ptrs[iy] : row_ptrs[iy + 1], :], function, 0
                )
                for iy in range(len(row_ptrs) - 1)
                if row_ptrs[iy + 1] > row_ptrs[iy]
            }
            lines.extend(get_switch_statement("iy", cases, 1))

        elif (
            function in sensi_functions
            and equations.shape[1] == self.model.num_par()
        ):
            cases = {
                ipar: self._code_printer._get_sym_lines_array(
                    equations[:, ipar], function, 0
                )
                for ipar in range(self.model.num_par())
                if not smart_is_zero_matrix(equations[:, ipar])
            }
            lines.extend(get_switch_statement("ip", cases, 1))
        elif function in multiobs_functions:
            if function in sparse_functions:
                cases = {
                    iobs: self._code_printer._get_sym_lines_array(
                        equations[iobs], function, 0
                    )
                    for iobs in range(self.model.num_obs())
                    if not smart_is_zero_matrix(equations[iobs])
                }
            else:
                cases = {
                    iobs: self._code_printer._get_sym_lines_array(
                        equations[:, iobs], function, 0
                    )
                    for iobs in range(equations.shape[1])
                    if not smart_is_zero_matrix(equations[:, iobs])
                }
            if function.startswith(("Jz", "dJz", "Jrz", "dJrz")):
                iterator = "iz"
            else:
                iterator = "iy"
            lines.extend(get_switch_statement(iterator, cases, 1))

        elif (
            function in self.model.sym_names()
            and function not in non_unique_id_symbols
        ):
            symbols = (
                self.model.sparsesym(function)
                if function in sparse_functions
                else self.model.sym(function)
            )

            if function in ("w", "dwdw", "dwdx", "dwdp"):
                # References to every output are declared once, up front,
                # covering both the static and dynamic subsets below.
                lines += self._code_printer._get_output_declarations(
                    symbols, function, 4
                )

                # Split into a block of static and dynamic expressions.
                static_idxs = self.model.static_indices(function)
                if len(static_idxs) > 0:
                    tmp_lines = self._code_printer._get_sym_lines_symbols(
                        sp.Matrix([[symbols[i]] for i in static_idxs]),
                        sp.Matrix([equations[i] for i in static_idxs]),
                        function,
                        8,
                        static_idxs,
                    )
                    if tmp_lines:
                        lines.extend(
                            [
                                "    // static expressions",
                                "    if (include_static) {",
                                *tmp_lines,
                                "    }",
                            ]
                        )

                # dynamic expressions
                dynamic_idxs = self.model.dynamic_indices(function)
                if len(dynamic_idxs):
                    tmp_lines = self._code_printer._get_sym_lines_symbols(
                        sp.Matrix([[symbols[i]] for i in dynamic_idxs]),
                        sp.Matrix([equations[i] for i in dynamic_idxs]),
                        function,
                        4,
                        dynamic_idxs,
                    )
                    if tmp_lines:
                        lines.append("\n    // dynamic expressions")
                        lines.extend(tmp_lines)

            else:
                lines += self._code_printer._get_output_declarations(
                    symbols, function, 4
                )
                lines += self._code_printer._get_sym_lines_symbols(
                    symbols, equations, function, 4
                )

        else:
            lines += self._code_printer._get_sym_lines_array(
                equations, function, 4
            )

        return [line for line in lines if line]

    def _get_create_splines_body(self):
        if not self.model._splines:
            return ["    return {};"]

        ind4 = " " * 4
        ind8 = " " * 8

        body = ["return {"]
        for ispl, spline in enumerate(self.model._splines):
            if isinstance(spline.nodes, splines.UniformGrid):
                start = self._code_printer.doprint(spline.nodes.start)
                stop = self._code_printer.doprint(spline.nodes.stop)
                nodes = f"{ind8}{{{start}, {stop}}}, "
            else:
                nodes = f"{ind8}{{{', '.join(map(self._code_printer.doprint, spline.nodes))}}}, "

            # vector with the node values
            values = f"{ind8}{{{', '.join(map(self._code_printer.doprint, spline.values_at_nodes))}}}, "
            # vector with the slopes
            if spline.derivatives_by_fd:
                slopes = f"{ind8}{{}},"
            else:
                slopes = f"{ind8}{{{', '.join(map(self._code_printer.doprint, spline.derivatives_at_nodes))}}},"

            body.extend(
                [
                    f"{ind4}HermiteSpline(",
                    nodes,
                    values,
                    slopes,
                ]
            )

            bc_to_cpp = {
                None: "SplineBoundaryCondition::given, ",
                "zeroderivative": "SplineBoundaryCondition::zeroDerivative, ",
                "natural": "SplineBoundaryCondition::natural, ",
                "zeroderivative+natural": "SplineBoundaryCondition::naturalZeroDerivative, ",
                "periodic": "SplineBoundaryCondition::periodic, ",
            }
            for bc in spline.bc:
                try:
                    body.append(ind8 + bc_to_cpp[bc])
                except KeyError:
                    raise ValueError(
                        f"Unknown boundary condition '{bc}' "
                        "found in spline object"
                    )
            extrapolate_to_cpp = {
                None: "SplineExtrapolation::noExtrapolation, ",
                "polynomial": "SplineExtrapolation::polynomial, ",
                "constant": "SplineExtrapolation::constant, ",
                "linear": "SplineExtrapolation::linear, ",
                "periodic": "SplineExtrapolation::periodic, ",
            }
            for extr in spline.extrapolate:
                try:
                    body.append(ind8 + extrapolate_to_cpp[extr])
                except KeyError:
                    raise ValueError(
                        f"Unknown extrapolation '{extr}' "
                        "found in spline object"
                    )
            line = ind8
            line += "true, " if spline.derivatives_by_fd else "false, "
            line += (
                "true, "
                if isinstance(spline.nodes, splines.UniformGrid)
                else "false, "
            )
            line += "true" if spline.logarithmic_parametrization else "false"
            body.append(line)
            body.append(f"{ind4}),")

        body.append("};")
        return ["    " + line for line in body]

    def _get_explicit_roots_body(self) -> list[str]:
        events = self.model.events()
        lines = []
        trigger_syms = self.model.explicit_trigger_symbols

        for event_idx, event in enumerate(events):
            # one entry per event with explicit trigger times, matching
            #  `DEModel.num_events_solver`
            if not event.has_explicit_trigger_times(trigger_syms):
                continue

            line = (
                "    {"
                + ", ".join(
                    self._code_printer.doprint(tt)
                    for tt in event.get_trigger_times()
                )
                + "},"
            )
            if event_idx == len(events) - 1:
                line = line[:-1]  # remove trailing comma for last event
            lines.append(line)

        if not lines:
            return []

        return ["    return {", *(" " * 4 + line for line in lines), "    };"]

    def _write_wrapfunctions_cpp(self) -> None:
        """
        Write model-specific 'wrapper' file (``wrapfunctions.cpp``).
        """
        template_data = {"MODELNAME": self.model_name}
        apply_template(
            TEMPLATE_DIR / "wrapfunctions.template.cpp",
            os.path.join(self.model_path, "wrapfunctions.cpp"),
            template_data,
        )

    def _write_wrapfunctions_header(self) -> None:
        """
        Write model-specific header file (``wrapfunctions.h``).
        """
        template_data = {"MODELNAME": str(self.model_name)}
        apply_template(
            TEMPLATE_DIR / "wrapfunctions.template.h",
            os.path.join(self.model_path, "wrapfunctions.h"),
            template_data,
        )

    def _write_model_header_cpp(self) -> None:
        """
        Write model-specific header and cpp file (MODELNAME.{h,cpp}).
        """
        model_type = "ODE" if self.model.is_ode() else "DAE"

        def event_initializer(event: Event) -> str:
            """Return amici::Event initializer for the given event."""
            init = AmiciCxxCodePrinter.print_bool(event.get_initial_value())
            priority = event.get_priority()
            priority = (
                "NAN"
                if priority is None
                else self._code_printer.doprint(priority)
            )
            trig_val = AmiciCxxCodePrinter.print_bool(
                event.uses_values_from_trigger_time
            )
            return f'Event("{event.get_id()}", {trig_val}, {init}, {priority})'

        def event_initializer_list() -> str:
            if events := self.model.events():
                lst = f",\n{' ' * 18}".join(map(event_initializer, events))
                return f"\n{' ' * 18}{lst}\n{' ' * 14}"
            return ""

        output_parameter_idxs = self.model.output_parameter_indices()

        tpl_data = {
            "MODEL_TYPE_LOWER": model_type.lower(),
            "MODEL_TYPE_UPPER": model_type,
            "MODELNAME": self.model_name,
            "NX_RDATA": self.model.num_states_rdata(),
            "NXTRUE_RDATA": self.model.num_states_rdata(),
            "NX_SOLVER": self.model.num_states_solver(),
            "NXTRUE_SOLVER": self.model.num_states_solver(),
            "NX_REINIT": self.model.num_state_reinits(),
            "NY": self.model.num_obs(),
            "NYTRUE": self.model.num_obs(),
            "NZ": self.model.num_eventobs(),
            "NZTRUE": self.model.num_eventobs(),
            "NEVENT": self.model.num_events(),
            "NEVENT_SOLVER": self.model.num_events_solver(),
            "NOBJECTIVE": "1",
            "NSPL": len(self.model._splines),
            "NW": len(self.model.sym("w")),
            "NWS": len(self.model.sym("ws")),
            "NDWDP": len(
                self.model.sparsesym(
                    "dwdp", force_generate=self.generate_sensitivity_code
                )
            ),
            "NDWDX": len(self.model.sparsesym("dwdx")),
            "NDWDW": len(self.model.sparsesym("dwdw")),
            "NDXDOTDW": len(self.model.sparsesym("dxdotdw")),
            "NDXDOTDP_EXPLICIT": len(
                self.model.sparsesym(
                    "dxdotdp_explicit",
                    force_generate=self.generate_sensitivity_code,
                )
            ),
            "NDXDOTDX_EXPLICIT": len(self.model.sparsesym("dxdotdx_explicit")),
            "NDJYDY": "std::vector<int>"
            + get_initializer_list(map(len, self.model.sparsesym("dJydy"))),
            "NDJYDSIGMAY": "std::vector<int>"
            + get_initializer_list(
                map(len, self.model.sparsesym("dJydsigmay"))
            ),
            "NDSIGMAYDY": len(self.model.sparsesym("dsigmaydy")),
            "NDYDX": len(self.model.sparsesym("dydx")),
            "NDYDP": len(
                self.model.sparsesym(
                    "dydp", force_generate=self.generate_sensitivity_code
                )
            ),
            "NDSIGMAYDP": len(
                self.model.sparsesym(
                    "dsigmaydp", force_generate=self.generate_sensitivity_code
                )
            ),
            "NDXRDATADXSOLVER": len(self.model.sparsesym("dx_rdatadx_solver")),
            "NDXRDATADTCL": len(self.model.sparsesym("dx_rdatadtcl")),
            "NDTOTALCLDXRDATA": len(self.model.sparsesym("dtotal_cldx_rdata")),
            "UBW": self.model.num_states_solver(),
            "LBW": self.model.num_states_solver(),
            "NP": self.model.num_par(),
            "NK": self.model.num_const(),
            "O2MODE": "amici::SecondOrderMode::none",
            # using code printer ensures proper handling of nan/inf
            "FREE_PARAMETERS": self._code_printer.doprint(self.model.val("p"))[
                1:-1
            ],
            "FIXED_PARAMETERS": self._code_printer.doprint(
                self.model.val("k")
            )[1:-1],
            "FREE_PARAMETER_NAMES_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "p"
            ),
            "STATE_NAMES_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "x_rdata"
            ),
            "STATE_NAMES_SOLVER_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "x_solver"
            ),
            "FIXED_PARAMETER_NAMES_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "k"
            ),
            "OBSERVABLE_NAMES_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "y"
            ),
            "NOISE_DISTRIBUTIONS_INITIALIZER_LIST": "\n".join(
                f"{_noise_distribution_to_cxx(dist)}, // y[{idx}]"
                for idx, dist in enumerate(
                    self.model.get_noise_distributions()
                )
            ),
            "EVENT_NOISE_DISTRIBUTIONS_INITIALIZER_LIST": "\n".join(
                f"{_noise_distribution_to_cxx(dist)}, // z[{idx}]"
                for idx, dist in enumerate(
                    self.model.get_event_noise_distributions()
                )
            ),
            "EXPRESSION_NAMES_INITIALIZER_LIST": self._get_symbol_name_initializer_list(
                "w"
            ),
            "FREE_PARAMETER_IDS_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "p"
            ),
            "STATE_IDS_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "x_rdata"
            ),
            "STATE_IDS_SOLVER_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "x_solver"
            ),
            "FIXED_PARAMETER_IDS_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "k"
            ),
            "OBSERVABLE_IDS_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "y"
            ),
            "EXPRESSION_IDS_INITIALIZER_LIST": self._get_symbol_id_initializer_list(
                "w"
            ),
            "STATE_IDXS_SOLVER_INITIALIZER_LIST": ", ".join(
                str(idx)
                for idx, state in enumerate(self.model.states())
                if not state.has_conservation_law()
            ),
            "REINIT_FIXPAR_INITCOND": AmiciCxxCodePrinter.print_bool(
                self.allow_reinit_fixpar_initcond
            ),
            "N_OUTPUT_PARAMETERS": len(output_parameter_idxs),
            "OUTPUT_PARAMETER_IDXS_INITIALIZER_LIST": ", ".join(
                map(str, output_parameter_idxs)
            ),
            "AMICI_VERSION_STRING": __version__,
            "AMICI_COMMIT_STRING": __commit__,
            "W_RECURSION_DEPTH": self.model._w_recursion_depth,
            "W_RECURSION_DEPTH_DYNAMIC": self.model.w_recursion_depth_dynamic,
            "EVENT_LIST_INITIALIZER": event_initializer_list(),
            "Z2EVENT": ", ".join(map(str, self.model._z2event)),
            "ID": ", ".join(
                str(float(isinstance(s, DifferentialState)))
                for s in self.model.states()
                if not s.has_conservation_law()
            ),
        }

        for func_name, func_info in self.functions.items():
            if func_name in nobody_functions:
                continue

            if not func_info.body:
                tpl_data[f"{func_name.upper()}_DEF"] = ""

                if (
                    func_name in sensi_functions + sparse_sensi_functions
                    and not self.generate_sensitivity_code
                ):
                    impl = ""
                else:
                    impl = get_model_override_implementation(
                        func_name,
                        self.model_name,
                        self.model.is_ode(),
                        nobody=True,
                    )

                tpl_data[f"{func_name.upper()}_IMPL"] = impl

                if func_name in sparse_functions:
                    for indexfield in ["colptrs", "rowvals"]:
                        if (
                            func_name in sparse_sensi_functions
                            and not self.generate_sensitivity_code
                        ):
                            impl = ""
                        else:
                            impl = get_sunindex_override_implementation(
                                func_name,
                                self.model_name,
                                indexfield,
                                nobody=True,
                            )
                        tpl_data[
                            f"{func_name.upper()}_{indexfield.upper()}_DEF"
                        ] = ""
                        tpl_data[
                            f"{func_name.upper()}_{indexfield.upper()}_IMPL"
                        ] = impl
                continue

            tpl_data[f"{func_name.upper()}_DEF"] = (
                get_function_extern_declaration(
                    func_name, self.model_name, self.model.is_ode()
                )
            )
            tpl_data[f"{func_name.upper()}_IMPL"] = (
                get_model_override_implementation(
                    func_name, self.model_name, self.model.is_ode()
                )
            )
            if func_name in sparse_functions:
                tpl_data[f"{func_name.upper()}_COLPTRS_DEF"] = (
                    get_sunindex_extern_declaration(
                        func_name, self.model_name, "colptrs"
                    )
                )
                tpl_data[f"{func_name.upper()}_COLPTRS_IMPL"] = (
                    get_sunindex_override_implementation(
                        func_name, self.model_name, "colptrs"
                    )
                )
                tpl_data[f"{func_name.upper()}_ROWVALS_DEF"] = (
                    get_sunindex_extern_declaration(
                        func_name, self.model_name, "rowvals"
                    )
                )
                tpl_data[f"{func_name.upper()}_ROWVALS_IMPL"] = (
                    get_sunindex_override_implementation(
                        func_name, self.model_name, "rowvals"
                    )
                )

        if self.model.num_states_solver() == self.model.num_states_rdata():
            tpl_data["X_RDATA_DEF"] = ""
            tpl_data["X_RDATA_IMPL"] = ""

        tpl_data = {k: str(v) for k, v in tpl_data.items()}

        apply_template(
            TEMPLATE_DIR / "model_header.template.h",
            os.path.join(self.model_path, f"{self.model_name}.h"),
            tpl_data,
        )

        apply_template(
            TEMPLATE_DIR / "model.template.cpp",
            os.path.join(self.model_path, f"{self.model_name}.cpp"),
            tpl_data,
        )

    def _get_symbol_name_initializer_list(self, name: str) -> str:
        """
        Get SBML name initializer list for vector of names for the given
        model entity

        :param name:
            any key present in ``self.model._syms``

        :return:
            Template initializer list of names
        """
        if name == "x_solver":
            # The current x_solver symbols are different from the names we
            #  want here
            names = [
                state.get_name()
                for state in self.model.states()
                if not state.has_conservation_law()
            ]
        elif name == "w":
            # `ReturnData::w` holds `w` followed by `ws`
            names = self.model.name("w") + self.model.name("ws")
        else:
            names = self.model.name(name)

        return "\n".join(
            f'"{symbol}", // {name}[{idx}]' for idx, symbol in enumerate(names)
        )

    def _get_symbol_id_initializer_list(self, name: str) -> str:
        """
        Get C++ initializer list for vector of names for the given model
        entity

        :param name:
            any key present in ``self.model._syms``

        :return:
            Template initializer list of ids
        """
        if name == "x_solver":
            # The current x_solver symbols are different from the ones we
            #  want here
            syms = [
                state.get_sym()
                for state in self.model.states()
                if not state.has_conservation_law()
            ]
        elif name == "w":
            # `ReturnData::w` holds `w` followed by `ws`
            syms = list(self.model.sym("w")) + list(self.model.sym("ws"))
        else:
            syms = self.model.sym(name)

        original_ids = self.model.reserved_symbol_original_ids
        return "\n".join(
            # NOT self._code_printer.doprint(symbol): that mangles for C++
            # use; public ids must stay exactly as the user named them.
            f'"{original_ids.get(symbol.name, symbol.name)}", // {name}[{idx}]'
            for idx, symbol in enumerate(syms)
        )

    def _write_c_make_file(self):
        """Write CMake ``CMakeLists.txt`` file for this model."""
        sources = "\n".join(
            sorted(
                f + " "
                for f in os.listdir(self.model_path)
                if f.endswith(
                    (".cpp", ".h"),
                )
                and f != "main.cpp"
            )
        )

        template_data = {
            "MODELNAME": self.model_name,
            "SOURCES": sources,
            # Use major.minor.patch for find_package compatibility.
            # CMake version only has number components, no ".dev", ".post", ...
            "AMICI_VERSION": ".".join(__version__.split(".")[:3]),
        }
        apply_template(
            MODEL_CMAKE_TEMPLATE_FILE,
            Path(self.model_path, "CMakeLists.txt"),
            template_data,
        )

    def _write_swig_files(self) -> None:
        """Write SWIG interface files for this model."""
        Path(self.model_swig_path).mkdir(exist_ok=True)
        template_data = {"MODELNAME": self.model_name}
        apply_template(
            TEMPLATE_DIR / "modelname.template.i",
            Path(self.model_swig_path, self.model_name + ".i"),
            template_data,
        )
        shutil.copy(
            SWIG_CMAKE_TEMPLATE_FILE,
            Path(self.model_swig_path, "CMakeLists.txt"),
        )

    def _write_module_setup(self) -> None:
        """
        Create a setuptools ``setup.py`` file for compile the model module.
        """

        template_data = {
            "MODELNAME": self.model_name,
            "AMICI_VERSION": __version__,
            "PACKAGE_VERSION": "0.1.0",
        }
        apply_template(
            TEMPLATE_DIR / "setup.template.py",
            Path(self.model_path, "setup.py"),
            template_data,
        )
        apply_template(
            TEMPLATE_DIR / "MANIFEST.template.in",
            Path(self.model_path, "MANIFEST.in"),
            {},
        )
        # write __init__.py for the model module
        Path(self.model_path, self.model_name).mkdir(exist_ok=True)

        apply_template(
            TEMPLATE_DIR / "__init__.template.py",
            Path(self.model_path, self.model_name, "__init__.py"),
            template_data
            | {
                "OUTPUT_PARAMETER_OBSERVABLES": repr(
                    self.model.output_parameter_observables()
                ),
            },
        )

    def set_paths(self, output_dir: str | Path | None = None) -> None:
        """
        Set output paths for the model and create if necessary

        :param output_dir:
            relative or absolute path where the generated model
            code is to be placed. If ``None``, this will default to
            ``amici-{self.model_name}`` in the current working directory.
            will be created if it does not exist.

        """
        if output_dir is None:
            output_dir = get_model_dir(self.model_name)

        self.model_path = os.path.abspath(output_dir)
        self.model_swig_path = os.path.join(self.model_path, "swig")

    def set_name(self, model_name: str) -> None:
        """
        Sets the model name

        :param model_name:
            name of the model (may only contain upper and lower case letters,
            digits and underscores, and must not start with a digit). It must
            not be the name of a generated source file or directory (e.g.,
            ``x0``), independent of the case.
        """
        if not is_valid_identifier(model_name):
            raise ValueError(
                f"'{model_name}' is not a valid model name. "
                "Model name may only contain upper and lower case letters, "
                "digits and underscores, and must not start with a digit."
            )
        # the model name is used for source files and the package directory,
        #  next to the generated files and directories (case-insensitive file
        #  systems)
        reserved_names = {
            *(name for name, info in functions.items() if info.generate_body),
            "main",
            "wrapfunctions",
            "swig",
        }
        if model_name.casefold() in {n.casefold() for n in reserved_names}:
            raise ValueError(
                f"'{model_name}' is not a valid model name. "
                "Model name must not be the name of a generated source file "
                "or directory (case-insensitive), such as 'x0', 'xdot', "
                "'main' or 'swig'."
            )

        self.model_name = model_name


def is_valid_identifier(x: str) -> bool:
    """
    Check whether `x` is a valid identifier for conditions, parameters,
    observables... . Identifiers may only contain upper and lower case letters,
    digits and underscores, and must not start with a digit.

    :param x:
        string to check

    :return:
        ``True`` if valid, ``False`` otherwise
    """

    return IDENTIFIER_PATTERN.match(x) is not None


def _write_gitignore(dest_dir: Path) -> None:
    """Write .gitignore file.

    Generate a `.gitignore` file to ignore a model directory.

    :param dest_dir:
        Path to the directory to write the `.gitignore` file to.
    """
    dest_dir.mkdir(exist_ok=True, parents=True)

    with open(dest_dir / ".gitignore", "w") as f:
        f.write("**")


def _noise_distribution_to_cxx(noise_distribution: str) -> str:
    """Get the ``amici::NoiseDistribution`` value for a canonical id."""
    return f"NoiseDistribution::{noise_distribution.replace('-', '_')}"
