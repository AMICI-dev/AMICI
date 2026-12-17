"""Miscellaneous AMICI Python interface tests"""

import pytest
import sympy as sp
from amici.exporters.sundials.cxxcodeprinter import csc_matrix
from amici.exporters.sundials.de_export import _cxx_string_literal
from amici.importers.utils import symbol_with_assumptions
from amici.testing import skip_on_valgrind


@skip_on_valgrind
def test_csc_matrix():
    """Test sparse CSC matrix creation"""
    matrix = sp.Matrix([[1, 0], [2, 3]])
    (
        symbol_col_ptrs,
        symbol_row_vals,
        sparse_list,
        symbol_list,
        sparse_matrix,
    ) = csc_matrix(
        matrix,
        rownames=[sp.Symbol("a1"), sp.Symbol("a2")],
        colnames=[sp.Symbol("b1"), sp.Symbol("b2")],
    )

    assert symbol_col_ptrs == [0, 2, 3]
    assert symbol_row_vals == [0, 1, 1]
    assert sparse_list == sp.Matrix([[1], [2], [3]])
    assert symbol_list == [
        symbol_with_assumptions("da1_db1"),
        symbol_with_assumptions("da2_db1"),
        symbol_with_assumptions("da2_db2"),
    ]
    assert str(sparse_matrix) == "Matrix([[da1_db1, 0], [da2_db1, da2_db2]])"


@skip_on_valgrind
def test_csc_matrix_empty():
    """Test sparse CSC matrix creation for empty matrix"""
    matrix = sp.Matrix()
    (
        symbol_col_ptrs,
        symbol_row_vals,
        sparse_list,
        symbol_list,
        sparse_matrix,
    ) = csc_matrix(matrix, rownames=[], colnames=[])

    assert symbol_col_ptrs == []
    assert symbol_row_vals == []
    assert sparse_list == sp.Matrix(0, 0, [])
    assert symbol_list == []
    assert str(sparse_matrix) == "Matrix(0, 0, [])"


@skip_on_valgrind
def test_csc_matrix_vector():
    """Test sparse CSC matrix creation from matrix slice"""
    matrix = sp.Matrix([[1, 0], [2, 3]])
    (
        symbol_col_ptrs,
        symbol_row_vals,
        sparse_list,
        symbol_list,
        sparse_matrix,
    ) = csc_matrix(
        matrix[:, 0],
        colnames=[sp.Symbol("b")],
        rownames=[sp.Symbol("a1"), sp.Symbol("a2")],
    )

    assert symbol_col_ptrs == [0, 2]
    assert symbol_row_vals == [0, 1]
    assert sparse_list == sp.Matrix([[1], [2]])
    assert symbol_list == [
        symbol_with_assumptions("da1_db"),
        symbol_with_assumptions("da2_db"),
    ]
    assert str(sparse_matrix) == "Matrix([[da1_db], [da2_db]])"

    # Test continuation of numbering of symbols
    (
        symbol_col_ptrs,
        symbol_row_vals,
        sparse_list,
        symbol_list,
        sparse_matrix,
    ) = csc_matrix(
        matrix[:, 1],
        colnames=[sp.Symbol("b")],
        rownames=[sp.Symbol("a1"), sp.Symbol("a2")],
        identifier=1,
    )

    assert symbol_col_ptrs == [0, 1]
    assert symbol_row_vals == [1]
    assert sparse_list == sp.Matrix([[3]])
    assert symbol_list == [symbol_with_assumptions("da2_db_1")]
    assert str(sparse_matrix) == "Matrix([[0], [da2_db_1]])"


@skip_on_valgrind
def test_match_deriv():
    from amici._symbolic.de_model import DERIVATIVE_PATTERN as pat

    def check(str, out1, out2):
        match = pat.match(str)
        assert match[1] == out1, (str, match[1], match[2])
        assert match[2] == out2, (str, match[1], match[2])

    check("dwdx", "w", "x")
    check("dx_rdatadtotal_cl", "x_rdata", "total_cl")
    check("dtotal_cldx_rdata", "total_cl", "x_rdata")
    check("dxdotdw", "xdot", "w")
    check("dxdotdx_explicit", "xdot", "x")


@pytest.mark.parametrize(
    "s",
    ["", "abc", 'a "b"', "a\\nb\\", "a\nb\tc\r\x01\x7f", "µ σ 1", "€1"],
)
def test_cxx_string_literal(s):
    """Test conversion to C++ string literals."""
    literal = _cxx_string_literal(s)
    assert literal.isascii()
    assert literal[0] == literal[-1] == '"'
    # the escapes used are a subset of Python's
    decoded = literal[1:-1].encode().decode("unicode_escape")
    assert decoded.encode("latin-1").decode("utf-8") == s


def test_cxx_string_literal_nul():
    """Test that NUL characters are rejected."""
    with pytest.raises(ValueError, match="NUL"):
        _cxx_string_literal("a\0b")


def test_function_signatures_match_cxx_declarations():
    """Generated model functions take their inputs in the order of the
    `amici::AbstractModel` / `Model` / `Model_ODE` / `Model_DAE`
    declarations.

    The generated overrides forward their arguments by position, and most
    arguments are `const realtype*`, so a different order compiles, but
    silently binds the wrong arrays.
    """
    import re
    from pathlib import Path

    import amici
    from amici.exporters.sundials.cxx_functions import functions

    include_dir = Path(amici.__file__).parent / "_installation" / "include"
    # inputs that must not be swapped
    checked = (
        "p",
        "k",
        "ws",
        "dwsdp",
        "h",
        "w",
        "tcl",
        "dtcldp",
        "dx",
        "spl",
        "sspl",
    )
    # different names for the same input
    aliases = {"stcl": "dtcldp"}

    def arg_names(args: str) -> list[str]:
        # unnamed parameters (e.g., `AmiVector const&`) are not checked
        names = [
            match[-1] if (match := re.findall(r"\w+\s*$", arg.strip())) else ""
            for arg in args.split(",")
            if arg.strip()
        ]
        return [aliases.get(name, name) for name in names]

    def declarations(header: str) -> dict[str, list[list[str]]]:
        text = (include_dir / "amici" / header).read_text()
        text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
        text = re.sub(r"//[^\n]*", "", text)
        decls = {}
        for match in re.finditer(r"\bf(\w+)\s*\(([^()]*)\)", text):
            decls.setdefault(match.group(1), []).append(
                arg_names(match.group(2))
            )
        return decls

    common = [declarations("abstract_model.h"), declarations("model.h")]
    by_ode = {
        True: [*common, declarations("model_ode.h")],
        False: [*common, declarations("model_dae.h")],
    }
    n_compared = 0
    for name, info in functions.items():
        for ode in (True, False):
            if not (args := info.arguments(ode)):
                continue
            generated = arg_names(args)
            for decls in by_ode[ode]:
                for declared in decls.get(name, []):
                    if len(declared) != len(generated):
                        continue
                    n_compared += 1
                    assert [a for a in declared if a in checked] == [
                        a for a in generated if a in checked
                    ], (name, ode, declared, generated)
    # the declarations were found at all
    assert n_compared > 50
