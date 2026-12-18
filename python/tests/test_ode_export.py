"""Miscellaneous AMICI Python interface tests"""

import re
from pathlib import Path

import pytest
import sympy as sp
from amici.exporters.sundials import de_export
from amici.exporters.sundials.cxxcodeprinter import csc_matrix
from amici.exporters.sundials.de_export import (
    _cxx_string_literal,
    _pack_by_size,
)
from amici.importers.antimony import antimony2amici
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


def test_pack_by_size():
    """Test first-fit decreasing packing of sources into groups."""
    sizes = {"a": 50, "b": 300, "c": 120, "d": 60, "e": 40, "f": 70}
    groups = _pack_by_size(sizes, 150)
    # larger items alone, others first-fit by decreasing size
    assert groups == [["b"], ["c"], ["d", "f"], ["a", "e"]]
    # independent of the input order
    assert _pack_by_size(dict(reversed(sizes.items())), 150) == groups
    # ties are broken by name
    assert _pack_by_size({"y": 2, "x": 2, "z": 2}, 4) == [["x", "y"], ["z"]]
    assert _pack_by_size(sizes, 1000) == [sorted(sizes)]
    assert _pack_by_size({}, 100) == []


@skip_on_valgrind
def test_translation_units(tempdir, monkeypatch):
    """Test grouping generated sources into translation units.

    A small size limit forces both single-file and multi-file translation
    units, which the default limit doesn't produce for small models.
    Compiling grouped sources is covered by the other tests that compile
    models.
    """
    max_size = 1500
    monkeypatch.setattr(
        de_export, "MAX_TRANSLATION_UNIT_SOURCE_SIZE", max_size
    )
    model_name = "tu_test"
    antimony2amici(
        """
        model test
            k1 = 0.5
            A = 2
            A' = -k1 * A
        end
        """,
        model_name=model_name,
        output_dir=tempdir,
        observation_model=None,
        compile=False,
    )

    # every generated source is compiled exactly once: either listed in the
    # CMake source list, or included by exactly one listed source
    model_dir = Path(tempdir)
    tu_pattern = re.compile(rf"{model_name}_tu\d+\.cpp")
    cmake_lists = (model_dir / "CMakeLists.txt").read_text()
    listed = re.search(r"set\(SRC_LIST_LIB ([^)]*)\)", cmake_lists).group(1)
    listed = [f for f in listed.split() if f.endswith(".cpp")]
    tu_files = [f for f in listed if tu_pattern.fullmatch(f)]
    singles = [f for f in listed if f not in tu_files]
    assert tu_files
    assert "generic_model.cpp" in singles
    assert set(singles) - {"generic_model.cpp"}
    compiled = list(singles)
    for f in tu_files:
        included = re.findall(
            r'^#include "(.*)"$', (model_dir / f).read_text(), re.M
        )
        assert len(included) > 1
        assert (
            sum((model_dir / i).stat().st_size for i in included) <= max_size
        )
        compiled.extend(included)
    generated = [
        f.name
        for f in model_dir.glob("*.cpp")
        if f.name != "main.cpp" and not tu_pattern.fullmatch(f.name)
    ]
    assert sorted(compiled) == sorted(generated)
