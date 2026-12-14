"""Miscellaneous AMICI Python interface tests"""

import os
import re
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import amici
import pytest
import sympy as sp
from amici._installation.custom_commands import AmiciBuildPy
from amici.importers.utils import (
    maximum_bipartite_matching,
    noise_distribution_to_cost_function,
    smart_subs_dict,
    symbol_with_assumptions,
    sympify_str,
)
from amici.sim.sundials import (
    ParameterScaling,
    parameter_scaling_from_int_vector,
)
from amici.testing import skip_on_valgrind
from setuptools import Distribution


def test_parameter_scaling_from_int_vector():
    """Ensure we can generate a ParameterScaling vector from Python"""

    scale_vector = parameter_scaling_from_int_vector(
        [
            ParameterScaling.log10,
            ParameterScaling.ln,
            ParameterScaling.none,
        ]
    )

    assert scale_vector[0] == ParameterScaling.log10
    assert scale_vector[1] == ParameterScaling.ln
    assert scale_vector[2] == ParameterScaling.none


@skip_on_valgrind
def test_hill_function_dwdx():
    """Kinetic laws with Hill functions, may lead to NaNs in the Jacobian
    if involved states are zero if not properly arranged symbolically.
    Test that what we are applying the right sympy simplification."""

    w = sp.Matrix([[sp.sympify("Pow(x1, p1) / (Pow(x1, p1) + a)")]])
    x1 = sp.Symbol("x1")
    dwdx = w.diff(x1)

    def has_zero_denominator(expr):
        return any(
            sp.denom(term).subs(x1, 0) == 0 for term in sp.Add.make_args(expr)
        )

    # Verify that without simplification we fail
    assert has_zero_denominator(dwdx[0])

    # Test that powsimp does the job
    dwdx = dwdx.applyfunc(lambda x: sp.powsimp(x, deep=True))
    assert not has_zero_denominator(dwdx[0])
    with sp.evaluate(False):
        res = dwdx.subs({"x1": 0.0})
    _ = str(res)


@skip_on_valgrind
@pytest.mark.skipif(
    os.environ.get("AMICI_SKIP_CMAKE_TESTS", "") == "TRUE",
    reason="skipping cmake based test",
)
def test_cmake_compilation(sbml_example_presimulation_module):
    """Check that CMake build succeeds for one of the models generated during
    Python tests"""

    source_dir = os.path.dirname(sbml_example_presimulation_module.__path__[0])
    build_dir = f"{source_dir}/build"
    # path hint for amici base installation, in case CMake configuration has
    #  not been exported
    amici_dir = (Path(__file__).parents[2] / "build").absolute()
    cmd = (
        f"set -e; "
        f"cmake -S {source_dir} -B '{build_dir}' "
        f"-DCMAKE_BUILD_TYPE=Debug -DAmici_DIR={amici_dir}; "
        f"cmake --build '{build_dir}' --config Debug"
    )

    try:
        subprocess.run(
            cmd,
            shell=True,
            check=True,
            capture_output=True,
        )
    except subprocess.CalledProcessError as e:
        print(e.stdout.decode())
        print(e.stderr.decode())
        raise


@skip_on_valgrind
@pytest.mark.skipif(sys.platform == "win32", reason="requires POSIX shell")
def test_model_rebuild_reruns_swig_on_swig_change(tmp_path, monkeypatch):
    """Check that rebuilding a model reruns SWIG if the SWIG version changed,
    even if the SWIG executable path and the interface file didn't.

    Also checks that the build uses cmake and ninja of the current Python
    environment.
    """
    from amici.exporters.sundials import compile as compile_module
    from amici.exporters.sundials.compile import build_model_extension
    from amici.importers.antimony import antimony2amici

    # The fake SWIG version below would otherwise fail the version check.
    monkeypatch.setattr(
        compile_module, "_check_swig_version", lambda swig: None
    )

    real_swig = os.environ.get("SWIG") or shutil.which("swig")

    # SWIG wrapper that can report a fake version and logs code generation
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake_version_file = bin_dir / "fake_version"
    swig_runs_file = bin_dir / "swig_runs"
    swig = bin_dir / "swig"
    swig.write_text(
        "#!/bin/sh\n"
        f'if [ "$1" = "-version" ] && [ -f "{fake_version_file}" ]; then\n'
        f'  echo "SWIG Version $(cat "{fake_version_file}")"; exit 0\n'
        "fi\n"
        f'case " $* " in *" -python "*) echo run >> "{swig_runs_file}";; esac\n'
        f'exec "{real_swig}" "$@"\n'
    )
    swig.chmod(0o755)
    monkeypatch.setenv("SWIG", str(swig))

    # Also check that the model build uses cmake and ninja of the current
    #  Python environment, not broken ones that come first on PATH.
    from amici._installation.build_tools import _get_env_tool_dir

    if _get_env_tool_dir("cmake") and _get_env_tool_dir("ninja"):
        for tool in ("cmake", "ninja"):
            _write_fake_tool(bin_dir, tool)
        monkeypatch.setenv(
            "PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}"
        )

    module_name = "test_model_rebuild_reruns_swig"
    model_dir = tmp_path / module_name
    antimony2amici(
        "x = 1; x' = -x",
        model_name=module_name,
        output_dir=model_dir,
    )
    assert swig_runs_file.read_text().count("run") == 1

    # rebuild with a "different" SWIG version, without regenerating the model
    fake_version_file.write_text("9.9.9")
    build_model_extension(model_dir)
    assert swig_runs_file.read_text().count("run") == 2

    # the CMake cache must not keep the previous SWIG version
    (cmake_cache,) = model_dir.rglob("CMakeCache.txt")
    assert re.search(
        r"^SWIG_VERSION:STRING=9\.9\.9$",
        cmake_cache.read_text(),
        re.MULTILINE,
    )


@skip_on_valgrind
@pytest.mark.parametrize("flatten_first", [True, False])
def test_smart_subs_dict(flatten_first):
    expr_str = "c + d"
    subs_dict = {
        "c": "a + b",
        "d": "c + a",
    }
    expected_default_str = "3*a + 2*b"
    expected_reverse_str = "2*a + b + c"

    expr_sym = sp.sympify(expr_str)
    subs_sym = {sp.sympify(k): sp.sympify(v) for k, v in subs_dict.items()}
    expected_default = sp.sympify(expected_default_str)
    expected_reverse = sp.sympify(expected_reverse_str)

    result_default = smart_subs_dict(
        expr_sym, subs_sym, flatten_first=flatten_first
    )
    result_reverse = smart_subs_dict(
        expr_sym, subs_sym, reverse=False, flatten_first=flatten_first
    )

    assert sp.simplify(result_default - expected_default).is_zero
    assert sp.simplify(result_reverse - expected_reverse).is_zero


@skip_on_valgrind
def test_get_default_argument():
    # no default
    with pytest.raises(ValueError):
        amici._get_default_argument(lambda x: x, "x")

    # non-existant parameter
    with pytest.raises(KeyError):
        amici._get_default_argument(lambda x: x, "y")

    # okay
    assert amici._get_default_argument(lambda x=1: x, "x") == 1


def _write_fake_swig(path: Path) -> Path:
    """Create a fake ``swig`` executable that only reports its version."""
    path.mkdir(parents=True, exist_ok=True)
    swig = path / "swig"
    swig.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "-version" ]; then echo "SWIG Version 1.2.3"; exit 0; fi\n'
        "exit 1\n"
    )
    swig.chmod(0o755)
    return swig


@skip_on_valgrind
@pytest.mark.skipif(sys.platform == "win32", reason="requires POSIX shell")
def test_model_build_uses_env_swig(tmp_path, monkeypatch):
    """Check that model compilation uses the SWIG of the current Python
    environment, not the first one on PATH."""
    from amici._installation.build_tools import get_env_swig
    from amici.exporters.sundials import compile as compile_module

    if (env_swig := get_env_swig()) is None:
        pytest.skip("no swig in the current Python environment")

    fake_swig = _write_fake_swig(tmp_path / "bin")
    monkeypatch.delenv("SWIG", raising=False)
    monkeypatch.setenv(
        "PATH", f"{fake_swig.parent}{os.pathsep}{os.environ['PATH']}"
    )

    # record the environment of the build command instead of building
    build_envs = []
    orig_run = subprocess.run

    def run(args, **kwargs):
        if args[0] == sys.executable:
            build_envs.append(kwargs["env"])
            return subprocess.CompletedProcess(args, 0, stdout=b"")
        return orig_run(args, **kwargs)

    monkeypatch.setattr(compile_module.subprocess, "run", run)

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        compile_module.build_model_extension(tmp_path)

    assert len(build_envs) == 1
    assert build_envs[0]["SWIG"] == env_swig != str(fake_swig)


def _write_fake_tool(directory: Path, name: str) -> Path:
    """Write a dummy executable ``name`` to ``directory``."""
    directory.mkdir(parents=True, exist_ok=True)
    tool = directory / name
    tool.write_text("#!/bin/sh\nexit 1\n")
    tool.chmod(0o755)
    return tool


@skip_on_valgrind
@pytest.mark.skipif(sys.platform == "win32", reason="requires POSIX shell")
def test_use_env_build_tools(tmp_path, monkeypatch):
    """Check that cmake and ninja of the current Python environment take
    precedence over those on PATH."""
    from amici._installation import build_tools

    env_dirs = {}
    for tool in ("cmake", "ninja"):
        env_dirs[tool] = tmp_path / f"env_{tool}"
        _write_fake_tool(env_dirs[tool], tool)
    monkeypatch.setattr(
        build_tools, "_get_env_tool_dir", lambda name: str(env_dirs[name])
    )
    monkeypatch.setattr(build_tools, "get_env_swig", lambda: "/env/swig")
    other_dir = tmp_path / "other"
    _write_fake_tool(other_dir, "cmake")

    def which(name, env):
        return shutil.which(name, path=env["PATH"])

    # not on PATH at all
    env = {"PATH": str(tmp_path / "empty")}
    build_tools.use_env_build_tools(env)
    assert which("cmake", env) == str(env_dirs["cmake"] / "cmake")
    assert which("ninja", env) == str(env_dirs["ninja"] / "ninja")
    assert env["SWIG"] == "/env/swig"

    # a different cmake comes first on PATH, the env one later
    orig_path = os.pathsep.join(map(str, [other_dir, *env_dirs.values()]))
    env = {"PATH": orig_path, "SWIG": "/my/swig"}
    build_tools.use_env_build_tools(env)
    # only cmake is prepended, ninja already resolves to the env one
    assert env["PATH"] == f"{env_dirs['cmake']}{os.pathsep}{orig_path}"
    assert env["SWIG"] == "/my/swig"

    # already the env tools -> PATH unchanged
    orig_path = os.pathsep.join(map(str, [*env_dirs.values(), other_dir]))
    env = {"PATH": orig_path}
    build_tools.use_env_build_tools(env)
    assert env["PATH"] == orig_path

    # PATH unset
    env = {}
    build_tools.use_env_build_tools(env)
    assert env["PATH"].endswith(os.defpath)
    assert which("cmake", env) == str(env_dirs["cmake"] / "cmake")


@skip_on_valgrind
def test_use_env_build_tools_not_activated():
    """Check that the build tools of the current Python environment are found
    if the environment is not activated."""
    from amici._installation.build_tools import (
        _get_env_tool_dir,
        use_env_build_tools,
    )

    for path in (os.devnull, ""):
        env = {"PATH": path}
        use_env_build_tools(env)
        # an empty entry would mean the current directory
        assert "" not in env["PATH"].split(os.pathsep)
        for tool in ("cmake", "ninja"):
            if (tool_dir := _get_env_tool_dir(tool)) is None:
                pytest.skip(f"no {tool} in the current Python environment")
            assert shutil.which(tool, path=env["PATH"]) == shutil.which(
                tool, path=tool_dir
            )


@skip_on_valgrind
@pytest.mark.skipif(sys.platform == "win32", reason="requires POSIX shell")
def test_model_build_swig_version_mismatch(tmp_path, monkeypatch):
    """Check that a mismatching SWIG version fails before compilation."""
    from amici.exporters.sundials.compile import build_model_extension

    fake_swig = _write_fake_swig(tmp_path / "bin")
    monkeypatch.setenv("SWIG", str(fake_swig))

    # There is nothing to build, so a CalledProcessError would mean that the
    # check did not stop the build.
    with pytest.raises(
        amici.AmiciVersionError, match=r"SWIG version mismatch.*1\.2\.3"
    ):
        build_model_extension(tmp_path)


@skip_on_valgrind
def test_model_import_swig_version_mismatch(sbml_example_presimulation_module):
    """Check that importing a model built with a different SWIG version than
    amici fails."""
    module_name = sbml_example_presimulation_module.__name__
    module_path = Path(sbml_example_presimulation_module.__file__).parents[1]
    # Run in a new process, as the model module is already imported here.
    script = (
        "import amici, amici.sim.sundials\n"
        "amici.sim.sundials._SWIG_VERSION = (1, 2, 3)\n"
        "try:\n"
        f"    amici.import_model_module({module_name!r}, {str(module_path)!r})\n"
        "except amici.AmiciVersionError as e:\n"
        "    print('AmiciVersionError:', e)\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "AmiciVersionError: SWIG version mismatch" in result.stdout, (
        result.stdout + result.stderr
    )
    assert "(1, 2, 3)" in result.stdout


def _run_python(script: str) -> str:
    """Run `script` in a fresh interpreter, turning warnings into errors.

    Returns the script's stdout.
    """
    result = subprocess.run(
        [
            sys.executable,
            "-W",
            "error",
            # as in pytest.ini (SWIG-generated extensions, e.g. libsbml)
            "-W",
            "ignore:builtin type:DeprecationWarning",
            "-c",
            script,
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


def test_import_amici_is_lazy():
    """`import amici` does not import the heavy model import machinery."""
    assert (
        _run_python(
            "import sys, amici\n"
            "print(sorted({'sympy', 'libsbml', 'amici.importers.sbml'}"
            " & set(sys.modules)))\n"
        ).strip()
        == "[]"
    )


@pytest.mark.parametrize(
    "name",
    [
        "_input_hash",
        "_model_dir",
        "_symbolic",
        "constants",
        "exporters",
        "importers",
        "logging",
        "JAXModel",
        "MeasurementChannel",
        "SbmlImporter",
        "assignment_rules_to_observables",
        # nested, after importing the parent package (but not the submodule)
        "exporters._mangling",
        "exporters.sundials",
        "exporters.sundials.cxx_functions",
        "exporters.sundials.cxxcodeprinter",
        "importers._observation_model",
        "importers.sbml",
        "importers.utils",
    ],
)
def test_implicit_submodule_access_deprecated(name):
    """Implicit access to formerly eagerly imported submodules warns."""
    parent = name.rpartition(".")[0]
    script = (
        "import warnings, amici\n"
        + (f"import amici.{parent}\n" if parent else "")
        + "with warnings.catch_warnings(record=True) as w:\n"
        "    warnings.simplefilter('always')\n"
        f"    obj = amici.{name}\n"
        f"w = [x for x in w if '`amici.{name}`' in str(x.message)]\n"
        "assert len(w) == 1, w\n"
        "assert issubclass(w[0].category, DeprecationWarning)\n"
        "assert w[0].filename == '<string>', w[0].filename\n"
        "print(type(obj).__name__)\n"
    )
    expected = {
        "JAXModel": "type",
        "MeasurementChannel": "type",
        "SbmlImporter": "type",
        "assignment_rules_to_observables": "function",
    }.get(name, "module")
    assert _run_python(script).strip() == expected


def test_from_amici_import_deprecated_attribute():
    """`from amici import SbmlImporter` warns once, pointing to the caller."""
    _run_python(
        "import warnings\n"
        "with warnings.catch_warnings(record=True) as w:\n"
        "    warnings.simplefilter('always')\n"
        "    from amici import SbmlImporter\n"
        "w = [x for x in w if '`amici.SbmlImporter`' in str(x.message)]\n"
        "assert len(w) == 1, w\n"
        "assert w[0].filename == '<string>', w[0].filename\n"
        "from amici.importers.sbml import SbmlImporter as S\n"
        "assert SbmlImporter is S\n"
    )


@pytest.mark.parametrize(
    "script",
    [
        "import amici.importers.sbml\namici.importers.sbml.SbmlImporter\n",
        "from amici import constants\nconstants.SymbolId\n",
        "from amici import _symbolic, logging\nlogging.get_logger\n",
    ],
)
def test_explicit_submodule_import_no_warning(script):
    """No deprecation warning after importing the submodule explicitly."""
    _run_python(f"import amici\n{script}")


def test_submodule_access_after_deprecated_attribute():
    """Deprecated attributes import all formerly imported submodules."""
    _run_python(
        "import amici, warnings\n"
        "with warnings.catch_warnings(action='ignore'):\n"
        "    amici.MeasurementChannel\n"
        "amici.importers.sbml.SbmlImporter\n"
        "amici.constants.SymbolId\n"
    )


def _assert_valid_matching(edges, matching):
    """Check that `matching` is a matching in the bipartite graph `edges`."""
    assert all(right in edges[left] for left, right in matching.items())
    assert len(set(matching.values())) == len(matching)


@pytest.mark.parametrize(
    "edges, expected_size",
    [
        ({}, 0),
        ({"a": []}, 0),
        ({"a": [1], "b": []}, 1),
        # `b` needs `a` to switch from 1 to 2
        ({"a": [1, 2], "b": [1]}, 2),
        # `c` needs `b` to switch to 3, `b` needs `a` to switch to 2
        ({"a": [1, 2], "b": [1, 3], "c": [1]}, 3),
        # two left vertices compete for a single right vertex
        ({"a": [1], "b": [1]}, 1),
        ({"a": [1, 2], "b": [1, 2], "c": [1, 2]}, 2),
    ],
)
def test_maximum_bipartite_matching(edges, expected_size):
    matching = maximum_bipartite_matching(edges)
    _assert_valid_matching(edges, matching)
    assert len(matching) == expected_size


def test_maximum_bipartite_matching_long_augmenting_path():
    """Test that long augmenting paths don't hit the recursion limit."""
    n = 5000
    # left i is first matched to right i; the last left vertex then needs
    # all others to shift by one
    edges = {i: [i, i + 1] for i in range(n - 1)}
    edges[n - 1] = [0]
    matching = maximum_bipartite_matching(edges)
    _assert_valid_matching(edges, matching)
    assert len(matching) == n


def test_build_py_skips_vendored_sources(tmp_path):
    """Vendored third-party sources are not installed as package data"""
    data_file = tmp_path / "data.txt"
    data_file.touch()

    cmd = AmiciBuildPy(Distribution({"package_data": {"": ["*.txt"]}}))
    cmd.ensure_finalized()
    cmd.manifest_files = {}

    for package in (
        "amici._installation.ThirdParty",
        "amici._installation.ThirdParty.sundials.src",
    ):
        assert cmd.find_data_files(package, str(tmp_path)) == []

    assert cmd.find_data_files("amici._installation", str(tmp_path)) == [
        str(data_file)
    ]


def test_sympify_str():
    """Test the grammar of expression strings.

    See also the doctests of `sympify_str`.
    """
    x = symbol_with_assumptions("x")

    # no constants: names that are not called are symbols with canonical
    #  assumptions, including names of sympy objects and functions
    for name in (
        "pi",
        "E",
        "I",
        "S",
        "oo",
        "zoo",
        "nan",
        "true",
        "false",
        "gamma",
        "ff",
        "re",
        "factor",
        "sin",
        "Symbol",
    ):
        assert sympify_str(name) == symbol_with_assumptions(name)
    assert sympify_str("2*pi*x") == 2 * symbol_with_assumptions("pi") * x
    assert sympify_str("re*2") == 2 * symbol_with_assumptions("re")

    # called names are functions
    assert sympify_str("log(x, 10)") == sp.log(x, 10)

    # locals take precedence and their symbols are kept as is
    y = sp.Symbol("y")
    assert sympify_str("y + pi", {"y": y, "pi": sp.pi}) == y + sp.pi
    assert sympify_str("Symbol + x", {"Symbol": y}) == y + x

    # other callables are not evaluated
    for name in ("rem", "gcd", "diff", "simplify", "solve", "hash", "eval"):
        assert sympify_str(f"{name}(x, 2)") == sp.Function(name)(x, 2)
    assert sympify_str("abs(x) + pow(x, 2)") == sp.Abs(x) + x**2

    for invalid in ("x &&& y", "x.y", "x.diff(x)", "exp('pi')", "None"):
        with pytest.raises(ValueError, match="Could not parse"):
            sympify_str(invalid)
    for invalid in ("(x, 1)", "Poly(x)"):
        with pytest.raises(ValueError, match="not a mathematical expression"):
            sympify_str(invalid)


@pytest.mark.parametrize(
    "noise_distribution",
    [
        "normal",
        "log-normal",
        "log10-normal",
        "laplace",
        "log-laplace",
        "log10-laplace",
        "binomial",
        "negative-binomial",
    ],
)
def test_noise_distribution_to_cost_function(noise_distribution):
    """Test the built-in cost functions against sympy.stats densities."""
    from sympy import stats

    # y: simulation, m: measurement
    y, m, sigma = sp.symbols("y m sigma", real=True)
    ln10 = sp.log(10)
    log_m, log10_m = sp.log(m), sp.log(m, 10)
    if noise_distribution == "binomial":
        values = {y: 5, m: 2, sigma: sp.Rational(3, 10)}
    else:
        values = {y: 3, m: 2, sigma: sp.Rational(2, 5)}
    y_val, sigma_val = values[y], values[sigma]

    dist, x, jacobian = {
        "normal": (stats.Normal("X", y_val, sigma_val), m, 1),
        "log-normal": (
            stats.Normal("X", sp.log(y_val), sigma_val),
            log_m,
            1 / m,
        ),
        "log10-normal": (
            stats.Normal("X", sp.log(y_val, 10), sigma_val),
            log10_m,
            1 / (m * ln10),
        ),
        "laplace": (stats.Laplace("X", y_val, sigma_val), m, 1),
        "log-laplace": (
            stats.Laplace("X", sp.log(y_val), sigma_val),
            log_m,
            1 / m,
        ),
        "log10-laplace": (
            stats.Laplace("X", sp.log(y_val, 10), sigma_val),
            log10_m,
            1 / (m * ln10),
        ),
        "binomial": (stats.Binomial("X", y_val, sigma_val), m, 1),
        # sympy's `p` is the probability of failure
        "negative-binomial": (
            stats.NegativeBinomial(
                "X", y_val * (1 - sigma_val) / sigma_val, 1 - sigma_val
            ),
            m,
            1,
        ),
    }[noise_distribution]
    expected = -sp.log(stats.density(dist)(x) * jacobian)

    actual = noise_distribution_to_cost_function(noise_distribution)(
        y, m, sigma
    )
    assert actual.free_symbols == {y, m, sigma}
    assert float(actual.subs(values)) == pytest.approx(
        float(expected.subs(values)), rel=1e-12
    )


def test_noise_distribution_to_cost_function_custom():
    """Test parsing of custom cost function strings."""
    y, m, sigma = sp.symbols("y_renamed my sigma", real=True)

    def nllh(str_symbol):
        return f"(m{str_symbol} - {str_symbol})**2 / sigma{str_symbol} + pi"

    actual = noise_distribution_to_cost_function(nllh)(
        y, m, sigma, str_symbol="obs"
    )
    assert actual == (m - y) ** 2 / sigma + symbol_with_assumptions("pi")
