"""
Top-level module.
"""

import contextlib
import importlib
import importlib.util
import os
import subprocess
import sys
import warnings
from collections.abc import Callable
from pathlib import Path
from types import ModuleType
from typing import Any

__all__ = [
    "import_model_module",
    "AmiciVersionError",
    "get_model_root_dir",
    "get_model_dir",
    "__version__",
]


def _get_amici_path():
    """
    Determine package installation path, or, if used directly from git
    repository, get repository root
    """
    basedir = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
    if os.path.exists(os.path.join(basedir, ".git")):
        return os.path.abspath(basedir)
    return os.path.dirname(__file__)


def _get_commit_hash():
    """Get commit hash via git

    Only trusted if ``basedir`` itself is the root of the discovered
    repository -- otherwise git's upward directory search could pick up
    an unrelated ancestor repository (e.g. a venv installed inside some
    other git-tracked directory) and return its commit hash instead.
    """
    basedir = os.path.dirname(os.path.dirname(os.path.dirname(amici_path)))
    try:
        result = subprocess.run(
            ["git", "rev-parse", "--show-toplevel", "HEAD"],
            cwd=basedir,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if result.returncode == 0:
            toplevel, commit_hash = result.stdout.strip().split("\n")
            if os.path.realpath(toplevel) == os.path.realpath(basedir):
                return commit_hash
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return "unknown"


def get_model_root_dir() -> Path:
    """Get the default root directory for AMICI models.

    Get the default root directory for AMICI models for the current AMICI
    version.

    :return:
        The model root directory.
        This defaults to `{base_dir}/{amici_version}`.
        If the environment variable `AMICI_MODELS_ROOT` is set,
        it is used as `base_dir`, otherwise `amici_models` in the current
        working directory.
    """
    try:
        base_dir = Path(os.environ["AMICI_MODELS_ROOT"])
    except KeyError:
        base_dir = Path("amici_models")

    return base_dir / __version__


def get_model_dir(model_id: str | None = None, jax: bool = False) -> Path:
    """Get the default directory for the model with the given ID.

    :param model_id:
        The model ID.
    :param jax:
        Whether to get the model directory for a JAX model.
        If `True`, a suffix `_jax` is appended to the `model_id`.
    :return:
        The model directory.
        This defaults to `{root_dir}/{model_id}`, where `root_dir` is
        determined via :func:`get_model_root_dir`.
        If `model_id` is `None`, a temporary directory is created in
        `{base_dir}/{amici_version}` and returned.
    """
    base_dir = get_model_root_dir()

    suffix = "_jax" if jax else ""

    if model_id is None:
        import tempfile

        # mkdtemp requires the parent directory to exist
        base_dir.mkdir(parents=True, exist_ok=True)
        return Path(tempfile.mkdtemp(dir=base_dir, suffix=suffix))

    return base_dir / (model_id + suffix)


# Initialize AMICI paths
#: absolute root path of the amici repository or Python package
amici_path = _get_amici_path()
#: absolute path of the amici swig directory
amiciSwigPath = os.path.join(amici_path, "swig")
#: absolute path of the amici source directory
amiciSrcPath = os.path.join(amici_path, "src")
#: absolute root path of the amici module
amiciModulePath = os.path.dirname(__file__)


# Get version number from file
with open(os.path.join(amici_path, "_installation", "version.txt")) as f:
    __version__ = f.read().strip()

__commit__ = _get_commit_hash()

# Deprecated aliases, imported on first access. Importing them eagerly
# would make `import amici` expensive (sympy, libsbml).
# TODO: remove these and the shim below in a future release
_DEPRECATED_ATTRIBUTES = {
    "SbmlImporter": "amici.importers.sbml",
    "assignment_rules_to_observables": "amici.importers.sbml",
    "MeasurementChannel": "amici.importers.utils",
}

# Submodules that `import amici` used to import as a side effect, by package.
_DEPRECATED_IMPLICIT_SUBMODULES = {
    "amici": frozenset(
        {
            "_input_hash",
            "_model_dir",
            "_symbolic",
            "constants",
            "exporters",
            "importers",
            "logging",
        }
    ),
    "amici.exporters": frozenset({"_mangling", "sundials"}),
    "amici.exporters.sundials": frozenset({"cxx_functions", "cxxcodeprinter"}),
    "amici.importers": frozenset({"_observation_model", "sbml", "utils"}),
}


def _import_former_eager_imports() -> None:
    """Import the submodules that `import amici` used to import."""
    importlib.import_module(".importers.sbml", __name__)
    importlib.import_module(".importers.utils", __name__)


def _called_from_handle_fromlist(depth: int) -> bool:
    """Check whether the caller `depth` frames up is `_handle_fromlist`.

    For `from package import name`, the import machinery's
    `_handle_fromlist` first probes the attribute via `hasattr`.
    """
    try:
        frame = sys._getframe(depth)
    except ValueError:
        # no Python caller, e.g., attribute access from C
        return False
    return frame.f_code.co_name == "_handle_fromlist"


def _deprecated_implicit_submodule(package: str, name: str) -> ModuleType:
    """Import a formerly implicitly imported submodule, with a warning.

    To be called from the module ``__getattr__`` of `package`.
    """
    if name not in _DEPRECATED_IMPLICIT_SUBMODULES.get(package, ()) or (
        # `from package import name`: an explicit import, no warning.
        # The import machinery imports the submodule on AttributeError.
        _called_from_handle_fromlist(3)
    ):
        raise AttributeError(f"module {package!r} has no attribute {name!r}")

    # Warn first: if the warning raises, it must raise on every access.
    warnings.warn(
        f"Accessing `{package}.{name}` without importing it is deprecated "
        "and will stop working in a future release. Explicitly import "
        f"the module you use, e.g., `import {package}.{name}`.",
        DeprecationWarning,
        stacklevel=3,
    )
    _import_former_eager_imports()
    return importlib.import_module(f"{package}.{name}")


def __getattr__(name: str) -> Any:
    if (module_name := _DEPRECATED_ATTRIBUTES.get(name)) is not None:
        # `from amici import name` first checks `hasattr(amici, name)` and
        # then gets the attribute: only warn for the latter, so that the
        # warning points to the caller.
        if not _called_from_handle_fromlist(2):
            warnings.warn(
                f"`amici.{name}` is deprecated and will be removed in a "
                f"future release. Use `{module_name}.{name}` instead.",
                DeprecationWarning,
                stacklevel=2,
            )
        # Import everything, not only `module_name`. Otherwise, a partially
        # imported subpackage would hide its submodules from the
        # deprecation shim.
        _import_former_eager_imports()
        # not cached in `globals()`, so that every access warns
        return getattr(importlib.import_module(module_name), name)

    if name in _DEPRECATED_IMPLICIT_SUBMODULES[__name__]:
        return _deprecated_implicit_submodule(__name__, name)

    if name == "JAXModel":
        # warn only once for `from amici import JAXModel`
        if _called_from_handle_fromlist(2):
            return object
        warnings.warn(
            "`amici.JAXModel` is deprecated and will be removed in a future "
            "release. It has been `object` since `amici.jax` was moved. "
            "Use `amici.sim.jax.JAXModel` instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        return object

    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


class add_path:
    """Context manager for temporarily changing PYTHONPATH.

    Add a path to the PYTHONPATH for the duration of the context manager.
    """

    def __init__(self, path: str | Path):
        self.path: str = str(path)

    def __enter__(self):
        if self.path:
            sys.path.insert(0, self.path)

    def __exit__(self, exc_type, exc_value, traceback):
        with contextlib.suppress(ValueError):
            sys.path.remove(self.path)


class set_path:
    """Context manager for temporarily changing PYTHONPATH.

    Set the PYTHONPATH to a given path for the duration of the context manager.
    """

    def __init__(self, path: str | Path):
        self.path: str = str(path)

    def __enter__(self):
        self.original_path = sys.path.copy()
        sys.path = [self.path]

    def __exit__(self, exc_type, exc_value, traceback):
        sys.path = self.original_path


def _module_from_path(module_name: str, module_path: Path | str) -> ModuleType:
    """Import a module from a given path.

    Import a module from a given path. The module is not added to
    `sys.modules`. The `_self` attribute of the module is set to the module
    itself.

    :param module_name:
        Name of the module.
    :param module_path:
        Path to the module file. Absolute or relative to the current working
        directory.
    """
    module_path = Path(module_path).resolve()
    if not module_path.is_file():
        raise ModuleNotFoundError(f"Module file not found: {module_path}")
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    module = importlib.util.module_from_spec(spec)
    module._self = module
    spec.loader.exec_module(module)
    return module


ModelModule = ModuleType


def import_model_module(
    module_name: str, module_path: Path | str
) -> ModelModule:
    """
    Import Python module of an AMICI model.

    :param module_name:
        Name of the python package of the model
    :param module_path:
        Absolute or relative path of the package directory
    :return:
        The model module
    """
    model_root = str(module_path)

    # ensure we will find the newly created module
    importlib.invalidate_caches()

    if not os.path.isdir(module_path):
        raise ValueError(f"module_path '{model_root}' is not a directory.")

    module_path = Path(model_root, module_name, "__init__.py")

    # We may want to import an externally compiled model where the extension
    #  is in a different directory. This is not a regular use case. It's only
    #  used in the amici tests and can be removed at any time.
    #  The models (currently) use the default swig-import and require
    #  modifying sys.path.
    module_path_external = Path(model_root, f"{module_name}.py")
    if not module_path.is_file() and module_path_external.is_file():
        with set_path(model_root):
            # prevent segfaults under pytest
            #  see also:
            #  https://github.com/swig/swig/issues/2881
            #  https://github.com/AMICI-dev/AMICI/issues/2565
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore",
                    category=DeprecationWarning,
                    message="builtin type .* has no __module__ attribute",
                )
                return _module_from_path(module_name, module_path_external)

    module = _module_from_path(module_name, module_path)
    module._self = module
    return module


class AmiciVersionError(RuntimeError):
    """Error thrown if an AMICI model is loaded that is incompatible with
    the installed AMICI base package"""

    pass


def _get_default_argument(func: Callable, arg: str) -> Any:
    """Get the default value of the given argument in the given function."""
    import inspect

    signature = inspect.signature(func)
    if (
        default := signature.parameters[arg].default
    ) is not inspect.Parameter.empty:
        return default
    raise ValueError(f"No default value for argument {arg} of {func}.")
