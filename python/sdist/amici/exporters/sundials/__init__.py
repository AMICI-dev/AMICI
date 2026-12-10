"""Code generation for models for simulation with SUNDIALS solvers."""

from typing import Any


def __getattr__(name: str) -> Any:
    # TODO: remove with the compatibility shim in `amici/__init__.py`
    from amici import _deprecated_implicit_submodule

    return _deprecated_implicit_submodule(__name__, name)
