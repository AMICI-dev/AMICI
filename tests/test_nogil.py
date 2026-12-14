import os
import subprocess
import sys
import sysconfig

import pytest

pytestmark = pytest.mark.skipif(
    not os.environ.get("AMICI_NOGIL"),
    reason="only run in nogil workflow",
)


def test_import_warns_without_python_gil():
    """Loading AMICI's extension module enables the GIL, with a warning.

    Python only warns for the first extension module that enables the GIL.
    To not depend on which other extension modules are imported first,
    import AMICI's extension module directly in a fresh interpreter.
    """
    assert sysconfig.get_config_var("Py_GIL_DISABLED"), (
        "AMICI_NOGIL is set, but Python is not a free-threaded build"
    )
    code = (
        "import sys\n"
        "assert not sys._is_gil_enabled(), 'GIL enabled at startup'\n"
        "import amici._installation._amici\n"
        "assert sys._is_gil_enabled(), 'GIL not enabled'\n"
    )
    res = subprocess.run(
        [sys.executable, "-W", "always", "-c", code],
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
        env={k: v for k, v in os.environ.items() if k != "PYTHON_GIL"},
    )
    assert res.returncode == 0, res.stderr
    assert (
        "The global interpreter lock (GIL) has been enabled to load module "
        "'amici._installation._amici'" in res.stderr
    ), res.stderr
