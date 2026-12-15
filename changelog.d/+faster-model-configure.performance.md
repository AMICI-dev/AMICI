Configuring the build of a model extension is faster:
the model's CMake project no longer detects a C compiler,
and, except on Windows, the model's `setup.py` passes the Python include
directory and extension suffix to CMake,
which then skips `find_package(Python3)`.
For small models with a warm compiler cache,
this reduces the build time by about 0.3 s (20 %).
