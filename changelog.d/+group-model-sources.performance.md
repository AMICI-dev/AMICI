Model extensions compile faster: the generated model source files are now
compiled in groups of up to about 400 kB of code instead of one by one,
which avoids repeating the fixed per-file compilation cost.
Without a compiler cache, this more than halves the build time of small and
mid-size models with the default serial build
(e.g., 8.7 s -> 3.5 s for Isensee_JCB2018, 11.2 s -> 4.6 s for
Smith_BMCSystBiol2013).
Source files larger than that are still compiled separately,
to keep parallel builds (`AMICI_PARALLEL_COMPILE`) of large models efficient.
C++ users building models with their own build system need to compile only
the sources listed in the generated `CMakeLists.txt`,
not all `*.cpp` files in the model directory.
