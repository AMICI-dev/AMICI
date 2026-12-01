The CMake files of AMICI and of generated models no longer use directory-scoped
commands (`add_compile_options`, `add_compile_definitions`, `link_libraries`,
`include_directories`), which CMake >= 4.5 reports when author warnings are
enabled. `AMICI_LDFLAGS` set when building AMICI is no longer added to the link
interface of the AMICI CMake package; set it when building models instead.
Generated models are now compiled with the same GSL contract-checking
definitions as the AMICI Python extension (violations throw instead of
terminating).
