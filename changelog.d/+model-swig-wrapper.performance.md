Building a model extension no longer runs SWIG.
The SWIG wrapper for model extensions is now generated and compiled once
when AMICI is built, and model extensions only link it.
This rules out SWIG version mismatches between AMICI and newly built models,
and reduces the build time of small models by about 0.45 s
with a warm compiler cache and about 1.5 s without.
The `SWIG` environment variable no longer affects model builds,
and `swig` is no longer a runtime dependency of the `amici` package.
