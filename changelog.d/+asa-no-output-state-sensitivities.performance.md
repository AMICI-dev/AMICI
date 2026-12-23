Adjoint sensitivity analysis no longer stores the state sensitivities
for every output timepoint and event, where they were not used.
This reduces the memory use for many output timepoints;
e.g., for Zheng_PNAS2012 with 10,000 additional output timepoints,
the peak memory increase of the simulation goes from 440 MB to 41 MB
([#3805](https://github.com/AMICI-dev/AMICI/issues/3805)).
