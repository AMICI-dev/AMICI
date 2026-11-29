When simulating PEtab v2 problems, sensitivities with respect to *output
parameters*, i.e., estimated parameters that the model state does not depend
on, such as scaling, offset, and noise parameters of observables, are now only
computed for the experiments in which an observable that depends on them is
measured. Before, they were computed for every experiment. This reduces the
simulation time and memory consumption for problems with many output
parameters that are specific to some of the experiments. As a consequence,
the parameter dimension of `rdata.sx`, `rdata.sy`, etc. differs between
experiments ([#11](https://github.com/AMICI-dev/AMICI/issues/11)).
