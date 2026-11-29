Forward sensitivity analysis no longer integrates the sensitivity equations
for *output parameters*, i.e., parameters that the model state does not
depend on, such as scaling, offset, and noise parameters that only occur in
observables and sigmas. This reduces the simulation time and the memory used
by the solver for models with many such parameters. Output parameters are
determined during model import, so previously imported models need to be
re-imported to benefit. They can be queried via `Model.is_output_parameter`,
and the parameters whose sensitivity equations were integrated in the most
recent simulation via `Solver.get_integrated_sensitivity_indices`
([#11](https://github.com/AMICI-dev/AMICI/issues/11)).
