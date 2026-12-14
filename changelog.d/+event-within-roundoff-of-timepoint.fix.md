Fixed simulations with events occurring within roundoff before an output
timepoint, e.g., at a trigger time that is computed as `5 - 1e-15` for an
output at `t = 5`. If that was the last output timepoint, the states,
observables and likelihood there were NaN, the event observables of events
that did not occur were not filled in, and adjoint sensitivity analysis
failed. If it was followed by post-equilibration, the simulation failed.
For other output timepoints, adjoint sensitivity analysis failed.
For DAE models, simulations also failed for events a few ulp before or
after an output timepoint
([#3670](https://github.com/AMICI-dev/AMICI/issues/3670)).
