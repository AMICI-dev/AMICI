Fixed the likelihood and its gradient for models with event observables if an
event occurs exactly at the last output timepoint, e.g., `at time >= 5` with
an output at `t = 5`. Its event observables were treated like those of events
that did not occur until the last output timepoint (only the root function
value entered the likelihood), and adjoint sensitivity analysis could fail.
