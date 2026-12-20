Fixed wrong forward and adjoint sensitivities for ODE models with reaction
rates or other expressions that depend on a spline and on a parameter:
derivatives w.r.t. the parameter that depend on spline values but not on the
model state, e.g., `s1` for the rate `s1 * k`, were not updated during the
simulation, but only at certain points, e.g., initially and after events.
This affected AMICI 1.2.0 and 1.3.0.
