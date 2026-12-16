Fixed wrong steady-state sensitivities from the linear system solve
(`SteadyStateSensitivityMode.newtonOnly` or `integrateIfNewtonFails`)
if the Jacobian at steady state is numerically singular,
e.g., due to conserved quantities that were not eliminated.
Previously, unless the factorization hit an exactly zero pivot,
the meaningless solution was used (with only a warning for
forward sensitivities).
Now, the linear system solve is considered failed:
adjoint sensitivities are then computed by simulation
if the sensitivity mode allows it;
otherwise, and for forward sensitivities of a steady state found by
Newton's method, the simulation fails.
