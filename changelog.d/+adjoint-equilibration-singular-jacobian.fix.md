Fixed adjoint sensitivities with pre- or post-equilibration
for ODE models with a singular Jacobian at steady state
due to conserved quantities that were not eliminated (#3646).
Previously, the nonzero limit of the adjoint state was ignored,
which gave incorrect gradients if the conserved totals depend on the
parameters.
This fix only applies if the coefficients of the conserved quantities
don't depend on the parameters (e.g., not `V1 * A1 + V2 * A2` with
estimated `V1`); otherwise, adjoint equilibration may still give
incorrect gradients.
In that case, use forward sensitivities or eliminate the conserved
quantities.
Backward equilibration by simulation now also requires the adjoint state
to be stationary.
For models with very slow dynamics,
this may require more steps or fail where it previously returned
inaccurate gradients.
For DAE models, backward equilibration by simulation still doesn't work
(it now fails instead of returning inaccurate gradients).
