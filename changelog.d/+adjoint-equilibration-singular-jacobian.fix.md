Fixed adjoint sensitivities with pre- or post-equilibration
for ODE models with a singular or nearly singular Jacobian at steady state,
e.g., due to conserved quantities that were not eliminated (#3646).
In this case, the sensitivities also depend on the initial state of the
equilibration, which the steady-state shortcuts don't account for.
Previously, the gradient contribution of the non-decaying part of the
adjoint state was ignored.
Now, the backward problem for such equilibrations is solved by a backward
simulation at the final state of the equilibration,
followed by backward integration along the forward equilibration
trajectory.
This requires the steady state to be computed by simulation:
if the Jacobian is detected to be singular and the steady state was found
by Newton's method, or with `SteadyStateSensitivityMode.newtonOnly`,
the simulation now fails with an explanatory message.
For models with very slow dynamics,
the backward simulation may require more steps or fail where it
previously returned inaccurate gradients.
In this case, `preeq_numsteps_b` and `posteq_numsteps_b` aren't reported.
For DAE models, this still doesn't work
(the simulation fails instead of returning inaccurate gradients).
