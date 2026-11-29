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
It also fails if the steady-state sensitivities don't exist
(e.g., a state drifting linearly with a parameter),
instead of returning a wrong gradient
(for forward sensitivities, see #3752).
For models with very slow dynamics,
the backward simulation may require more steps or fail where it
previously returned inaccurate gradients.
`preeq_numsteps_b`, `posteq_numsteps_b`, `preeq_cpu_time_b`, and
`posteq_cpu_time_b` now cover all stages of the backward equilibration.
Previously, they were zero for backward equilibration along the trajectory
(with events during equilibration), and with events during
post-equilibration, the backward steps of post-equilibration ended up in
the first entry of `numsteps_b`, and their CPU time in `cpu_time_b`.
For DAE models, this still doesn't work
(the simulation fails instead of returning inaccurate gradients).
