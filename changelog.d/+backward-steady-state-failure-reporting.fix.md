Fixed failure handling in adjoint pre- or post-equilibration by simulation:
integration failures were reported as forward failures (`FORWARD_FAILURE`);
`Solver.set_max_time` was not applied; and the number of steps was limited by
`Solver.set_max_steps` (failing with status `AMICI_ERROR`) instead of
`Solver.set_max_steps_backward_problem`. Note that the latter defaults to
100 times `Solver.get_max_steps()`, so non-converging backward simulations may
now take longer before failing with `AMICI_TOO_MUCH_WORK`.
