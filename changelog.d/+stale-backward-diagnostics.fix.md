Fixed stale backward solver diagnostics (`numsteps_b`, `num_rhs_evals_b`, ...)
for adjoint sensitivity analysis with post-equilibration
if a `Solver` instance is reused:
one entry contained the value from the previous simulation.
