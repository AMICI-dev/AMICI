Stricter validation of solver and model settings. `Solver` setters and
`Model.set_steady_state_{computation,sensitivity}_mode` now reject
out-of-range enum values (e.g., `set_linear_solver(99)`).
`Solver.set_max_time` rejects negative values and NaN,
`Solver.set_max_step_size` and `Solver.set_newton_damping_factor_lower_bound`
reject NaN, and `Solver.set_constraints` rejects values other than 0, ±1,
and ±2. Previously, such values were accepted, possibly leading to silently
wrong behavior. Such settings are also rejected when reading them from HDF5
or when unpickling.
