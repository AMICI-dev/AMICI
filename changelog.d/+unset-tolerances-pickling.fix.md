Pickling solvers and `get_solver_settings`/`set_solver_settings` keep
forward-sensitivity, backward, and steady-state tolerances that are not set
explicitly unset, so that they still follow the forward tolerances (#3665).
Previously, they were stored with their current values and thus fixed.
