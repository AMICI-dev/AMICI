`write_solver_settings_to_hdf5` stores forward-sensitivity, backward, and
steady-state tolerances that are not set explicitly as NaN, so that they
remain unset when read back (#3665).
Previously, their current values were stored.
