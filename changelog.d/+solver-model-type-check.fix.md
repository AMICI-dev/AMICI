Whether the model type matches the solver (`Model_ODE` for `CVodeSolver`,
`Model_DAE` for `IDASolver`) is now checked once when the solver is set up,
which raises an error for a mismatch instead of failing at the first
right-hand-side evaluation.
