Gradients only evaluate the derivatives of the observables and their noise
models (`dydx`, `dydp`, `dsigmaydp`) that the measured observables' objective
functions depend on, instead of all of them, at each output time point. These
derivatives are generated as sparse matrices with one compressed row per
observable, and their rows are evaluated on demand. For models with many
observables, this avoids evaluating and zeroing dense `ny` x `nx` and
`ny` x `nplist` arrays at each output time point. Models need to be
re-imported.
