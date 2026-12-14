The derivatives of the observables and their noise models (`dydx`, `dydp`,
`dsigmaydp`) are generated and stored as sparse matrices with one compressed
row per observable, instead of dense `ny` x `nx` and `ny` x `nplist` arrays
that were zeroed and filled at each output time point. `dydp` and `dsigmaydp`
are evaluated once for all parameters instead of once per sensitivity
parameter. For models with many observables, this also shortens code
generation and the generated code.
