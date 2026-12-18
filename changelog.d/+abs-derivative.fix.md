Fixed code generation for models with `abs()` of an expression that SymPy
can't prove to be real-valued, such as `abs(k * log(x))`, which failed with
`PrintMethodNotImplementedError: ... arg`. This affected, e.g., BioModels
BIOMD0000000469 to BIOMD0000000473. All model quantities are now assumed to
be real-valued when differentiating `abs()`. This also fixes NaN derivatives
of the negative log-likelihood for `log-laplace` and `log10-laplace` noise
distributions if the simulated observable equals the measurement
([#3760](https://github.com/AMICI-dev/AMICI/issues/3760)).
