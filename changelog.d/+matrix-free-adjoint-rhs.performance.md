The right-hand side of the adjoint states (ODE models) is evaluated as
vector-matrix products, without forming the Jacobian and the total state
derivative of the expressions (`dwdx`) at every evaluation. For a model with
365 states, adjoint gradients for 64 conditions took 26.1 s instead of
38.4 s.
