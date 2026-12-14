Adjoint sensitivity analysis: the model expressions (`w`) are no longer
evaluated again for each evaluation of the backward right-hand side and the
quadratures at the same time point and state, e.g., in the iterations of the
nonlinear solver.
