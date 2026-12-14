Fixed zero adjoint sensitivities for pre-/post-equilibration by simulation if
the quadrature tolerances are infinite (i.e., quadrature error control is
disabled). The forward tolerances are now used for the convergence check in
that case.
