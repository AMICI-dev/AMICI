The right-hand side of the adjoint quadratures, `-xB^T * dxdot/dp`, is now
evaluated as vector-matrix products. It no longer forms the sparse matrices
`dxdot/dw * dw/dp` and `dw/dp` (including the chain rule through `dw/dw`) at
every step of the backward integration.
