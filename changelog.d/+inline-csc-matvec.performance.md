Sparse matrix-vector products with column-compressed matrices are faster,
which mainly speeds up forward sensitivity analysis
(product of the Jacobian with the state sensitivities for each parameter).
For the Isensee_JCB2018 benchmark model,
forward sensitivity analysis takes about 10-15 % less time.
