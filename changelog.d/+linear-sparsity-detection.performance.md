Model import determines the sparsity pattern of Jacobians (`smart_jacobian`)
and the compressed sparse column representation of sparse matrices
(`csc_matrix`) in time linear in the number of nonzero entries. Previously,
both visited every pair of rows and columns, which is quadratic, e.g., in the
number of observables for the derivatives of the observation model.
