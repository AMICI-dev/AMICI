`SUNMatrixWrapper::sparse_multiply` and `SUNMatrixWrapper::sparse_add` support
matrices in CSR format, and take time proportional to the number of nonzero
entries involved instead of the matrix dimensions: they reuse their workspace
across calls, and only reserve the memory needed for the result.
