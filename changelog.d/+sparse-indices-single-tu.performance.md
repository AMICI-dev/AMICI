The sparsity patterns of sparse model functions are now generated as plain
arrays into the model's main source file, instead of together with setter
functions into each function's source file. The value source files no
longer include the SUNDIALS matrix wrapper and gsl-lite headers, which
reduces the compilation time of generated model code. Models need to be
re-imported.
