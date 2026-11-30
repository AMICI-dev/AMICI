Adjoint sensitivity analysis: the storage for the forward solution is now
allocated for the steps that are actually taken, instead of for the maximum
number of steps up front. This reduces the memory use and the time for setting
up and freeing the solver of each simulation, which was considerable for large
models and with multiple threads.
