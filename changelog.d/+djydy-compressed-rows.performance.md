The derivative of each observable's objective function w.r.t. the observables
(`dJydy`) is stored with compressed rows. Previously, it was stored with
compressed columns, which needs `ny + 1` column pointers per observable. For
models with many observables, these quadratically many indices dominated the
size of the generated code, the memory of each model instance, and the time to
evaluate `dJydy` at each output time point.
