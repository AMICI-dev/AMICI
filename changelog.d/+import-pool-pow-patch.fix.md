Fixed NaN derivatives, e.g., of `(x/K)^h` at `x = 0`, in models imported with
`AMICI_IMPORT_NPROCS` > 1, where the same model imported serially had finite
derivatives. The worker processes didn't use AMICI's rule for differentiating
powers ([#3735](https://github.com/AMICI-dev/AMICI/issues/3735)).
