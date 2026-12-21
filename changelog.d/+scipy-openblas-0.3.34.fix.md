AMICI now uses OpenBLAS 0.3.34 (`scipy-openblas64==0.3.34.481.7`) instead
of 0.3.30 on Linux and Windows
([#3787](https://github.com/AMICI-dev/AMICI/pull/3787)). This includes fixes
for a race condition in OpenBLAS 0.3.30 that could give wrong results in
multithreaded matrix multiplications, for a potential deadlock in
multithreaded code after `fork()`, and for the accuracy of matrix-vector
products on ARM CPUs with SVE (e.g., Neoverse V1). Building AMICI from source
on Linux now requires glibc >= 2.27, since scipy-openblas64 no longer
provides wheels for older glibc versions.
