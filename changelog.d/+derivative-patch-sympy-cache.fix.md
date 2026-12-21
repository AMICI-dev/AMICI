Fixed derivatives in generated model code that depended on what SymPy had
differentiated earlier in the same Python process. SymPy's cache could return
derivatives of powers computed without AMICI's rule during model import,
e.g., leading to NaN Jacobian entries for Hill functions at zero species
amounts. Conversely, after a model import, SymPy could return AMICI's
derivatives for expressions differentiated in user code
([#3737](https://github.com/AMICI-dev/AMICI/issues/3737)).
