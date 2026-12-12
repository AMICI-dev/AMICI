With `AMICI_IMPORT_NPROCS` > 1, the worker processes used for parallel model
import now differentiate powers by the same rule as the process that imports
the model. Before, they used sympy's own rule instead of AMICI's rule for
powers whose base can be zero. A model built in parallel could then have
derivatives that are NaN where those of the same model built serially are
finite (e.g. d/dx (x/K)^h at x = 0), and its simulation could fail. See #3735.
