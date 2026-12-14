Fixed the import of models with sigmas that depend on states, conservation
law totals, `piecewise` functions, or splines and can be expressed in terms
of the respective observable, but not by solving the observable formula for
the first such symbol and substituting it. For example, PEtab noise formulas
such as `n1 + n2 * (o + s * (x1 + x2))` that repeat an observable formula
`o + s * (x1 + x2)` with more than one state, or that repeat an observable
formula that is a conservation law total, failed to import with "The SBML
model contains features that are currently not supported". This affected
in particular PEtab v2 problems (PEtab v1 import handled the case of a
repeated observable formula)
([#3716](https://github.com/AMICI-dev/AMICI/issues/3716)).
