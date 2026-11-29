Fixed simulation failures for SBML models that use `rateOf` in assignment
rules or kinetic laws together with `piecewise`: the generated code evaluated
the `piecewise` conditions directly (also where such expressions are used in
event assignments) instead of via the Heaviside variables that are updated at
the corresponding events.
