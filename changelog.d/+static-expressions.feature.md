Added *static expressions* (`ws`) as a new model quantity
(`amici._symbolic.de_model_components.StaticExpression`): derived
quantities that are evaluated once at the start of a simulation from free
parameters, the fixed parameters of the first simulation period, the initial
time, and other static expressions. They keep their values in later
simulation periods, e.g., after pre-equilibration with different fixed
parameters. Unlike regular expressions (`w`), they can be referenced from
initial conditions, sigma formulas, and event assignments. Their parameter
sensitivities are computed once at initialization and enter all
sensitivities. Their values are appended to `ReturnData::w` (shape `nt` x
(`nw` + `nws`)) and their IDs to the expression IDs. This is the
infrastructure for a simpler mapping of SBML initial assignments (#3409); no
importer makes use of it yet. The generated model functions and the
`amici::AbstractModel` virtual functions take the additional arguments `ws`
and, for parameter derivatives, `dwsdp`; this only affects C++ code that
subclasses `amici::AbstractModel` or `amici::Model` directly.
