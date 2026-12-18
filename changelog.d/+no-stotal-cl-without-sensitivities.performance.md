Simulations without sensitivities no longer allocate and copy the
sensitivities of the conservation law totals (`ncl` × `np`) for every stored
time point and event. For models with many conservation laws and parameters,
this reduces memory use and run time of simulations without sensitivities
(#3761).
