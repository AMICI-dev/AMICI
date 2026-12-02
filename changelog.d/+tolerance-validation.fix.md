Solver tolerance setters now reject NaN and infinity for the forward
tolerances and the steady-state tolerance factors, and infinity for the
sensitivity, backward, and steady-state tolerances, which led to failures or
wrong results. NaN still means "not set"
where tolerances are derived from the forward tolerances. NaN is no longer
accepted for the quadrature tolerances; previously, it meant "use the forward
tolerances", but broke adjoint steady-state computations by simulation.
