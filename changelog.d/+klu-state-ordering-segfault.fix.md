Fixed a segmentation fault in `Solver.set_state_ordering` with the KLU linear
solver on a solver that was already used for a simulation, unless the last
adjoint simulation also used KLU.
