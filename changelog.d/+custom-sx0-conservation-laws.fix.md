Simulations with custom initial state sensitivities (`ExpData.sx0`,
`Model.set_initial_state_sensitivities`, ...) now fail with an error instead
of silently ignoring sensitivities of constant species eliminated via
conservation laws w.r.t. parameters their initial values don't depend on.
Import the model with `compute_conservation_laws=False` for such
sensitivities.
