Constant species are now eliminated via conservation laws also in SBML models
with events, piecewise or Heaviside functions, and in PySB models with events,
unless they are changed by event assignments. Previously, conservation laws
were turned off for such models. Conservation laws for non-constant species
remain turned off for these models, and all conservation laws remain turned
off for SBML models with events, piecewise or Heaviside functions imported for
JAX. This reduces
the number of solver states, so simulation results may change within the
solver tolerances, and quantities and settings that refer to solver states
(e.g., Jacobians, `Model.set_steadystate_mask`) have fewer entries.
`Model.set_state_is_non_negative` raises an error for models with
conservation laws if any state is set to non-negative; use
`compute_conservation_laws=False` if needed. Noise formulas of observables
may now depend on species eliminated via conservation laws, as long as they
can be expressed in terms of the respective observable, as for other states.
Models need to be re-imported.
