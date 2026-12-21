Fixed silently skipped state reinitialization for models imported with
`allow_reinit_fixpar_initcond=False`: state indices set via
`Model.set_reinitialization_state_idxs`,
`ExpData.reinitialization_state_idxs_sim`, or
`ExpData.reinitialization_state_idxs_presim` were accepted, but the states
were not reinitialized. This now raises an error (`run_simulations` reports
`AMICI_ERROR` status for the respective conditions). Also, if applying
`ExpData` settings to a model fails, the previous model settings are now
restored.
