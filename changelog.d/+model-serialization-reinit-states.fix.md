C++ interface: Fixed Boost serialization of `amici::Model` losing the
indices of the states to reinitialize, which are set via
`Model.set_reinitialization_state_idxs` or
`Model.set_reinitialize_fixed_parameter_initial_states`. After
deserialization, no states were reinitialized, without any error or warning.
