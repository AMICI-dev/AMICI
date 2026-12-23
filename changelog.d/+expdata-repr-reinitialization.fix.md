Fixed `ExpData.__repr__` misreporting state reinitialization: it listed the
reinitialization index lists only if
`reinitialize_fixed_parameter_initial_states` was `True`, in which case they
are ignored
([#3474](https://github.com/AMICI-dev/AMICI/issues/3474)).
