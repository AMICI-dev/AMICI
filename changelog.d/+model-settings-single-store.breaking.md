C++ interface: The constructors of `amici::Model`, `amici::Model_ODE`, and
`amici::Model_DAE` now take the nominal fixed and free parameters as two
vectors instead of an `amici::SimulationParameters` object. `amici::Model` no
longer keeps redundant copies of its parameters and simulation settings, and
`amici::ModelState` no longer contains the free parameters and the parameter
list. Model objects serialized with previous AMICI versions can't be
deserialized (relates to
[#2573](https://github.com/AMICI-dev/AMICI/issues/2573)).
