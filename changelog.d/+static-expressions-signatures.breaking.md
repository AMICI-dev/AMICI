C++ interface: The generated model functions and the
`amici::AbstractModel` virtual functions that take the fixed parameters
`k` now also take the static expressions `ws`, and those computing
parameter derivatives also take their sensitivities `dwsdp`. This only
affects hand-written C++ models, i.e., code that subclasses
`amici::AbstractModel`, `amici::Model`, `amici::Model_ODE`, or
`amici::Model_DAE` directly.
