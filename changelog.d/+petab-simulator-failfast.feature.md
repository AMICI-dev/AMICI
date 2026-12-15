`amici.sim.sundials.petab.PetabSimulator` has a `failfast` option (default
`True`). With `failfast=False`, all experiments are simulated, also after a
failed one, instead of skipping the remaining ones
([#3740](https://github.com/AMICI-dev/AMICI/issues/3740)).
