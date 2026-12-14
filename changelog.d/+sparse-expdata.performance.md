`ExpData` stores measurements and noise scales sparsely, for each time point
only those of the observables with a measurement or a noise scale, instead of
dense `nt` x `nytrue` arrays. The likelihood, its derivatives and the
residuals only visit the measured observables of each output time point.
`ExpData.set_sparse_data` sets all measurements and noise scales from
coordinate lists; the PEtab v2 `ExperimentManager` uses it. For a model with
34,232 observables, an `ExpData` with 25 output time points took 12 MB
instead of a few kB.
