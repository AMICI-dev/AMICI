A simulation with an `ExpData` for another number of observables or event
observables than the model has now fails with an error that says so. Before,
an `ExpData` with fewer observables than the model failed with a range check,
and one with more observables was silently ignored, with a log-likelihood
of 0.
