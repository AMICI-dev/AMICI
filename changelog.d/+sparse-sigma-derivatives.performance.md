The derivatives of the noise model w.r.t. the observables, `dsigmaydy`
(`ny` x `ny`) and `dJydsigmay` (`ny` x `ny` across all observables), are sparse
instead of dense. Gradients no longer allocate, zero, and multiply dense
`ny` x `ny` arrays at each output time point; they now take time proportional
to the number of nonzero derivatives of the measured observables. This makes
gradients feasible for models with tens of thousands of observables.
Models need to be re-imported.
