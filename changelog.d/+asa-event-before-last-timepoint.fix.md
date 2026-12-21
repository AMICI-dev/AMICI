Fixed adjoint sensitivity analysis ignoring a state-dependent event that
occurred at or within the root-finding tolerance before the last output
timepoint.
Its updates and outputs were missing, so states, likelihood and gradient
differed from those of forward sensitivity analysis.
