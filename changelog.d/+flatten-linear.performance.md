`flatten_timepoint_specific_output_overrides` is linear in the size of the
problem: it builds the observable table once instead of once per observable,
and one data frame per measurement table instead of one per measurement.
