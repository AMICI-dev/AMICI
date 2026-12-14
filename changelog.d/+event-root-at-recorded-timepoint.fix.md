Fixed wrong adjoint sensitivities if the solver located an event exactly at
an output timepoint only after recording the output there, e.g., for an
event located within the root-finding tolerance before that timepoint.
The output at that timepoint now includes the event updates, as for events
located before recording it.
