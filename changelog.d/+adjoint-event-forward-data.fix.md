Fixed adjoint sensitivities at events that change the right-hand side: the
backward problem was evaluated with the forward solution before the event
also above the event time, i.e., by steps that were integrated past the
event time, and at the event time itself. This caused errors well above the
tolerances, growing with the number of events, and, if a quadrature was zero
above the event, could stall the backward integration until the maximum
number of steps (`CVodeB: TOO_MUCH_WORK`). The backward problem is now
integrated up to each event instead of past it. At the event time, it is
evaluated with the forward solution after the event when it is integrated up
to the event, and with the forward solution before the event when it is
continued from there.
