Model import: event state updates (`deltax`) and expressions evaluated
without access to `w` (e.g., event observables) substitute states and
expressions in a single traversal of each expression, instead of one per
state. For a model with 365 states, computing `deltax` took 4.6 s instead
of 212 s.
