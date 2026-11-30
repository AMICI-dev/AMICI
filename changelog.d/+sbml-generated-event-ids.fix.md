Fixed the IDs generated for SBML events without an ID (`event_<index>`)
clashing with other IDs in the model.
In particular, if the generated ID was also the ID of another event,
one of the two events was silently dropped.
Clashing generated IDs now get a numeric suffix, e.g., `event_1_2`.
