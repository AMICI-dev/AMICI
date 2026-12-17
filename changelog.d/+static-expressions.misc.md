Added infrastructure for *static expressions* (`ws`), a new kind of derived
model quantity for a simpler mapping of SBML initial assignments (#3409). They
are evaluated once at the start of a simulation, with the fixed parameters and
the initial time of the first simulation period, and keep their values in
later periods. Their values are appended to `ReturnData::w` and their IDs to
the expression IDs. No importer makes use of them yet.
