Generating the event sensitivity code (`stau.cpp`, `deltasx.cpp`) no longer
scales with the number of model parameters. The terms that are the same for
all parameters are now generated once per event instead of once per event and
parameter, which substantially reduces the import time of models with events
and many parameters, in particular of PEtab v2 problems, where experiments
are implemented as events.
