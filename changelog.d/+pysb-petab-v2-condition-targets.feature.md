PEtab v2 import of PySB models now supports `pysb.Parameter`s as condition
targets, in the first period and in later periods, including parameters
used in `pysb.Initial`s (#3068). Changing such a parameter after the first
period does not affect the species.
