PEtab v1 import of PySB models now adds output parameters introduced in the
observables table to the model sorted by ID. Previously, their order, and
thus the generated model code, could differ between Python processes.
