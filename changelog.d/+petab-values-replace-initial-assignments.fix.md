PEtab import: Parameter table values of model parameters now replace their
initial assignments, for PEtab v1 and v2. So do PEtab v1 condition table
values. Previously, the values of such parameters were silently ignored and the
initial assignment was used instead. PEtab v1 condition table columns for
parameters with a non-numeric initial assignment that are only partially empty
now raise a `NotImplementedError`.
([#2418](https://github.com/AMICI-dev/AMICI/issues/2418))
