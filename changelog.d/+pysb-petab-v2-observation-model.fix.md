Fixed PEtab v2 import of PySB models with noise formulas referring to their
own observable, which failed with a `ComponentDuplicateNameError`, and with a
parameter order that depended on `PYTHONHASHSEED`
([#3662](https://github.com/AMICI-dev/AMICI/issues/3662)).
