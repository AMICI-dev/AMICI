Mapping tables in PEtab v1 problems are deprecated. PEtab v1 has no mapping
tables; only libpetab-python <= 0.11 sets `petab.v1.Problem.mapping_df`,
when loading PEtab v2 YAML files into a `petab.v1.Problem`. Support will be
removed together with support for libpetab-python <= 0.11. Use the PEtab v2
import instead
([#3305](https://github.com/AMICI-dev/AMICI/issues/3305)).
