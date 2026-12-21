Fixed crashes or wrong fixed parameters when importing PEtab v2 problems
with SBML models that use the `comp` package more than once in a process,
and possible crashes when an `SbmlImporter` created from a `libsbml.Model`
outlived that model's document. `SbmlImporter` now works on a copy of the
document if it gets a `libsbml.Model` and no longer modifies the given model;
the processed model is available as `SbmlImporter.sbml_model`
([#3671](https://github.com/AMICI-dev/AMICI/issues/3671)).
