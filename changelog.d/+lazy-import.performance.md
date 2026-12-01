`import amici` no longer imports SymPy and libSBML,
which makes it about 0.5 s faster.
`amici.SbmlImporter`, `amici.assignment_rules_to_observables`
and `amici.MeasurementChannel` are imported on first access.
This also speeds up model compilation.
