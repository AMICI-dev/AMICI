`amici.SbmlImporter`, `amici.assignment_rules_to_observables`,
and `amici.MeasurementChannel` are deprecated.
Use `amici.importers.sbml.SbmlImporter`,
`amici.importers.sbml.assignment_rules_to_observables`,
and `amici.importers.utils.MeasurementChannel` instead.

Accessing `amici` submodules such as `amici.importers.sbml`
after only `import amici`,
without importing the submodule itself,
is deprecated and emits a `DeprecationWarning`.
This used to work because `import amici` imported them as a side effect.
Import the submodules you use explicitly,
e.g., `import amici.importers.sbml`.
This also applies to attribute probes like `hasattr(amici, "importers")`
and to string targets in `pytest`'s `monkeypatch.setattr`,
e.g., `monkeypatch.setattr("amici.importers.sbml.SbmlImporter.foo", ...)`.

`amici.JAXModel` is deprecated as well;
it has been `object` since `amici.jax` was moved.
Use `amici.sim.jax.JAXModel` instead.
