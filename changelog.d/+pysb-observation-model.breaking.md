PySB import:
* Observables are now ordered as in the `observation_model` list, instead of
  in the order of the corresponding PySB observables and expressions.
* Observable names are now taken from `MeasurementChannel.name`, if set,
  instead of the name of the PySB observable or expression. For PEtab v2
  problems with PySB models, these are the observable names from the
  PEtab problem, if set.
* A `MeasurementChannel` without formula whose ID is not the name of a PySB
  observable or expression now raises a `ValueError`, instead of being
  silently ignored. A `MeasurementChannel` with formula whose ID is the name
  of a PySB parameter, expression, or observable, or `time`, now raises a
  `NotImplementedError`; previously, the formula was ignored (or, for
  parameter names and `time`, the channel was silently ignored). Duplicate
  channel IDs and event-resolved channels now raise an error, instead of
  being silently overridden or treated as time-resolved, respectively.
* `pysb_model_has_obs_and_noise` is now ignored. PySB expressions used as
  observable or sigma always remain model expressions, i.e., they are
  included in the model's expression IDs.
* PEtab v2 problems with PySB models: observable and noise formulas are no
  longer added to the PySB model as expressions (`{observableId}` and
  `{observableId}_sigma`), and the observables of the PEtab problem are no
  longer modified during import. Observable IDs that are names of PySB
  parameters, expressions, or observables, which PEtab doesn't allow, now
  raise a `NotImplementedError`; previously, the formula was ignored if the
  ID was the name of a PySB expression. Output parameters are added to the
  model sorted by name.
