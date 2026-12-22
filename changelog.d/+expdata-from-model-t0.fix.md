`ExpData(model)` now copies the model's start time `Model.t0()` to
`ExpData.t_start`. Previously, `t_start` was left at `0.0`, so passing such an
`ExpData` to `run_simulation` silently started the simulation at `0` instead
of at `Model.t0()`. This changes results for code that sets a non-zero
`Model.t0()` and simulates with `ExpData(model)`, e.g., PEtab v1 simulations,
PEtab v2 experiments without a main period, and `ExpData` read from HDF5
files without a `tstart` attribute. Accordingly, presimulation now starts at
`Model.t0() - t_presim`, and pre-equilibration, unless `ExpData.t_start_preeq`
or the deprecated `Model.t0_preeq()` is set, at `Model.t0()`
([#3473](https://github.com/AMICI-dev/AMICI/issues/3473)).
