For SBML import, the SBML L3 formula names `INF`, `NaN`, `rem`, `avogadro`,
`exponentiale`, and `log10` no longer have a special meaning in
`MeasurementChannel` formulas and sigmas. Strings are parsed by
`amici.importers.utils.sympify_str`. `INF`, `NaN`, `avogadro`, and
`exponentiale` now refer to the model entity with that ID, or otherwise
result in an unknown-symbol error. `log10(...)` and `rem(...)` are
rejected.
