SBML models with species, parameters, compartments, species references,
reactions, or measurement channels whose IDs are `INF`, `NaN`, `rem`,
`avogadro`, `exponentiale`, `log10`, `pi`, `true`, or `false` can now be
imported. Previously, import failed. Such entities with ID `time`, `True`,
or `False` remain unsupported, but now result in a clearer error message.
