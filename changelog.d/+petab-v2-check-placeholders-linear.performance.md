The PEtab v2 importer's check for timepoint-specific placeholder overrides
groups the measurements by experiment once, instead of looking them up per
experiment, which was quadratic in the size of the problem.
