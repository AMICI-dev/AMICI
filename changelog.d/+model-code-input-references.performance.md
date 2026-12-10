Generated model functions now bind their inputs as `const` references
(`const realtype &k1 = p[17];`) instead of copying them into local variables.
This can roughly halve the GCC compile time of large models and reduces the
peak per-file compiler memory usage (e.g., Froehlich_CellSystems2018:
88 s -> 43 s CPU, 794 MB -> 245 MB).
