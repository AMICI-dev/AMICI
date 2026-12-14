`Solver.set_tolerances` sets several integration tolerances in one call,
e.g., `solver.set_tolerances(rtol=1e-8, atol=1e-12, rtol_b=1e-6)`.
If any value is invalid, none of them is applied (#3709).
