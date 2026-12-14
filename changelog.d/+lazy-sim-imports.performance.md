`import amici.sim.sundials` no longer imports SymPy, xarray, and pandas,
which makes it about 4x faster,
e.g., for worker processes that only simulate.
The PEtab v1 importer and simulation helpers only import PySB for PySB models.
