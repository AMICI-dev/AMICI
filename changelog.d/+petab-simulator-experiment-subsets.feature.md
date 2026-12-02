`PetabSimulator` can simulate a subset of the experiments of a PEtab v2
problem (`experiment_ids`), and `ExperimentManager.create_edatas` can create
the `ExpData` objects for a subset. Results for disjoint subsets add up to
those for all experiments, e.g., to distribute the experiments of a large
problem across processes.
