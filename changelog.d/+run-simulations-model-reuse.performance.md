`run_simulations` clones the model once per worker thread instead of once per
condition. For large models, the clone, which allocates the model's
workspace, could take longer than simulating the condition.
