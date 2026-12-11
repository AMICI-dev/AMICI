Simulations without sensitivities no longer allocate and copy state
sensitivity arrays (`nx` × `nplist`) for every stored time point and event.
This makes simulations without sensitivities faster for models with many
parameters in `Model.get_parameter_list()`.
