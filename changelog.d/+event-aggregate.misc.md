C++ API: `amici::Event` is now an aggregate with public members (`id`,
`use_values_from_trigger_time`, `initial_value`, `priority`) instead of a
class with a positional constructor and getters. Generated model code uses
designated initializers for events. This only affects C++ code that
constructs or inspects `amici::Event` directly.
