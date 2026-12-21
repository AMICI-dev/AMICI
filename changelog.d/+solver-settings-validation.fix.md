`Solver` equality and Boost serialization now include the sensitivity method
for pre-equilibration, and `Model` equality now includes the steady-state
computation and sensitivity modes. Setting the return data reporting mode to
`residuals` is now rejected if adjoint sensitivities are selected for
pre-equilibration, independent of the order of the setter calls (previously,
this combination could be set by calling the setters in the opposite order).
This also applies if the sensitivity method for pre-equilibration has no
effect, e.g., if no pre-equilibration is performed.
