Fixed forward and adjoint sensitivities for events and `piecewise` switches
with different triggers that trigger at the same time, e.g., two dosing times
given by different parameters with the same value. All of them used the
event-time sensitivity of a single trigger, which attributed the sensitivities
to the wrong parameters. For DAE models with `piecewise` switches involved,
they may still be inaccurate, which is reported by a warning
([#3668](https://github.com/AMICI-dev/AMICI/issues/3668)).
