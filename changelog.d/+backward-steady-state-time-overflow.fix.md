Fixed a hang with unbounded memory growth in adjoint pre- or
post-equilibration by simulation if the backward simulation does not converge.
It now fails with status `AMICI_T_OVERFLOW` before the simulation time
overflows. The corresponding check in the forward equilibration now keeps a
margin, since the solver may step beyond the requested output time.
