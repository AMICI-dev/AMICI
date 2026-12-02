Residuals, chi2, and the FIM are now computed whenever all measured
time-resolved observables have (log-/log10-)normal noise and there are no
event measurements, also for models with other noise distributions.
Whether they can be computed is available as `ReturnData.quadratic_llh`
([#3315](https://github.com/AMICI-dev/AMICI/issues/3315)).
