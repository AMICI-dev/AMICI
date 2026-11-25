`res`, `sres`, and `FIM` are no longer computed (`None` in Python), and
`chi2` is NaN, if the experimental data contains event measurements, since
they don't include event data. In `RDataReporting.residuals` mode, `chi2`
is now NaN instead of 0 if it is not computed
([#3315](https://github.com/AMICI-dev/AMICI/issues/3315)).
