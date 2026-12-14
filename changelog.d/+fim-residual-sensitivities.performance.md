The Fisher information matrix (`ReturnData.FIM`), which is computed by
default for forward sensitivities with (log-)normal noise, is computed
faster: residual sensitivities are no longer re-evaluated for every pair of
parameters.
