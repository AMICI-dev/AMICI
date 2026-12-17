Model import simplifies each distinct subexpression only once in the default
`powsimp` simplification. For models with large, repetitive derivatives (e.g.,
nested `Piecewise` from events), this reduces code generation time
substantially, e.g., from more than half an hour to less than a minute for
BIOMD0000000429. The generated code is unchanged
([#3762](https://github.com/AMICI-dev/AMICI/issues/3762)).
