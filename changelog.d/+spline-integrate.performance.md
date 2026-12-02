`AbstractSpline.integrate` is substantially faster and more accurate for
numeric integration bounds and nodes, unless logarithmic parametrization is
used: the antiderivatives of the spline pieces are now computed once and
cached, instead of symbolically integrating the full piecewise formula on
every call. This also evaluates integrals of splines with one-sided periodic
extrapolation, which previously remained unevaluated.
