Explicit event trigger times are no longer computed with floating-point
numbers rounded to nearby simple fractions (e.g., `1.00000001` to `1`).
Previously, for example, an event triggered by `time >= 1 + 1e-8` was
executed at `t = 1`
([#3514](https://github.com/AMICI-dev/AMICI/issues/3514)). Such triggers
are now handled by root-finding. Sigmas that depend on states are no
longer expressed in terms of observables that contain such numbers by
solving the observable formula, so the import may fail (e.g., for the
sigma `n1 * A` and the observable `1.00000001 * A`); replacing the number
by a parameter avoids that.
