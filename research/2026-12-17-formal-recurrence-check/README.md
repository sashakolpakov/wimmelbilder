# Exact checks of the formal maximum recurrence

The [research note](../../notes/quarter-sixth-path-audit.md) proves the
closed form of `a[j+1] = max(theta*a[j], rho[j])` and explains why this
identity alone is not a runtime or stopping theorem.

Run `python3 -B check.py` from this directory to reproduce `results.json`.
The checks use exact rational arithmetic, constant and varying floors,
zero initial values, the initial-stage exception, and self coefficients
strictly below one. The receipt binds the note, this checker and the
pre-existing cost statement that the note cites.

These are finite illustrations of the algebraic proof. They do not run
the research samplers, generate semiprimes, or measure any algorithm's
complexity.
