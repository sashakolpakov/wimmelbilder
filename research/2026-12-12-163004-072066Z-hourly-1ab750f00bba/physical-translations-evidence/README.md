# Shared physical-rank translation samplers

All programs use the Python 3 standard library. A positive composite native integer n coprime to six is required. Every supplied pad must preserve the least prime of n. Native factors occur only in grading checks. The shift numerators may be negative, positive or zero.

* `joint_shifts.sample(n, pads, shifts)` returns both physical residue increments at each pad from one shared initial rank, together with a path label. The entries for the first and second sites are interleaved.
* `conditional_shifts.result(n, pads, shifts, x)` returns the second-site increments conditional on their common original first angle being the rational x, together with work counts. Use a Fraction to provide an exact rational.

Both accept an optional seeded random generator for reproduction and otherwise use SystemRandom. Ignoring the diagnostic category gives the simulated observable.

Run each command from this directory. The third control derives literal support afresh.

```sh
python3 -B check.py | cmp - results.json
python3 -B conditional_check.py | cmp - conditional-results.json
python3 -B executable_check.py | cmp - executable-results.json
```
