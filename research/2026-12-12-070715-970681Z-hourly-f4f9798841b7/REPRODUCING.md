# Reproducing the complete-period checks

The two checks use the Python standard library. In a working copy run `python3 check.py > fresh.json`, then `cmp fresh.json results.json`. The primary verifier enumerates every residue coset in the plan, tests the hard supports and soft atomic weights under every sign prescription, and hashes the integer masses. The seeded draws are extra support checks. The study records the two examples seen before the plan was fixed.

Independently, run `python3 independent/check_soft.py > fresh-independent.json` and `cmp fresh-independent.json independent/results.json`. This implementation builds its small ground-truth bases from prime valuations and verifies exact normalized atom probabilities and rejection fractions. It does not import the primary module.

## Using the sampler

`Coset(rows, a, stride)` restricts to the odd residues in the complete progression `a + stride*k` modulo eight times the least common multiple of the odd row parts. The default is the full odd period. `cell.sample(negative=0, soft=True)` returns one exact normalized draw. Set bit `i` of `negative` to request a minus on row `i`. Set `soft=False` for the hard signs. `cell.estimate_mass(epsilon, delta, negative=0, soft=True)` returns a rational approximation and its certified number of Bernoulli trials. Strings such as `"1/8"` specify a rational tolerance. These calls use system randomness unless a random generator is supplied. The soft routine checks whether the initial affine system is consistent. The hard routine detects zero mass exactly. For example, the three independent rows `Coset([10,28,55])` have exact soft mean `1/8` on the full odd period.
