# Two-character tilted count and a shared arithmetic test

This directory is self-contained. The standard Python modules and python-flint are required. Run from the evidence directory.

    python3 -B check.py | cmp - results.json
    python3 -B binary_check.py | cmp - binary-results.json

Sampler(m, p, a, y) accepts nonnegative integer m and rational probability and angles in turns. draw(rng, counters) returns the full integer count. EmptyLaw is raised if admitted mass is zero. Use fractions.Fraction for noninteger inputs, a fresh random.SystemRandom for independent production randomness, and collections.Counter for the counters. The executable uses documented python-flint Arb enclosures for the shell and outer coins. All probabilities for proposal selection, shells and phases are represented by exact integers or fractions before those two real comparisons.

The first checker reconstructs complete finite laws by rational arithmetic on quarter turns. The second drives the real-coin sampler on five large binary inputs with the predeclared seed. The n=77 factor in the rare-letter example is a deliberately designed two-prime demonstration. The controls test the drawn count and same-count gcd. The general factor-or-clear runtime uses the separately documented affine interval algorithm.
