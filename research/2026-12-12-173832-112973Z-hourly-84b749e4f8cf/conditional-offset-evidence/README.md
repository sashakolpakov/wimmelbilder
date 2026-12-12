# Reproduce the conditional harmonic controls

Install Python and python-flint (tested with python-flint 0.9.0). From this directory run:

    python3 -B check.py > replay.json
    cmp results.json replay.json

The production entry points are soft and hard in sampler.py. They take the balanced input n, modulus T coprime to n, the prescribed residue R, a Ticket and RootSearch(n); the public sampler accepts no native factors. The soft branch also takes the bit-tree depth and a rule returning a signed frequency and a Boolean selecting sine for each answer prefix. The hard branch takes one signed frequency and a sorted sequence of rational cumulative cuts. Each returns a label and an audit dictionary; an empty condition returns None plus its branch audit. If a root is recovered, the audit explicitly contains the verified gcd.

The test uses the oracle's hidden primes only for separate grading or to construct the explicitly identified planted frequency. The 239-bit production calls pass a factorization callback that raises on use. roots.py verifies each lattice certificate. The exhibit's fixed caps prevent unexpectedly long finite runs and throw an exception on an uncertified block. The runnable full-factor callback uses FLINT. The manuscript's general wall-clock estimate instead uses the cited bit-complexity results and unrestricted linear small-root algorithm. Fresh native R acquisition is proved in the manuscript. This package implements the prescribed-R interface. The two protocol files distinguish the originally registered suite from the empty-class and terminal supplements.
