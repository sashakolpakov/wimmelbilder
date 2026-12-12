# Registered controls for the two-character tilted binomial sampler

The main proof and a two-group hand example at n=77 have been derived before this registration. No implementation of the new tilted count sampler or results for these controls have yet been produced.

1. Use m=0,...,18, success probability in {0,1/8,1/2,7/8,1}, and a,y in {0,1/4,1/2,3/4} turns. At these angles W(k) is an integer. Enumerate all outcomes with rational arithmetic, reconstruct both the unconditional proposal and the probabilities after retention, and compare exactly with the normalized tilted law. Test the degeneration and emptiness decisions, each dyadic shell's domination by one, both integer sides of a nonintegral mean, and the nonzero centered-square profile. Count all records and both spread branches. For positive-variance m repeat the finite-mode check with probabilities 1/101,100/101 to stress a single rare success. Check exact singleton and residue probabilities against their direct sum for all moduli 2,...,10 on the stated main grid.

2. At seed 2470313 draw 16 counts in each of these profiles. (a) m=2^127−1, p=1/2, y=2^-200, a=−y·m/2 (exact centering), (b) same with a=1/7, (c) m=2^127−1, p=2^-254, a=0,y=1/2 and (d) complement the Bernoulli variable of (c), (e) m=2^80+1, p=1/3, a=2/7, y=−2/5. Require all draws to be in support. For (c) and (d), rigorously bound the conditional probability of more than one rare letter from the binomial mass ratio, record how many single rare letters occurred, and use their native mode (1+5Krare,0) for n=77 with base 2, explaining that the two-site fixture was chosen deliberately. Check the operation counts. The statistics illustrate the arithmetic, not an all-input source of useful modes.

3. In all positive interior small-grid cases, verify a bound for the probability of any one residue class via peaked components computed exactly, alongside the native affine-order formula at n=77. The mathematical constants in the asymptotic residue bound will be proved independently of this calculation.

Both scripts will be runnable with Python and python-flint. No private factors enter the count sampler.
