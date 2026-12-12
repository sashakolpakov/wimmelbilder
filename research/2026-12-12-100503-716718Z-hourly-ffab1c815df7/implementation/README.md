# Canonical equal-target quadratic sampler

The standalone Python 3.10+ module draws the joint bank of coefficients at the canonical count. It implements the high-count construction in *Sampling repeated equal-target quadratics by searching complementary divisors*, with rational Poisson thinning in the dyadic bands. The executable uses python-flint 0.9.0 for proven primality tests. The function also accepts a callable proven primality predicate. The formal polynomial expected bit bound uses a polynomial-time proven predicate. The executable implements the canonical-count construction, separate from the paper's LPP algorithm for lower counts.

From this directory, using the project's Python installation:

```sh
"$HOME/.venvs/global/bin/python3" -B canonical_quadratic_sampler.py 39614081257132168796771987513 --seed 2061212
"$HOME/.venvs/global/bin/python3" -B canonical_quadratic_sampler.py 45 --radical 15
"$HOME/.venvs/global/bin/python3" -B canonical_quadratic_sampler.py 100160063 --squarefree
"$HOME/.venvs/global/bin/python3" -B check.py
```

The default source of random bits is `SystemRandom`. The seed option selects Python's reproducible pseudorandom test generator. The same interface is available as `sample(n)`, `sample(n, radical=rad)`, or `sample(n, squarefree=True)`. The caller supplies the actual radical or the squarefree promise in the two modes that return the parent; cheap structural checks on the radical catch some invalid inputs.

Every coefficient pair is ordered `[A,B]` for the polynomial `X²+A X+B`. The sorted `noncoincident_primes` are exactly the prime bases where the common parent differs from one in the field. Each `agreement_masks[i]` includes the full prime power for every prime where that row's two field evaluations agree. Thus `first_collision` tests equality modulo all prime bases, irrespective of their exponents. The optional `parent` and `addresses` are otherwise null.

## Sparse rational sampling

At an address in a length-S dyadic band, let d denote the desired flag probability, with d≤1/2 and Sd≤1. Draw two independent Poisson(1) counts and assign each occurrence an independent uniform address in this band. For a Poisson(1) draw, propose an integer j≥0 with mass 2^(−j−1) and accept it with probability 2^j/(2 j!). The accepted distribution is proportional to 1/j!. For an occurrence at the chosen address, draw a fresh such geometric j and retain it with probability Sd(2d)^j/(j+1). The mean retention is −S log(1−d)/2. Independent Poisson splitting therefore gives independent accepted counts of mean −log(1−d) at each address, and the indicators of nonempty counts have the desired law. Every operation in the program is rational. Repeated addresses are combined only after thinning their occurrences. The number and size of geometric proposals have exponential tails.

For the parent search, the address is s=n/p computed from the original modulus. At p>max(5,h) the desired probability is at most both 1/2 and 1/S. Divisibility by s and proven primality of n/s test an individual drawn address. The finitely many primes through the displayed cutoff use their direct rational probabilities. On the remaining coincident cofactor, every polynomial gets an independent bank at prime addresses, with probabilities 1/(2p−1). The program performs O(log n) dyadic band calls for each polynomial and uses only polynomial expected work in the canonical input length. A nonempty sample can of course reveal prime factors.

## Verification

The frozen main protocol precedes the implementation. The exact small-ring reference computes likelihoods from each possible unit parent and quadratic, integrating the remaining rows' weights. The sampled-frequency comparisons in `results.json` use 640 fixed-seed banks at each of five moduli, plus separate small enumeration, forced interpolation, mask and CRT controls. Its largest empirical difference from an exact bin probability was below 0.033 at the stated sample size. The 27-bit squarefree fixture ran ten times and records its first complete output.

The separate bare-input protocol selected 2^95+12345 without giving the sampler factors, a radical or a squarefree promise. Its 97-row output in `bare-input.json` is reproduced by the first command above. The structural checks on this larger draw complement the direct-law calculations on smaller moduli. The exact sampling claim follows from the rational thinning and conditional coefficient laws.
