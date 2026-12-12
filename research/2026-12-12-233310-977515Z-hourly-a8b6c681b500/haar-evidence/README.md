# Coherent binomial arithmetic audit

Public-clear evidence for `proper-gcd-probabilities-under-public-coherent-phase-filters.md`. The two protocols were written before their respective scripts ran. The original three files were not changed when adding the all-input extension.

Replay using Python with python-flint:

```sh
python3 -B check.py
python3 -B all_input_check.py
```

Each script ran twice with byte-identical output. `results.json` SHA-256 is `8bbe1b97065e580dabf4c0c18607d18757115f7595e9554a03e305b4df1e508f`; `all-input-results.json` is `18ba2d1197070aab8ea962c2f794b3b784a252643fb0d54cda07f3b4ede24a88`.

The original suite grades nine Haar identities, eighteen finite scalar envelopes and three broad-binomial limits, plus a nonunit-frequency gcd guard. The separate extension grades 39 all-input Haar identities, twenty quantitative binomial transfers and eight parity-conditioned modular-power events. It retains small-prime and repeated-power cases. Filters use public n, frequencies, coefficients, rational means and modular powering. Factorization data are isolated to reference formulas; the literal event uses ordinary gcd.

The forward calculations use a finite list of small residues and 192-bit Arb intervals. Exact rational arithmetic handles the finite binomial envelope. Symbolic identities are established in the manuscript, not inferred from overlapping numerical intervals. The code does not implement the general binary-sized prefix/inverse-CDF sampler, and the finite Fourier reference explicitly pays the numerical modulus. The root's multi-dimensional coherent-sampler suite is separate.

The parity example is an actual public count law coupled to its own modular-power gcd; its finite success rates do not prove a general incidence bound. No Monte Carlo or native phase oracle is used. This folder contains discussion/release evidence only, with no Git changes.
