# Small post-pad unit: forward receiver evidence

This directory contains an independent registered test, not an unfactored measurement supplier. Run with the installed global Python environment and python-flint:

```sh
"$HOME/.venvs/global/bin/python3" -B check.py > replay.json
cmp results.json replay.json
```

The native least prime is supplied only to the forward grader and to the known-law Monte Carlo experiment. The fixture prime pad is the first prime above n^3. This choice fixes reproducible cases and makes no worst-case prime-search claim. Bernoulli coins in the small soft Monte Carlo use certified Arb probabilities and lazy dyadic tickets.

## Checked identities and scope

For C>n^2 prime, b=[-C*2^{-1}]_n is a unit with 0<b<n. The integer k=(C+2b)/n satisfies 0<k<C, so its inverse modulo C exists. At r=[2k^{-1}t]_C the exact phase is

`b v_r/C = q t/C - lambda W/p (mod 1)`, with `lambda=1+2b/C`.

Consequently its characteristic is `e_C(qt) E exp(-2 pi i lambda W/p)`. The triangular characteristic has positive real amplitude at least `4/pi^2` and phase `pi lambda/p`. Both are certified in the checks. In particular the jitter denominator is p, not 2p. An exact deterministic hard-bit assertion for every W is false: n=49, p=7, C=117659, W=-2 already gives a wrong next-bit semicircle answer at j=2.

For t nearest C/2^j, the central event `|W| <= floor(s/2)` has phase error bounded by

`q/(2C) + lambda floor(s/2)/p < 1/4`.

The sufficient inequality `C > 2n + 2b(p-1)` follows from C>n^2. The central event has probability strictly above 3/4. If s=2h its excluded probability is `(h-1)^2/[2h(2h-1)]`; if s=2h+1 it is `h/[2(2h+1)]`.

The hard decoder starts with the known odd low bit. At each step it uses the semicircle of radius 1/4 centered at the candidate whose next bit is zero. On one genuinely shared W, centrality makes the entire adaptive path correct, hence whole-path success exceeds 3/4. With independently reset records, only the per-step guarantee transfers directly; the checker uses fresh majority votes. These are different access contracts. The soft decoder uses independently reset cosine and sine coins, with 512 samples per component per bit; it does not assume a free continuous phase.

## Results

The seven small native inputs include repeated powers and a three-prime input. The suite checked 280 exact exponent identities, 81 certified characteristic comparisons and 41 exact correct-prefix hard success probabilities. All 21 small soft Monte Carlo paths, 21 fresh-majority hard paths and 21 registered shared-W paths succeeded. The reported counterexamples preserve the distinction from deterministic correctness at every W.

On the 239-bit fixture, C has 716 bits and k has 478 bits. All 238 certified soft bit decisions recovered the cofactor. The central interval was certified for every W in it by an exact affine bound. Of 16 registered shared-W hard paths, exactly 13 were central and exactly those 13 succeeded; all failures remain in the JSON. The independent-record path with 129 reports per bit also succeeded.

A fresh replay was byte-identical to `results.json`. An initial prime-search parity typo stalled before fixtures; its correction is disclosed in the protocol. The numerical work here is forward grading with known p, not evidence that the required addressed reports can be acquired within quarter time.
