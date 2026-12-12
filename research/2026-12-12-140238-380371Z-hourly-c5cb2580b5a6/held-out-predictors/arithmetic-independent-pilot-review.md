# Independent held-out predictor replay and scope review

Date: 2026-12-12. Public-clear. I read the frozen protocol, complete checker, discussion and author evidence receipt without changing them. A fresh run of the checker produced `/tmp/heldout-predictors-arithmetic-replay.json`, byte-identical to the frozen 853,537-byte `results.json`, SHA-256 `71e488636c6dab521922cb80dda17471b3cd9a049e97772b095b9684c501b486`.

The executable predictor-facing path receives only n, its generated public multiplier's prime inventory, and the public dyadic generation scale h. The known native primes are used after prediction for reference calculation and membership checks. The fixed seeds separate calibration, held-out native draws and public-front draws. Across 144 calibration and 768 held-out natives the recorded no-exit and no-reused-prime findings match the data. This is a finite held-out experiment on the registered generator, not a theorem about arbitrary semiprimes or an unknown native factor conditioned on one fixed n.

I checked the exact virtual half-sum and acceptance-set calculations. The two nearest supplied divisors around sqrt(w)/x suffice for the virtual minimum; their comparison reduces to the sign of d0*d1-w. For integer threshold T, the closed sublevel uses (bx-T)^2<=T^2-w, and the strict sublevel uses the integer right side T^2-w-1. The union, clipping and difference operations therefore compute the stated public INTEGER-POPULATION surrogate exactly. They do not give the conditional arithmetic probability of the true p. All 5,700 small set comparisons replayed successfully.

At h=52,64,78, respectively, the held-out hit counts at E=floor(n^(3/4)) are: square-root baseline 39,9,0; shifted baseline 43,13,0; best tested public-population candidate 43,13,0; virtual-grid median 9,0,0. The fixed calibration winners give 43,0,0 held-out hits. Eight virtual predictions give 61,1,0 hits, whereas eight contiguous equal-tolerance bands give 118,25,0. Both arms receive eight candidate readings; no success probability for a distinct untested list-selection law is inferred. The descriptive relative-error statistics and the exact E-hit events are correctly distinguished in the discussion.

The wide-front generator is actually executed on these fixtures. Its finite size choices are controls, not proof of the asymptotic constants or of a scalar evaluator. The results neither establish a factoring algorithm nor exclude an untested predictor or joint reading operation.

## Frozen source inventory

| File | Bytes | SHA-256 |
|---|---:|---|
| `protocol.md` | 3723 | `5c0d1f0171e17c2bafd9477b57d368ea279c9ee902d56a569e0e1617854f601e` |
| `check.py` | 7780 | `6faec393accd3658e01c4b2e0a800087f1c56408e2a7a6deedd9e9df5e33fb39` |
| `results.json` | 853537 | `71e488636c6dab521922cb80dda17471b3cd9a049e97772b095b9684c501b486` |
| `discussion.md` | 3224 | `8809dcf069c70314f506f0392e4a56d165e93e86de5207eacd9473ef7725e660` |
| `pilot-evidence-receipt.json` | 1013 | `fa45d497b74da0d947de3bbb82b8bb83c6954c1f0080a2d7fd5f07fd03d3f20e` |
