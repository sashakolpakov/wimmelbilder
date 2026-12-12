# Numerical two-shift conic: independent discussion controls

Replay with standard-library Python:

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
```

The frozen registration precedes the code and first experiment. All cases passed, and the fresh replay matched byte for byte. The finite grader knows p,q; the public-ring conic routine and the category-gate routine receive no factors or native character values.

For n=143 and 221 the census covers every one of the 264 admissible seeds and every projective direction. The 68,544 primitive direction pairs represent the 420 projective directions with constant multiplicity phi(n), including both mixed-infinity types. Across the 58,212 conic calls, 38,688 are accepted. Each numerical X in the seed's native class has exactly sixteen accepted projective lifts. There are 264 basepoint/tangent returns and 5,880 accepted mixed-infinity cases. The smallest observed projective acceptance probability is 8/21.

All four local category counts match the stated formula, and all sixteen global classes are nonempty. Two independent category-gate laws were checked on every one of their 512 tickets. Their product weights, combined with the exact conic class laws, give uniform X among the unit sites. The exact probability that sixteen independent seeds have their sixteen assigned native labels is positive and at least 36^-16.

The last statement is a setup event, not an acquired certificate. Conditional on that event, every row drawn with fresh category and projective randomness has the exact numerical law and the assigned true labels, and successive rows are independent even though seeds are reused. On a wrong setup the arithmetic remains defined and rejection still terminates, but labels can be wrong. This is intended for a verified-recovery reduction, not an unconditional true-label supplier. Only sites with X(X+1) a unit are covered. The construction is for two distinct native primes, not arbitrary odd composite inputs.

The test uses explicit small trial search and complete enumeration. It does not benchmark fast factorization, acquire the correct seed labels, or prove a new all-input factoring algorithm. Public files are `protocol.md`, `check.py`, `results.json`, this README, `author-evidence-receipt.md`, and `manifest.json`; the local replay is disposable.
