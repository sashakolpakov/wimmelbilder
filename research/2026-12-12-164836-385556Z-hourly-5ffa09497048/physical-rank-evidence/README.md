# Coprime high-carrier banks and actual physical rank

These public-clear controls accompany `exact-high-carrier-banks-with-a-coprime-residue-and-coarse-physical-rank.md`.

```sh
python3 -B check.py > replay-results.json
cmp results.json replay-results.json
```

Only the Python standard library is used. The protocol was saved before the checker was written or executed. The code compares complete joint distributions, retaining the full pad residue, five simultaneously observed row labels and the actual physical-rank bin. All arithmetic is exact `Fraction` arithmetic. The known least primes are grader inputs computed directly on the small fixtures.

The result is 8,154 literal physical floor cells, 4,954 occupied joint report atoms, and 8,088 conditional lift atoms across ten cases. The five native/pad pairs are each tested with a three-bin and sixteen-bin rank partition. The carriers include 81-bit and 130-bit signed integers. The code independently verifies the conditional small interval, uniform q-grid and fair lift by matching their integrated joint distribution to the literal floors. It also checks each physical correction bound and the high-carrier phase identity.

The collar union is computed exactly on these small fixtures, including the seam at zero. With five eight-bin rows and these small primes, the conservative public collars cover the whole circle. Thus this finite suite validates the collar bound and seam bookkeeping but does not experimentally demonstrate rare opening at large inputs. That probability estimate is proved in the manuscript.

This file is a forward-law checker, not an implementation or benchmark of Harvey–Hittmeir or Lenstra–Pomerance factorization. The source gives a constructive exact rare-repair algorithm using those published work bounds; it does not infer them from the small fixtures. Its regular b-bit rank invoice explicitly charges the numerical `2^b` opening probability without enumerating that many bins.

No fine scalar contractor, full retained v sampler, or new all-input quarter-time factoring algorithm is asserted. The manifest binds this protocol, checker, results and README. Independently authored reviewer receipts may be archived alongside them.
