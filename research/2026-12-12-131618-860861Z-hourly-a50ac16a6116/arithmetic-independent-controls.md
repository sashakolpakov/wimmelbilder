# Independent exact-law controls

Completed 2026-12-12 by arithmetic_support_structure. Public-clear evidence; no manuscript or Git changes.

**PASS for the finite laws tested.** The final standard-library checker is `check.py`, 9,268 bytes, SHA-256 `9c0b1bd7922565ed43dfbc8dffa53223ec7eb25fb2ab7197e4dc85b3831aa1c0`. Running `python3 -B check.py > replay.json` reproduced `results.json` byte-for-byte: 13,431 bytes, SHA-256 `2e6dded003925314e3b4632168abf2c3754f83b28e7429ee83ee3dae1c107937`.

## Factored integers in a prescribed AP

The suite checked 38 unit classes: 18 main-branch classes and 20 direct-branch classes, including four empty direct classes. In the main branch it examined 66,542 m proposals and 431,915 progression pairs. The accepted canonical pairs matched the independent target enumeration on all 42,767 target integers. Each had exact unnormalized mass 1/(L K0), where L is the number of dyadic bands. The 76 direct outputs had the stated uniform conditional masses.

Coverage includes 5,366 prime targets, 14,983 targets with a repeated prime factor, 163 with a tied largest prime above Z, and 4,103 Z-smooth targets using a composite sorted-prefix cofactor. Every reported factorization multiplied back to its target. The final checker explicitly rejects m>T=floor(H/M) before the gcd test, matching the written algorithm.

## Fixed-cutoff positive readings

The suite checked 1,474 unit-class windows with inclusive endpoints, including 313 positive classes and 1,161 empty classes. It examined 13,464 d proposals and 16,784 offset pairs. Independent brute divisor enumeration found 728 target occurrences and 738 witness occurrences. The proposal found every reference witness exactly once, and no other pair passed the interval, congruence, parity, nonsquare and sum guards.

Ten target occurrences had two witnesses. For every nonempty class, weighting each witness by 1/C_w(t) gave the same exact unnormalized mass 1/(number_of_d_sites * L_e) to every target modulus. The witness law conditional on a target was uniform over its C_w(t) witnesses. Empty controls had zero acceptance mass; this finite finding does not assert a general empty-set detection algorithm.

The three added multiwitness moduli were 101745, 156009 and 326025, at t=321,397,573 and B=1. They include repeated native factors. For example 101745 has the two admitted pairs (285,357) and (315,323).

## Protocol and disclosed amendments

`protocol.md` was saved before the first run: 3,039 bytes, SHA-256 `1434a73d8e7af98def2ffe0dd40c6a9e99a5c9634a0113504299be26f2fc64e7`.

The initial run completed all algebraic comparisons but failed its final coverage assertion because none of its fixed-t cases had multiple witnesses. The initial script and summary remain as `check-initial.py` and `initial-results.json`. The three explicit multiwitness fixtures were declared in `coverage-amendment.md` before the amended run. The later m>T guard was requested to match the manuscript; it changed only rejected-proposal counts. Its predecessor script, output and matching replay remain under `before-early-guard` names. The final amendment file is 1,284 bytes, SHA-256 `8b8e406b0e0669a8847f0d5939a4c01a3899c12bce63d3a154543808849290b6`.

These controls use exact integers and Fractions. Small reference factorizations are validation data; no factor oracle, approximate probability, simulation or asymptotic runtime experiment is hidden in the checks. They verify the finite proposal law and witness correction, not a new method for evaluating a positive-reading bit at a specified input.
