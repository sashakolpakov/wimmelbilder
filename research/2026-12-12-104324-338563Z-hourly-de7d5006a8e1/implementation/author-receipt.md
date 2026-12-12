# Implementation completion receipt

2026-12-12. This is an implementation and finite-evidence receipt, not a
new factoring algorithm or an assertion that a hard-bin source is supplied.

Frozen executable `fejer_aligned_sampler.py` SHA-256
3075e0196a2299dbed8f0989f01f988d02e69c6ed6361e1fde81d71093f520f0.
The only revision after its first independent code read moved the noise
envelope crossover to floor(n/(2D)); this bounds its total rational mass
below four. The final source received a second independent binding.

The promised input is any distinct-odd-prime semiprime, not necessarily
balanced, with a public Jacobi-minus unit and bandwidth at most its negative
prime. The sampler accepts no factors. It returns the joint full S bank and
Fejer reports in the hidden-bit likelihood-averaged law. Standard-library
exact rational coins, gcd tickets, a rare trial branch, and certified lazy
sine comparisons implement the construction. D=1 skips both the noise
calculation and the minus-coincidence gate. Optional Arb is imported only
on a nontrivial noise comparison.

The frozen standard-library checker and its fresh replay produced identical
JSON, SHA-256 da44fad7b4f2335515790f3f0b676bc2388105e4fa8b1159e92c326289d064ad.
It checks 12 local parent/polynomial laws with 1,962 joint entries; 38 exact
conditional-type odds; 781 rational Fejer enclosures; 53 exact cyclotomic
normalizations; 1,450 exact uniform progression convolutions; 220 first
harmonic boundary identities; and 1,450 ordered ticket pairs. It also runs
864 seeded implementation draws, including 100 rare noise banks and 60
zero-ticket trial branches. The separate 3,000-draw joint smoke statistic
was empirical TV 0.06136395; this statistic is descriptive only.

The optional backend suite produced backend-results.json SHA-256
cbe8b7555f82c3fafeb104063173cbd20d339139ed342370d9f17184b7e96e4a.
On installed python-flint 0.9.0, all 96 paired noise draws, 64 paired joint
draws and two scripted comparison decisions agreed exactly. Another 64
small unbalanced draws covered both sign orientations of 3*101, including
20 rare noise banks. These finite results make no asymptotic performance
claim about FLINT.

Independent review: connected-independent-code-review.md, SHA-256
fde5f33da97b38eb7eedd1434a3e1674d9ef8335c224fb929b386fbb8282e4b4,
also replayed the main suite and checked 72 additional paired backend draws.

All work is staged under /tmp/semiprime-fejer-aligned-implementation.
No Git, queue, publication or target-sized factoring operation was performed.
The only known factors used by reference checks are those in the prespecified
small fixtures; they are never passed to the sampler.
