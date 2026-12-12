# Independent implementation and replay review

2026-12-12. PASS for the final implementation:

- haar_tilted_quadratics.py:
  5a4cb4128ef2b3d7d2b438cf75aeadfc013edbb1ee740bc165cb4ef107ff81e8
- sibling fejer_aligned_sampler.py:
  3075e0196a2299dbed8f0989f01f988d02e69c6ed6361e1fde81d71093f520f0
- check_sampler.py:
  5f22ef20901b5cb14bb971f04fcd5ab64d0638a43a1441b9d8200e8762e2d06d
- protocol.md:
  f7ee1ea7b2fbf3a30f6bccb5c8cfc01086332c6086cb7ab24fb05ea4b4ac4870

I read the whole final source and the associated mathematical construction.
This receipt covers the executable law and finite replay; the separate
whole-manuscript review is owned by another reviewer.

The first-value sampler has the correct joint native zero flags. Conditional
on those flags, the original ticket is uniform on units of the complementary
cofactor; squaring it gives the nonzero square law, including uniform higher
digits. Fresh uniform multiples on the named native powers supply the zero
lifts. Trial division acts only on the ticket gcd and extracts full powers
from the original modulus. The CRT implementation also handles a remaining
cofactor of one.

The parent proposal assigns weight W to one and weight one to every other
ambient residue before rejecting nonunits. The map from its n-1 ordinary
indices excludes exactly one. Fixed-parent row rejections use the correct
nonnegative factor for every rational coefficient in [-1,1], including the
negative endpoint. The final cosine coin encloses 1-2 sin^2(pi*t) directly,
with min/max handling either coefficient sign. Its dyadic comparison is
certified and converges almost surely. The bandwidth-two noise has mean
acceptance exactly one half. The change from the earlier generic sine
quotient to this formula preserves the probability law and removes the
small-denominator guard cost.

The optional second target is generated after the row's acceptance, with
the full native nonunit support found by modular powering and gcd. On that
support it is a fresh unit; elsewhere it is the true second value times an
independent unit square. This is the correct conditional target law. The
geometric-unit count gives the stated exact rational unbiased estimator.

Independent command: `python3 -B check_sampler.py > independent-replay.json`.
The replay is byte-identical to results.json; both have SHA-256
3614ad0347f2c4240ad05467bded6acdf28ded314cc1801ebe762225ba161176.
The controls cover 317 exact first-value probabilities at seven moduli,
63 scripted geometric-ticket values, and 168 ordinary/tilted smoke rows
with optional targets. They include repeated prime powers and one fixed
63-bit, two-row smoke case. The known small factors are used only by the
reference checks and are not supplied to the implementation.

The finite smoke rows check defining identities and target support, not an
empirical proof of the full tilted distribution. That distribution is
justified by the parent and conditional row rejections above. This review
performs no Git or publication operation.
