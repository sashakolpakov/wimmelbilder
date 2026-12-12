# Prespecified implementation controls

2026-12-12, written before implementation tests. This package implements
the two-tag source using the existing exact Fejer and bandwidth-two-noise
modules by import. No factors are inputs to its public routines.

Frozen cases:

* Local fields p=3,5,7 and tag-sign words of lengths one through three:
  enumerate literal monic coefficients and a shared unit parent. Compare
  parent coincidence odds and the full S-bank marginal with the native
  type/zero formulas, including zero positive-row counts.
* Ordered pairs (3,5),(5,3),(5,7),(7,5),(7,11), m=1,2,3 and canonical
  m=512*ceil(log2(2n)): verify exact four-type weights, residual mixture
  nonnegativity, and the public correction gate. Small m deliberately
  exercises the general numerical-cost fallback; the expected-polynomial
  theorem applies to canonical or sufficiently large m.
* Exhaust all Jacobi-minus tags and Jacobi-plus x at n=15,35 to check that
  the supplied relation is equivalent to native orientation agreement.
  Check the known-type field interpolation helper at all four type pairs
  with seeded draws, including generic u=-1 when it occurs.
* Seeded calls to the public S-only routine on mixed tag lists at n=15,35,77;
  seeded supplied-relation calls in both relations, first at m=1,2, then
  one canonical-count bank per relation at n=15. Returned values must have
  valid range and square support, and every path must terminate.
* Fresh-tag mode with a true supplied pseudosquare and, separately, the
  deliberately false setup b=1. On the true setup compare every tracked
  relation to the actual native signs. On the false setup check only
  mechanical termination and well-formed outputs, not the target law.
  A random setup retains the good-setup verified-search guarantee only;
  it is not an unconditional exact sampler of arbitrary chosen-tag laws.

The parent author independently owns literal full posterior enumeration
for the mathematical note. These implementation checks do not turn seeded
smoke paths into a statistical or asymptotic proof. No Git, publishing or
target-sized factor search is part of this protocol.
