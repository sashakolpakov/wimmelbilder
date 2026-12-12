# Independent review of the known-field tensor controls

Reviewer: arithmetic_support_structure. Date: 2026-12-12.

Status: PASS for the registered forward arithmetic and the stated equivariant spectral comparison. This receipt is not a review of a subsequently revised manuscript or an acquisition algorithm over an unfactored modulus.

Reviewed files:

- `protocol.md`: 2,066 bytes, SHA-256 `d0eaab0234d87a01374a84b1b480305a6bcc339f4761febe3e40e629309f0a4f`.
- `check.py`: 6,426 bytes, SHA-256 `2576530637b20596e2f212b5386b6e64b088978d7d10ca6545952bfa60a12d9d`.
- `results.json`: 4,181 bytes, SHA-256 `8c6152352f1934868134e0617d54aec38cfe1a2314268d14fb811d9c52c374ba`.

I read the protocol and complete checker, then ran `/Users/sasha/.venvs/global/bin/python3 -B check.py` from the evidence directory. Fresh stdout was byte-identical to the registered JSON.

The quadratic-field multiplication, independent point counts, conjugation of the actual equations, ordinary test, and distinct-quadratic-field filter check. The symmetric-power matrices implement homogeneous substitution by the stated companion. Multiplication by the determinant power puts all Schur constituents of a fixed tensor degree at the same weight; omitting it would give an incorrect comparison when the indices differ. The independent intertwiner matrices and multiplicity-weighted characteristic-polynomial gcds compute the claimed fixed dimensions. The full Kronecker matrices have dimension at most 128, rather than materializing the much larger Hom tensor.

The replay contains four conjugate and four distinct-field fixtures, 472 Schur characteristic-polynomial comparisons, 72 direct intertwiner-nullspace checks, 320 unequal bare-weight controls, 56 full Kronecker comparisons, and 28 graded maximum checks.

Independently, on the ordinary isospectral regime the fixed multiplicity in Sym^a dual tensor Sym^b is min(a,b)+1; for geometrically nonisogenous ordinary curves descended from the base prime field, only the joint zero weight survives. A fixed nonnegative operator commuting with SU(2) times SU(2) therefore gives a convex combination of the constituent excesses. Their maxima are 1/2 for odd tensor degree, attained at (1,1), and 2/9 for positive even tensor degree, attained at (2,2). Degree zero has excess zero. A separate exact weight enumeration through degree twelve confirmed these maxima.

These are comparisons for the same isotypic weights in the two regular spectral regimes. Supersingular configurations, geometrically isogenous split pairs, configuration-dependent weights, and additional cross-fiber identifications are not covered by this bound. In particular, the tests receive the field prime and construct the native Frobenius polynomial from direct point counts. They neither recover that polynomial from an unfactored input nor construct a native conjugation transport. Picard identities are outside the numerical registration.
