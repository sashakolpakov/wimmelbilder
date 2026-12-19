# Original-row composition of the quadratic square criterion

[QuadraticKernelComposition.lean](../formalization/Wimmelbilder/QuadraticKernelComposition.lean)
contains one exported theorem, `quadratic_original_row_kernel_iff`.
It composes the actual integer-row parity correction from
[KernelParityLift.lean](../formalization/Wimmelbilder/KernelParityLift.lean)
with the quadratic descent criterion from
[QuadraticSquareClassKernel.lean](../formalization/Wimmelbilder/QuadraticSquareClassKernel.lean).

The theorem takes an explicit quadratic basis presentation over fields
$F,K$, with $2\ne0$ in $F$ and nonzero discriminant $\Delta$; finite
index types $I,J$; units $x_i\in K^\times$; an integer matrix $B_{ij}$;
and natural column multiplicities $c_j$. For each actual row
$\gamma_j=\prod_i x_i^{B_{ij}}$, it takes nonzero descent certificates
$\kappa_j\in F$, $\rho_j\in K$ satisfying
$\gamma_j\kappa_j=\rho_j^2$, with the scalar embedding understood.
It derives the equivalence

$$
 \prod_i x_i^{(\sum_j B_{ij}c_j)\bmod2}\text{ is a square in }K
 \quad\Longleftrightarrow\quad
 \prod_j\kappa_j^{c_j}\text{ is a square in }F
 \quad\text{or}\quad
 \frac{\prod_j\kappa_j^{c_j}}{\Delta}\text{ is a square in }F.
$$

The result holds for all natural $c_j$, including the intended binary
choices, and for arbitrary integer row entries. It derives the powered
descent certificates before applying the second-pass theorem. A private
helper converts a field square root of a unit to an actual unit by
proving that the root is nonzero. The imported parity equivalence retains
the exact even-exponent correction; the original-row kernel conclusion
is not a hypothesis.

This companion does not acquire the norm-kernel basis or its certificates,
compute rational squareclasses, prove polynomial bit costs, or establish
a source law, positive kernel frequency, or modular factoring probability.
Those remain in the ordinary
[quadratic squareclass algorithm](quadratic-squareclass-kernel.md).
The basis presentation is an actual degree-two field interface, not an
arbitrary larger ambient field containing one square root.

## Saved validation

The final source SHA-256 is
`f502e2cb098c9bc881078db7f86a556b60cec7cc93b90ec63417d9ec27bd92d4`.
It imports the checked core source
`85a124d805989a96d6f0a18c904054aafaa3927de945ab582d7a59c9aae626e3`
and parity-lift source
`d01b9fda6ebd0a10db335688596716acfc65500a2c1ef9d5a0b9dc68aae452cd`.

The revised target-only check, session `19567`, exited zero with no
warnings. It used pinned Lean 4.35.0, verified every cached package
revision against `lake-manifest.json`, and reused the existing derivative
overlay. The saved log is
`/private/tmp/wimmelbilder-quadratic-kernel-composition-final-check.log`,
SHA-256
`6cb0933212a1f076b8c924cce5d0b8f36b9f460b718490fdc867c76fc344cb17`.
Its one exported axiom report is exactly
`[propext, Classical.choice, Quot.sound]`.

The initial target-only check, session `96560`, reported two elaboration
mismatches in power rewriting and the coercion of a natural power of a
unit. Both were repaired without changing the theorem statement. Its log
remains at `/private/tmp/wimmelbilder-quadratic-kernel-composition-check.log`,
SHA-256
`ea5b84530842020fd34e13651427384e476cf0c98682d0bb91045fb80a1a7403`.
No umbrella check, dependency build, or numerical experiment was run in
this validation. The parent explicitly changed the authorized validation
to target-only after the shared registry advanced from 318 to 324; the
registered umbrella is a separate integration check.
