# wimmelbilder

Classical semiprime factoring through exact algebra, probability, and
Lean-checked mathematics.

Write $N=pq$ and $n=\lceil\log_2N\rceil$. Complexity bounds concern
each fixed semiprime; expectation is over the algorithm's randomness.

## Manuscripts

1. Start with the five routes to semiprime factorization. The survey compares their algorithms and obstructions, then points to later results in the technical edition. [Exact Algebraic, Geometric, and Tensor Routes to Semiprime Factorization (PDF)](clean/manuscript/algebraic-routes-to-semiprime-factoring.pdf)
2. Read the technical edition for the conditions under which relations yield factors, the proofs for quaternion and finite-torus constructions, and the reduction from finding a square root in a short interval. The all-input quarter-scale factoring bound remains open. [Conditional Relation Acquisition and Factor Recovery for Semiprimes (PDF)](manuscript/conditional-relation-acquisition-and-factor-recovery-for-semiprimes.pdf) · [LaTeX source](manuscript/conditional-relation-acquisition-and-factor-recovery-for-semiprimes.tex)
3. For the independent geometric theorem, see the deterministic algorithms for listing all bounded rational projective points or affine integer points on a supplied plane curve irreducible over the rationals. [Deterministic Listing of Bounded Points on Plane Curves (PDF)](manuscript/deterministic-listing-of-bounded-points-on-plane-curves.pdf)

## Complete factorization bound

Under the arithmetic estimates used in the multilevel descent and bounded
small-prime recovery, the strongest complete bound recorded here is
expected bit work

```math
\mathbb{E}T(N)\le L_N[1/3,C]=\exp\!\big((C+o(1))(\log N)^{1/3}(\log\log N)^{2/3}\big),
\qquad C=\frac{7.29}{\sqrt[3]{6.06}}=3.9985572664\ldots .
```

A small modular square supplies each private row. Sampling through a
canonical divisor gives every eligible rational point the same proposal
mass. The proof charges rejected proposals, all launched searches,
reconstruction, restarts and the final factor worklist.
[Complete proof and arithmetic inputs](notes/gentry-harmonic-complete-descent.md)
· [Finite Lean checks](formalization/complete-descent/README.md)

## One point and a new field

The [smaller-input source](notes/planted-point-exponent-transfer.md) returns
a verified factor or an eligible point with a fully factored value in a
newly sampled field, in expected work

$$
\exp(n^{1/6+o(1)})
$$

This is a component acquisition bound, not a complete factorization bound.

## Current target

The immediate milestone is a complete $`L_N[1/4,O(1)]`$ bound.
The [recent reset and support advances](notes/quarter-support-reset-advances.md)
prove a capped factor-or-unit-or-new-support worker with polynomial cost
in its explicit cap, together with 16 finite Lean theorems. The joint
useful-before-cap estimate remains open.

The [frame and gluing update](research/2026-12-09-frames-and-gluing/README.md)
archives exact primitive-frame sampling, discriminant readouts, and their
mass and collision costs. Polynomial-time frame or genus sampling does not
by itself close the all-input quarter-scale bound.

The [spinor and shell update](research/2026-12-09-spinor-shells/README.md)
archives the latest class-mass samplers, modular norm-shell operations and
constrained coordinate updates. The factor-revealing integer-shell sampler
remains an additional unacquired operation.

The [9 December follow-up](research/2026-12-09-followup/README.md) adds the
latest lattice-shell, neighbor and frame manuscripts, with exact source pins.
It includes the fixed five-dimensional sampling reduction; acquiring that
sampler at the target cost remains open.

The [9 December archival research snapshot](research/2026-12-09/README.md)
brings the manuscript record up to date, with byte-preserved sources, a
portable index and explicit review scope. The all-input quarter-scale
bound remains unproved.

The [8 December research snapshot](research/2026-12-08/README.md) preserves
recent reviewed results on carry aggregates, affine inference, and factor
recovery from operand projections, with source hashes and bounded audit
records. The all-input quarter-scale acquisition bound remains open.

The open target is expected bit work

$$
n^{O(\log^{\ast} n)}
$$

or the stronger polynomial bound

$$
n^{O(1)}.
$$

Here the star denotes iterated logarithms. Both targets remain open.

Several acquired algebraic structures already have polynomial readout.
The remaining arithmetic task is to prove a useful relation rate with
every trial charged.

The [critical path](notes/crown-jewel-critical-path.md) identifies the
active construction, its exact remaining estimate and alternative routes.

The merged [factorization research experiments](local-research/README.md)
add finite certificates, controls and implementation baselines. The
[post-merge audit](local-research/reports/post-merge-audit.md) records their
evidence limits and the conditional cost bounds still needed for the
all-input quarter-scale target. Reported numerical results were not rerun
during integration.

<!-- scheduled-research-snapshot -->
[Latest scheduled research snapshot](research/2026-12-12-014626-656879Z-hourly-e90c19ea99ce/README.md) — Research archive, 12 December 2026 at 01:46 UTC.
<!-- /scheduled-research-snapshot -->

## Proofs and working notes

The 11 December archive preserves the quaternion and finite-torus derivations, their review records, and the earlier editions. Formal proofs are in `formalization/`, executable work and saved results in `code/`, and working derivations in `notes/`. [11 December source archive](research/2026-12-11-native-recovery/README.md)

For odd primes $p\lt q$, a deterministic search takes $N=pq$ and a product
$B$ of chosen prime powers with primes congruent to $3\bmod 4$. Its work
bound improves as more of $B$ divides the product of the half-sum
$(p+q)/2$ and the half-gap $(q-p)/2$.
[Supported sum and gap proof](notes/supported-sum-and-gap.md)

## Reproduce

The Lean toolchain and dependencies are pinned. From the repository root,
with Lean managed by elan:

```sh
lake exe cache get
lake build Wimmelbilder
```

The [formalization guide](formalization/README.md) states the exact checked
scope and cached-build procedure. Lean checks finite algebraic,
probability and cost-ledger statements; the full arithmetic and expected
bit-cost arguments also use ordinary mathematical proofs.

The [code guide](code/README.md) gives experiment commands and dependencies.
Saved numerical runs are documented separately from kernel-checked proofs.

## History

The [research history](notes/research-history.md) preserves the former
front-page narrative, earlier constructions, detailed references and
complexity comparisons.
