# wimmelbilder

Classical semiprime factoring through exact algebra, probability, and
Lean-checked mathematics.

Write $N=pq$ and $n=\lceil\log_2N\rceil$. Complexity bounds concern
each fixed semiprime; expectation is over the algorithm's randomness.

The [17 December benchmark checkpoint](research/2026-12-17-tensor-torsor-benchmark-checkpoint/README.md) preserves the independently graded local pilot and an explicitly partial snapshot of the running continuation.

The [conic incidence records](research/2026-12-17-conic-incidence-records/README.md) preserve the finalized conditional-incidence refinements and their independent finite-field checks.

## Manuscripts

Each PDF and its standalone LaTeX source are in the [manuscript directory](manuscript/).

| Manuscript | Result | PDF | LaTeX |
|---|---|---|---|
| Exact Algebraic, Geometric, and Tensor Routes to Semiprime Factorization: Reductions, Algorithms, and Obstructions | Surveys five approaches to factoring and identifies their computational costs and open steps. | [PDF](manuscript/algebraic-routes-to-semiprime-factoring.pdf) | [Source](manuscript/algebraic-routes-to-semiprime-factoring.tex) |
| Deterministic listing of bounded points on plane curves | Lists all rational or integer points within prescribed height bounds on a supplied rationally irreducible curve. | [PDF](manuscript/deterministic-listing-of-bounded-points-on-plane-curves.pdf) | [Source](manuscript/deterministic-listing-of-bounded-points-on-plane-curves.tex) |
| Exact sampling of projected arithmetic intervals and Cartesian boxes | Samples a site and its amplitude sign from a projected box on any odd composite. | [PDF](manuscript/exact-sampling-of-projected-arithmetic-intervals-and-cartesian-boxes.pdf) | [Source](manuscript/exact-sampling-of-projected-arithmetic-intervals-and-cartesian-boxes.tex) |
| Sampling projected polynomial profiles on arithmetic intervals | Samples squared projected piecewise-polynomial values exactly on products of two distinct odd primes. | [PDF](manuscript/sampling-projected-polynomial-profiles-on-arithmetic-intervals.pdf) | [Source](manuscript/sampling-projected-polynomial-profiles-on-arithmetic-intervals.tex) |
| Conditional Relation Acquisition and Factor Recovery for Semiprimes | Gives factor-recovery algorithms and states the cost and success probability required of their relation sources. | [PDF](manuscript/conditional-relation-acquisition-and-factor-recovery-for-semiprimes.pdf) | [Source](manuscript/conditional-relation-acquisition-and-factor-recovery-for-semiprimes.tex) |
| Exponent lattices of shifted quadratic units and divisor windows | Identifies short local exponent relations and searches for divisors in prescribed polynomial bands. | [PDF](manuscript/exponent-lattices-of-shifted-quadratic-units-and-divisor-windows.pdf) | [Source](manuscript/exponent-lattices-of-shifted-quadratic-units-and-divisor-windows.tex) |
| Hidden prime orders from coincident curve values | Tests for local agreement of curve values, gives factor-recovering elliptic tensor slices, derives a conditional incidence law, and bounds the prime support of a fixed three-point search. | [PDF](manuscript/hidden-prime-orders-from-coincident-curve-values.pdf) | [Source](manuscript/hidden-prime-orders-from-coincident-curve-values.tex) |
| The divisor relation lattice of translated quadratics | Classifies shortest relations among translates of $X(X-1)$ and samples designated signed tags after a binary number of common-site stride hits. | [PDF](manuscript/the-divisor-relation-lattice-of-translated-quadratics.pdf) | [Source](manuscript/the-divisor-relation-lattice-of-translated-quadratics.tex) |
| Fourier bands and algebraic masks for the idempotents of a composite | Computes smooth Fourier band energies and evaluates polynomial masks for inputs with two prime-power components. | [PDF](manuscript/direct-fourier-band-sums-for-idempotent-harmonics.pdf) | [Source](manuscript/direct-fourier-band-sums-for-idempotent-harmonics.tex) |
| Twisted tensor powers on the idempotents of a composite | Bounds the Fourier bandwidth needed on balanced semiprimes and recovers factors from specified harmonic readings. | [PDF](manuscript/twisted-tensor-powers-on-the-idempotents-of-a-composite.pdf) | [Source](manuscript/twisted-tensor-powers-on-the-idempotents-of-a-composite.tex) |
| Two shifted copies on the idempotent shell | Samples individual shifted gcd amplitudes exactly and identifies measurements of their shared residue that recover a factor. | [PDF](manuscript/two-shifted-copies-on-the-idempotent-shell.pdf) | [Source](manuscript/two-shifted-copies-on-the-idempotent-shell.tex) |
| Arithmetic progressions under finite coherent binomial powers | Bounds progression probabilities and tails and samples the full binomial count for two interfering characters. | [PDF](manuscript/arithmetic-progressions-under-finite-coherent-binomial-powers.pdf) | [Source](manuscript/arithmetic-progressions-under-finite-coherent-binomial-powers.tex) |
| Searching for elliptic relations with a bank of tensor modes | Tests the span of supplied modes for elliptic relations that distinguish the two primes. | [PDF](manuscript/sampling-coherent-binomial-tensors-and-testing-native-relations.pdf) | [Source](manuscript/sampling-coherent-binomial-tensors-and-testing-native-relations.tex) |

## Complete factorization bound

The multilevel descent gives the following expected bit bound under its
arithmetic estimates and bounded small-prime recovery.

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
newly sampled field. Using the complete factorer above, its expected
work is

$$
\exp\!\big(O(n^{1/6}(\log n)^{5/6})\big).
$$

This bound covers one point and its field.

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
[Latest scheduled research snapshot](research/2026-12-18-090100-721662Z-hourly-b5a0db269f63/README.md) — Research archive, 18 December 2026 at 09:01 UTC.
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

## Benchmark results

The [16 December 2026 benchmark tables](research/2026-12-16-semiprime-benchmarks/README.md) record modulus-only results on the corrected 28 RSA challenges, historical RSA controls and independently generated products. They include exact verified divisors, run budgets and factor-aware comparisons.

## History

The [research history](notes/research-history.md) preserves the former
front-page narrative, earlier constructions, detailed references and
complexity comparisons.
