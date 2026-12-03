# Quarter-exponent route: acquired resets and a capped support theorem

The completed advance is a finite worker with polynomial cost in the input
bit length and an explicit new-support cap. Every run returns a proper
factor, a compact nontrivial totally positive quadratic unit, or a checked
certificate that the cap was exceeded. The source uses exact ideal
arithmetic and gcd-free refinement, with no child integer factorizations.
The [worker proof](birth-budget-factor-or-support-worker.md) gives the
complete invoice.

Write $`N=pq`$ for distinct odd primes and $`n=\lceil\log_2N\rceil`$.
Choose a known squarefree helper $`c\le\operatorname{poly}(n)`$ with
$`D=cN\equiv1\pmod8`$. Work in the explicit maximal order
$`B=\mathbb Z[(1+\sqrt D)/2]`$; its scalar map sends the displayed
generator to $`1/2\bmod N`$. The norm guard is $`8\sqrt D<N`$;
its failure is covered by polynomial trial division. The reset notes
use $`1+\lceil\log_2D\rceil`$ as their local size parameter, equivalent
up to a constant factor under the helper bound.

## The completed worker theorem

Let $`B_0`$ be the initial atom norm-bit mass and $`H\ge1`$ a public
numerical cap. One of two fully specified schedules, the
[rounded ellipsoid schedule](fixed-palette-full-word-separation.md) or
[dyadic descent](fixed-palette-dyadic-descent.md), costs

```math
\operatorname{poly}(n,B_0,H,\text{written initial data}).
```

Each schedule has its own query law. No success estimate is transferred
between schedules or to the sign-only policy. The actual outcomes are:

1. A verified proper factor of $`N`$.
2. A compact totally positive nontrivial unit, with its exact cochain and
   a known phase bound whose **bit length** is polynomial in the paid data.
3. Acquired pairwise-coprime fresh integers $`r_i>1`$, coprime to initial
   unramified support, with their child ideal records and

```math
\sum_i\lceil\log_2r_i\rceil>H,
\qquad \log_2\prod_i r_i>H/2.
```

[Birth-sensitive amortization](birth-sensitive-gcd-free-amortization.md)
charges both genuinely new support and all old-atom refinements.
[Dyadic composition](dyadic-birth-budget-composition.md) supplies the
alternative complete finite schedule. These are ordinary mathematical
proofs; the finite Lean scope is stated below.

## The exact remaining quarter bound

Put

```math
q(n)=n^{1/4}(\log(2+n))^{3/4},\qquad
H=\lceil\exp(Cq(n))\rceil.
```

A full capped attempt then costs $`L_N[1/4,O(1)]`$ for polynomial initial
data. The required fixed-input arithmetic estimate is

```math
\Pr[\text{proper factor, or good helper and a useful unit before the cap}]
\ge \exp(-O(q(n))).
```

The event includes the specified unit readout and every rejection and
restart. It is a **joint** event: constant good-helper mass alone does
not establish it. A good field means that its positive norm-one
fundamental unit has mixed scalar signs at the two input primes.
The [helper-field source](real-fundamental-unit-mixed-sign-helper-source.md)
proves constant mass in polynomial expected work under the project's
[pinned zero-free-strip estimate](smoothed-prime-ideal-estimate.md).
Its statement includes that premise and distinguishes odd powers from
arbitrary units. The [compact unit reader](compact-quadratic-unit-phase-readout.md) uses
phase halving and the [binary phase sampler](real-quadratic-terminal-phase-sampler.md)
to recover an odd fundamental-unit power from any acquired nontrivial
totally positive unit on a good field. Its cost is polynomial in the compact certificate
and the bit length of the phase bound. It never expands the unit or
requests a compact field square root.

The joint estimate is not proved in this bundle. No complete general
$`\alpha=1/4`$ factoring theorem is asserted. The objective remains an
improvement in $`\alpha`$, with quasipolynomial or better bounds as the
stronger targets; improving only the constant in an existing exponent
is outside this work.

## Source and schedule proofs

| Proof | Acquired result |
| --- | --- |
| [Positive reset](positive-square-reset-dual-violation.md) | One exact positive-phase column violates a supplied rational dual, including refined support. |
| [Full-word margin](full-word-positive-reset-margin.md) | An expanded, paid source word gives a normalized margin at least $`1/(2L)`$ and bounded integer coordinates. |
| [Support births and streaming duals](support-birth-gate-and-streaming-dual.md) | An exact gcd test identifies fresh support; a new coordinate supports a polynomial-bit strict-dual update. |
| [Sign-only birth epochs](sign-only-birth-epochs.md) | During a birth epoch the source depends on explicit HNFs and persistent orientations; rational dual reconstruction is paid. |
| [Complete primitive menu](full-word-reset-primitive-choice-menu.md) | All primitive rays in the actual weighted ellipse are acquired, including a smaller-child or many-choice alternative and a paid minimum-new-mass selector. |
| [Deterministic key prefixes](deterministic-dyadic-reset-key-prefix-bound.md) | Exact key and first-birth bounds for its specified canonical reset; no free key discovery or transfer to another selector. |

## Exact class and content structure

| Proof | Result and scope |
| --- | --- |
| [Actual birth subgroup](actual-birth-signed-subgroup-correction.md) | Whole opaque births remain in the subgroup of refined atoms and known local classes; subgroup growth does not bound all births. |
| [Aggregate odd-power recurrence](sign-epoch-aggregate-power-recurrence.md) | The actual source follows an odd-power recurrence with an acquired overlap correction and compact cochain. |
| [Positive Schur elimination](sign-epoch-anchor-and-reversal.md) | Birth pivots can be eliminated exactly while retaining the initial columns and every remaining coordinate. |
| [Two-birth retained anchor](two-birth-schur-anchor-bound.md) | Initial-only reversal with born signs fixed retains a separating anchor after two births; other source policies remain distinct. |
| [Paired positive resets](paired-positive-reset-principal-product.md) | Exact content and complementary-ideal identities for opposite source orientations. |
| [Forced content classification](paired-reset-content-congruence-classification.md) | Forced ideal divisibility pays its lattice determinant and residual-norm cost. |
| [Old-ideal retention](forced-old-ideal-retainer.md) | A specified old ideal is retained with its full norm invoice. |
| [Same-orientation residual reuse](same-orientation-residual-reuse.md) | A repeated source has explicit sparse columns and compact powering; reuse frequency remains separate. |
| [Phase-zero Farey fan](phase-zero-farey-fan-paired-divisors.md) | Exact rough-support pair equations reduce to a finite weighted graph and an acquired small-support cone. |

## Lean scope and validation

The [optional Lean appendices](../formalization/quarter-support/README.md)
contain **16 finite theorem exports**: 13 norm, pairing and margin claims,
and three nonzero positive-Schur equivalences. Their exact reviewed sources
compile with Lean 4.35.0 and the repository's pinned mathlib revision.
The reported axioms are subsets of `propext`, `Classical.choice`, and
`Quot.sound`. The portable checker records commands, dependency revisions,
source and output hashes, compiler logs and axiom reports outside the repo.

These appendices are outside the `Wimmelbilder` umbrella and do not alter
its registered module count. They do not formalize the number-field source,
helper distribution, amortized bit complexity, or remaining success rate.
The ordinary proofs retain their explicit acquisition and probability
premises. Publication changes to the reviewed notes are reference cleanup,
formatting, and the explicitly identified direct metric appendix; the
recent unreviewed research drafts are excluded.
