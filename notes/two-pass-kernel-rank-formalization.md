# Exact two-pass and pooled rank ledgers

[TwoPassKernelRank.lean](../formalization/Wimmelbilder/TwoPassKernelRank.lean)
proves seven finite linear-algebra statements. Its maps, kernels, projections
and equivalences are literal objects; no desired dimension formula or
kernel equivalence is supplied as an assumption.

## One discriminant column

Over a field $F$, the first map is $A:F^k\to U$. The augmented second
map has actual domain $C:\ker A\times F\to V$. Define
$\pi:\ker C\to F^k$ by $\pi(w,f)=w$, retaining the inclusion
$\ker A\subseteq F^k$.

The hypothesis $C(0,1)\ne0$ derives injectivity of $\pi$: a vector
in its kernel is vertical, and a nonzero scalar cannot annihilate the
nonzero vertical column. The definition `twoPassKernelEquiv` constructs
the resulting linear equivalence $\ker C\simeq\mathrm{im}\,\pi$.
In the quadratic application, the hypothesis says that the discriminant
**squareclass column** is nonzero; it follows from rational nonsquareness
of the discriminant, not merely from its being a nonzero number.

The five exported statements are:

- `two_pass_kernel_projection_injective`: derives that injectivity.
- `two_pass_kernel_rank_sum`: derives
  $\dim\mathrm{im}\,\pi+\mathrm{rank}\,A+\mathrm{rank}\,C=k+1$.
- `two_pass_kernel_nonzero_iff`: the projected kernel is nonzero exactly
  when $\mathrm{rank}\,A+\mathrm{rank}\,C<k+1$.
- `two_pass_projected_kernel_rank_sum`: for an actual seed projection $P$,
  derives $\mathrm{rank}(P\pi)+\dim\ker(P\pi)+\mathrm{rank}\,A+
  \mathrm{rank}\,C=k+1$.
- `two_pass_projected_kernel_nonzero_iff`: derives the corresponding
  useful-nonzero criterion, charging the actual $\ker(P\pi)$ term.

The codomains need not be finite dimensional: the domains and hence the
relevant kernels and ranges are finite dimensional. The case $k=0$ is
included. Specializing $F=\mathbb F_2$ gives the binary rank ledger.

## Dependent helpers and pooling

For finite-dimensional $W,H$, let $C:W\times H\to S$ be arbitrary.
The module defines the useful projection $\pi:\ker C\to W$ and the
actual helper map $D:H\to S$, $D(h)=C(0,h)$. The explicit definition
`pooledKernelVerticalEquiv` gives

$$
                         \ker\pi\simeq\ker D
$$

by taking the second coordinate and inserting a zero first coordinate.
It needs no helper-independence or nonzero-column assumption. Three
rank-nullity identities then give the remaining two exports:

- `pooled_kernel_rank_sum` proves
  $\mathrm{rank}\,\pi+\mathrm{rank}\,C=\dim W+\mathrm{rank}\,D$.
- `pooled_kernel_nonzero_iff` proves that the useful image is nonzero
  exactly when $\mathrm{rank}\,C<\dim W+\mathrm{rank}\,D$.

Thus helper relations are removed by their actual kernel dimension, and
the helper contribution is its rank rather than the number of columns.
These are the finite ledgers used in
[pooled quadratic certificates](pooled-quadratic-blocks.md).

The arithmetic identification of the rational squareclass matrices with
these maps, basis and root acquisition, modular denominator tests, bit
costs, private-root laws, and any probability of a positive rank remain
ordinary results. In particular, neither positive rank nor a useful
helper is supplied by the rank identities themselves.

## Saved validation

Final source SHA-256:
`a4f8c56f3c87475e2c1b6ba06e8882b67c713715c1cedd771d0344ad55e2c689`.
The only direct import is the already checked
`QuadraticSquareClassDeficit.lean`, SHA-256
`b78b1eb136595dd1253dc14fa558c754dc64f9d804e0967cc3070f8064918fb6`.

The final target-only check, session `43405`, exited zero with no warnings
and seven reports, each exactly `[propext, Classical.choice, Quot.sound]`.
It used pinned Lean 4.35.0, verified all cached package revisions against
`lake-manifest.json`, and reused the existing quadratic-deficit and
derivative overlays. The saved log is
`/private/tmp/wimmelbilder-two-pass-kernel-rank-final-check.log`, SHA-256
`1e238b944b304c39e72d76e465de74a2e4285278618296ebffae8b8cc460630c`.

The initial five-export check, session `78265`, required explicit field
and domain parameters for one application of rank-nullity. Its log remains
at `/private/tmp/wimmelbilder-two-pass-kernel-rank-check.log`, SHA-256
`d73f4e7e436e48626e18277848923dd61b329047901de64719a8a33d899a2218`.
The proof-only repair passed in session `48324`, with five clean reports;
that log is `/private/tmp/wimmelbilder-two-pass-kernel-rank-five-check.log`,
SHA-256 `50445aaa2a2c1468562a9dd1ae4a4cc0e8186cbf735d841af29ff7d7a1a0c685`.
The subsequently authorized pooled extension passed its first check.
No umbrella check, dependency build, or numerical experiment was run as
part of this target validation. Registration and any umbrella validation
are separate integration work.
