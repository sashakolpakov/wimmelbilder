# Optional finite appendices for the quarter-exponent route

These two unchanged, reviewed sources provide 16 finite algebraic theorems.
They are opt-in appendices, outside the `Wimmelbilder` umbrella and its
registered module count. They do not formalize the ideal construction,
source probability, iteration bound, or a complete factoring bound.

## Full-word reset margin

[FullWordResetMargin.lean](FullWordResetMargin.lean) works with finite real
vectors. Its 13 theorem exports, in namespace `FullWordResetMargin`, are:

| Export | Checked conclusion |
| --- | --- |
| `coordinate_le_oneNorm` | A coordinate's absolute value is at most the sum of absolute values. |
| `sign_pairing` | Pairing with coordinate signs gives that sum. |
| `refinement_oneNorm_le` | The stated daughter-count and magnitude bounds imply refinement does not increase that sum. |
| `child_pairing_le` | The stated coordinate and child-size bounds control their pairing. |
| `reset_pairing_eq` | Exact pairing identity for the reset column. |
| `reset_margin` | The explicit scalar hypotheses imply the full-word margin. |
| `coefficient_bound` | The stated coordinate bounds control the reset coefficient. |
| `normalized_margin` | Normalization preserves the stated quantitative margin. |
| `margin_constant` | For positive `L` and `e = L + 1`, the margin is at least `1 / (2 * L)`. |
| `reset_strict_negative` | A positive refined norm makes the stated margin strictly negative. |
| `normalize_oneNorm` | Dividing a nonzero vector by its norm gives norm one. |
| `normalize_coordinate` | A coordinate bounded by a positive scale normalizes to absolute value at most one. |
| `normalize_pairing` | Exact pairing identity under two scalar normalizations. |

The hypotheses are explicit finite inequalities. In particular, the file
does not acquire a reset column or prove a bound on the number of resets.

## Positive Schur elimination

[PositiveSchur.lean](PositiveSchur.lean) works over rational coefficient
spaces, with maps `E`, `F`, `G`, a pivot map `π`, and an invertible map `A`.
It defines `correction z = -A⁻¹(π(G z))` and
`reduced z = G z + F (correction z)`. Its namespace is `PositiveSchur`.

| Export | Checked conclusion |
| --- | --- |
| `forced_pivot_coeff` | Under `π E = 0` and `π F = A`, a full kernel vector has the uniquely forced eliminated coefficient. |
| `kernel_schur_iff` | Exact equivalence of the full and reduced kernel equations. |
| `nonnegative_kernel_iff` | A nonzero nonnegative kernel exists in one system exactly when it exists in the other, under the explicit inverse-positivity and pivot-sign hypotheses. |

The inverse-positivity hypothesis and the arithmetic birth-matrix
construction are external. The theorem preserves nonzeroness in both
directions; it does not derive the required hypotheses from ideal arithmetic.

## Reproduce using an existing cache

From the repository root, with its pinned dependencies already compiled:

```sh
python3 formalization/quarter-support/check.py \
  --lean /path/to/lean-4.35.0/bin/lean \
  --packages /path/to/existing/.lake/packages \
  --output-dir /path/to/outside-repository/receipts
```

For a local cache managed by the pinned toolchain, `--lean` and `--packages`
may be omitted. An additional compiled dependency root can be supplied with
`--dependency-overlay /path/to/compiled/lib/lean`.

The checker follows [the existing cache check](../check_cached.py): it checks
Lean 4.35.0 and every dependency revision in `lake-manifest.json`, including
mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`. The dependency check uses
read-only `git rev-parse`; it does not download or build dependencies.
It compiles only these two sources and validates all 16 printed axiom lists
against `propext`, `Classical.choice`, and `Quot.sound`.

Each run creates a fresh directory outside the repository containing source
snapshots, `.olean` files, compiler logs, commands, exit codes, dependency
revisions, axiom reports, and SHA-256 hashes in `receipt.json`. A failed check
also retains its receipt. No numerical source sample is run.

The exact reviewed source hashes are:

| Source | SHA-256 |
| --- | --- |
| `FullWordResetMargin.lean` | `de3b5901a95a0a56ca40468f56e8905b5d212be3d282f02445cb5cbfea4ef734` |
| `PositiveSchur.lean` | `e3a21388baa3cfd4ca5143833b1e7937c10e96ea46ff472dbc96bfa43e3029b4` |
