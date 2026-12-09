# Interruption recovery and the outstanding joint probability

The objective is an all-input classical \(L_N[1/4]\) factoring bound. It remains active and unproved. Leading-constant optimization remains stopped.

## What survived the interruptions

An independent read-only audit matched 26 files against previously recorded SHA-256 values. It also located a readable proof file for each of the nine most recent completed main-thread turns. The four files marked “current digest” below were located and hashed during this check. The audit did not have a separate earlier digest for those four. The [preceding checkpoint](interruption-checkpoint-ledger-2026-12-05.md) was preserved at `a4f24aba2363119a7897791db14c05ddec835ceaf403a6b64414d08def6e5362`.

| Recent proof | SHA-256 | Check |
| --- | --- | --- |
| [Stratified joint-event bounds](stratified-joint-event-sharp-bounds-2026-12-05.md) | `0a065827324f980a00bca58845f9723ef3b30fc12ff459fb561ccefda9031814` | Current digest |
| [Growing-genus smooth order parts](growing-genus-smooth-order-parts-2026-12-05.md) | `68aa0115303c1408968dc7d6e811ec921b8d5e1e34413e44acde6b7d40285388` | Current digest |
| [Simultaneous small values of binary forms](simultaneous-small-values-of-two-binary-forms-2026-12-05.md) | `0694a4b0ae72fbffb5b611b6a445aa353f6f92da28f5a321aa6e6f754ceae2ca` | Current digest |
| [Projective resultant count and listing](projective-resultant-count-and-complete-listing-2026-12-05.md) | `8997ce3eab6745ff18e9d7e617e4b05853332e02a7c37b1a09b1e94dd6237c63` | Current digest |
| [Higher-degree norm count](higher-degree-norm-pencils-and-small-value-count-2026-12-05.md) | `2def2c5e50bbbfb01372c4d405d8c4e6b9c16db68e8677c79275f7f5a8d59cda` | Earlier digest matched |
| [Exact norm listing](exact-norm-listing-in-coefficient-boxes-2026-12-05.md) | `0d630c2c593f898cc3b7e7501e9c6afc52f3c61130823f99655d54e5903670ac` | Earlier digest matched |
| [Computed coefficient height](coefficient-height-from-real-place-constraints-2026-12-05.md) | `7f2bad6e8212d7e1c0f0c427d6c8b60ba45668bf10e550bd49c50dba5e4fe9eb` | Earlier digest matched |
| [Monic norm-two construction](monic-complex-smooth-norm-block-and-unit-rank-2026-12-05.md) | `d0e72b9af0a8fd5ae3ca5fa6828b5397652c59b122dc859496a32b731cfd1819` | Earlier digest matched |
| [Exact dyadic unit saturation](exact-dyadic-unit-saturation-and-smooth-atom-squareclasses-2026-12-05.md) | `0c65c59810edbbc6ff245428b4502b47e425ebf00766d9c3f2d20ea13a60dce2` | Earlier digest matched |

The wide-window argument existed in the working handoff and had no saved proof when the audit started. It is now [written and independently reviewed](wide-window-norm-family-formal-square-kernel-2026-12-05.md), SHA-256 `25c111fe4dd7822be7267ced099446189fcb56aa8533f2138821c02e148e75a7`. Two side agents read the entire final file and returned the same digest and a pass. One reviewed the specialization and the unit index. The other reviewed the conditional list count, deterministic extension and exact parity kernel. This recovers the live argument without modifying its dependencies.

Two recent turns show failures following automatic cybersecurity review. The audit used status metadata with outputs disabled. The provisional saved-root calculation and unfinished torsion-witness review remain held under the disposition in the earlier ledger. No stopped output or partial was accessed. The audit establishes continuity for visible records and available files. Unsaved work outside those records cannot be verified.

## What the probability work still needs

The [original source and complete menu](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md) still match their recorded digest `fe94180d3d9e5ab8730f7aa2c29438659251b12ad2364a166643fe0122e0330a`. Let \(F\) specify the good endpoint and full saved-root fiber, and let \(C\) count the admissible catalogue entries after the original public-lift randomness. The explicit sufficient bound is
\[
 \Pr_{\mathrm{original}}(F\cap\{C>0\})\ge \exp(-O(Q_N)),\qquad
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4} .
\]
The source proof also defines the probability of a successful comparison across the complete catalogue, including potentially useful two-sign fibers. The wide-window result concerns a different family and does not supply either estimate.

The [attained-residue pairing idea in morerumor](../../morerumor/RESIDUE_PAIR_PREPARATION.md) explains how to preserve the original label weights in a paired experiment. It draws the first record with the original law, then draws a second record with the attained label fixed. A join of two independent unconditional records followed by rejection would instead weight a label by the product of the two label masses. This matters for the joint bound because the saved-root condition can concentrate on labels that have low catalogue mass. Applying the idea requires a genuine conditioned completion law, or a weighted witness-count estimate on the original label law. The finite lattice tables in the morerumor note provide neither for the factoring source. The [previous morerumor review](interruption-and-morerumor-review-2026-12-05.md) retains the separate weighted-count and density-comparison approaches.
