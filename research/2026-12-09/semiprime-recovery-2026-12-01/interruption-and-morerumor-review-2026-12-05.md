# Continuity check and related joint-probability methods

The objective remains active and unproved. It is the complete classical \(L_N[1/4]\) factoring bound. The instruction to stop optimizing the leading constant remains in force.

## Continuity

Root and a side agent separately checked the three prior audit records and five completed proof files against their recorded final SHA-256 values. Every digest matched.

| File | SHA-256 |
| --- | --- |
| [Initial audit](interruption-recovery-audit-2026-12-04.md) | `8e9383d225e2c477ef5f067a04b90ebc2c992d34b94f8d2fb1816815fe6f3b9e` |
| [Audit follow-up](interruption-recovery-followup-2026-12-04.md) | `2e7a24c6453ae17f1d91bb1440589f2c1ed03580776cb2c08344b10b7da53d72` |
| [Earlier continuity check](interruption-continuity-check-2026-12-04.md) | `ff4c51904c9952fe80ffff9fc885d93798573843a6ec036aeae5955ac30e6d85` |
| [Squarefree interval sampler](squarefree-cofactor-interval-sampler-2026-12-04.md) | `320370c746c45579db9d4db8619246992f953a94674806138030f9d38b44ad6a` |
| [Cyclic ideal square divisors](cyclic-ideal-square-divisor-2026-12-04.md) | `f5a92ce4d8c543f91912a8848ba7a29fd6ba22042268e37f39ed906a0e088ded` |
| [Gaussian annular square completions](gaussian-annular-square-completion-2026-12-04.md) | `915298fba34cb7a73c77cf67b7343b87e0f38ee630d23d686bad1cfa36a74237` |
| [Thin Gaussian subset sampler](thin-gaussian-norm-sampler-2026-12-04.md) | `03c38e1af2147107ab76e45cb29c2de20a84410e83ac74e2939850aa604902e5` |
| [Full thin Gaussian sampler](full-thin-gaussian-norm-sampler-2026-12-04.md) | `11b37916da7bee946e923c04431b0ebb86b5d4627f2de9f510c9d3dbf2c61068` |

The most recent completed proof is the full thin-annulus sampler. Its scope is ordinary Gaussian sampling and principal square-factor acquisition. The completed [factoring menu](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md) also retains its hash `fe94180d3d9e5ab8730f7aa2c29438659251b12ad2364a166643fe0122e0330a` and explicitly requires a joint probability lower bound under its original source law.

The recent app metadata reports turn `01a24461-8ea5-7a01-a33e-d58e4dc3daad` as failed following automatic cybersecurity review. It also confirms the earlier prime-product rejection already recorded in the follow-up. This check used the failure status and reason. Failed output and possible partials were outside the audit. No new proof from the failed turn is adopted here. The earlier stop records remain in force. This recheck establishes continuity of the named saved files and the visible statuses. Unsaved work is unverified.

## Ideas from morerumor

[Certifying overlap by equal-parent collisions](../../morerumor/BALANCED_OVERLAP_MOMENTS.md#L5) uses moments of allocations sharing one parent, and subtracts the leakage from an approximate gate on those same moments. Its domain is a lattice tower with an explicit weighted graph. The weighted counting idea has a direct abstract formulation for the present probability question.

Take expectations over a single draw of the original reference record. Let \(F\) indicate that the endpoint and saved-root fiber conditions hold, and let \(C\) count admissible matching witnesses on that record, with a uniform cap \(K\). The desired joint event in this sufficient condition is \(\Xi=\Pr(F=1,C>0)\). Since \(0\le FC\le K\mathbf 1_{\{F=1,C>0\}}\),
\[
                 \Xi\ge \mathbb E[FC]/K.
\]
Alternatively, by Cauchy–Schwarz, \(\Xi\ge \mathbb E[FC]^2/\mathbb E[FC^2]\) when the denominator is positive. If a nonnegative pointwise estimate \(G\) satisfies \(0\le G-F\le\delta\), the valid lower bound is \((\mathbb E[GC]-\delta\mathbb E[C])_+/K\). Thus a lower bound on the *gated* expected match count suffices with a quarter-scale catalogue cap. An unconditional match count requires a separate bound on how much of its weight lies off the gate.

[Coupling conditioned first-place states through one exterior](../../morerumor/COUPLED_FIRST_PLACE_CONDITIONALS.md#L5) instead uses pointwise likelihood bounds to get a multiplicative density comparison. The abstract version is that an auxiliary law \(\nu\) with \(\nu|_E\le D\mu|_E\) on the actual joint event satisfies \(\mu(E)\ge\nu(E)/D\). The comparison requires the event and weights on the same records. The note proves its comparison for a full-rank component of its own product prior. It supplies no such domination for the factoring source. Its separate distinct-target average is also conditional on a specified shared law and independent remaining randomness.

The two notes were read for their mathematical probability arguments. No experiment, code run, source instance, build, or Git operation was used. The transfer identities identify what needs to be estimated under the original law. Neither a gated match-count lower bound nor a comparison with an auxiliary law successful on the original joint event has been proved.
