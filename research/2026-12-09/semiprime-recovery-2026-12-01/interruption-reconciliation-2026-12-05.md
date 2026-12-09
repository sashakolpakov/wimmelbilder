# Interruption reconciliation

The full all-input classical \(L_N[1/4]\) factoring objective remains active and unproved. Leading-constant optimization remains stopped. The missing bound is still a lower bound for the probability of the matching and saved-root conditions holding on the same record under the original factoring source.

## Verified saved work

I checked 23 previously pinned files directly against their recorded SHA-256 values. These cover the previous five audit records, their named completed proofs, the factoring menu, and the three subsequent Pell count and sampler notes. All 23 hashes match. I also checked the manifest hashes, all 25 payload hashes and sizes, and the exact file inventories of the [factorial admission checkpoint](common-bit-factorial-admission-2026-12-04/README.md), [factorial interpolation checkpoint](common-bit-factorial-interpolation-2026-12-04/README.md), and [general-input retained-anchor transfer](retained-anchor-general-input-transfer-2026-12-04/README.md). All match. A side agent separately read the [previous recheck](continuity-recheck-2026-12-05.md) and all four files it directly pins and verified their hashes. The older file-by-file pins are in the [initial audit](interruption-recovery-audit-2026-12-04.md), [follow-up](interruption-recovery-followup-2026-12-04.md), [continuity check](interruption-continuity-check-2026-12-04.md), and [morerumor review](interruption-and-morerumor-review-2026-12-05.md).

| Later work | Verified SHA-256 |
| --- | --- |
| [Short norm-minus-one field count](short-negative-pell-field-count-2026-12-05.md) | `8526c10e2d6627d6b3aa0312f3984a1b5b53abca3284eeff5be43ac812e85298` |
| [Short norm-minus-one field sampler](short-negative-pell-field-sampler-2026-12-05.md) | `53bdf6c4043a2dae4eaea803fabc658069558a7a7dd07cd29378b24be39aff9d` |
| [Short norm-one field count](short-positive-pell-field-count-2026-12-05.md) | `afb12ec7561d10323c1e35b220079f297fb9ccfa6f4c9d274b643b0a8c32b983` |
| [Short norm-one field sampler, completed this turn](short-positive-pell-field-sampler-2026-12-05.md) | `adff1ab54b12ba4240cd190d185948026a280e43b190dbb08b4b0d8b9e48136f` |

The previously in-flight norm-one sampler is now saved. Two side agents read the entire 8,495-byte proof at SHA-256 `721f22e1f43a3235158d933d8b732ba1694e046fd6797890a62b56250a008273`. Both verified the uniform raw sampler, screen error, cost, and conditioning law. Both asked for the same opening qualification because a nonempty raw population is guaranteed only for sufficiently large \(X\). The only change replaces `Take integer interval endpoints` with `For sufficiently large \(X\) depending on the fixed exponents, take integer interval endpoints`. The final file is 8,558 bytes. Reversing that single replacement recovers the two reviewed agents' exact input.

## Stopped and open work

I queried recent status metadata with outputs disabled. The main-thread turns `01a24690-3680-7a91-ba23-8d62879f0744` and `01a24461-8ea5-7a01-a33e-d58e4dc3daad` are still recorded as failed for possible cybersecurity risk. These concerned single-prime joint counting and the factoring-menu and Pell interface respectively. The earlier stopped scopes remain in the linked audits. I used the failure statuses and reasons. Failed outputs and possible partial files were outside this check, and no result from those branches was resumed or adopted. On the companion thread, `01a246f7-f94d-7ad3-b9b3-2e637ba60574` was in progress at the status check. This records its app status only.

The [morerumor review](interruption-and-morerumor-review-2026-12-05.md) records two ideas already recovered from that workspace, namely witness-weighted overlap bounds and a multiplicative comparison between distributions on the same records. The completed Pell samplers give separate auxiliary field distributions. An original-source gated moment bound or a comparison on the original joint event is still missing. The auxiliary screen preserves rare events within its own squarefree population, so the unresolved step is the change of law to the original matching and saved-root records.

This reconciliation establishes continuity of the named saved work and the visible statuses. Unsaved material remains unverified. The only writes this turn were the auxiliary sampler proof and this audit. No mathematical experiment, source instance, build, Git operation, or leading-constant optimization was used.
