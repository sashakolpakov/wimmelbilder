# Correlated modes and sampled Gaussian rows — 2026-12-08 19:57 UTC

The goal remains classical complete factorization on every input in expected exp(O((log N)^(1/4)(log log N)^(3/4))) bit work. It is **unachieved**. This checkpoint uses the actual clock reading 2026-12-08 19:57:01 UTC. The [19:20 audit](factored-resonances-and-signed-complements-audit-2026-12-08-1920Z.md) remains unchanged: 14731 bytes / 65 lines, SHA256 `b6a532acf811f081b4da13938e9feb9715380fc8b493cb80c491f97413b74514`. No goal status is changed.

Root reports whole-file proof reads of the three peer notes below. The root-team correlated-mode note also has independent whole-file review and publication receipts. This checkpoint's author read all four current files, checked their pins and fourteen local-link occurrences, and records their contracts without adding a theorem. No arithmetic target runs, simulations, git operations, or edits to frozen sources were used.

| File | Bytes / lines | SHA256 |
|---|---:|---|
| [correlated-gaussian-modes-over-divisors.md](correlated-gaussian-modes-over-divisors.md) | 14561 / 237 | `e7765d54296d0149dafd6fb0e80d5a710cabcb777c73138afe60a69a273230ca` |
| [full-gaussian-cusp-rows-with-squarefull-denominators.md](../full-gaussian-cusp-rows-with-squarefull-denominators.md) | 11456 / 65 | `c404b32390c51d2ab42bb30124fb076b3cac0f8c308b2871e74af5ac77d9c992` |
| [sampling-full-gaussian-cusp-rows-with-small-first-power-part.md](../sampling-full-gaussian-cusp-rows-with-small-first-power-part.md) | 10730 / 61 | `1ad2f3aa353b40c384ebdd2211de26a204c6d78e306c1af10a5f34e0a55a69c5` |
| [selecting-an-even-modulus-for-sampled-gaussian-cusp-rows.md](../selecting-an-even-modulus-for-sampled-gaussian-cusp-rows.md) | 12705 / 62 | `2d8bde852f99a2494c4bc4f9f54554426d873ce889b61eb90130ea883d0a7634` |

## Acquired finite-mode and row operations

The first note contracts the correlated modes ell(M/c)^2=B over all eligible divisors c of a supplied fully factored odd M coprime to q. The value divided by sigma_1(B) is acquired from plain binary B, without factoring B or evaluating sigma_1(B): local valuations at known primes of M cancel the unknown coprime factor. Cost is polynomial in the stated bit lengths, requested absolute bits, and the numerical prime-base bound for M. The unitary-divisor restriction is also paid. Unnormalized output additionally needs sigma_1(B_0), with a factorization of B sufficient. Large c is permitted for this finite-mode operation; no full modular series is thereby truncated cheaply.

Its receiver makes the missing operation concrete. At a known M=3^e near a native dyadic q, a single full Gaussian row would recover sigma_1(N). The all-B identity uses the unitary restriction and the three paid corrections -Z_1+Z_1^pol+Z_M^pol. With normalized finite-mode outputs, the required outer sum is weighted by sigma_1(B). Neither that weighted aggregate nor the large-denominator full row is acquired. The separate exact dyadic periodizations are receiver identities outside the odd-M source premise.

The second note prices each supplied fully factored odd denominator in the moderate range c<=sqrt(q/m), coprime to q, in expected work polynomial in bit lengths, requested accuracy and the largest prime occurring to exponent one. Thus squarefull denominators allow arbitrarily large repeated prime bases at polynomial bit cost. Common-valuation reductions to a prime modulus are charged using the retained positive-mode bound. Verified supplied quadratic nonresidues make the root step deterministic. A list still pays for its row calls.

## Joint sampling and modulus selection

The third note acquires an additive-rho estimate of the complete signed row sum, scaled by 2 exp(tN)/(q sqrt(U)), for every fixed input. The family has c<=sqrt(q/m), (c,N)=1, and first-power part d(c)<=Y; bounded row weights and their evaluation costs are charged. Expected work is polynomial in numerical Y, 1/rho, failure bits and input lengths. Factored random draws and a second-moment bound replace denominator enumeration; the squarefree central elementary contribution is restored explicitly. Error rho on this scale is error rho sqrt(U) in the native normalized reading, not fine absolute precision for that reading.

The fourth note selects an admissible even q from a supplied interval to within additive rho of the maximum of this scaled partial sum's real part, with the stated high probability and polynomial cost. Fixed real projections and complex modulus are also covered. Within each bit-length band, V and row weights are fixed independently of q; the denominator-size cutoff varies with q. An additional (c,q)=1 eligibility test is excluded. Shared samples, polynomial approximation and finite rational optimization price selection over the interval without scanning every q. The theorem does not show that its optimum matches the full native coefficient or produces a factor. The signed complementary denominators remain separate.

## Not used as a source here

The proposed whole B-cylinder contractor is not pinned or used as a dependency here; its separate root review was incomplete at this cutoff. It is not a dependency of this checkpoint. Its simplified proposed costs require the stated q/M control; at a general dyadic q, a cheap central stationary root does not account for the other Gaussian aliases. The proposed q=2M specialization must be distinguished from that general case. No complete cylinder inventory or full native contraction is recorded as acquired.

The sigma_1(B)-weighted all-B operation and an all-input factor-producing completion remain missing. The goal is active and unachieved.
