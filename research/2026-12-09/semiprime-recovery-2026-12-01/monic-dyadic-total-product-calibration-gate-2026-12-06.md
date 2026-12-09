# Monic dyadic total-product calibration: a finite counting and expected-work lemma

Date: 2026-12-06. Status: finite mathematical result; no source execution or new constructor.

This note concerns the simple-center expression

\[
 f(X)=\prod_{i=1}^{d}(X-a_i)+2^T,\qquad a_i\in\mathbb Z,\quad T\in\mathbb Z_{\ge0},                 \tag{1}
\]

and calibration of **all coordinates of one prescribed, originally independent seed record**. It does not bound arbitrary recombinations or subsets of records, any factor exit, or the useful-word probability of the frozen squared-center norm-two source. No irreducibility, signature, multiplicative independence, or class-group hypothesis is needed for the necessary calibration bound below.

## 1. Provenance and contribution scope

The completed `wimmelbilder/notes/prescribed-norm-seed-family.md`, especially §§4–6, already distinguishes an independently marked scalar relation from adding a scalar whose root is defined as the product of old roots. It also proves a common-ideal signature restriction and a different, finite cubic-pattern count. Its actually acquired polynomial has a variable leading coefficient; the monic restriction in (1) must not be silently imposed on that old source.

The completed calibrated norm-two source supplies the original released-square/private-root law and its exact CRT reader. Its polynomial is instead
\(2+\prod_i(X-a_i)^2(X^2+2w)\). Thus (1)'s total-product identity does **not** apply to that source, and this note gives no new bound on its \(\delta_N\).

A bounded read/search of these completed notes and the existing mark-surplus audit found the scalar-relation issue, but not the adaptive exponent-menu count and expected-work formulation proved here. This is a scoped provenance statement, not a claim of a complete literature search. ROOT contributed the adaptive-exponent formulation, elementary uniform QR bound, expected-work extension, and cancellation-safe written-length qualification; the author checked and expanded those finite arguments. No historical stopped construction or partial result is used.

Exact input pins, relative to `/Users/sasha/rumor/`:

| Input | SHA-256 |
|---|---|
| `wimmelbilder/notes/prescribed-norm-seed-family.md` | `988670c91929900d602551b688ecc0f9fd4ece317ed7cc9cdc79d23e6d26e30b` |
| `semiprime-recovery-2026-12-01/calibrated-dyadic-norm-source-2026-12-06/calibrated-norm-two-source.md` | `59deb227dac629b81040f8a659c6f720e6da28bd7bd3f0a3ea2c4d3b8581c564` |
| `calibrated-mark-surplus-and-index-applicability-audit-2026-12-06.json` | `383734fcb1adfbd673e5abecaf13e46a7ce86f94a5647245932516c61ba19b51` |

## 2. Exact necessary event for one original record

Fix odd \(N\ge3\). Put \(G=\operatorname{QR}_N\), the subgroup of squares in \((\mathbb Z/N\mathbb Z)^\times\), and \(g=|G|\). Fix \(d\ge1\) before the record is drawn. Draw independent uniform unit seeds \(h_1,\ldots,h_d\), retain them, and release only \(R_i=h_i^2\). The vector \(R\) is uniform on \(G^d\), and

\[
                         Z=\prod_{i=1}^{d}R_i
\]

is exactly uniform on \(G\). Indeed, for each fixed choice of the first \(d-1\) coordinates and each desired product, there is one possible last coordinate.

Allow the anchors, exponent, public modular image \(m\), and all other public choices to depend arbitrarily on the complete released vector and independent public coins. Suppose an output satisfies (1), \(f(m)=0\pmod N\), and the original calibration
\(m-a_i=R_i\pmod N\) for every coordinate. Necessarily

\[
                           Z=-2^T\pmod N.                              \tag{2}
\]

This is simply (1) evaluated at \(m\). Equivalently, in the quotient algebra with \(\theta\) the image of \(X\),
\(\prod_i(\theta-a_i)=-2^T\).

For the other fixed orientation, \(a_i-m=R_i\), the necessary event is instead

\[
                           Z=(-1)^{d+1}2^T\pmod N.                     \tag{3}
\]

Both orientations have the same count. To include an orientation or sign chosen after the draw, use the target set \(\{\pm2^T\}\) and pay its possible factor of two.

More precisely, for a finite exponent menu \(\mathcal T\subset\mathbb Z_{\ge0}\) fixed before the draw and a fixed sign \(\eta\), define
\(A=G\cap\{\eta2^t\bmod N:t\in\mathcal T\}\). The exact probability of the necessary event is \(|A|/g\), even if the chosen exponent is adaptive. A valid output is a subset of this event, so its probability is at most \(|\mathcal T|/g\). Coincident target residues only decrease this count. The menu can depend on previous history, provided the present record is fresh conditional on that history.

In particular, write \(\kappa=1\) for a fixed orientation/sign, and \(\kappa=2\) when either sign is allowed adaptively. For \(0\le T\le B\),

\[
 \Pr(\text{valid calibrated output with }T\le B)
       \le \min\left(1,\frac{\kappa(B+1)}{g}\right).                    \tag{4}
\]

This counts the original record, not a vector assembled by selecting an arbitrary subset of a larger pool or multiplying coordinates together. Such operations change the event being counted and are outside (4).

If seeds are instead drawn uniformly from \(\{1,\ldots,N-1\}\), the branch where all seeds are units has probability \((\varphi(N)/(N-1))^d\); conditional on that branch the law above is exact. Thus (4) still upper-bounds the raw probability of this nonfactor calibrated output. It does not bound proper factors returned by seed gcds or by any other operation.

## 3. A uniform elementary bound for every odd modulus

Writing \(N=\prod_{p^e\parallel N}p^e\), the usual square map on units gives

\[
            g=\prod_{p^e\parallel N}p^{e-1}\frac{p-1}{2}
                \ge \frac{2}{\sqrt{15}}\sqrt N.                       \tag{5}
\]

For completeness, after division by \(p^{e/2}\) the local factor is
\(p^{e/2-1}(p-1)/2\), increasing with \(e\). At \(e=1\) it is \((p-1)/(2\sqrt p)\), which is at least one for every prime \(p\ge7\). Its values at 3 and 5 are respectively \(1/\sqrt3\) and \(2/\sqrt5\). Including both worst factors gives (5); omitting either or increasing its exponent improves the bound. Factoring \(N\) is used only to prove the identity, not as an algorithmic input.

Combining (4) and (5) yields

\[
 \Pr(\text{valid output},T\le B)
       \le \min\left(1,\frac{\kappa\sqrt{15}(B+1)}{2\sqrt N}\right).     \tag{6}
\]

## 4. Written length pays the exponent, even with cancellation

The constant coefficient of \(f\) is not generally \(2^T\). To avoid a false length inference, define
\(b(z)=1+\lfloor\log_2\max(1,|z|)\rfloor\) for an integer \(z\), and set

\[
                  W_0=b(f(0))+\sum_{i=1}^{d}b(a_i).
\]

From the exact integer identity
\(2^T=f(0)-\prod_i(-a_i)\),

\[
 2^T\le |f(0)|+\prod_i\max(1,|a_i|)
       <2^{1+\max(b(f(0)),\,\sum_i b(a_i))}.
\]

Since \(T\) is an integer,

\[
              T\le\max\left(b(f(0)),\sum_i b(a_i)\right)\le W_0.        \tag{7}
\]

Thus any ordinary fully written binary representation of the field polynomial and all anchors has length \(W\ge W_0\ge T\), up to the conventional constant factor for the encoding. Cancellation in \(f(0)\) cannot hide a large exponent from the total written input. If \(2^T\) itself is also written, its bit length gives an additional direct bound, which is not needed here. A compressed symbolic representation with unpaid expansion is not the representation covered by (7).

## 5. Expected work for one record; no hard exponent cap required

Consider any policy applied to one original record as in §2. Let \(A\) be its valid calibrated-output event. On \(A\), let \(W\ge W_0\) be the written size. Set \(C=\mathbb E[W\mathbf1_A]\), or replace \(C\) by any larger expected work bound paying that output. If \(C\) is finite, then for every integer \(B\ge1\), (4), (7), and Markov's inequality give

\[
 p:=\Pr(A)\le\frac{\kappa(B+1)}g+\frac CB.                              \tag{8}
\]

Indeed split \(A\) according to \(T\le B\); on its remaining part, \(W\ge T>B\). No assumption about independence between success and output length is made. Choosing
\(B=\lceil\sqrt{(C+1)g/\kappa}\rceil\) shows

\[
 p\le\min\left(1,\;2\sqrt{\frac{\kappa(C+1)}g}+\frac{2\kappa}g\right).
                                                                         \tag{9}
\]

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) in the asymptotic range, expected work \(C\le\exp(O(Q_N))\) therefore implies
\(p\le N^{-1/4}\exp(O(Q_N))\). This is a statement about this output event under this original record law, not a factoring lower bound.

## 6. Fresh batches, retained records, and total expected work

First, for at most \(M\) fresh prescribed records and a common exponent cap \(B\), the union bound gives \(M\kappa(B+1)/g\). It remains valid when the decision to draw another record, its dimension, and its sign convention depend on previous history. Conditional on that history, the new product is uniform on \(G\). A policy may retain records and later choose which whole record to output; if its final output has exponent at most \(B\), the chosen record must belong to the same bounded target event. Stopping or rejecting records cannot enlarge this union. The bound does not allow selecting new coordinate subsets or recombining records.

Here is an explicit expected-total-work version. Charge at least one unit of actual work for each fresh record, and charge its complete output representation. Let \(X\) be total work until a valid calibrated output, with the convention that failure to produce such an output gives \(X=\infty\). At a total budget \(L\in\mathbb Z_{\ge1}\), there have been at most \(L\) records and an output has \(T\le W\le L\). Therefore

\[
       \Pr(X\le L)\le\min\left(1,\frac{\kappa L(L+1)}g\right).          \tag{10}
\]

If this calibrated output is the policy's **only** completion and it occurs almost surely with finite mean \(\mu=\mathbb E X\), then \(\mu\ge1\). Take \(L=\lceil2\mu\rceil\). Markov gives \(\Pr(X\le L)\ge1/2\), while \(L\le3\mu\) and \(L+1\le4\mu\). Hence

\[
          \mu\ge\sqrt{\frac{g}{24\kappa}}
             \ge \frac{\sqrt{2/\sqrt{15}}}{\sqrt{24\kappa}}\,N^{1/4}.  \tag{11}
\]

In particular the adaptive-sign version has \(\mu\ge\sqrt{g/48}\). If the mean is infinite, the lower bound is automatic. The model explicitly pays a fresh record and its written output; a fixed rescaling of work units only changes the constants. This is a lower bound for completion by the specified calibrated output alone. It excludes all early or later factor exits, alternative successful operations, changed seed laws, and subset/recombination policies. It is not a lower bound for factoring, for the variable-leading-coefficient source, or for the squared-center source59deb.

For comparison, if both the number of calls and their exponent cap are at most \(\exp(O(Q_N))\), the simpler union bound is \(\exp(-\tfrac12\log N+O(Q_N))\) for such nonfactor outputs. Equations (8)–(11) are needed when only expected work, rather than hard caps, is supplied.

## 7. Original fibers and a genuine rational relation

None of these counts asserts that a publicly selected genuine square relation would have a defective reader. On the unit branch, conditional on the entire public vector \(R\), the original independent seed fibers remain full. If \(N\) has \(r\ge2\) distinct prime divisors, a nonempty 0/1 word in the original coordinates has a saved-root product uniform on its \(2^r\) CRT roots, including prime-power moduli. If a square root of its actual field value is acquired using public data and is legally evaluated modulo \(N\), comparison has factor probability \(1-2^{1-r}\). Public conditioning on an event depending only on \(R\) and public coins preserves that statement. The present lemma prices one necessary event for obtaining the calibrated field in the first place.

For example, with the old orientation \(\zeta_i=a_i-\theta\), odd \(d\) and even \(T\), the total product in (3) is the rational square \(2^T\). Its known rational root is a genuine comparison against the originally independent full-coordinate product, **if** that calibration event is acquired. It is not automatically a defining comparison. Equations (4)–(11) still charge the event. Conversely, assigning the last seed to make its product equal that rational root changes the original joint seed law and makes this chosen comparison defining. Adding an extra scalar row with assigned root \(\prod_i h_i\) is likewise the already-known defining-relation construction, not an extra independent mark.

The parity condition from the frozen norm-two source must not be generalized without checking norms. When (1) is irreducible and defines a degree-d field, \(\operatorname{Norm}(\theta-a_i)=(-1)^d2^T\), whereas \(\operatorname{Norm}(a_i-\theta)=2^T\). Depending on \(d,T\), odd words may or may not be excluded by norms. The product count above uses neither irreducibility, a parity assumption, nor a unit-rank estimate.

No new source, global squareword incidence estimate for59deb, class-group estimate, or factoring exponent is obtained here. The finite result is the necessary total-product gate under the stated original law, together with its paid written-length and expected-work consequences.
