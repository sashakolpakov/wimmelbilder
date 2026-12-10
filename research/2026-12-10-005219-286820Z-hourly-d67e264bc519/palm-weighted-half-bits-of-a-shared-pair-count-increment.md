# Palm-weighted half-bits of a shared pair-count increment

Use the physical experiment and parameters of [shared-process increments at elapsed-success offsets](shared-process-pair-count-increments-at-elapsed-success-offsets.md). Thus \(n=pq\), \(p<q\le Rp\), \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), \(M\asymp G^3\) is even, and
\[
 K=5^{16}\bigl(16nM(4(2M^2+1)+1)\bigr)^8.
\]
A uniform divisor chooses \(B\in\{1,p-1,q-1,(p-1)(q-1)\}\). One rate-\(B^{-2}\) count process \(C_t\), one independent rate-\(B^{-1}\) waiting path \(W_j\), and an independent elapsed time \(H_a\) through \(a\) rate-\(B^{-1}\) successes give
\[
 j_0=K+1+C_T,\qquad j_1=K+1+C_{T+H_a},\qquad
 S=W_{j_1}-W_{j_0},\qquad
 X_i=\mathbf1_{\{W_{j_i}\le j_i s,\ [W_{j_i}]_M<M/2\}} .
\]
The pilot \(T\ge0\) is written in binary. Here require \(a\ge1\). The new target is the **weighted physical law**
\[
                 \Pr^*(E)=\frac{\mathbb E[S\mathbf1_E]}a .              \tag{1}
\]
Its output is only \((X_0,X_1)\), with the actual deadline tests. It does not return the displacement, the elapsed offset, a marked success, or any other latent variable.

**Theorem.** For every fixed \(0<\delta<1\), the target (1) has an exact algorithm of polynomial expected bit work in the written lengths when \(1\le a\le G^{4-\delta}\). Constants may depend on the fixed balance and scale bounds and on \(\delta\). This acquires a size-biased *observation*, not a full size-biased displacement draw. The source leaves the earlier unweighted manuscript unchanged.

## The joint spine law and the normalization

For one elapsed success, the unweighted displacement \(Y\) has generating function
\[
 \psi(z)=r+\frac{\theta^2 z}{1-rz},\qquad
 r=\frac{B^2-1}{B^2+B-1},\qquad \theta=1-r .
\]
In particular \(\mathbb EY=1\) and \(\operatorname{Var}Y=2(B-B^{-1})\). The \(a\) elapsed-success blocks are independent, so
\[
 \mathbb E[S\mid B,T]=a,\qquad
 \frac{\mathbb E[S^2\mid B,T]}{a^2}
       =1+\frac{2(B-B^{-1})}{a}.                                      \tag{2}
\]
Thus (1) is normalized without knowing the factors. The uniform grid prior and any independently sampled pilot law are unchanged. Conditional on \(B,T\), the count prefix \(C_T\), the waiting anchor, and the first waiting prefix are also unchanged and remain independent of the biased increment.

To describe an exact known-factor draw, choose one of the \(a\) elapsed-success blocks uniformly as the spine. Within that block:

* Draw \(H^*=G_1+G_2-1\), where the two \(G_i\) are independent positive geometric variables of rate \(1/B\). This is the size-biased law of its elapsed time.
* Select a uniform one of its \(H^*\) pilot slots and force that slot's paired-success indicator to be one. All other indicators are independent of rate \(B^{-2}\). The paired-success count is therefore
  \[
                         J^*=1+\operatorname{Bin}(H^*-1,B^{-2}).
  \]
* At the forced paired success, replace the ordinary geometric waiting length by \(L^*=G_3+G_4-1\), using two fresh rate-\(1/B\) geometrics. All other paired-success waiting lengths remain ordinary.

These operations give the exact size bias of one block by its total displacement. For an ordinary block of elapsed length \(h\), forcing a specified successful slot and giving its waiting length \(w\) the size-biased law changes the density by
\[
       \frac hB\cdot\frac1h\cdot B^2\cdot\frac wB=w.
\]
Summing over the forced slot gives the block's displacement. Choosing the spine block uniformly gives total density \(S/a\), exactly (1).

The remaining \(a-1\) ordinary blocks can be aggregated: draw their total elapsed time at rate \(1/B\), then its binomial paired-success count, and then the geometric waiting total for that count. A supplied internal spine index can instead split these ordinary blocks before and after the spine; only a constant number of aggregate draws is needed. This construction retains the joint total elapsed offset \(H\), paired-success count \(J\), and displacement \(S\). Independently draw the unchanged count prefix and waiting prefix. The second physical quota is **\(K+1+C_T+J\)**, not a quota reconstructed from \(S\).

All these known-factor draws have polynomial expected bit work in \(\log(2n)+\log(2+T)+\log(2+a)\), by the binary binomial and negative-binomial constructions in the unweighted source. The random elapsed times have bounded polynomial moments of their excess bit length. No list of the \(a\) blocks, \(H\) slots, or \(J\) waiting lengths is generated.

## Coupling the projected law to a public pair

Marginally the spine displacement \(Y^*\) has generating function
\[
                         \frac{z\theta^2}{(1-rz)^2}.
\]
Equivalently it is the sum of two independent positive rate-\(\theta\) geometrics minus one. It is at least one and
\[
                    \mathbb E(Y^*-1)=2(B-B^{-1}).
\]
The other \(a-1\) displacement blocks keep their unweighted independent laws. On the smaller stochastic grid \(B=p-1\le s\), this proves
\[
                   \mathbb E^*|S-a|\le\sqrt{2as}+2s.                    \tag{3}
\]
The marginal spine formula alone does not give the deadline quota; the joint completion above is used for all physical trials.

As before, first test \(s,s+1\) for proper divisibility, use direct simulation on a hit, and handle a fixed bounded initial range directly. Otherwise the smaller grid has \(B\le s-2\), and both larger grids have \(B\ge s+1\). The cropped-anchor flag and its failure probability \(n/K+4M/\sqrt K\) are unchanged by (1), because the anchor is independent of the biased increment. After adding the unchanged waiting prefix and jittering one grid step, the reference anchor \(U\) is uniform and independent of that increment. Use
\[
                         Y=(f(U),f(U+a/M)),\qquad f=\mathbf1_{[0,1/2)}.
\]
This has the explicit four rational masses in equation (5) of the unweighted source, including possible zero atoms.

Deadline estimates must be changed under the weight. For any physical event \(E\), Cauchy–Schwarz and (2) give
\[
           \Pr^*(E\mid B,T)
             \le\sqrt{\left(1+\frac{2B}{a}\right)\Pr(E\mid B,T)}.         \tag{4}
\]
For the union of the two smaller-grid deadline failures, the original probability is at most \(2n/K\), uniformly in the random quotas. Consequently the full smaller-grid pair has a known-factor coupling to the public reference with mismatch at most
\[
 e_0^*=
 \frac{2\sqrt{2as}+4s}{M}+\frac nK+\frac{4M}{\sqrt K}
       +\sqrt{\frac{2n}{K}\left(1+\frac{2s}{a}\right)}.                  \tag{5}
\]
The first term uses (3) and the uniform-anchor half-boundary bound. The other terms respectively pay the unchanged anchor and the weighted deadlines. A rational upper bound within a factor two is obtained by guarded square-root rounding and clipping at one; the positive terms in (5) have polynomial-bit lower bounds. In the theorem's range it is \(O_R(G^{-\delta/2}+G^{-1})\).

## Exact correction and its cost

Apply the unweighted source's finite-law correction with this rational mismatch bound \(e\). Draw a reference symbol \(y\) of mass \(\nu_y>0\), and use the gate \(\gamma_y=\min(1,2e/\nu_y)\). On an opening factor \(n\), and use fresh trials from the joint spine construction to implement the outflow and incoming-mismatch replacement. A nonsaturated gate uses a fixed-gap linear factory on the mismatch indicator. A saturated gate uses a coupled trial conditional on its reference symbol. Its cost \(1/\nu_y\) is paid by the probability \(\nu_y\) of proposing that symbol. The global mismatch-conditional replacement is reached with exactly its own probability and so pays its reciprocal retry cost. Zero reference atoms are created by incoming mismatches, not by conditioning the reference onto nonexistent symbols. Total factor-gate probability is at most \(8e\), and the unconditional number of coupled trials is bounded by a constant. [Zero-atom correction and its bit invoice](shared-process-pair-count-increments-at-elapsed-success-offsets.md#exact-finite-law-correction-when-reference-atoms-can-vanish)

At size one \(S=a\), so the physical law is unchanged and is computed directly. On a larger role the original probability of any nonzero bit is at most \(2(s+1)^2/K\). Since \(B<n\), equation (4) bounds its weighted probability by the public quantity
\[
                  e_1^*=\sqrt{\frac{2(s+1)^2}{K}(1+2n)} .
\]
Take a rational upper bound within a factor two of this positive quantity, and use the zero pair and its gated exact nonzero correction with the known-factor Palm trials. The total expected work is therefore a bit polynomial times
\[
                1+\min(1,8e+4e_1^*)F(n),\qquad F(n)=n^{o(1)}.           \tag{6}
\]
The negative fixed power in (5), and the much smaller deadline terms, pay this unconditional verified factorization cost. The ordinary branch emits only the public pair; factors and all spine variables stay internal. All retry and precision accounting uses the actual weighted physical law, including its second deadline.

At \(a=1\), an ordinary offspring is positive only with probability \(\theta\asymp1/B\), whereas its size-biased version is always positive. The public normalization \(\mathbb ES=1\) does not turn the existing rare-event full-count method into a cheap full-spine sampler. The positive result here is the projection to the physical half-bits: its additional displacement is only \(O(B/M)\) on the circle. At \(a\asymp G^4\), (5) no longer gives a small correction without additional information about the variance. Nothing here acquires that critical source or replaces a deterministic pilot increment \(\Delta\) by a grid-dependent elapsed-success clock.
