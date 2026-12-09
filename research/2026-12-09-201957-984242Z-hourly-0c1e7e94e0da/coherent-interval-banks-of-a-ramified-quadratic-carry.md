# Coherent interval banks of a ramified quadratic carry

Use the supplied-count squarefree setting of the [any-depth-count ramified scale source](interval-banks-at-any-supplied-depth-count-of-a-ramified-line.md): \(M\) is odd and squarefree, \(h=\omega(M)\) and an outside count \(0\le r\le h\) are supplied, and \(n=M^3\). On one critical line take independent generators giving unit outputs
\[
                 Q_i=u_i^2+M c_i v_i^2\pmod n,
                 \qquad \gcd(M,c_1c_2(c_1-c_2))=1.
\]
Condition on exactly \(r\) depth-zero prime bases. The initial output pair is directly two independent uniform square units modulo \(n\). Put \(R=Q_2/Q_1\), let \(T\) be the actual squared relative generator scale, and define its normalized carry
\[
       Z=\left[\frac{[T/R]_n-1}{M}\right]_M
                           =(c_1-c_2)t^2\pmod M.            \tag{1}
\]
Here \((1,t)^t\) is the unit-first-coordinate chart of the actual line. The division is integral because \([T/R]_n\equiv1\pmod M\); it precedes reduction modulo \(M\). Equation (1) follows by expanding
\((1+M c_1t^2)/(1+M c_2t^2)\) to first order in \(M\). It is an observation of the physical relative scale, not of artificial square witnesses in the initial sampler.

There is an exact sampler of the initial pair and a written coherent bank of interval-membership bits of one common unit-affine image \(Y=[AZ+B]_M\), in polynomial expected bit work. The marks may depend on the initial pair. This source does not return \(Z\) or permit inexpensive successive refinements of one retained carry. In a nontrivial sector \(0<r<h\), its full value would give the proper divisor \(\gcd(Z,M)=M/D\), where \(D\) is the product of outside primes.

## The latent support and direct conditional draws

Use exactly the sparse-flag/binomial rejection and deferred hypergeometric assignments of the any-count source. They generate a latent outside subset \(\mathcal S\) with
\[
 \Pr(\mathcal S)\propto\prod_{p\in\mathcal S}\frac{p-1}{3p-2},
                  \qquad |\mathcal S|=r,
                  \qquad D=\prod_{p\in\mathcal S}p.         \tag{2}
\]
Its expected initialization work is polynomial. Selected labels are assigned only when a gcd ticket or a later prime search actually exposes them. When \(D\) is known, a direct conditional carry draw is cheap: choose a uniform unit modulo \(D\), put the slope zero modulo \(M/D\) by CRT, square it and multiply by \(c_1-c_2\). This uses only polynomial bit work and no enumeration of \(D\). It also gives a direct coin for any requested carry interval.

For \(r=0\) the carry is zero. For \(r=h\) a uniform unit slope modulo \(M\) supplies the full carry directly. The following algorithm handles the other sectors and can also be applied whenever not all selected labels are yet known.

## One exposed prime supplies a bounded score

Fix a selected prime \(q\) and suppose all selected labels are now known. Sample the other outside slope components directly, keeping planted components zero. Conditional on those coordinates, the image \(Y\) lies on a full-grid \(q\)-point progression. In its canonical ordered index \(j\bmod q\), its law is
\[
                         j=a x^2+b\pmod q,
           \qquad x\text{ uniform in }\mathbb F_q^*,
           \qquad a\ne0.                                   \tag{3}
\]
The coefficients and grid offset are computed by CRT and modular inversion. A cyclic interval \(I\) induces one cyclic interval \(J\) in this index, of length \(k\), with
\[
                         |k/q-|I|/M|\le1/q.                \tag{4}
\]

For \(v\ne0\bmod q\), let \(\chi_q\) be the Legendre symbol and \(\epsilon_q=1\) or \(i\) according as \(q\equiv1\) or \(3\pmod4\). The ordinary quadratic Gauss formula gives the exact characteristic value
\[
 H_q(v)=\mathbb E e_q(vj)
       =e_q(vb)\frac{\epsilon_q\chi_q(va)\sqrt q-1}{q-1},
       \qquad |H_q(v)|\le2/\sqrt q\quad(q\ge5).             \tag{5}
\]
No prime Kloosterman sum or interval character sum is being supplied as a primitive. The coefficients (5) are computed directly in polynomial bit work. [Quadratic Gauss score arithmetic](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md#2-a-supplied-factor-score-for-the-mixed-branch)

Write \(\widehat{1_J}(v)=q^{-1}\sum_{j\in J}e_q(-vj)\). For \(d(v)=\min(v,q-v)\), put
\[
 \rho_v=2^{-\lfloor\log_2d(v)\rfloor},\qquad
 B_q=\sum_{v=1}^{q-1}\rho_v\le2\lceil\log_2q\rceil.
\]
The geometric-sum formula gives \(|\widehat{1_J}(v)|\le1/(2d(v))\le\rho_v\). Sample \(V\) with probabilities \(\rho_v/B_q\), using the \(O(\log q)\) dyadic ranges; there is no frequency list of numerical length \(q\). Then
\[
 S_I=\frac{k}{q}-\frac{|I|}{M}
       +B_q\Re\!\left(\frac{\widehat{1_J}(V)H_q(V)}{\rho_V}\right)
                                                                  \tag{6}
\]
has mean \(F_D(I)-|I|/M\), after averaging the sampled other coordinates. With \(L=\lceil\log_2(2M)\rceil\), it satisfies the pointwise bound
\[
                            |S_I|\le5L/\sqrt q.             \tag{7}
\]
Geometric sums, Legendre symbols, square roots and rational-angle phases are evaluated to the absolute precision demanded by a fresh lazy coin, in polynomial bit work. Their divisions require only \(O(\log q)\) additional guard bits. The score bounds are deterministic, not estimated by simulation.

## Search only on the unresolved comparison strips

Use deterministic complete prime searches through a cutoff \(X\), of cost \(\sqrt X\operatorname{poly}(L)\), and reveal the selected membership of every newly found prime by the deferred rule. These searches list all prime divisors up to the cutoff, not only one factor. [Complete-search alternative and its bit invoice](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md)

Take
\[
       X_0=(256L)^2,\qquad X_j=4^jX_0,\qquad
       g_j=8L/\sqrt{X_j}=2^{-j}/32.                          \tag{8}
\]
Perform the initial search before drawing the comparison tape. If all selected labels are then known, directly sample the carry and its requested bin. Otherwise at least one selected prime exceeds \(X_0\). More generally, while a selected prime remains unidentified after the search through \(X_j\), conditioning on that prime's other coordinates and applying (7) gives
\[
                 |F_D(I)-|I|/M|\le g_j.                    \tag{9}
\]
This certificate holds for every completion of the remaining latent subset.

For a single interval, draw one uniform tape and compare it to the uniform center \(s=|I|/M\), with an unresolved strip \([s-2g_j,s+2g_j]\cap[0,1]\). Outside that strip, the bit is certified by (9). Inside, continue to the next search cutoff. Its reach probability is at most \(4g_j\), which pays the next \(\sqrt{X_{j+1}}\operatorname{poly}(L)\) search. There are \(O(L)\) stages.

At the first stage completing the selected-label list, select a newly exposed outside prime \(q>X_j\), where \(j\) was the preceding unresolved stage. Formula (6) now gives scores bounded by \(g_j\), and the actual conditional carry can be sampled directly from the known \(D\). Preserve the old strip; its conditional comparison must still be completed. Do not substitute an independent unconditional carry draw for that comparison.

During an unresolved strip, a selected product inferred only because all unnamed labels are forced selected is not treated as a completed list for this step. Continue until the selected primes are actually named, so that a valid newly exposed \(q>X_j\) is available. A fully known product before the initial tape is drawn may of course be sampled directly. This distinction prevents a hidden local-transform assumption.

## Positive completion, including short intervals

The positive-channel completion for listed threshold banks applies to these scores. Sort all requested interval endpoints, and write their internal cumulative cuts as \(t_i\), uniform centers \(s_i=t_i/M\), and true probabilities \(F_i\). At an unresolved scale use the union of strips \([s_i-2g,s_i+2g]\cap[0,1]\). A connected component \([a,d]\) contains consecutive boundary indices \(l,\ldots,r\), with
\[
                 a=\max(0,s_l-2g),\qquad
                 d=\min(1,s_r+2g).
\]
Once the selected labels have been completed, perform repeated trials choosing one of three channels uniformly:

* A direct conditional carry draw supplies its actual bin if it lies between \(t_l\) and \(t_r\). Extend the left endpoint to zero when \(a=0\), and the right endpoint to \(M\) when \(d=1\).
* If \(a>0\), a fresh score \(S_l\) supplies a coin of parameter \(2g+S_l\), returning the left-edge bin on success; otherwise this channel rejects.
* If \(d<1\), a fresh score \(S_r\) supplies a coin of parameter \(2g-S_r\), returning the right-edge bin on success; otherwise this channel rejects.

The score coins lie in \([g,3g]\subset[0,1]\). Their means are respectively \(F_l-a\) and \(d-F_r\). The direct channel supplies the internal bin masses and the clipped edge masses. These nonnegative channel masses sum to \(w=d-a\). A trial succeeds with probability \(w/3\), and on success returns precisely the inverse-CDF bin conditional on the old uniform tape lying in that component. This includes empty internal bins, clipped endpoints and arbitrarily short requested intervals. [Full positive-channel proof and exact precision accounting](listed-threshold-banks-for-an-original-critical-quadratic-value.md#3-three-positive-channels)

For a bank with \(b\) cumulative cuts, the unresolved union has measure at most \(4bg_j\). The next complete search therefore has polynomial expected cost, since \(g_j\sqrt{X_{j+1}}=16L\). Conditional on a fixed latent subset, a particular old component is reached with probability exactly its length \(w\), subject to the preceding nested strips. Its race takes \(3/w\) trials on average, and each trial has polynomial expected bit work. Multiplication by the reach probability pays every race. Summing over at most \(b\) components and \(O(L)\) levels proves the claimed bound.

The strip endpoints are rational with polynomial written length. Comparisons to the original uniform tape have polynomial expected precision. The score coins use fresh tapes and absolute enclosures; their positive-channel parameters contain no division by a tiny strip width. The usual geometric precision tail thus pays their arithmetic and random bits as well. No unknown normalizer, clipped Bernoulli amplification, or numerical frequency sum is assumed.

## What is shared

The returned bank is coherent for one actual carry (1). Different quadratic coefficients on the same line give affine multiples of \(t^2\), but unrelated affine masters can have many joint canonical cuts; they are not covered at a cost depending only on their number. A fully written threshold tree is covered by listing its cuts, while retaining one carry and requesting a sequence of new conditioned refinements is not supplied.

The latent outside support can be retained across fresh independent physical records exactly as in the any-count source. Before it has been disclosed, every early output is certified for all completions of its deferred assignments. After disclosure, its state is exact. Fresh tapes give the same conditional-on-support expected bounds for adaptive choices of fresh-record marks. This shares the support, not a line slope or one old carry between records.

This source observes a genuine lower-conductor carry that is absent from the earlier free-lift interval comparison. It remains a finite observation source on the explicit supplied-count squarefree family. It does not recover the full factor-revealing carry or establish the all-input \(L_M[1/4,O(1)]\) factoring goal. The carry target, selected-prime score, and positive completion were developed in discussion with ROOT and independently checked against the existing Gauss and threshold primitives.
