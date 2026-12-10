# Factor recovery from coarse first-harmonic stride prefixes

Let \(n=pq\) for distinct odd primes with \(p<q\le Rp\), where the fixed balance bound \(R\) is supplied. Put \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and suppose the public integers \(H\) and even \(M\) satisfy
\[
 h_-G^2\le H\le h_+G^2,\qquad m_-G^3\le M\le m_+G^3
\]
for fixed positive rational bounds. Write \(B=p-1\) and
\[
 z=\frac{e^{2\pi i/M}}{B-(B-1)e^{2\pi i/M}},\qquad
 c_g=1+\left\lfloor\frac{H-1}{g}\right\rfloor=\left\lceil\frac Hg\right\rceil,
 \qquad S_g=\left|z\frac{1-z^{gc_g}}{c_g(1-z^g)}\right|^2.       \tag{1}
\]
The score is that of the full residue progression \(1,1+g,\ldots,1+(c_g-1)g\) in \([1,H]\). Its exact coin is already acquired in polynomial expected bit work for every written \(g=O(G)\), and every head returns a verified factor. [Individual score coin](first-harmonic-score-coins-for-menon-lag-progressions.md)

There is a public interval \(I\) of \(O_R(G)\) strides, all of order \(G\), and computable positive constants \(\sigma,C\), depending only on the fixed public bounds, such that
\[
                  \max_{g\in I}S_g\ge\sigma,
             \qquad \sigma\le\sum_{g\in I}S_g\le C.              \tag{2}
\]
Consequently, readings of the **unnormalized** prefixes \(\sum_{g\in I,\,g\le t}S_g\) to additive error at most \(\sigma/16\) factor this promised class with \(O_R(\log n)\) readings and polynomial expected additional work. No exact sum, relative accuracy, or normalized prefix oracle is assumed. The reads may be adaptive; their error guarantee must hold at the requested endpoints. This is a receiver for a missing aggregate source, not an acquisition of the readings or an all-input factorization theorem.

## A public cover and a score bounded away from zero

Inputs below a fixed effective cutoff can be factored directly. Choose
\[
 b_-=\max\!\left(2,\left\lfloor\frac{s}{8(\lceil R\rceil+1)}\right\rfloor\right),
 \qquad \ell=\max\left(1,\left\lfloor\frac{M}{2s}\right\rfloor\right),
 \qquad u=\left\lceil\frac{3M}{b_-}\right\rceil,
 \qquad I=[\ell,u]\cap\mathbb Z .                                \tag{3}
\]
For sufficiently large inputs, \(b_-\le B\le s\), the endpoints of \(I\) are fixed positive multiples of \(G\), and \(u\le H\). All small-input cutoffs here and below depend only on the supplied fixed bounds.

Write \(z=\rho e^{2\pi i\alpha}\), with the phase continuous from the geometric-wait phase at \(B=1\), and put \(\tau=-\log\rho\). Elementary differentiation and the geometric modulus identity give
\[
 \frac{B}{2M}\le\alpha\le\frac BM,\qquad
 \rho^2=\frac1{1+4B(B-1)\sin^2(\pi/M)},\qquad
 \frac{2B^2}{M^2}\le\tau\le\frac{2\pi^2B^2}{M^2}.               \tag{4}
\]
The last pair follows from \(\sin(\pi/M)\ge2/M\), \(B(B-1)\ge B^2/2\), and \(x/2\le\log(1+x)\le x\) when the displayed modulus parameter is at most one. The phase bounds follow by integrating its derivative, which lies between \(\pi/M\) and \(2\pi/M\) for \(1\le B\le s\). [Phase derivative and its regime](first-harmonic-score-coins-for-menon-lag-progressions.md#searching-only-where-a-head-is-possible)

Thus one can choose positive rational constants \(a_-,a_+,t_-,t_+,v_-,v_+,d_-,d_+\), using just the fixed public bounds, such that throughout \(I\)
\[
 \frac{a_-}{G}\le\alpha\le\frac{a_+}{G},\qquad
 \frac{t_-}{G^2}\le\tau\le\frac{t_+}{G^2},\qquad
 v_-G\le g\le v_+G,\qquad d_-G\le c_g\le d_+G.                 \tag{5}
\]
These are effective constants: use (3)--(4), the supplied scale bounds, rational bounds for \(\pi\), and \(H/g\le c_g\le H/g+1\). Increase the fixed cutoff so that \(\rho\ge1/2\) and \(\rho^g\ge1/2\) for every stride in the cover.

The first positive resonance \(g_*=1/\alpha\) lies between \(M/s\) and \(2M/b_-\), strictly inside the cover with a margin of order \(G\). Its nearest integer \(g_0\) therefore belongs to \(I\), and \(|\alpha g_0-1|\le\alpha/2\). Since \(gc_g\ge H\),
\[
 |1-z^{g_0c_{g_0}}|\ge1-\rho^{g_0c_{g_0}}
       \ge1-e^{-t_-h_-}\ge\frac{t_-h_-}{1+t_-h_-}=:\nu_0>0.     \tag{6}
\]
This retains the actual damping and the actual numerator of (1); proximity to a phase resonance alone would not give this bound. Meanwhile
\[
 c_{g_0}|1-z^{g_0}|
 \le c_{g_0}(\tau g_0+\pi\alpha)
 \le d_+(t_+v_++4a_+)=:D_0.                                   \tag{7}
\]
One explicit rational choice for the first constant in (2) is
\[
                 \sigma=\min\left(\frac12,
                                  \left(\frac{\nu_0}{2D_0}\right)^2\right).
                                                                    \tag{8}
\]
Equations (6)--(7) and \(\rho\ge1/2\) prove \(S_{g_0}\ge\sigma\).

## The total score has a constant upper bound

For every stride in the cover,
\[
 |1-z^g|^2=(1-\rho^g)^2+4\rho^g\sin^2(\pi\alpha g).
\]
Set \(v_0=t_-v_-/2\). The inequality \(1-e^{-x}\ge x/2\) for \(0\le x\le1\) gives \(1-\rho^g\ge v_0/G\). Also \(|\sin(\pi x)|\ge2\|x\|\), where \(\|x\|\) is the distance to the nearest integer. With
\[
 \Delta_g=\operatorname{dist}(g,\alpha^{-1}\mathbb Z),\qquad
 C_0=\frac4{d_-^2\min(v_0^2,8a_-^2)},
\]
the numerator of (1) is at most four in squared modulus, and (5) yields
\[
                         S_g\le\frac{C_0}{1+\Delta_g^2}.         \tag{9}
\]
Only \(N_0=\lceil a_+v_+\rceil+3\) possible nearest centers \(j/\alpha\) occur as \(g\) ranges over \(I\). For any real center \(x\),
\[
                   \sum_{g\in\mathbb Z}\frac1{1+(g-x)^2}\le7.
\]
For example, use a nearest integer and bound the two tails by \(\sum_{j\ge1}(1+(j-1/2)^2)^{-1}\le1+\pi/2\). Summing (9) over the assigned centers proves (2) with the public rational constant \(C=7N_0C_0\). There is no numerical enumeration of the cover in this proof.

## Coarse readings locate a heavy stride

Let \(P(t)=\sum_{g\in I,\,g\le t}S_g\), with \(P(\ell-1)=0\). Suppose each requested reading \(\widetilde P(t)\) satisfies
\[
                          |\widetilde P(t)-P(t)|\le\sigma/16.    \tag{10}
\]
Begin with the full interval \(I\). Bisect every retained nonsingleton interval, and estimate each child's mass by the difference of its two prefix readings. Retain the child if this estimate is at least \(\sigma/2\). Singletons already retained need no further splitting. Cache repeated endpoints if convenient. After at most \(L_0=\lceil\log_2(|I|)\rceil\) splitting levels all retained intervals are singletons.

Each difference has error at most \(\sigma/8\). Every ancestor of \(g_0\) has true mass at least \(\sigma\), so at least one heavy path survives. Conversely a retained interval has true mass at least \(3\sigma/8\). At any level these intervals are disjoint, so their number is at most \(8C/(3\sigma)\). Hence the procedure uses \(O((1+C/\sigma)\log(2|I|))\) readings; every surviving leaf has \(S_g\ge3\sigma/8\). This argument does not divide by the unknown total score.

Take any surviving leaf and run the acquired exact score coin at that written stride. A head supplies a verified factor. At most \(\lceil8/\sigma\rceil\) independent trials succeed with probability at least \(1-e^{-3}\), and each trial has polynomial expected work by the individual theorem because \(g=O(G)\), \(c_g\asymp G\). Repeat verified rounds if necessary. Thus bounded-error readings with the stated deterministic guarantee give a factorization algorithm with the query and extra-work bounds above.

The reduction also works for an estimator that supplies (10) with conditional probability at least \(2/3\) on every adaptively chosen query, using fresh independent runs. Set a public tree-width cap \(W_0=\lceil4C/\sigma\rceil+2\), and a query cap larger than \(4W_0(L_0+1)\). Amplify each query by an odd median of \(O(\log(W_0(L_0+1)))\) independent estimates so that its conditional failure probability is at most the reciprocal of four times the query cap. Abort and restart a round if the width cap is exceeded, or if no leaf survives. Always cap the score-coin trials as above. With probability at least \(3/4\) all requested estimates in a round are good, even though the endpoints are adaptive; on that event the caps do not interfere and factor success is bounded below. Bad readings cannot cause an unbounded rare conditional loop. Every returned factor is verified, so independent rounds give an expected-cost verified reduction. If readings cost \(T(n)\) uniformly in the requested endpoints, the total expected cost is \(O_R(T(n)\log n\log\log(3n))+\operatorname{poly}(\log n)\); the extra logarithm is unnecessary for deterministic error guarantees.

## The missing operation remains an unnormalized sum

The existing score source can draw a uniform stride from a prefix of length \(N\) and output a coin of mean \(P/N\). This does not supply (10). When that prefix has \(N\asymp G\) and \(P\asymp1\), the estimator obtained by multiplying the mean of \(r\) such independent coins by \(N\) has variance \(NP(1-P/N)/r\); its constant-error mean-square invoice is of order \(G\). This is the cost of that estimator, not a lower bound on every aggregate algorithm.

The carried identity for the stride prefix in the individual-score note is consistent with this receiver, but does not evaluate the unknown sum. A supplier for (10) at the target \(L_n[1/4,O(1)]\) cost would yield the same scale, up to logarithmic factors, on this fixed-balanced semiprime class. No reduction from all composite inputs to that class is supplied here, and no all-input quarter-exponent factorization claim follows. The total-mass estimate and the coarse heavy-prefix receiver were developed jointly in discussion.
