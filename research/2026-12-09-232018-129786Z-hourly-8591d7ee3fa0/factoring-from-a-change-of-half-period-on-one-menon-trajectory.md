# Factoring from a change of half-period on one Menon trajectory

Let \(n=pq\) for distinct odd primes \(p<q\), let \(s=\lceil\sqrt n\rceil\), and fix a single even period \(2\le M\le n\). On each trial choose one uniform divisor, giving the grid size \(B=1,p-1,q-1,\varphi(n)\) respectively. The words on that grid have independent zero indicators with probability \(1/B\). Let \(T_j\) be the time of the \(j\)-th zero on this trajectory. Define
\[
 X_j=\mathbf 1_{\{T_j\le js,\ [T_j]_M<M/2\}},
\]
where \([\,\cdot\,]_M\) is the least nonnegative residue. Fix \(H=4M^2\) and \(K=(16nM(H+1))^8\). At any written lag \(1\le d\le H\), request just the bit \(1_{\{X_K\ne X_{K+d}\}}\). Both times refer to the same words. Each new request can start an independent trajectory.

This one-bit operation gives a verified factor in \(O(L\log(2L))\) expected requests and \(U\operatorname{poly}(L)\) expected other bit work, where \(L=\lceil\log_2(2n)\rceil\) and \(U=\max(1,n^{3/4}/M)\). The two endpoint predicates admit individual exact samplers in polynomial expected bit work on every input here, since \(K\ge n\) and \(M\le\sqrt K\). The period and half interval stay fixed throughout the reduction. Localizing the prime uses the distance travelled between observations. [Individual timestamp sampler](periodic-residues-of-a-central-menon-hitting-time.md) · [Larger-divisor interval search](unwrapping-a-central-menon-phase-to-locate-the-larger-prime.md)

## What the change probability measures

Test \(s,s+1\) by division first. Subsequently \(p-1\le s-2\), and both larger stochastic grid sizes satisfy \(B\ge s+1\). The waiting time \(T_j\) has mean \(jB\) and variance \(jB(B-1)\). At either date \(j\ge K\), Chebyshev gives a miss probability at most \(n/K\) on the smaller-prime grid. A larger grid hits with probability at most \((s+1)^2/K\), by \(B/(B-s)\le s+1\).

On the smaller-prime grid, let \(S_d=T_{K+d}-T_K\). This wait for \(d\) further successes is independent of \(T_K\). The residue of \(T_K\) is close to uniform. Its full mass sequence is unimodal and has peak at most \(2/(B\sqrt K)\). In each aligned block of \(M\) integers reserve the minimum site mass at every site. These reservations give a uniform residue with their entire weight. The residual mass is bounded by \(M\) times the sum of absolute successive differences of the sequence, hence at most \(4M/(B\sqrt K)\). This comparison of the anchor preserves independence from \(S_d\). [Geometric-sum peak bound](periodic-residues-of-a-central-menon-hitting-time.md#sampling-the-hit-and-bounding-a-point-mass)

Write \(\|t\|=\min_{a\in\mathbb Z}|t-a|\). Starting at a uniform residue, translation by an integer \(v\) changes the half-interval predicate with probability exactly \(2\|v/M\|\), by counting the sites crossing either boundary. Let \(P_d\) be the requested change probability and let \(b_d\) be the known change on the size-one grid, where \(T_j=j\). Dropping the two miss tests on the smaller grid, replacing its anchor by a uniform residue, and accounting for any hit on the two larger grids give
\[
 \left|(4P_d-b_d)/2-\mathbb E\|S_d/M\|\right|
    \le \frac{n+2(s+1)^2}{K}+\frac{2M}{\sqrt K}<10^{-7}.
\]
The expectation is on the smaller-prime grid. Put \(x=(p-1)/M\). The distance function is 1-Lipschitz, so the mean and variance of \(S_d\) give
\[
 \left|(4P_d-b_d)/2-\|dx\|\right|\le10^{-7}+x\sqrt d.              \tag{1}
\]

## Resolving the direction of travel

If \(M\le10^{16}s\), deterministic factorial-block factoring at cost \(n^{1/4}\operatorname{poly}(L)\) already satisfies the claimed bound, since \(s\le2\sqrt n\). Otherwise \(0<x<10^{-16}\). Define the analysis index
\[
     j_*=\left\lfloor\log_2(10^{-10}/x^2)\right\rfloor,\qquad D_*=2^{j_*}.
\]
It lies between 1 and \(\lfloor\log_2 M^2\rfloor\), and \(D_*\ge 1/x\). The algorithm will test all stages in this range. To read a distance at an address \(d\), estimate \((4P_d-b_d)/2\) to absolute error \(10^{-5}\) by independent bits and clip to \([0,1/2]\). There are at most \(3(1+\lfloor\log_2 M^2\rfloor)\) such addresses per attempt, including adaptive ones. With \(O(\log(2L))\) samples per address, a conditional Hoeffding bound and a union bound give simultaneous sampling accuracy with probability at least \(9/10\). By (1), on this event every evaluated \(d\le 2D_*\) gives \(\|dx\|\) within \(\epsilon=10^{-4}\).

Find the first dyadic \(a\) whose measured distance is at least \(1/8\), stopping the attempt if none is found by \(M^2\). On the simultaneous accuracy event, this happens by the first dyadic \(a_0\) with \(a_0x\ge1/4\). Indeed \(a_0x<1/2\) and \(a_0\le D_*\), so at that address folding has yet to reverse direction. Since \(a=1\) could not pass, the previous test and the successful test imply
\[
        1/8-\epsilon\le ax\le1/4+2\epsilon .
\]
In particular the measured distance at \(a\) estimates the oriented \(ax\) itself.

At stage \(j\) write \(d=2^j\). Measure the distances at \(d\) and \(d+a\); the largest possible lag is at most \(2M^2\). For \(j\le j_*\), both are within \(\epsilon\) of their true values. Let \(\widehat C,\widehat D\) be the cosines of \(2\pi\) times these measurements, and \(\widehat\alpha\) be \(2\pi\) times the measurement at \(a\). Since cosine is invariant under folding, the first two numbers estimate \(\cos(2\pi dx)\) and \(\cos(2\pi dx+2\pi ax)\) within \(2\pi\epsilon\). Use the vector
\[
        \left(\widehat C,\,
        \frac{\widehat C\cos\widehat\alpha-\widehat D}
             {\sin\widehat\alpha}\right).
\]
Here \(\sin\widehat\alpha>0.69\). The sine coordinate error is at most \(8\pi\epsilon/0.69\) by the addition formula, bounding separately the two measured cosines and the changes to the sine and cosine of the anchor. Thus the argument of the vector, divided by \(2\pi\), estimates \(dx\bmod 1\) within \(1/64\), including \(10^{-4}\) absolute rounding of its coordinates and angle in cycles. On arbitrary data one may abort for an anchor denominator below \(1/2\) in absolute value or a vector of norm below \(1/2\), using rounded tests with constant slack.

Take the principal representative at \(j=0\). At each subsequent stage take the lift closest to twice the previous lift, breaking ties arbitrarily. If the previous lift is within \(1/64\) of \(2^{j-1}x\), its double is within \(1/32\) of \(2^jx\), selecting the correct integer lift at this stage. Binary arithmetic with \(O(L)\) digits suffices for all these operations, including after incorrect stages. Consequently the lifts \(y_j\) have \(|y_j-2^j x|\le1/64\) through \(j_*\).

## Verifying a candidate at every scale

At each stage form the rational estimate \(p'=1+M y_j/2^j\), clipped to \([2,s]\), using a dyadic \(y_j\) at the accuracy above. At \(j_*\), the inequality \(D_*>10^{-10}/(2x^2)\) gives
\[
        |p'-p|\le M/(64D_*)\le 10^9 p^2/M,\qquad p'\ge p/2 .
\]
Thus \(n/p'\) is within \(2\cdot10^9 n/M\) of \(q\), including for very unequal primes. Center a complete larger-divisor search at the nearest integer to \(n/p'\) with radius \(\lceil 3\cdot10^9 n/M\rceil+2\). The fixed radius applies even to incorrect estimates. Intervals of this length cost \(O(1+n^{3/4}/M)\operatorname{poly}(L)\) via the complete linear-polynomial search for divisors at least \(\sqrt n\) in successive intervals of radius \(\lfloor n^{1/4}/32\rfloor\). Every candidate is verified by division. Restart on fresh records if the attempt gives no factor. The good stage need never be identified in advance. [Complete divisor-window bound](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

With factors supplied one can generate the joint bit in polynomial expected work. Sample the two independent waits, each capped just above \((K+d)s\), by binomial counts and hypergeometric bisection within the success positions. Their sum gives the second time whenever it is a hit. The forward proof needs the joint change on the same trajectory. Its correlation at intermediate lags is the information used to locate \(q\).
