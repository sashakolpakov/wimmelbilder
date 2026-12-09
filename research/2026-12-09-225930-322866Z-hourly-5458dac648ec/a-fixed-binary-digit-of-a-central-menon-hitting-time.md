# A fixed binary digit of a central Menon hitting time

Suppose \(n=pq\) for distinct odd primes \(p<q\), with only \(n\) supplied. Each trial chooses a fresh uniform divisor \(m\mid n\). Words on its Menon grid are then independent, with probability \(1/B_m\) of zero. The four grid sizes at \(m=1,p,q,n\) are \(1,p-1,q-1,(p-1)(q-1)\). Write \(T_k\) for the position of the \(k\)-th zero in the infinite sequence, counting from one. A finite record of length \(J\) observes this time only if \(T_k\le J\). [Grid size and binomial law](factoring-from-a-binary-zero-count-on-one-menon-grid.md#recovering-a-factor-from-the-count)

Let \(s=\lceil\sqrt n\rceil\), \(L=\lceil\log_2 n\rceil\), and \(b=2L+10\). For \(i=0,\ldots,L\) use the written menu
\[
                  k_i=2^{b-i},\qquad J_i=k_i s .
\]
For every entry, the indicator \(1_{\{T_{k_i}\le J_i\}}\) has an exact sampler in polynomial expected bit work. Consider adding one binary digit through the following single output rule at every entry. On a hit return \(\operatorname{bit}_b(T_{k_i})\), and on a miss return zero. Digits are indexed from zero at the least significant bit. A supplier of this one marked bit at the written menu gives a verified factor in \(O(L\log(L+1))\) expected calls and polynomial other bit work. The digit position and its interpretation are fixed throughout. The oracle can use independent grids in all trials. Given the factors the marked bit itself can be sampled in polynomial expected bit work.

## Sampling the unmarked event

Write \(k=k_i,\ J=J_i\). For a grid of size \(B\), use \(J\) conceptual independent uniform points on \([0,1)\). The count of points at most \(1/B\) has the success-count law. Its \(k\)-th order statistic \(U\) tests whether the quota is reached through \(U\le 1/B\). Expose \(K=\min(n,\lfloor1/U\rfloor)\) by the [shared dyadic binomial tree](central-zero-count-windows-on-a-semiprime-menon-grid.md#exposing-the-ranks-and-pricing-the-searches). Here the root has population \(J\) and the rank density is at most \(J\). After depth \(h\), ambiguity lies within \(2^{-h}\) of at most \(n+1\) reciprocal boundaries. Thus the depth tail \(O(J(n+1)2^{-h})\) pays polynomial expected bit work in \(\log J+\log n=O(L)\).

Choose among the four grid roles with fair bits. For either singleton-prime role \(v\in\{p,q\}\), let \(D=\min(n,K+1)\). The bit is \(1_{\{v\le D\}}\). Search the integer sums between \(\lceil 2\sqrt n\rceil\) and \(\lfloor D+n/D\rfloor\) for a nontrivial decomposition of \(n\), by the square discriminant test. A miss forces \(p<D<q\) by
\[
                    D(D+n/D-p-q)=(D-p)(D-q).
\]
Consequently on a miss the smaller role returns one and the larger role returns zero. A hit gives the factors for the comparison. The beta moments \(\mathbb E U=k/(J+1)\) and \(\mathbb E(1/U)=J/(k-1)\) show that the expected number of sums tested is at most
\[
 2+J/(k-1)+nk/(J+1)-2\sqrt n
 \le 2+(s-\sqrt n)^2/s+s/(k-1).
\]
Indeed \(1/U\le1+\lfloor1/U\rfloor\le1+1/U\), and capping at \(n\) only reduces the sum \(D+n/D\) above \(n\). This is a constant expected number even at the largest binary horizon in the menu.

The \(m=1\) role always hits. At \(m=n\), \(B_m\ge n/4\), so \(4K<n\) certifies a miss. Factor by trial division through \(\sqrt n\) and compare directly if \(4K\ge n\). This costs polynomial expected bit work since its probability is at most \(4J/[n(k-1)]=O(1/\sqrt n)\). This proves the unmarked assertion on all the promised inputs.

## Two consecutive possible integer labels

Test \(s,s+1\) for divisibility of \(n\) first, returning a proper factor if found. Thereafter \(p\le s-1,\ q\ge s+2\). The menu has \(k_i\ge 1024n\). Conditional on a grid size \(B\), \(T_k\) is a sum of \(k\) independent geometric variables on the positive integers, of mean \(B\) and variance \(B(B-1)\). At \(B=p-1\), put \(X=T_k-kB\) and \(\sigma^2=kB(B-1)\). Chebyshev gives
\[
 \Pr(|X|\ge k)\le B(B-1)/k\le 1/1024.                        \tag{1}
\]
On \(|X|<k\) the hit occurs since \(B\le s-2\), and \(\lfloor T_k/k\rfloor\) equals \(B-1\) for \(X<0\) and \(B\) for \(X\ge0\).

Both possibilities retain appreciable probability, including at \(p=3\). The exact fourth moment is
\[
 \frac{\mathbb E X^4}{\sigma^4}=3+\frac{6+1/[B(B-1)]}{k}\le4.
\]
For a geometric summand, the log moment generating function near zero is \(u-\log B-\log(1-(1-1/B)e^u)\). Its second and fourth derivatives at zero give variance \(r/(1-r)^2\) and fourth cumulant \(r(1+4r+r^2)/(1-r)^4\), with \(r=1-1/B\). Cumulants add for the independent sum, giving the displayed formula. Hölder's inequality yields \(\mathbb E|X|\ge \sigma^3/(\mathbb E X^4)^{1/2}\ge \sigma/2\). Since \(X\) is centered, its positive and negative parts both have mean at least \(\sigma/4\). Cauchy–Schwarz then gives \(\Pr(X>0),\Pr(X<0)\ge1/16\). After (1), each of the two integer labels on a hit has probability at least \(1/16-1/1024\).

At either \(m=q\) or \(m=n\), the grid size satisfies \(B\ge s+1\). Its contribution can be bounded without any fourth moment:
\[
 \Pr(T_k\le ks)\le\frac{B(B-1)}{k(B-s)^2}
                   \le\frac{(s+1)^2}{k}\le \frac1{256}.
\]
The second bound follows from \(B/(B-s)\le s+1\). The third uses \(s+1\le2\sqrt n\), valid here. The \(m=1\) grid hits deterministically at time \(k_i\).

## Decoding the raw digit

Because \(k_i=2^{b-i}\), the fixed requested digit is exactly \(\operatorname{bit}_i(\lfloor T_{k_i}/k_i\rfloor)\). Let \(P_i\) be the mean of the marked bit and define
\[
                 R_i=4P_i-\operatorname{bit}_i(1).
\]
This removes the known contribution of the deterministic grid. The two large grids together contribute between zero and \(2/256\) to \(R_i\). At the smaller-prime grid, (1) and the sign bounds give three disjoint cases:

* If the two digits of \(B-1\) and \(B\) at position \(i\) are both zero, \(R_i\le 1/1024+2/256\).
* If both are one, \(R_i\ge1-1/1024\).
* On a disagreement, \(1/16-1/1024\le R_i\le1-1/16+1/1024+2/256\).

Use fresh trials and estimate each \(R_i\) to error at most \(1/128\). The thresholds \(1/32\) and \(31/32\) separate the three cases even at this error. Hoeffding's inequality with \(O(\log(L+1))\) independent bits per entry gives simultaneous accuracy with probability at least \(9/10\), for an absolute choice of constant.

The disagreement indices of the consecutive integers \(B-1,B\) are precisely \(0,\ldots,v_2(B)\). The largest disagreement gives the position of the lowest one of \(B\); all lower digits are zero and every higher digit is an observed agreement. This recovers the entire \(B=p-1\). Reject inconsistent classifications and check that \(B+1\) divides \(n\) properly. Repeating with fresh trials gives the claimed expected bound.

With the factors supplied, choose the grid, draw its binary-sized count, and on a hit locate the \(k\)-th success by hypergeometric splits of the retained positions. This implements the marked bit without enumerating the time steps. A supplier returning only the digit conditional on a hit also suffices in the forward direction. First draw the independent, exact unmarked event above and request the conditional digit only on its success. Conversely the conditional supplier with known factors costs at most four mean trials since the deterministic grid always meets the quota. [Retained quota positions](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

The available upper-tail sampler pays \({\cal E}(\lceil J_i/k_i\rceil+2)\operatorname{poly}(L)={\cal E}(s+2)\operatorname{poly}(L)\) here, where \({\cal E}(x)=\exp(O((\log x)^{2/3}(1+\log\log x)^{1/3}))\) for large \(x\). The unmarked event has the polynomial construction above. Acquiring its marked digit at the quarter scale remains open.
