# Coarse window averages of two low binomial carries

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), for a fixed public rational \(R>1\). Put \(B_n(u)=[n\mid\binom{2u}{u}]\) and \(J(t)=[\{t\}\in[1/2,1)]\). Given \(n\) and \(0<\epsilon\le1\), a deterministic algorithm either factors \(n\) or certifies that the fraction of positive sites differs from \(1/4\) by at most \(\epsilon\) on **every** ordinary interval of \(H\ge n^{3/4}\) nonnegative integer sites with \(2u<p^2\) throughout. Work is polynomial in \(\log n\) and \(1/\epsilon\) for fixed \(R\) and a dyadic accuracy parameter. Every dyadic prefix of length \(W\le n/(2R)\) satisfies the upper-site condition. A cyclic interval of length \(n^{3/4}\le H\le W\) on this prefix obeys the same conclusion. Shorter windows have an explicit tradeoff below. [Exact distance samples on a shorter balanced prefix](exact-distance-samples-from-a-balanced-binomial-window.md)

Indeed the factorial valuation at an odd prime \(r\) is \(\sum_{j\ge1} J(u/r^j)\), by subtracting the floor formulas for the factorials. Thus on the indicated range \(B_n(u)=C(u):=J(u/p)J(u/q)\). The certification of the mean of \(C\) itself applies at arbitrary integer starts.

## Testing the small Fourier frequencies

Choose integers \(F\ge2,\ U\ge1\), and put \(T=n^{1/4}U\). If \(n\le16RF^2\) or \(n\le R^2U^4\), trial divide up to \(\lfloor\sqrt n\rfloor\), at most \(\max(4\sqrt R F,RU^2)\) divisions. The remaining case has \(p\ge\sqrt{n/R}>\max(4F,T)\).

For every \(1\le a,b<F\) start at \(S_0=\lceil\sqrt{4abn}\rceil\) and inspect the integers through \(S_0+U^2\). If \(S^2-4abn=D^2\) with \(D\ge0\) and \(S,D\) of like parity, test the gcds of \(n\) with \((S\pm D)/2\), returning any proper factor. If \(|aq-bp|\le T\), then \(S=aq+bp\) is in the tested range because
\[
 0\le S-\sqrt{4abn}
 =\frac{(aq-bp)^2}{S+\sqrt{4abn}}\le\frac{U^2}{4\sqrt{ab}} .
\]
The two half-sums are \(aq,bp\) in some order. Their gcds with \(n\) are \(q,p\), since \(a,b<p\). The work is \(O(F^2(1+U^2))\) integer square tests and gcd pairs on \(O(\log(nFU))\)-bit integers. This uses the difference-of-squares test on a multiple of \(n\). [Lehman, *Factoring large integers*](https://doi.org/10.1090/S0025-5718-1974-0340163-2)

After a negative test, every frequency \(s=aq+bp\) with \(|a|,|b|<F\) and \((a,b)\ne(0,0)\) has \(T<|s|<n/2\). Opposite signs are covered by the test, matching signs and the one-axis cases give \(|s|\ge p\), and \(F(1/p+1/q)<1/2\). For any interval \(I\) of consecutive integers the geometric progression therefore gives
\[
 \left|\sum_{u\in I}\exp(2\pi i s u/n)\right|
 \le\frac{1}{|\sin(\pi s/n)|}\le\frac{n}{2T}.
 \tag{1}
\]

## Smoothing on the actual residue grids

Use the mass-one Fejér kernel \(K_F(t)=F^{-1}|\sum_{j=0}^{F-1}\exp(2\pi ijt)|^2\) on the circle and \(J_F=J*K_F\). We have \(0\le J_F\le1\), constant coefficient \(1/2\), and frequencies \(|a|<F\). Its Fourier coefficient at \(a\ne0\) has modulus at most \(1/(\pi|a|)\) by integration over the half-circle and the triangular kernel multiplier. Its coefficient \(\ell^1\)-norm is at most \(2(1+\log F)\), with natural logarithms.

At a fixed translation \(v\in[-1/2,1/2]\), the fraction of sites of the complete \(r\)-grid where \(J(i/r-v)\ne J(i/r)\) is at most \(2|v|+4/r\), by the two endpoint arcs. Also \(K_F(v)\le\min(F,1/(4Fv^2))\). Integrating separately below and above \(1/F\) gives \(2\int |v|K_F(v)\,dv\le(2+\log F)/F\). Thus
\[
 \frac1r\sum_{i=0}^{r-1}|J(i/r)-J_F(i/r)|
 \le D_r,\qquad D_r=\frac{2+\log F}{F}+\frac4r .
\]
On any interval of length \(h\) each residue occurs at most \(h/r+1\) times, so the **sum** of errors is at most \((h+r)D_r\), including \(h<r\). Replacing any product of \(j\in\{0,1,2\}\) of the two low indicators by its smoothed product costs at most \((2h+2q)D_p\) in the sum. The smoothed expansion has constant term \(2^{-j}\) and coefficient norm at most \(4(1+\log F)^2\). By (1), replacing that smooth sum by \(h\,2^{-j}\) costs at most \(2(1+\log F)^2 n^{3/4}/U\).

In particular, over \(m\) disjoint ordinary pieces of total length \(H\), each with a prescribed subset of the two required low indicators, their joint count differs from the sum of \(h\,2^{-j}\) by at most \(H\) times
\[
 E_m(H)=\left(2+\frac{2mq}{H}\right)D_p+
          \frac{2m(1+\log F)^2n^{3/4}}{HU}.
 \tag{2}
\]
The public replacements \(q\le\sqrt{Rn}\) and \(p\ge\sqrt{n/R}\) can be used here. An ordinary low-carry window uses \(m=1,j=2\), and a wrapped one uses at most two pieces. For instance take
\[
 F=\lceil(128/\epsilon)^2\rceil,\qquad
 U=\lceil16(1+\lceil\log_2 F\rceil)^2/\epsilon\rceil .
\]
On passing the preliminary size test, \(H\ge n^{3/4}\) implies \(H\ge q\). Since \(4/p<1/F\) and \(\log F\le\sqrt F\), (2) gives \(E_2(H)<\epsilon\). The output in this branch is the rational \(1/4\). On the factored branch the exact low-carry count is also available in polynomial bit work. In dimension three count points \((u,i,j)\) with \(u\in I\), \((p+1)/2\le u-pi<p\), and \((q+1)/2\le u-qj<q\). Each admissible \(u\) has unique \(i,j\). Strict integer upper bounds can be decreased by one. [Barvinok's fixed-dimensional lattice-point counting theorem](https://doi.org/10.1287/moor.19.4.769)

## Higher carries on prefixes up to \(n\)

Suppose \(W\le n,\ p>2R\), and \(H\le W\). The remaining case \(p\le2R\) can be handled by trial division through \(2R\). For \(0\le u<W\), \(2u< p^3\), so for \(r=p,q\) the only additional indicator is \(A_r(u)=J(u/r^2)\). Split at each change of \(A_p,A_q\) and at the cyclic seam. There are at most \(m_R=\lceil2R\rceil+8\) ordinary pieces in any cyclic interval, since the real breakpoints are the positive multiples of \(r^2/2\), and \(n/p^2\le R,\ n/q^2\le1\). On each piece a prime needs its low indicator exactly when \(A_r(u)=0\). Consequently (2) bounds the difference between the true density and the window mean of the function
\[
 V(u)=2^{-(2-A_p(u)-A_q(u))}
\]
by \(E_{m_R}(H)\) after a negative factor test. This gives a public uniform bound for any subinterval where the higher indicators are certified. With known factors one can instead count each piece exactly by the preceding polytope, omitting any unneeded quotient coordinate.

There is a conditional approximation for uniformly random cyclic starts. Given positive rational estimates \(\tilde p,\tilde q\) with \(|\tilde r/r-1|\le\xi\le1/4\) for \(r=p,q\), form \(\widetilde V\) from their squared cutoffs in the same formula. Its window mean is evaluated by sorting \(O_R(1)\) rational breakpoints and counting integer sites. The bit work is polynomial in the input lengths. If \(W<n/(4R)\), both true and estimated cutoffs have their first breakpoint above the prefix. Otherwise \(W\ge n/(4R)\), and successive true and estimated breakpoints with the same index differ by \(O_R(\xi n)\) through the end of the prefix. Indeed only \(O_R(1)\) indices are relevant for either list and \(|\tilde r^2-r^2|\le3\xi r^2\). The fraction of grid sites affected by endpoint movement or rounding is \(O_R(\xi+1/n)\). Each site appears equally often under uniform cyclic translation of a length-\(H\) window, so the expected absolute error of its computed mean for the true density is at most \(E_{m_R}(H)+O_R(\xi+1/n)\). This extension charges the relative accuracy of the supplied cutoffs. The low-range uniform estimate requires only \(n\) and the balance promise.
