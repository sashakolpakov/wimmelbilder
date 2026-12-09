# Recovering a balanced factor from one window mass

Suppose \(N=pq\), with \(p<q<2p\) distinct odd primes and \(3\nmid N\). Put \(T=\sqrt N\), \(H=\lceil T\rceil\), and \(I=\{h\in\mathbb Z_{>0}:9N<2h^2,\ h^2<9N\}\). Consider the **original unnormalized power** at angular label \(2N\), summed over the public window with no spatial twist or extra row weight,
\[
 S=\sum_{h\in I}\frac{A(h/H)^2}{4\pi^2N^2}
                   c_h(N)^2\sin^2(2\pi N/h),
 \qquad A(y)=\sqrt y(1+y)e^{-\pi(y+1/y)} .
\]
Here \(c_h\) is the Ramanujan sum. A single estimate \(\widehat S\) with \(|\widehat S-S|\le \epsilon H^2/N^2\), \(0<\epsilon\le1\), suffices to factor \(N\) with \(O(1+\epsilon N^{1/4})\) polynomial-bit computations in \(\log N\), plus the cost of reading the estimate and its error guarantee. At \(\epsilon=N^{-1/4}\) the decoding cost is polynomial in \(\log N\). The factorization problem on this promise and estimation at this precision reduce to each other in polynomial bit work. This gives a target for a classical evaluator of the scalar. The available inexpensive estimate for the *reweighted* window sum measures a different quantity. [Original joint power](joint-angular-and-spatial-fourier-power-sampling.md) · [Single-row window and reweighted estimate](single-factor-window-at-twice-the-input.md)

## Dependence of the mass on the smaller factor

The only noncoprime row of nonzero weight in \(I\) is \(3p\). Indeed the possible multiples of \(p\) are \(3p,4p\), with \(c_{4p}(N)=0\). The only possible multiple of \(q\) is \(2q\), where the sine vanishes. The strict ratio bounds place \(3p\) in \(I\). At that row, \(c_{3p}(N)=-(p-1)\) and the squared sine is \(3/4\). All other contributing rows have \(c_h(N)^2=\mu(h)^2\le1\). Thus
\[
 S=f(p)+R,\quad f(x)=\frac{3(x-1)^2}{16\pi^2N^2}A(3x/H)^2,\qquad
 0\le R\le C H/N^2 .
\]
For instance, \(|I|<2H\) and \(A(y)^2\le48\) throughout \(0<y\le3\), so \(C=3\) suffices. This bound on all remaining rows costs no sampling.

On \([T/\sqrt2,T]\), write \(y=3x/H\). For all sufficiently large \(N\) we have \(2\le y\le3\). The derivative with respect to \(y\) of \(\log f(Hy/3)\) is
\[
 \frac{2}{y-3/H}+\frac1y+\frac{2}{1+y}-2\pi(1-y^{-2}).
\]
For \(H\ge32\) and \(2\le y\le3\) it lies between \(-2\pi\) and \(-2\). Moreover \(f(x)\asymp H^2/N^2\) on this interval, with effective absolute constants. For example \(y(1+y)^2e^{-2\pi(y+1/y)}\ge18e^{-7\pi}\) there, and \(x-1\ge H/2\) for all sufficiently large \(H\). Hence \(f\) is decreasing with \(-f'(x)\asymp H/N^2\). The finite initial range can be factored directly.

Intersect the range of \(f\) with the allowed mass values after including the bound on \(R\) and the measurement error. Invert the resulting interval by monotonicity. An equivalent implementation bisects the decreasing function at \(\widehat S\), clipping to the endpoints. Compute \(f\) to additive \(O(H/N^2)\) in each comparison. An interval comparison containing the measured value gives an inverse location to \(O(1)\) because of the derivative lower bound. Otherwise bisection continues down to unit width. All computations use \(O(\log N)\) significant and guard bits up to an absolute constant, after rounding the supplied measurement to \(O(H/N^2)\). Enlarge the resulting interval using the effective comparison constants. This gives a public interval containing \(p\) of length \(O(1+\epsilon H)\). The map \(x\mapsto N/x\) has derivative of magnitude at most two on the allowed interval, so we also get an interval of that length containing the larger divisor \(q\).

## Converting the interval to exact factors

For completeness, a short version of the small-root argument gives a uniform endpoint bound. For an integer center \(c\) in the larger-divisor search, take \(m=\lceil\log_2(2N)\rceil\), \(B=\lfloor N^{1/4}/16\rfloor\). Assume \(B\ge1\) and \(|q-c|\le B\). Use the coefficient vectors after \(X\mapsto BX\) of the \(2m\) polynomials
\[
 N^{m-i}(X+c)^i \quad (0\le i<m),\qquad
 X^j(X+c)^m \quad(0\le j<m).
\]
Before scaling, each evaluates to a multiple of \(q^m\) at \(x_0=q-c\). Their degrees run from \(0\) to \(2m-1\), so triangularity gives the determinant \(N^{m(m+1)/2}B^{m(2m-1)}\). LLL supplies a nonzero integral combination whose scaled coefficient vector has norm at most \(2^{(2m-1)/4}\) times the \(2m\)-th root of the determinant. Let \(g\) be its unscaled polynomial. Since \(|x_0|\le B\) and \(q\ge\sqrt N\), Cauchy–Schwarz gives
\[
 \frac{|g(x_0)|}{q^m}
 \le \sqrt{2m}\,2^{(2m-1)/4}\frac{N^{(m+1)/4}B^{m-1/2}}{N^{m/2}}
 \le \sqrt{2m}\,2^{-7m/2+7/4}N^{1/8}<1 .
\]
Thus \(g(x_0)=0\) over the integers. Factor \(g\) over the rationals, list its integer roots and verify each candidate by division into \(N\). The lattice dimension is \(O(\log N)\), its entry bit lengths are \(O((\log N)^2)\) for these centers, and both lattice reduction and rational polynomial factorization take polynomial bit time. This is the standard known-high-bits application of the small-root method. [Coppersmith, *Finding Small Solutions to Small Degree Polynomials*, §5](https://cr.yp.to/bib/2001/coppersmith.pdf) · [Lenstra, Lenstra and Lovász, *Factoring polynomials with rational coefficients*](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Cover the interval for \(q\) by \(O(1+(1+\epsilon H)/B)=O(1+\epsilon N^{1/4})\) such windows. All accepted outputs are verified. Conversely, given \(p\), the single elementary evaluation \(f(p)\) estimates \(S\) to \(O(H/N^2)\), better than \((H^2/N^2)N^{-1/4}\) for sufficiently large \(N\). At target accuracy the scalar has about \(\frac14\log_2 N\) significant binary digits, since \(S\asymp H^2/N^2\). A bound on the number of output digits gives no bound on the work needed to compute them.

In particular, write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Even at the weaker accuracy \(\epsilon=N^{-1/4}\exp(O(Q_N))\), the decoding costs \(\exp(O(Q_N))\). An estimator attaining this accuracy with constant success on every promised input and expected work \(\exp(O(Q_N))\) would give the same expected factoring bound on that branch by independent retries and division checks. Acquiring such an estimator remains open.
