# A constant ordering signal and the cost of its Fourier evaluation

Let \(N=pq\) with \(5\le p<q\) distinct primes, \(3/2\le q/p\le2\), and \(\chi(N)=-1\) for the real character \(\chi=\chi_8=(2/\cdot)\). Consider the public scale \(u=1/(4\sqrt N)\), put \(z=e^{-u}\), and define
\[
 F_N(u)=\sum_{n\ge1}\chi(n)\mathbf1_{(n,N)=1}z^n,\qquad
 G(v)=\sum_{n\ge1}\chi(n)e^{-vn}.
\]
The centered reading \(C=F_N(u)-G(u)-\chi(N)G(Nu)\) has the sign of \(\chi(p)\) and \(|C|\ge1/(18\sqrt6)\). This strengthens the inverse-logarithmic contrast in the [real-argument comparison](a-size-weighted-two-prime-reading.md#an-analytic-comparison-for-factors-a-constant-ratio-apart). The original series and the finite Fourier expansion of its coefficients each give an explicit unbiased estimator for \(C\) using just \(N\). Adding back the two public terms yields an unbiased estimate of \(F_N(u)\). Each estimator has variance \(\Theta(\sqrt N)\).

## The signal

Summing one period gives \(G(v)=\sinh(v)/\cosh(2v)\). Inclusion and exclusion then give
\[
 C=\chi(p)\,[G(qu)-G(pu)] .
\]
For \(0\le v\le\sqrt2/4\) one has \(\sinh(v)<1/2\), so
\[
 G'(v)=\frac{\cosh(v)(1-2\sinh^2 v)}{(1+2\sinh^2 v)^2}\ge2/9.
\]
Both prime arguments lie in this interval. Also, \((q-p)/\sqrt N\ge1/\sqrt6\). The mean value theorem proves the claimed sign and constant. Deciding it from this reading only needs fixed absolute accuracy.

## Sampling the original series

Draw \(n\ge1\) with probability \((e^u-1)e^{-un}\). Let \(m=0,1,2\) according as \((n,N)=1\), \(1<(n,N)<N\), or \(N\mid n\). Then \(X=-\chi(n)m/(e^u-1)\) has mean \(C\).

Since \(m=\mathbf1_{p\mid n}+\mathbf1_{q\mid n}\) and \(\chi^2\) is the odd-integer indicator, summation over odd multiples gives
\[
 \mathbb E X^2
 =\frac{\operatorname{csch}(pu)+\operatorname{csch}(qu)+2\operatorname{csch}(Nu)}
 {2(e^u-1)}=\Theta(\sqrt N).
\]
Here \(\Pr(X\ne0)=\Theta(1/\sqrt N)\), by the same geometric sums. The ordinary average of \(o(\sqrt N)\) draws returns zero with probability tending to one. With \(O(\sqrt N)\) draws, Chebyshev's inequality gives error smaller than half the displayed signal bound with constant high probability.

To price the draw, put \(L=\lceil4\sqrt N\rceil\) and write \(n-1=Lb+j\). Draw \(b\) by continuing with probability \(e^{-uL}\), and independently accept a uniform \(0\le j<L\) with probability \(e^{-uj}\), retrying the latter proposal on rejection. The joint law is proportional to \(z^{Lb+j}\). Both loops have constant expected length. Uniform integers, gcds and comparison of fresh uniform bits to certified exponential enclosures have expected \(\operatorname{poly}(\log N)\) bit cost.

## Sampling the Fourier expression

Put \(D=8N\) and \(K(a)=\sinh(u)/(\cosh(u)-\cos(2\pi a/D))\) for \(a\bmod D\). This is the Poisson kernel with expansion \(\sum_{n\in\mathbb Z}z^{|n|}e^{2\pi ian/D}\). With the DFT normalized by \(1/D\), the transform of the even function \(\eta(n)=\chi(n)\mathbf1_{(n,N)=1}\) is
\[
 \widehat\eta(a)=\frac{\chi(N)\chi(a)c_N(a)}{\sqrt8\,N},\qquad
 c_N(a)=1-p\mathbf1_{p\mid a}-q\mathbf1_{q\mid a}+N\mathbf1_{N\mid a}.
\]
Indeed CRT separates the eight-term character sum, whose primitive Gauss sum is \(\sqrt8\), and the Ramanujan sum on the units modulo \(N\). The finite Fourier conventions for these two sums are standard. [NIST DLMF §27.10](https://dlmf.nist.gov/27.10)

Evenness and \(\eta(0)=0\) give \(F_N=\tfrac12\sum_a\widehat\eta(a)K(a)\). For every integer \(k\ge1\), summing the Poisson expansion against \(\chi(a)\) on the \(8k\)-point grid gives \(2\sqrt8\,k\,G(ku)\). Applying this identity to the constant and \(N\mathbf1_{N\mid a}\) terms of \(c_N\) gives precisely the two public terms removed in \(C\).

Let \(Z=\sum_a K(a)=D\coth(Du/2)\). Draw \(a\) with probability \(K(a)/Z\) and draw \(B\) independently and uniformly modulo \(N\). An unbiased estimator for \(C\) is
\[
 Y=-\frac{\chi(N)Z}{2\sqrt8\,N}\,
       \chi(a)(a,N)\mathbf1_{1<(a,N)<N}
   -G(u)\left(\frac1N+\mathbf1_{(B,N)>1}\right).
\]
In particular, evaluating the contribution from \(N\mid a\) can be done in expectation. The two middle terms of \(c_N\) on those frequencies contribute \(-(p+q)G(u)/N\) in total. Exactly \(p+q-1\) residues \(B\bmod N\), including zero, have gcd greater than one. This proves the correction formula without supplying \(\varphi(N)\).

Write \(A=Du/2=\sqrt N\). For odd \(d\mid N\), Poisson summation on the subgrid gives
\[
 \Pr(d\mid a)=\frac{\coth(A/d)}{d\,\coth A},\qquad
 \Pr(d\mid a,\ a\ \mathrm{odd})=\frac{\tanh(A/(2d))}{2d\,\coth A}.
\]
The second formula subtracts the \(2d\)-multiple subgrid. Taking the \(p,q\) terms and subtracting twice the \(N\) term gives probability \(\Theta(N^{-1/2})\) for an odd frequency with a proper gcd. The first term of \(Y\) has magnitude \(\Theta(\sqrt N)\) there and vanishes elsewhere. Its mean is bounded by the signal formula and the bounded correction. Independence of \(B\) now gives \(\operatorname{Var}(Y)=\Theta(\sqrt N)\). Thus the literal Fourier average also needs order \(\sqrt N\) draws for fixed accuracy below the signal. With \(o(\sqrt N)\) draws the first term vanishes throughout with probability tending to one, and the second has magnitude \(O(N^{-1/2})\) on every draw.

The Fourier proposal has expected polynomial-logarithmic bit cost. Let \(T=\lceil\sqrt N\rceil\), \(\rho=\min(a,D-a)\), and use shells \(\rho<T\) and \(2^{j-1}T\le\rho<2^jT\) for \(j\ge1\). On shell \(j\), \(K(a)\le16T/4^j\), using \(j=0\) on the first shell. For that shell use \(K\le4/u\). On the others use \(\cosh u-\cos(2\pi a/D)\ge8\rho^2/D^2\) and \(\sinh u\le2u\). The sum of these rational upper bounds over all positions is \(O(T^2)=O(N)\), and \(Z\ge D\). Choose a shell by its envelope mass, choose a uniform position inside it and accept by the ratio to its bound. This gives the exact law after a constant expected number of attempts. The denominator in \(K\) is at least \(u^2/2\), so \(O(\log N)\) guard bits suffice beyond the requested comparison precision. Lazy uniform-bit comparison has an exponentially decreasing precision tail. The real scale factors in \(X,Y\) can be carried symbolically or evaluated to fixed absolute error per observation with \(O(\log N)\) precision bits.

The exponential cutoff makes the sign visible at constant precision for this whole balanced subfamily. Fourier inversion also pays for the full-modulus correction. The remaining constant-sized contribution in both evaluation procedures comes from rare indices, and neither reaches the \(L_N[1/4,O(1)]\) target. The variance and sample bounds concern these two specified averages.
