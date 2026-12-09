# Complete chord certificates on balanced factor gaps

Let \(X=\sqrt N\), fix \(0<A<B<\infty\), and consider every integer gap \(d=y-x\) in \([AX,BX]\) on the proper cap \(2\le x<y<N,\ xy\ge N\). All estimates below are for large \(N\), with constants allowed to depend on the fixed band. A chord test on a positive interval \([a,b]\) asks whether an integer word satisfies
\[
 0\le xy-N\le N(d/a-1)(1-d/b).                              \tag{1}
\]
The right side is nonnegative only for \(d\in[a,b]\). This test is the comparison of \(\min(4xy/d+4Nd/(ab))\) with \(4N(1/a+1/b)\). An empty test excludes all true gaps in the interval. A point with both inequalities strict obstructs even the version that would exclude only its open interior. For fixed \(d\), narrowing \([a,b]\) around it can only decrease the right side. [Symmetric derivative and secant support values](secant-search-from-symmetric-product-derivatives.md)

A **complete certificate** covers every gap in the band by empty chord intervals or individually checked integer gaps, allowing overlap and adaptive real endpoints. It may record true factors separately. Its minimum size is \(\Theta(X^{2/3})=\Theta(N^{1/3})\) for every \(N\). The upper construction takes \(O(X^{2/3}\operatorname{poly}(\log N))\) bit work for fixed rational band constants. A single interval can nevertheless certify \(\asymp X^{1/2}\) consecutive gaps on a positive fraction of balanced semiprimes in a band specified below. These statements concern complete exclusion by (1). A factor search may stop at its first witness or use other certificates.

## Obstructions from rounded integer words

Put
\[
 f(d)=\frac{\sqrt{d^2+4N}-d}{2},\qquad
 f''(d)=\frac{2N}{(d^2+4N)^{3/2}}\asymp X^{-1}.
\]
At \(x=f(d)+u\), the product error is \(u\sqrt{d^2+4N}+u^2\). All constructions at gaps in the band with \(0\le u=o(X)\) produce proper words since \(f(d)\) and \(f(d)+d\) are comparable to \(X\).

First clip a tested interval to the band. If its clipped width exceeds \(C\sqrt X\), choose an integer \(d\) nearest its midpoint and \(x=\lceil f(d)\rceil+1\). Here \(0<u\le2\), the product error is positive and \(O(X)\), and the chord allowance is bounded below by a constant times the square of the clipped width. A sufficiently large \(C\) gives a strict false obstruction to the clipped and original tests.

For the complete-cover lower bound we prove a result allowing variable modular guards. Each test may also impose \(xy\equiv N\pmod M\) for any chosen \(1\le M\le M_*\), with \(M_*=o(X)\). In fact the obstruction can be placed in any single prescribed pair class \(x\equiv r_x,\ y\equiv r_y\pmod M\) satisfying \(r_xr_y\equiv N\pmod M\). For the full modular guard one can take \(r_x=1,r_y=N\bmod M\), even when \(M\) and \(N\) have common factors. Put \(Q=\lfloor(X/M_*)^{1/3}\rfloor\), so \(Q\) grows and \(Q^3\asymp X/M_*\).

Call an integer gap \(d_0\) good if \(\|q f'(d_0)\|>1/Q\) for all \(1\le q<\eta Q\), where \(\|\cdot\|\) is distance to the nearest integer. With sufficiently small fixed \(\eta>0\), there are \(\gg X\) good gaps, independently of all later choices of \(M\) and classes. Indeed the slope ranges over a bounded interval. For each \(q\) exclude \(O(q)\) intervals of radius \(1/(qQ)\) around rationals with denominator \(q\). Their total length over the stated denominators is \(O(\eta)\). Their inverse images under \(f'\) have total length \(O(\eta X)\) and counting integer endpoints adds \(O(Q^2)=o(X)\).

At any good \(d_0\), Dirichlet approximation followed by reduction gives coprime \(p,q\) with \(\eta Q\le q\le Q\) and \(|f'(d_0)-p/q|\le1/(qQ)\). Suppose a clipped interval containing \(d_0\) has width at least \(K M_*Q\), with \(K\) a sufficiently large band constant. Move from \(d_0\) toward its farther endpoint by less than \(M\) to an integer \(d_1\equiv r_y-r_x\pmod M\), allowing zero movement. Test \(d=d_1\pm Mk\) in that same direction for \(Q\le k<Q+q\). Taylor expansion at \(d_0\) gives
\[
  (f(d)-r_x)/M=c_0\ \pm pk/q+O_\eta(1/Q).
\]
Here \(c_0=(f(d_0)+f'(d_0)(d_1-d_0)-r_x)/M\). The slope error is \(O_\eta(1/Q)\) and the curvature error is \(O(MQ^2/X)=O(1/Q)\). Across \(q\) consecutive \(k\) the predicted phases make a translated \(1/q\)-grid modulo one. Choose a phase below its next integer by between \((C+1)/Q\) and \((C+1+2/\eta)/Q\), where \(C/Q\) bounds the Taylor error. This choice exists for large \(Q\) and the perturbed phase stays strictly below that integer.

Thus \(x=r_x+M\lceil(f(d)-r_x)/M\rceil\) has \(0<x-f(d)=O_\eta(M/Q)=o(X)\), and \(y=x+d\) has the prescribed second residue. Its positive product error is \(O_\eta(XM/Q)\). The distance to the endpoint behind the motion is at least \(MQ\), and that to the farther endpoint is at least \((K/2-3)M_*Q\). Since \(N/(ab)\) is bounded below on the clipped band and \(M_*Q^3\asymp X\), the allowance strictly exceeds this error for large enough \(K\). Monotonicity transfers the obstruction to the original interval.

Consequently every empty interval meeting a good gap has clipped width \(O(M_*Q)\), even if the tests choose different moduli, endpoints or compatible classes after examining \(N\) and prior answers. Covering the good gaps costs \(\Omega(X/(M_*Q))=\Omega((X/M_*)^{2/3})\) intervals or singleton checks. Omitting actual true gaps costs at most \(\tau(N)=O(N^{1/4})=o(X)\) gaps, since \(e+1\le p^{e/4}\) at primes \(p\ge16\) and the finitely many smaller primes have bounded suprema of \((e+1)p^{-e/4}\). With \(M_*=1\) this is the asserted unguarded lower bound. With \(M_*\le\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) it still gives \(N^{1/3-o(1)}\). An empty test of a single class certifies only that class. Using it to exclude an entire gap interval requires coverage of every relevant class or independent evidence that all relevant true words satisfy the chosen guard. The lower count prices a cover of the stated physical band. Other deductions about gaps or residues have separate costs.

## Constructing the unguarded certificate

In this section use \(Q=\lfloor X^{1/3}\rfloor\). Partition the integer gaps into disjoint panels of at most \(Q\) consecutive gaps, with their first and last integers as endpoints. Each site satisfying its own panel's (1) has \(0\le xy-N=O(Q^2)\), hence \(0\le x-f(d)\le C_0/Q\). For large \(N\) there is at most one such \(x\) at a given \(d\).

For \(m=\lfloor Q/(4(C_0+1))\rfloor\) the nonnegative Fejér kernel \(m^{-1}|\sum_{0\le k<m}e(kt)|^2\), with \(e(t)=\exp(2\pi i t)\), is bounded below by a constant times \(m\) on \(\|t\|\le C_0/Q\). This follows from the sine quotient, including its value at zero. Its Fourier coefficients have magnitude at most one. The second derivative test applied to \(k f\) gives
\[
 \left|\sum_{AX\le d\le BX}e(k f(d))\right|
  \ll \sqrt{kX}+\sqrt{X/k}\qquad(1\le k<m),
\]
because \(|(k f)''|\asymp k/X\). Summing the kernel over the integer gaps gives at most
\[
 O\left(X/m+m^{-1}\sum_{1\le k<m}(\sqrt{kX}+\sqrt{X/k})\right)
 =O(X^{2/3})
\]
sites satisfying their respective panel chords, after dividing the kernel sum by its lower bound on that arc. The exponential sums here bound the number of records. The algorithm obtains the actual records by quadratic inequalities. [Graham and Kolesnik, *Van der Corput’s Method of Exponential Sums*, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

For a panel of width \(w\), midpoint \(D\), and reduced rational \(p/q\), every obstruction lies on a line \(qx-pd=m_0\). Taylor expansion and the chord allowance put \(m_0\) within \(O(w|qf'(D)-p|+qw^2/X)\) of \(qf(D)-pD\). For \(w\le Q\), approximate \(f'(D)\) rationally to \(1/(4Q^2)\) and use the last continued-fraction convergent of denominator at most \(Q\) (use the rational itself if available). This gives \(1\le q\le Q\) and \(|qf'(D)-p|\le2/Q\). Only \(O(1)\) integer levels can occur. Square-root interval arithmetic encloses their range using \(O(\log N)\) bits, with fixed conservative band bounds from the displayed formula for \(f''\). For example \(x-f(d)\le w^2/(8 A^2 X)\) since the chord is at most \(w^2/(4A^2)\). Rounding the tangent-level endpoints outwards by one is harmless.

On one such line, integrality requires \(pd\equiv-m_0\pmod q\). The allowed class is found by Euclid, with \(q=1\) unrestricted. Substitute \(x=(pd+m_0)/q,\ y=x+d\). The range constraints, both inequalities in (1), and the panel endpoints give polynomials of degree at most two in the progression index after clearing positive denominators. Their exact integer sign intervals can be found by monotone binary searches or quadratic root isolation, including constant, linear and singleton cases. Thus all obstruction sites are represented by \(O(1)\) clipped progressions per panel, and can be enumerated in total \(O(X^{2/3}\operatorname{poly}(\log N))\) bit work. The same tangent calculation on a supplied wider panel pays the indicated number of levels plus one, which can be small near a rational slope. Solving \(xy=N\) on each line gives its true pairs directly because the hyperbola has no line component for \(N>0\).

Check each listed candidate gap as a singleton using \(d^2+4N=(x+y)^2\), the parity of \(x+y\) and the reconstructed proper operands. In each panel the intervening maximal integer runs contain no site satisfying that panel's chord. Their own narrower chords are therefore empty. The certificate has \(O(X^{2/3})\) items. The same \(O(1)\)-line construction verifies exact feasibility for each run. Alternatively a support oracle returning a minimizing word at every nonempty test permits removing its gap and recursing on the two disjoint sides. Nesting ensures that the number of splits is bounded by the same panel-site inventory. Boolean answers alone also allow ordinary binary subdivision, with an additional factor \(O(\log N)\) in this latter procedure.

## A long empty interval on actual prime products

Take any fixed band with \(1/\sqrt6\) in its interior. At the gap \(D=\sqrt{N/6}\) the real tangent has operand ratio \(3/2\) and \(f'(D)=-2/5\). For a centered interval of width \(w\), (1) forces the integer \(m_0=5x+2d=3x+2y\) into
\[
 2\sqrt{6N}\ \le\ m_0\ \le\ 2\sqrt{6N}+O(w^2/X).
\]
The lower bound follows from \(xy\ge N\). The upper uses the preceding tangent calculation with \(p=-2,q=5\). Rounding the interval endpoints inward preserves (1)'s exclusion. If \(\{2\sqrt{6N}\}\in[1/6,5/6]\), choosing \(w\) to be a sufficiently small constant times \(X^{1/2}\) leaves no integer \(m_0\). The whole interval is certified empty.

This condition holds for a positive fraction of prime pairs \(p,q\) in any two fixed disjoint positive-length scaled subintervals of \([R,2R)\). For \(N=pq\), consider \(S=\sum_{p,q}e(2\sqrt{6pq})\) over those primes. Cauchy–Schwarz in \(q\), followed by extending its squared-sum range to all integers of the second subinterval, gives a factor \(O(R)\) outside the expanded square. The diagonal inside is \(O(R^2)\). For \(p\ne p'\) at distance \(h\), the second derivative of \(2\sqrt6(\sqrt p-\sqrt{p'})\sqrt q\) in \(q\) has magnitude comparable to \(h/R^2\). The same second derivative theorem bounds the integer sum by \(O(\sqrt h+R/\sqrt h)=O(R/\sqrt h)\). There are \(O(R)\) pairs per distance, giving \(O(R^{5/2})\) for the total inside and \(S=O(R^{7/4})\). By the prime number theorem the number of pairs is \(\gg R^2/\log^2 R\). Their mean of \(\sin^2(\pi\,2\sqrt{6N})\) therefore tends to \(1/2\). Outside the indicated fractional-part interval it is at most \(1/4\), so a positive fraction lie inside. This proves sharpness of the single-interval width order on actual semiprimes, alongside the smaller characteristic width in the complete-cover bound. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)
