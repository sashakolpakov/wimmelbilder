# Acquired high symmetric derivatives and endpoint reconstruction

Let \(N\ge4\), let \(E\ge2\) be a binary integer, and let \(\Omega=\{(x,y)\in\mathbb Z^2:2\le x,y<N,\ xy\ge N\}\). Both orientations are counted. Put \(s=x+y\), \(d=x-y\), and
\[
 G(t)=\sum_\Omega(4N)^E(s^2-td^2)^{-E},\qquad t\le1.
\]
There is a positive reconstruction using derivatives whose individual values are acquired. Its outer integral is still unacquired at the quarter budget. Here \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\); numerical powers of \(N\) do not meet \(\exp(O(Q_N))\).

## Acquired derivatives

For a nonnegative integer \(m\),
\[
 G^{(m)}(t)=(4N)^E(E)_m\sum_\Omega d^{2m}(s^2-td^2)^{-E-m}.       \tag{1}
\]
For rational \(t\le0\), every binary order \(m\) is acquired to ordinary relative tolerance \(\varepsilon\) by the convex-level algorithm. For \(0<t\le1\), every \(m\ge E\) is acquired. A real cone \(d^2\le r_*s^2\) more generally permits \(m\ge Et r_*\). Cost is polynomial in the domain description, binary lengths of \(N,E,m,t\), and \(1/\varepsilon\). Compact evaluation of \((4N)^E(E)_m\) is charged. Positive orders vanish on the diagonal; the two sign halves have equal mass on the full domain. This source does not give polynomial cost in \(\log(1/\varepsilon)\).

On one sign half put \(u=|d|>0\). A positive upper level has the form
\[
 s\le f(u)=\sqrt{tu^2+c u^{2m/(E+m)}}.
\]
On this boundary the sign of \(f''\) is opposite to the sign of \(ms^2-Etu^2\). The cone condition \(u/\sqrt{r_*}\le f(u)\) selects an interval, since \(f(u)/u\) decreases. The stated condition therefore gives a convex upper level after intersecting the convex word domain. For \(t\le0\), use the convex norm \(\sqrt{s^2+|t|u^2}\) bounded by the concave power \(c u^{m/(E+m)}\). The [symmetric-jet source](../summing-low-symmetric-product-jets-by-operand-sum.md) proves the interface and its separate fine-precision low-order line algorithm, using the [convex-level algorithm](../convex-levels-of-products-with-binary-powers.md).

## Two positive integrals

Write \(G_{\rm off}\) for the sum over \(d\ne0\). For every integer \(m\ge\max(E,2)\),
\[
 G_{\rm off}(1)=\frac1{(m-1)!}\int_0^\infty
       \delta^{m-1}G^{(m)}(1-\delta)\,d\delta,                 \tag{2}
\]
\[
 G'(1)=\frac1{(m-2)!}\int_0^\infty
       \delta^{m-2}G^{(m)}(1-\delta)\,d\delta.                 \tag{3}
\]
Every integrand query at positive rational \(\delta\) is acquired by (1). No low-order Taylor polynomial is left unspecified.

Fix an off-diagonal word and put \(A=4xy\), \(B=d^2\), \(v=A/B\), and \(W=(N/(xy))^E\). Its derivative in (1) is
\[
 W(E)_m v^{-m}(1+\delta/v)^{-E-m}.
\]
The substitution \(\delta=vu\) leaves the beta integral \(B(m,E)\) in (2), giving \(W\). In (3) it leaves \(B(m-1,E+1)\), giving \(EW/v\), exactly the word's first derivative at one. All terms are nonnegative, and the word set is finite. The diagonal contributes the paid one-dimensional positive power sum
\[
 G_{\rm diag}(1)=\sum_{\max(2,\lceil\sqrt N\rceil)\le x<N}(N/x^2)^E
\]
to \(G(1)\), and zero to \(G'(1)\).

Take \(m=E\) and \(z=\log\delta\). The per-word measure in (2) becomes
\[
 W k_E(z-\log v)\,dz,\qquad
 k_E(a)=\frac{\Gamma(2E)}{\Gamma(E)^2}[2\cosh(a/2)]^{-2E}.       \tag{4}
\]
This is exactly the normalized beta-logit kernel from the [beta-mixture construction](beta-mixture-of-convex-affine-queries.md), with centers now \(\log(4xy/d^2)\). Since \(4/N\le v\le4N^2\), their range has length \(O(\log N)\). The width remains of order \(E^{-1/2}\).

In (3), the word has mass \(EW/v\) and centered log kernel
\[
 \widetilde k_E(a)=\frac{E-1}{E}e^{-a}k_E(a),                  \tag{5}
\]
the log-density of a \(\operatorname{BetaPrime}(E-1,E+1)\) variable. Its mode is \(\log((E-1)/(E+1))\). Using \(\|k_E\|_\infty\le\sqrt E\), its maximum is at most \(3\sqrt E\), hence its total variation is at most \(6\sqrt E\). Its two tails beyond distance \(A\ge4\) have total at most \(C e^{-A/2}\), uniformly in \(E\ge2\). For \(E\ge3\), multiply \(k_E(a)\le\sqrt E e^{-E|a|/2}\) by \(e^{|a|}\) and integrate. For \(E=2\), use \(3e^a/(1+e^a)^4\).

The existing positive quadrature proof thus gives both integrals with
\[
 O\!\left(\frac{\sqrt E}{\varepsilon}
       (\log N+\log(1/\varepsilon)+1)\right)
\]
integrand calls. Relative call accuracy, compact scales and summation are charged. Rational approximations to \(e^z\) suffice: the log derivative of each kernel integrand is \(O(E)\), so polynomially many bits in \(\log E+\log(1/\varepsilon)\) control node perturbations. This is an actual numerical-\(\sqrt E\) baseline, not a quarter-cost outer integrator. The [linear symmetric-grade receiver](one-linear-moment-of-symmetric-grades-and-factorization.md) explains why sufficiently accurate acquisition of \(N[G(1)+2G'(1)/E]\) gives complete factoring.

## An actual failure of global quasiconcavity

The positive mixture in (4) need not have convex upper levels, even on actual inputs. Let \(N\ge45\) be odd and divisible by 15. The smaller true divisor addresses 3 and 5 are consecutive. Their centers satisfy
\[
 v_x=\frac{4Nx^2}{(N-x^2)^2},\qquad
 2\log(5/3)<\Delta=\log(v_5/v_3)\le\log9.
\]
Every other true center lies outside the interval between them: the center increases with the smaller operand on \((0,\sqrt N)\), and a square pair is diagonal and absent. At \(z_i=\log v_i\), the log-coordinate density in (2) is at least \(k_E(0)\). At \(z_*=(z_3+z_5)/2\), its value is at most
\[
 N^2 k_E(0)
 \left\{\cosh(\Delta/4)^{-2E}
       +\left(\frac N{N+1}\right)^E\right\}.                 \tag{6}
\]
The first term bounds all true words, and the second all false words. For \(E\ge C N\log N\) with an absolute sufficiently large \(C\), (6) is below \(k_E(0)/4\). Thus the actual log-coordinate integrand is neither quasiconcave nor logconcave. The density in \(\delta\) divides this by \(e^{z_*}\). Since \(v_5/v_3\le9\), its value at the intermediate geometric mean is also below both endpoint values. It too fails quasiconcavity. This only rejects a global shape premise for this transform; no lower bound for a signed or joint integrator follows.

## Low-order signal away from one

Suppose \(N=pq\) for distinct odd primes and \(q/p\) belongs to a fixed compact subinterval of \((1,\infty)\). Write \(\lambda=(p-q)^2/N\), bounded above and away from zero. Take the public reference
\[
 s_0=\lceil2\sqrt N\rceil+2,\quad
 d_0=\max\{d\ge0:d\equiv s_0\pmod2,\ d^2\le s_0^2-4N\},\quad
 n_0=(s_0^2-d_0^2)/4.
\]
For \(N\ge64\) this is a proper off-diagonal word, and consecutive-square estimates give
\[
 2\sqrt N\le d_0^2\le16\sqrt N,\qquad
 0\le n_0-N\le5N^{1/4}.
\]
For \(\delta=1-t>0\), a true word has denominator \(4N+\lambda N\delta\), while the reference has denominator \(4n_0+d_0^2\delta\). Put \(c_\lambda=\log(1+\lambda/4)>0\). On \(0<\delta\le1\), the true weight is at most \(e^{-c_\lambda E\delta}\), and the reference weight is at least
\[
 \exp\{-E(4\delta/\sqrt N+5N^{-3/4})\}.
\]
For sufficiently large \(N\), if \(20c_\lambda^{-1}N^{-3/4}\le\delta_0\le1\), their ratio at \(\delta_0\) is at most \(e^{-c_\lambda E\delta_0/2}\). The ratio remains no larger for every \(\delta\ge\delta_0\), including negative \(t\): the quotient
\[
 (4n_0+d_0^2\delta)/(4N+\lambda N\delta)
\]
strictly decreases because \(d_0^2<\lambda N\). For the first derivative, its ratio acquires a factor \(\lambda N/d_0^2=O(\sqrt N)\) and one additional power of that quotient. Hence the two true records contribute fractions at most
\[
 2e^{-c_\lambda E\delta_0/2},\qquad
 O(\sqrt N)e^{-c_\lambda E\delta_0/2}                         \tag{7}
\]
to \(G(t)\) and \(G'(t)\), uniformly for \(t\le1-\delta_0\). Nonnegative combinations inherit the larger fraction bound.

In the acquired low-order regime \(E=100N\operatorname{bitlen}(N)\) and \(\delta_0=N^{-1/4}\exp(-A Q_N)\) for fixed \(A\), (7) is \(\exp[-\Omega(N^{3/4}\log N\exp(-A Q_N))]\), up to a polynomial prefactor. It is much smaller than \(2^{-b}\) for \(b\le\exp(O(Q_N))\). This is a signal statement for these particular actual sums. If an oracle model permits deletion of the true atoms, the resulting positive measures admit common approximate answers at that tolerance. The deleted measure is not asserted to be another arithmetic input. With \(N\) available, this is not an arithmetic complexity lower bound. Signed reconstruction with separately paid accuracy and other input-dependent operations remain outside.

The comparison also holds for complex readings at their positive real-part scale. If \(z=t+iv\), then \(|s^2-zd^2|\ge s^2-td^2>0\) for \(t\le1\). For \(j=0,1\), removing the true atoms changes \(G^{(j)}(z)\) by at most the fraction in (7) times \(G^{(j)}(t)\), uniformly in \(v\). This concerns absolute error \(2^{-b}G^{(j)}(t)\), not relative error against a possibly cancelling complex total. It is conditional on acquiring the complex readings; the real source alone does not supply them.

## High-derivative signal at one

On \(2\le x<y<N\), remove the common positive scale in (1). At \(t=1\) the weight is proportional to
\[
 H_m(x,y)=\frac{(y-x)^{2m}}{(xy)^{E+m}}.
\]
For \(m\ge E\), it decreases in \(x\) and increases in \(y\), since
\[
 \partial_y\log H_m
 =\frac{(m-E)y+(E+m)x}{y(y-x)}\ge0,\qquad
 \partial_x\log H_m<0.
\]
The corner \((2,N-1)\) is legal. For \(x\ge3\),
\[
 \frac{H_m(x,y)}{H_m(2,N-1)}
 \le\left(\frac{N-1-x}{N-3}\right)^{2m}
       \left(\frac2x\right)^{E+m}
 \le(2/3)^{E+m}.
\]
Every true word of an odd composite has both operands at least three. Its total contribution to the full derivative is therefore at most \(2N^2(2/3)^{E+m}\) times the contribution of that known corner. This explains why ordinary relative readings at one can ignore those words. It does not invalidate the source or price the outer integrals.

All arguments here are symbolic. No arithmetic target run, simulated factor instance, or unpriced integral is used.
