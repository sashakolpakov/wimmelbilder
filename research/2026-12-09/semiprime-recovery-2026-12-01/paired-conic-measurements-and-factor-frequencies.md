# Paired conic measurements and factor-bearing frequencies

For \(N=pq\) with distinct odd primes, write \(\chi_p,\chi_q\) for the local quadratic characters extended by zero, and \(J(x)=(x/N)\) for the public Jacobi symbol. A signed sample below means a public random draw with a bounded, possibly negative output whose expectation is the specified average. Uniform draws include zero unless indicated. All algorithms can return a verified proper divisor as soon as a gcd finds one.

## Direct measurement of two local characters

Put \(R(x)=\#\{a\bmod N:a^2=x\}\), \(K(x)=1+J(x)\). The following identity holds at every residue, including nonunits:
\[
 F(x):=R(x)-K(x)=\chi_p(x)+\chi_q(x).
\]
For any publicly evaluable weight \(|w|\le1\), a bounded sample of \(\mathbb E_x F(x)w(x)\) uses independent uniform \(a,x\) and returns \(w(a^2)-K(x)w(x)\). This calculates a signed average without evaluating \(F\) at a specified \(x\).

More strongly, for **every requested displacement** \(h\), a proper factor or a bounded unbiased sample of
\[
 \mathbb E_x F(x)F(x+h)w(x)
 \tag{1}
\]
is available in expected polynomial bit work in \(\log N\), plus a constant number of weight evaluations. For a unit \(h\), the \(RR\) term is exactly
\[
 \mathbb E_{t\bmod N}\mathbf1_{(t,N)=1}
     w\left(\left(\frac{h/t-t}{2}\right)^2\right).
\]
Indeed \(c^2-a^2=h\) gives the unique unit \(t=c-a\), and conversely \(c=(h/t+t)/2\). Count a rejected draw as zero. At \(h=0\), draw \(a\) uniformly and use \(R(a^2)w(a^2)\). Here \(R(a^2)\) is \(4,2,1\) according as \((a,N)\) is \(1\), a proper divisor, or \(N\). At any other nonunit \(h\) its gcd already gives a factor.

For the two subtracted cross terms use \(K(a^2+h)w(a^2)\) and \(K(a^2-h)w(a^2-h)\) with uniform \(a\). For the last term use \(K(x)K(x+h)w(x)\) at uniform \(x\). The sum of these samples with the appropriate signs has absolute value at most 12. Thus additive error \(\epsilon\) with failure probability \(\delta\) costs \(O(\epsilon^{-2}\log(2/\delta))\) draws. The displacement and weight can be chosen from earlier observations. The same calculation on nonunit \(h\) is unnecessary once a factor has been returned. The hyperbola parametrization itself is old. [Earlier conic sampler](alpha-priority-2026-12-02/evidence/03c2c243d2c9-public-hyperbola-tag-source.md)

## What a spectral reading would recover

Use \(\widehat F(k)=N^{-1}\sum_x F(x)\exp(-2\pi i kx/N)\). The prime Gauss sums and periodicity give exactly
\[
 |\widehat F(k)|^2=
 \begin{cases}
  1/p & q\mid k,\ k\ne0\bmod N,\\
  1/q & p\mid k,\ k\ne0\bmod N,\\
  0   & \text{otherwise}.
 \end{cases}
\]
For instance the first character is periodic modulo \(p\), and at \(k=qj\) its transform is the normalized prime Gauss sum at \(j\). The two supports are disjoint. Every draw from the normalized squared spectrum immediately gives a proper factor by gcd. The signed samples in (1) have a different law from a draw of that frequency. [Gauss-sum conventions](../round43_fourier_counts.md)

For a cyclic interval \(I\) of \(H\) frequencies let \(m_\ell(I)\) count its nonzero multiples of \(\ell\). Its energy is
\[
 E(I)=m_q(I)/p+m_p(I)/q
 =\frac HN(2-1/p-1/q)+O(1/p+1/q),
\]
uniformly over the start and width. This follows by counting an arithmetic progression in an interval and deleting zero if necessary. At the spacing of the prime multiples the mass of an individual occupied position on balanced inputs is of order \(N^{-1/2}\).

The public two-point interface does allow ordinary additive estimation of any such energy. Write \(C(h)=\mathbb E_xF(x)F(x+h)\), \(D_I(h)=\sum_{k\in I}\exp(2\pi i kh/N)\). Then \(E(I)=N^{-1}\sum_h D_I(h)C(h)\). Sample uniformly among the nonempty shells \(\{0\}\) and \(2^j\le\min(h,N-h)<2^{j+1}\), then uniformly inside the chosen shell. The geometric-sum bound \(|D_I(h)|\le\min(H,N/(2\min(h,N-h)))\) for \(h\ne0\) gives importance weight \(O(\log N)\), including the singleton. Each \(D_I(h)\) can be evaluated by a geometric series to the needed precision in polynomial bit work. Thus additive error \(\epsilon\) costs \(O(\epsilon^{-2}\log^2(2N)\log(2/\delta))\) samples, up to arithmetic and weight evaluation.

There is a simpler check on the information in the **unweighted** measurements. Prime character autocorrelation gives
\[
 C(h)=\mathbf1_{p\mid h}+\mathbf1_{q\mid h}-1/p-1/q .
\]
The first two indicators sum to \(0,1,2\) according to the public gcd. The constant contributes only at frequency zero. The new access in (1) is to arbitrary bounded weights as well. On balanced inputs the interval's deviation from the uniform mass bound is already much smaller than \(\exp[-O(Q_N)]\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Absolute estimates at that precision do not give the conditional frequencies needed for recursive sampling. No lower bound for other spectral decoders follows from this comparison.

## Actual root-consistent shift observations

For a fixed unit square \(y\), draw a uniform unit \(t\), set \(s=(t+y/t)/2\), and compute the sign \(\sigma=J(2t)\). At each prime \(\ell\mid N\), with a root \(r_\ell^2=y\), the local signed number of preimages of \(s\) is
\[
 \sum_{t:(t+y/t)/2=s}\chi_\ell(2t)
 =\chi_\ell(s+r_\ell)+\chi_\ell(s-r_\ell).
\]
If \(s^2-y\) is a nonzero square, the two terms agree by \(2t(s\pm r_\ell)=(t\pm r_\ell)^2\). With nonsquare discriminant they cancel. At \(s=\pm r_\ell\) there is one preimage and one nonzero character. Multiplication across primes gives the sum of the **four translates** \(J(s+r)\) for \(r^2=y\bmod N\). This spatial identity uses the same hyperbola as the prior Salié trace calculation. [Earlier Fourier trace](alpha-priority-2026-12-02/salie-source-continuation.md)

For labelled examples discard \(t\) unless \(t^2-y\) is a unit. Then \(\sigma=J(s+r)\) simultaneously for all four roots. For any false candidate \(d\), choose a prime \(\ell\) where \(d^2\ne y\). Its local agreement sign with zero allowed is \(\chi_\ell(t^2+2dt+y)\). Its sum over all \(t\) is \(-1\), as follows by completing the square and counting a hyperbola. Omitting \(0,\pm r_\ell\) makes the absolute normalized mean at most \(4/(\ell-3)\). By CRT the global probability of exact agreement is at most \((1+4/(\ell-3))/2\). After trial division through 17, puncturing costs constant expected work. Independence, a Chernoff bound and a union over \(N\) candidates show that \(O(\log N+\log(1/\delta))\) publicly generated samples isolate the four roots with a constant relative Hamming gap with probability \(1-\delta\). Exhaustive decoding would still visit \(N\) shifts.

## Coupled readings at two specified positions

Here is an explicit two-dimensional extension. Write
\[
 M(P,Q)=(\chi_p(P)+\chi_p(Q))(\chi_q(P)+\chi_q(Q)).
\]
Given a displacement \((D,E)\) with \((D,E,N)=1\), draw \(t,l\) independently and uniformly modulo \(N\). Form
\[
 P=(Dl^2-E)/(t^2-l^2),\qquad Q=Pt^2.
\]
Return zero unless \(t,l,t^2-l^2,P,P+D\) are units, testing each denominator before division. Otherwise output \(J(P)J(P+D)w(P,Q)\). On the unit locus, the conditions are precisely \(t^2=Q/P,\ l^2=(Q+E)/(P+D)\) and \(DQ-EP\) a unit. Each attainable pair has sixteen preimages, and there \(M(P,Q)M(P+D,Q+E)=16J(P)J(P+D)\). For a pair of unit coordinates whose ratio fails to be a square at a prime, the corresponding \(M\) vanishes. Therefore the sample estimates
\[
 \mathbb E_{P,Q}M(P,Q)M(P+D,Q+E)w(P,Q)
\]
with bias at most \(80(1/p+1/q)\) for \(|w|\le1\). The discarded base points lie on five lines over each prime, including \(DQ-EP=0\). The last form is nonzero locally by the displacement hypothesis. A proper common gcd yields a factor. At \(D=E=0\bmod N\), sample uniform \(P,t\) and output \(4w(P,Pt^2)\) on units and zero otherwise. Four preimages give the squared \(M\) weight with only the coordinate-line omissions. Trial division up to \(\lceil320/\epsilon\rceil\) pays for bias at precision \(\epsilon\) on all surviving inputs.

For \(D=E=h\) a unit, this chart has an additional exact interpretation. Write \(s=(P+Q)/2,\ b=(Q-P)/2,\ z=Pt,\ v=(P+h)l\). Then \(z^2=s^2-b^2\) and \(v^2=(s+h)^2-b^2\). Conditioned on the released \(s,z,v,b^2\) on acceptance, the privately generated \(b\) is exactly uniform on its four roots. Each choice gives a unique \(P,Q,t,l\) by the displayed formulas. The determinant condition reduces to \(2hb\) being a unit. Both public labels \(J(P),J(P+h)\) are invariant under changing the local signs of \(b\), since the respective coordinate ratios are local squares. Thus this actually generates two readings with the prescribed separation on one private example. It generates \(b^2\) as output, whereas the preceding one-point sampler accepts a supplied \(y\). None of the bounds gives a classical quarter-cost frequency sampler or a decoder locating a mixed root.
