# Which square lifts contribute a measurable factor harmonic?

Consider distinct odd primes \(p<q<2p\), \(N=pq\), and the public aperture \(A=2\lceil\sqrt N\rceil\). For all sufficiently large inputs \(2p\le A\le4p<N/2\). We work at the start zero. We can sum a portion of this aperture at any requested Fourier label in quarter-exponent work. For its unweighted power, the coefficients at nonzero lags sharing a factor with \(N\) tend uniformly to zero. The exact statements below delimit this partial reading. The [full smoothed reading](labeled-fejer-readings-for-semiprimes.md) averages over the start and has a different normalization.

## Exact enumeration across the square lifts

For \(0<s<N\), write \(s^2=mN+t\), \(0\le t<N\). Retain \(1\le t\le A\) whenever \(m=0\) or the squarefree part of \(m>0\) is at most \(U\). The quotient-zero contribution comprises \(s=c,t=c^2\), \(1\le c\le\lfloor\sqrt A\rfloor\). For each positive squarefree \(u\le\min(U,N-1)\) enumerate the primitive pairs
\[
  s_0^2-uN v_0^2=t_0,\qquad
  1\le s_0<N,\quad v_0\ge1,\quad 1\le t_0\le A .
\]
Each pair represents one family of points \(s=c s_0,\ t=c^2t_0\), with
\[
  1\le c\le L_i=\min\big(\lfloor(N-1)/s_0\rfloor,\lfloor\sqrt{A/t_0}\rfloor\big).
\]
Indeed \(m=u v^2\) uniquely, and division by \(c=\gcd(s,v)\) gives the primitive pair. Thus expanding all families visits each retained root exactly once, including all its occurrences at a repeated offset.

Put \(D=uN\). For \(V\le v_0<2V\), \(V\) dyadic,
\[
  0<s_0/v_0-\sqrt D
     =t_0/[v_0^2(s_0/v_0+\sqrt D)]\le 2/v_0^2 .
\]
When \(D\) is a square, the next square above \(Dv_0^2\) is at distance at least \(2\sqrt D+1>A\). Indeed \(\sqrt D\) is an integer at least \(\lceil\sqrt N\rceil\). Otherwise take consecutive convergents with denominators \(d\le V<d'\), using the last eligible denominator in case of a tie. If \(a/d\) is the first convergent of the pair, \(|d\sqrt D-a|<1/d'\), so the integer \(h=d s_0-a v_0\) satisfies \(|h|<4\). At \(h=0\) only \((a,d)\) is primitive. At each nonzero \(h\), the residue class \(a v_0=-h\bmod d\) is known and the ratio is \(a/d+h/(d v_0)\). Enclose the allowed slopes in a rational interval of width \(17/(8V^2)\) by rounding its lower endpoint down to the grid of step \(1/(8V^2)\). Each endpoint imposes a linear inequality on \(v_0\). Distinct denominators in this progression give distinct fractions, with spacing at least \(1/(4V^2)\). At most nine candidates remain. Check primitivity and all integer bounds directly. There are \(O(\log N)\) bins per \(u\), since \(v_0<N/\sqrt D\). An integer square root and the ordinary continued fraction of \(\sqrt D\) suffice, independently of the sizes of its partial quotients. Continued-fraction searches for quadratic residues using multipliers have a long history. [Earlier continued-fraction methods](https://math.dartmouth.edu/~carlp/PDF/implementation.pdf)

Write \(M\) for the number of families including the quotient-zero family, so \(M=O(1+U\log N)\). For any label \(0\le k<N\) the retained amplitude is
\[
   S(k)=\sum_{i=1}^M\sum_{c=1}^{L_i} e^{2\pi i k t_i c^2/N}.
\]
The exact integer enumeration and approximation of this amplitude to absolute error \(\epsilon\) take \((1+U)\operatorname{poly}(\log N,\log(2+1/\epsilon))\) bit operations for \(U\le N\). Apply Hiary's theorem to each one-dimensional sum at error \(\epsilon/M\), subtracting the initial term if needed. A triangular weight \(1-c^2t_i/A\) uses the degree-two moment as well. Its normalized moment coefficient \(L_i^2t_i/A\) is at most one. In particular \(U=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), is affordable. The [implementation](square_window_lifts.py) supplies the exact positive-quotient families. The quotient-zero family is explicit above. The numerical complexity statement invokes the published theta algorithm. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/2011/174-2/p03)

## Size of the signal at a factor lag

Let \(m(t)\) be the number of retained roots at offset \(t\), \(H=\sum_t m(t)\), and \(E=N^{-1}\sum_k |S(k)|^2=\sum_t m(t)^2\). There are at most four square roots at any offset by the Chinese remainder theorem, hence \(H\le E\le4H\). The bases \(t_i\) also have multiplicity at most four: their primitive roots \(s_0\) are distinct since \(s_0\) and its offset determine its quotient and its kernel. Ordering bases by size gives \(t_i\ge i/4\), whence
\[
   \lfloor\sqrt A\rfloor\le H=\sum_i L_i\le 4\sqrt{AM}.
\]
For \(P(k)=|S(k)|^2/E\) define \(\widehat P(h)=N^{-1}\sum_k P(k)e^{-2\pi i kh/N}\). We bound this coefficient for each \(h\ne0\bmod N\) with \(\gcd(h,N)>1\). An offset difference has magnitude \(<A<N/2\), so either the centered \(h\) is in this range or the coefficient is zero. Pick a prime \(\ell\mid(h,N)\). When the two offsets are divisible by \(\ell\), at most \(16\lfloor A/\ell\rfloor\) ordered root pairs occur at this fixed lag. For the other pairs fix two families with bases \(a,b\). Their equation is
\[
                       ax^2-by^2=h .
\]
Here \(x,y,a,b\) are units modulo \(\ell\). There are at most two possible ratios \(x/y\bmod\ell\). Within either class the determinant of two different solutions is a nonzero multiple of \(\ell\). Proportional positive solutions would give the same nonzero difference only at scale one. Scale the two axes by \(X=\sqrt{A/a}\), \(Y=\sqrt{A/b}\). The resulting vectors have norm at most \(\sqrt2\), so the sine of their angular separation is at least \(\ell/(2XY)\ge1/8\). The angles lie in the first quadrant. This gives at most 32 solutions per pair of families across the two classes. Consequently
\[
  |\widehat P(h)|\le
     \frac{32M^2+16\lfloor A/\ell\rfloor}{\lfloor\sqrt A\rfloor}
     \le N^{-1/4+o(1)}
       \quad \text{if }U=\exp(O(Q_N)).
\]
This is a bound on the Fourier coefficient of the *intensity as a function of the label* \(k\). It concerns the retained portion of the fixed-origin aperture. Neither the distribution obtained from all quotients nor the probability of other arithmetic tests is estimated here.

## Nonnegative weights on the families

Suppose family \(i\) is given constant weight \(w_i\ge0\) and the corresponding power is divided by its mean \(E_w>0\). The following sufficient condition has an explicit cost. If some choice of weights gives a coefficient at a proper-factor lag of magnitude at least \(\delta>0\), a deterministic search finds a factor in \(O((1+M)^3(1+1/\delta)\operatorname{poly}(\log N))\) bit operations after enumeration. The weights and lag need not be supplied.

First check the gcds of the base roots with \(N\). If these are units then all scale factors, at most \(\sqrt A<p\) for large inputs, are units too. Put \(T=\lceil64M/\delta\rceil\). Enumerate the offsets on every family of length less than \(T\). There are at most \(MT\) such records. For each of these known roots \(z\) and every family with base root \(s_i\), search \(1\le x\le L_i\) for a proper gcd with \(s_i x\pm z\). Indeed an offset difference divisible by \(\ell\) requires one of these two linear congruences modulo \(\ell\). A difference representing a nonzero centered lag cannot give gcd \(N\) in either congruence. Each search costs polynomial time by the univariate small-root theorem for an unknown divisor. Explicitly, for \(n=\lceil\log_2N\rceil\) take \(\beta=1/2-2/n\) for large inputs. Both primes exceed \(N^\beta\) and \(N^{\beta^2}\ge N^{1/4}/4\). Translate the linear polynomial to public intervals of length at most \(\lfloor N^{1/4}/8\rfloor\), making it monic using \(s_i^{-1}\bmod N\). A constant number of intervals covers \(L_i\le\sqrt A\le2N^{1/4}\). Verify gcds at returned integer roots. [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

If no factor was found, every contributing pair must come from two families of length at least \(T\). The numerator at each proper lag is at most \(32(\sum_{\rm long}w_i)^2\). Nonnegativity gives \(E_w\ge\sum_{\rm long}L_i w_i^2\). When the long weights vanish the numerator is zero. Otherwise Cauchy–Schwarz bounds the normalized coefficient by \(32M/T\le\delta/2\), proving the claim. Establishing that such weights exist on each remaining input is open.
