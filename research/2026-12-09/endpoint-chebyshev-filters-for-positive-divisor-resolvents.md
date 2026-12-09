# Chebyshev isolation at a positive divisor-resolvent anchor

Fix integers \(1\le r<q=2^e\), a positive rational \(v\ge q\), and an integer \(b\ge1\). For \(n=r+jq,\ j\ge0\), write \(a=v+r,\ t_n=a/(n+v)\), and \(\tau=a/(a+q)\). The first site has \(t_r=1\) and every later site has \(0<t_n\le\tau\). We study readings of \(F_3(w)=\sum_{n\equiv r(q),\,n\ge1}\sigma_1(n)/(n+w)^3\). At positive real part this third-order trace has a projected Bessel expansion with no affine calibration. [Third-order transform](simultaneous-additive-twists-of-broad-product-resolvents.md) · [Dyadic projection](one-dyadic-residue-of-broad-divisor-resolvents.md)

## Filter and acquisition

For the Chebyshev polynomial \(T_k\) let
\[
 P_k(t)=\frac{T_k(2t/\tau-1)}{T_k(2/\tau-1)},\qquad
 U_k=\sum_{\substack{n\equiv r(q)\\n\ge1}}\sigma_1(n)t_n^3P_k(t_n).
\]
Then \(P_k(1)=1\). On \([0,\tau]\), \(|P_k|\le 2e^{-2k\operatorname{asinh}\sqrt{q/a}}\), by the cosine formula on \([-1,1]\) and the hyperbolic cosine formula at \(1+2q/a\). Since \(\sum_n\sigma_1(n)n^{-3}=\zeta(2)\zeta(3)\),
\[
 |U_k-\sigma_1(r)|\le 2a^3\zeta(2)\zeta(3)e^{-2k\operatorname{asinh}\sqrt{q/a}} .
\]
For example one may choose \(k=\lceil (b\log2+3\log a+5)/(2\operatorname{asinh}\sqrt{q/a})\rceil\), or any certified integer between this value and two more. This makes the alias bound less than \(2^{-b-2}\). A value of \(U_k\) to error \(2^{-b-2}\) then suffices to recover the divisor sum by rounding. This construction uses the first positive representative of the progression.

The normalized moment of order \(j+3\) is
\[
  \sum_{n\equiv r(q)}\sigma_1(n)t_n^{j+3}
 =\frac{(-1)^j a^{j+3} F_3^{(j)}(v)}{j!\binom{j+2}{2}} .
\]
The coefficient absolute sum of \(P_k\) is at most \(10^k\). Indeed the zeros of \(T_k(2t/\tau-1)\) lie in \((0,\tau)\) so its coefficients alternate, and that sum before normalization equals \(T_k(1+2/\tau)\le T_k(5)\le10^k\). The denominator is at least one. Exact rational coefficients follow by recurrence with polynomial bit cost in the numerical \(k\) and the bit lengths of \(v,q,r\).

To acquire all derivatives, expand \(F_3(v+(v/2)z)\) at zero. On \(|z|\le3/2\) its modulus is at most \(\zeta(2)\zeta(3)\) since \(\Re w\ge v/4\). A discrete Fourier transform on the unit circle with \(m>k+C p\) equally spaced nodes gives all coefficients through degree \(k\) with error \(O(2^{-p})\), if its node errors are \(O(2^{-p})\). In each coefficient the alias terms start at degree at least \(m\) and have total modulus \(O((2/3)^m)\). One can sum the finite transform directly with extra \(O(\log m)\) bits. These coefficients need multiplication by at most \(a^3(2a/v)^k\le a^3 4^k\) to form the normalized moments. Taking
\[
 p=\left\lceil C'(k+b+\log(2a q)+\log(2k))\right\rceil
\]
with a sufficiently large absolute constant pays for these factors and the signed polynomial sum. Rational approximations to the complex nodes suffice, since \(|F'_3(w)|\le3\zeta(2)\zeta(3)\) for \(\Re w>0\).

At each node \(\Re\sqrt{w}\ge\sqrt{v/2}\). In the projected third-order formula a dual index \(n\) at conductor \(d\mid q\) thus has exponential decay at least \(\exp(-c\sqrt{nv}/d)\) in its Bessel term, up to polynomial prefactors. Use the existing absolute-tail cutoff \(M_d=\lceil C''(1+d^2/v)p^2\rceil\). The remaining factors, including the integer weights, can be evaluated at the displayed precision with logarithmic guards as in the cited transform. Complete dyadic Kloosterman sums handle each retained frequency in polynomial bit work. A single divisor sieve serves all nodes and conductors. The work is
\[
 (1+q^2/v)\operatorname{poly}(k,b,\log(2aq),\operatorname{bits}(v)).
\]
In the explicit inventory the conductor-\(q\) cutoff itself contains \(q^2p^2/v\). The prescribed \(k\) grows at least as \(c\sqrt{a/q}(b+\log a)\), since \(\operatorname{asinh} x\le x\). Thus this prescription retains an order-\(q(b+\log a)^2\) contribution even when \(v\) is large. At \(v=q\) it gives a deterministic \(q\operatorname{poly}(b,\log(2q))\) construction. Splitting the heat integral gives a different bound in the regime \(v\le q\). [Split-integral acquisition](positive-anchor-divisor-moments-on-one-progression.md)

## Exact representation by real heat times

There is a representation-specific explanation for precision loss at large \(v\). Assume \(a\ge64q,\ k\ge1\). Suppose a complex measure \(\mu\) on \(s\ge0\), of finite weighted variation \(V=\int e^{-rs}|d\mu(s)|\), represents \(t_n^3P_k(t_n)\) by \(\int e^{-ns}\,d\mu(s)\) at every \(n=r+jq,\ j\ge0\). Then
\[
 V\ \ge\ 2^{-5/2} e^{-k/4}
       [(1+\sqrt2)^k-(1+\sqrt2)^{-k}].
\]
For the proof, if \(P_k(t)=\sum_{\ell=0}^k p_\ell t^\ell\), a canonical representing density is
\[
 d\mu_0(s)=\sum_{\ell=0}^k
 \frac{p_\ell a^{\ell+3}}{(\ell+2)!}e^{-vs}s^{\ell+2}\,ds.
\]
Both weighted measures pushed forward by \(x=e^{-qs}\) to \([0,1]\) have identical polynomial moments. Polynomials are uniformly dense on this interval, hence the two finite complex measures agree. Each gives zero mass to \(x=0\). Integrating the bounded function \(x^{ia/q}\) therefore identifies the two transforms at \(n=r+ia\). Here \(t_n=(1-i)/2\) and \(z=2t_n/\tau-1=q/a-i(1+q/a)\) has \(|\Im z|\ge1\). Write \(z=(w+w^{-1})/2\) with \(|w|\ge1\). Then \((|w|-|w|^{-1})/2\ge1\), so \(|w|\ge1+\sqrt2\) and \(|T_k(z)|\ge(|w|^k-|w|^{-k})/2\). The normalizing denominator is at most \(e^{2k\operatorname{asinh}\sqrt{q/a}}\le e^{k/4}\). Since \(|t_n|^3=2^{-3/2}\), the claimed lower bound follows from \(|\int e^{-(r+ia)s}d\mu|\le V\).

Approximation changes this conclusion. One positive atom at \(s_0=2k\operatorname{asinh}\sqrt{q/a}/q\), with weighted variation one, gives responses \(e^{-(n-r)s_0}\) that agree at \(n=r\) and differ from this particular filter by at most \(3e^{-q s_0}\) on all later progression sites. Its separate arithmetic evaluation would have to be included in a cost bound. The exact variation estimate and the explicit Bessel inventory above address their respective implementations.
