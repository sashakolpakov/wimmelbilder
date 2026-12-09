# Where the two factor cosines survive on small grids

Let \(N=pq\) with distinct primes \(p<q<2p\), \(n=\log(2N)\), and \(L=\lceil Dn\rceil\) for a fixed \(D\ge 1\). The following estimate is uniform over all odd primes \(\ell\le L\) and all grid labels \(z=v/\ell,\ 0\le v<\ell\). Write \(e(t)=\exp(2\pi i t)\), fix \(K=1024\), and set
\[
 C=\left\lfloor\sqrt{N/(K L n)}\right\rfloor,\qquad
 \mathcal A=\bigcup_{c\le C}\ \bigcup_{a\bmod c}^{*}
       \{a/c+h/N\bmod1:\ -1\le h\le1\}.
\]
For large \(N\), \(L<C<p\). The arcs are disjoint up to endpoints by the spacing of reduced fractions. Use the series with both indices at least two,
\[
 L^\circ(z,\tau)=\sum_{m,j\ge2}j\cos(2\pi jz)e(mj\tau).
\]
Then
\[
 \sup_{\ell,v}\left|\frac{e^{2\pi}}{\sqrt N}
 \int_{\mathcal A}e(-N\alpha)L^\circ(z,\alpha+i/N)\,d\alpha\right|
       \ll_D \frac{1}{\log N}.                                             \tag{1}
\]
Thus integration over the complementary set alone gives the full numerical coefficient reading up to \(O_D(1/\log N)\) at every label, on the same set of phases for all grids. In particular the complement retains the larger factor's discrete Fourier coefficient with magnitude at least \(1/2-O_D(1/\log N)\). This is a location and contrast estimate. Evaluating the complementary integral at quarter cost remains open. [Full reading and small-grid reconstruction](factor-cosine-contrast-across-factor-ratios.md)

### The pole at each rational phase

First use the series \(L^+(z,\tau)\) with \(m,j\ge1\). At \(a/c+h/N\), put \(J=c(h+i)/N\) and \(A\equiv-a^{-1}\bmod c\), taking the determinant-one transformation as usual also at \(c=1\). In the transformed cosecant formula each term away from the real axis has imaginary part of absolute value \(|k+\{-cz\}|N/[c^2(1+h^2)]\). The nonzero \(|k+\{-cz\}|\) are at least \(1/\ell\). Summing their exponentially decreasing contributions over \(k\), the reduced numerators and all \(c\le C\), including the normalization and integration in \(h\), costs in absolute value
\[
        O\!\left(\sqrt N\log(2C)e^{-\pi N/(2C^2L)}\right)=O(N^{-2}).
\]
Indeed \(|J|^{-2}/(N\sqrt N)\le\sqrt N/c^2\), and there are at most \(c\) numerators. The \(h\)-independent original cosecant term, or the corresponding Laurent constant for \(z=0\), integrates to zero because \(\int_{-1}^1e(-h)\,dh=0\). The quasi-period correction contributes \(O(C/\sqrt N)\) after the numerator sum, since \(\sum^*_{a}e(-Na/c)=\mu(c)\) for \(c\le C<p\). [Transformed formula and zero-label limit](elliptic-addresses-for-the-two-factor-cosines.md) · [Cosecant expansion](https://dlmf.nist.gov/23.8.E3)

Write \(H_2=\int_{-1}^1 e(-h)/(h+i)^2\,dh\). The remaining contribution to the integral with \(L^+\) is
\[
           -\frac{e^{2\pi}\sqrt N}{8}\,H_2
                     \sum_{c\le C}\frac{D_c(v)}{c^2}.                         \tag{2}
\]
For \(v=0\), the Laurent formula gives \(D_c(0)=\mu(c)/3\). For \(v\ne0\), \(D_c=0\) unless \(\ell\mid c\). At \(c=\ell m\), a square factor in \(c\) kills the numerator sum: translation by \(c/t\) for \(t^2\mid c\) preserves the unit condition and \(a\bmod\ell\), while multiplying the phase by \(e(-N/t)\ne1\). In the squarefree case CRT gives the following formula, which also covers the vanishing cases if one sets the right side to zero for \((m,\ell)>1\):
\[
 D_{\ell m}(v)=\mu(m)\sum_{x\bmod\ell}^{*}
            e_\ell(-N m^{-1}x)\csc^2(\pi v x^{-1}/\ell).                      \tag{3}
\]
Inverses in (3) are taken modulo \(\ell\). The cosecant is unchanged by reversing the sign of its argument. The other CRT factor is \(\mu(m)\) because \(N\) is a unit modulo \(m\).

### Completing the Möbius sum

Extend the right sides of these finite formulas to all positive integers as arithmetic functions \(\widetilde D_c(v)\). This deliberately uses \(\mu\) even beyond the range in which \(N\) is coprime to all denominators. For all labels,
\[
           \sum_{c\ge1}\frac{\widetilde D_c(v)}{c^2}
                   =\frac{2}{\pi^2}\cos(2\pi Nv/\ell).                       \tag{4}
\]
At zero this is \(1/(3\zeta(2))\). Otherwise use the partial fraction identity \(\pi^2\csc^2(\pi t)=\sum_{k\in\mathbb Z}(k+t)^{-2}\). In (3) it replaces \(\ell^{-2}\csc^2(\pi v x^{-1}/\ell)\) by \(\pi^{-2}\sum_{j\equiv vx^{-1}\,(\ell)}j^{-2}\). Put \(k=mj\). The phase becomes \(e_\ell(-Nv k^{-1})\), and the coefficient of \(1/k^2\) is \(\sum_{m\mid |k|}\mu(m)\). All sums are absolutely convergent, and only \(k=\pm1\) survive. [Trigonometric partial fractions](https://dlmf.nist.gov/4.22)

For each fixed \(B>0\) the classical Möbius progression estimate is \(\sum_{m\le x,\ m\equiv a\,(\ell)}\mu(m)\ll_B x/(\log x)^B\), uniformly here. Partial summation bounds the corresponding \(m^{-2}\) tail beyond \(X\) by \(O_B(1/[X(\log X)^B])\). In (3) the absolute value of the finite \(x\)-sum is \(O(\ell^2)\), by summing squared reciprocal distances on the grid. Splitting \(m\) into at most \(\ell\) classes and setting \(X=C/\ell\) therefore bounds the tail of (4), multiplied by \(\sqrt N\), by
\[
       O_{B,D}\!\left(\frac{\sqrt N}{C}\,
                     \ell^2 (\log(C/\ell))^{-B}\right)=O_D(n^{-2})
\]
on taking, for example, \(B=8\). At \(v=0\) the same conclusion follows from the modulus-one estimate at \(X=C\). These are asymptotic estimates. [Matomäki et al., equation (1.13), citing Iwaniec–Kowalski, Corollary 5.29](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18)

### Removing the two public divisors

Put \(P(y)=y/(1-y)^2\). The \(m=1\) series is \([P(e(\tau+z))+P(e(\tau-z))]/2\). In the first term the resonant rational center is \(-z\), in the second \(z\). Both lie in \(\mathcal A\); at \(v=0\) they coincide. At these centers
\[
   P(e((h+i)/N))=-\tfrac14\csc^2(\pi(h+i)/N)
        =-\frac{N^2}{4\pi^2(h+i)^2}+O(1).
\]
The two numerator phases average to \(\cos(2\pi Nz)\). Thus the leading resonant axis contribution equals \(-e^{2\pi}\sqrt N H_2\cos(2\pi Nz)/(4\pi^2)\), exactly (2) with the infinite completion (4). This cancellation uses the same finite interval in \(h\) on both sides.

On every remaining numerator, the sum of the absolute \(P\) terms for a fixed denominator is \(O(c^2\ell^2)\). At \(h=0\) the closest nonzero distance to a pole is at least \(1/(c\ell)\), further distances are spaced at \(1/c\), and the shift \(1/N\) is at most half the first distance for large \(N\). This includes the nonresonant numerator terms at \(c=1,\ell\). Their total normalized contribution is \(O(\ell^2 C^3/N^{3/2})=O_D(1/n)\). The \(j=1\) axis is \(\cos(2\pi z)e(\tau)/(1-e(\tau))\); its central term at \(c=1\) costs \(O(N^{-1/2})\), and its other terms sum to \(O(c\log(2c))\) per denominator before normalization. The overlap correction is bounded by one pointwise. These contributions and \(C/\sqrt N=O_D(1/n)\) prove (1).

The proof uses \(c<p\) to identify the finite numerator sums with the Möbius function. Extending the actual Ramanujan sums through multiples of \(p\) or \(q\) would retain arithmetic information about the factors. Equation (4) concerns the explicitly defined extension. The estimate applies to the stated union of arcs of width \(2/N\); it supplies no evaluation rule on its complement.
