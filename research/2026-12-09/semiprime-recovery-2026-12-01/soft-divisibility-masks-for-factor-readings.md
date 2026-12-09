# Soft divisibility masks for factor readings

Let \(N=pq\) with \(3<p<q<2p\), \(X=\lceil\sqrt N\rceil\), and \(n=\lceil\log_2N\rceil\). Fix a public integer \(L\ge5\) up to \(\exp(CQ_N)\), with fixed \(C\) and \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For each requested integer precision \(b\ge1\), construct a window and its corresponding function \(G_L(a)\) of a cyclic label. Every entry costs \(\operatorname{poly}(L,n,b)\) bit operations to absolute error \(2^{-b}\). For the desired factor reading
\[
 T(a)=2\cos(2\pi ap/U)+2\cos(2\pi aq/U)
\]
the uniform-label root mean square difference between \(G_L\) and \(T\) is \(O(\sqrt X\,\min(1,n/L))\). Here \(U\) is the least power of four greater than \(64X^2\). Small constant absolute error, as required by the balanced prefix decoder, remains open at the stated prices.

## Arithmetic and the Fourier estimate

Screen finitely many small inputs directly. Let \(V\) be the least power of two at least \(5X\), and let \(\mathcal P\) be the odd primes in \([L,2L]\). Enumerate them and test their gcds with \(N\), returning any proper factor. Write \(s=|\mathcal P|\), so \(s\gg L/\log L\) by the prime number theorem and a finite adjustment. Use the smooth plateau \(w\) from the two-array construction. Explicitly it is the indicator of \([-2X,2X]\) convolved with \(J\) independent uniform integer steps in \([-m,m]\), where \(m=\lfloor X/(4J)\rfloor\). One may use \(J=b+30(n+\lceil\log_2(2L)\rceil+2)\) throughout a comparison. Thus \(0\le w\le1\), it has support in \([-9X/4,9X/4]\), and it equals one on \([-7X/4,7X/4]\). [Two computable modular-hyperbola readings](matching-two-computable-modular-hyperbola-readings.md)

For an odd \(x\) in this support interval take the centered representative \(y_x\) of \(N/x\bmod V\). The support interval for \(y\) has length less than \(V\). Put
\[
 u_x=w(x)w(y_x),\qquad h_x=(xy_x-N)/V,\qquad
 B(h)=s^{-1}\sum_{\ell\in\mathcal P}\mathbf1_{\ell\mid h}.
\]
Then \(B(0)=1\). Whenever \(u_x>0\) and \(h_x\ne0\), one has \(|h_x|<2X\). The product of its distinct prime divisors from \(\mathcal P\) is at most \(|h_x|\), whence
\[
 0\le B(h_x)\le \eta=\min\left(1,\frac{\log(2X)}{s\log L}\right).
\]
Define \(e_U(t)=\exp(2\pi i t/U)\) and \(G_L(a)=\sum_x u_x B(h_x)e_U(ax)\). Simultaneous sign reversal makes this real. The \(h_x=0\) terms give exactly \(T\), since \(x=\pm p,\pm q\) have weight one and \(N\) lies outside the windows. The \(x\)'s are distinct modulo \(U\), and their number is at most \(6X\). Parseval on the uniform label gives
\[
 \mathbb E_a|G_L(a)-T(a)|^2
   =\sum_{x:h_x\ne0}u_x^2 B(h_x)^2\le6X\eta^2.
\]
Rounding the entries adds at most \(2^{-b}\) to the root mean square bound.

## Computing the filtered reading

With \(M_\ell=V\ell\), the condition \(\ell\mid h_x\) is precisely \(xy_x=N\bmod M_\ell\). Therefore \(G_L\) is the average of the \(s\) single-congruence readings with the same two windows and phase \(e_U(ax)\). For an integer label \(\alpha\), the normalized Fourier coefficients of the first periodized window on the \(M_\ell\)-grid are
\[
 \frac{D_{2X}(\theta)}{M_\ell}
 \left(\frac{D_m(\theta)}{2m+1}\right)^J,\quad
 \theta=\alpha/U-t/M_\ell,\qquad D_r(\theta)=\sum_{j=-r}^r e^{2\pi i j\theta}.
\]
Use \(\alpha=a\) for the first coordinate and \(0\) for the second. For \(X\ge8J\), retain circular mode distances up to \(8M_\ell J/X\) from \(\alpha M_\ell/U\). The discarded coefficient one-norm is at most \((4X+1)2^{-J}\), and the full one-norm is at most \(4X+1\). Thus the discarded contribution is at most \(2M_\ell(4X+1)^2 2^{-J}\). There are \(O((1+\ell J)^2)\) retained mode pairs. The completed sum factors by CRT into a dyadic Kloosterman sum and a sum modulo \(\ell\) with the usual inverse-unit twists. The former has the elementary prime-power evaluator in the linked proof, and the latter has at most \(\ell\) terms. Trigonometric rounding at \(b+O(n+\log L+\log(J+1))\) bits suffices, using exact lengths at zero denominator angles. If \(X<8J\), direct window tabulation and summation have polynomial cost in \(J\). These bounds establish the stated per-label price. The chosen \(J\) also permits rounding substantially finer than \(2^{-b}\) while holding this window fixed.

## An unbiased correction

Let \(M_x\le6X\) be the number of odd \(x\) in the support interval. Draw one of them uniformly and use the correction
\[
 G_L(a)-M_x u_x B(h_x)\mathbf1_{h_x\ne0}\cos(2\pi ax/U).
\]
Its expectation at every fixed label is \(T(a)\); its variance is at most \(M_x^2\eta^2\). This follows directly from the displayed formula and the bound on \(B\) on the positive-weight residual. The residual can use independent bounded unbiased draws for \(u_x\) and for the cosine with the same second-moment bound. Two sets of \(J\) integer steps implement \(u_x\) by the defining convolution, and comparison of a uniform random number with \((1+\cos(2\pi ax/U))/2\) implements the cosine.

For exact unbiasedness in the first term, compute a rational \(g\) with \(|g-G_L(a)|\le2^{-10n}\), using the same \(J\) and sufficiently many rounding bits. Draw \(t\) uniformly from \([g-1,g+1]\) and return \(g-1+2\mathbf1_{t\le G_L(a)}\). Outside the small certified uncertainty interval the comparison needs only fair bits. Inside that interval, of probability at most \(2^{-10n}\), refine the comparison using direct window tabulation and the finite sum for \(G_L(a)\). Rational window entries have \(O(J\log(2X+1))\) denominator bits, and full tabulation costs at most \(\operatorname{poly}(n,J,L)O(X^3)\). Subsequent trigonometric precision increases have geometrically decreasing probability under the uniform threshold. The expected price stays polynomial in \(n,L,b\). This independent rounding adds at most one to the variance. The resulting variance bound is \(O(1+N\min(1,n/L)^2)\), still too large to certify quarter-cost averaging to constant error.

## Cost of conditioning on one prime

For completeness, fix \(\ell\in\mathcal P\) after the gcd tests and put \(D_\ell=\sum_x u_x\mathbf1_{\ell\mid h_x}\). Uniformly for all sufficiently large inputs in this range, \(D_\ell\asymp X/\ell\). To see this, count solutions \(xy=N\bmod M_\ell\) in \(I^2\), first for the integers of \([0.8X,0.9X]\), then for all integers in the support interval. Both have \(|I|\asymp X\), and the first box has weight one. In each case Fourier completion gives
\[
 \frac{\varphi(M_\ell)|I|^2}{M_\ell^2}
       +O\!\left(\ell\sqrt V\,\log^2(2M_\ell)\right).
\]
Indeed the completed sums away from the origin have modulus at most \(O(\ell\sqrt{V\gcd(a,b,V)})\) by CRT, the trivial prime bound and dyadic stationary phase. For normalized interval coefficients the sum of their absolute values on nonzero multiples of each \(d\mid V\) is \(O(\log(2M_\ell)/d)\); the zero coefficient is at most one. Summing the weights \(\sqrt d\) over powers of two bounds the two axes as well as the terms with both frequencies nonzero. The error is \(o(X/\ell)\) since \(\ell^2\log^2(2M_\ell)=o(\sqrt X)\) uniformly in the stated range.

Uniform odd \(x\) proposals accepted with probability \(u_x\mathbf1_{\ell\mid h_x}\) sample this conditioned distribution exactly, in \(M_x/D_\ell=\Theta(\ell)\) expected proposals. Its genuine-pair probability is exactly \(4/D_\ell=\Theta(\ell/X)\). In particular, independently drawing until a genuine pair occurs uses \(\Theta(X)\) expected raw proposals. Equivalently the ideal output \(D_\ell\mathbf1_{h_x=0}\cos(2\pi ax/U)\) on a conditioned draw has mean \(T(a)\) and second moment at most \(4D_\ell\). The smaller second moment comes with the stated conditioning cost.
