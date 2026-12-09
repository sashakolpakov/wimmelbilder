# Simultaneous additive twists of broad product resolvents

Let \(N\ge2,\ q\ge1,\ b\ge1\) be integers, \(1\le h\le N\) rational, \(L=\operatorname{bitlen}N\), and \(e(t)=\exp(2\pi i t)\). All \(q\) finite sums
\[
 H_a=\sum_{1\le x,y\le N} e(axy/q)\,\frac{hx}{(xy-N)^2+h^2},
 \qquad 0\le a<q,
\]
can be computed deterministically to simultaneous absolute error \(2^{-b}\) in
\[
 O\!\left((q+1+q^2N/h^2)\operatorname{poly}
 (b,L,\log(2q),\operatorname{bits}(h))\right)
\]
bit operations. The same bound gives the nonnegative mass in every product residue \(r\bmod q\) by the normalized inverse DFT \(q^{-1}\sum_a e(-ar/q)H_a\). The normalization has row absolute sum one. In particular \(h\ge\sqrt{qN}\), when admissible, gives a cost linear in the output count up to the displayed polynomial. This extends the [untwisted broad-height evaluation](broad-height-product-resolvents-from-a-short-bessel-sum.md).

## The cusp and the regularized primitive

Use \(a/d\) for a reduced frequency, \(\bar a=a^{-1}\bmod d\), and \(A_a(u)=\sum_{n\ge1}\sigma_1(n)e(an/d)e^{-2\pi nu}\). At \(d=1\) both characters are trivial. Choose \(a\bar a-b_0d=1\). The associated modular transformation sends \(-\bar a/d+i/(d^2u)\) to \(a/d+iu\), with automorphy factor \(i/(du)\). Substituting \(E_2=1-24A\) in its weight-two transformation gives
\[
 A_a(u)=\frac1{24}+\frac1{24d^2u^2}-\frac1{4\pi u}
             -\frac1{d^2u^2}A_{-\bar a}(1/(d^2u)).
\]
The anomalous term is independent of \(a,d\). [Zagier, transformation of \(E_2\)](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20) · [Bettin, §3.1, for the generalized Estermann functional equation](https://msp.org/ant/2019/13-2/ant-v13-n2-p01-s.pdf#page=13)

Multiply by \(4\pi^3u^2 e^{-2\pi wu}\) and integrate over \(u>0\), initially for real \(w>0\). The dual integral of \(e^{-2\pi wu-2\pi n/(d^2u)}\) is \(2\sqrt n\,(d\sqrt w)^{-1}K_1(4\pi\sqrt{nw}/d)\). Thus, on the principal slit plane,
\[
 \sum_{n\ge1}\frac{\sigma_1(n)e(an/d)}{(n+w)^3}
 =\frac{\zeta(2)}{2d^2w}-\frac1{4w^2}+\frac1{24w^3}
 -\frac{8\pi^3}{d^3\sqrt w}\sum_{n\ge1}
 \sigma_1(n)e(-\bar a n/d)\sqrt n\,K_1(4\pi\sqrt{nw}/d).
\]
Absolute convergence justifies integration on the positive axis, and on compact subsets of the slit plane the Bessel series decays exponentially in \(\sqrt n\). [Bessel integral](https://dlmf.nist.gov/10.32.E10)

Write \(\Phi_a(w)=\sum_{n\ge1}\sigma_1(n)e(an/d)[(n+w)^{-1}-n^{-1}+w n^{-2}]\). Its second derivative is twice the third-order trace. Differentiating the following \(G_a\) twice gives the same result, so \(\Phi_a(w)=C_a+D_aw+G_a(w)\) with two possibly complex constants and
\[
 G_a(w)=\frac{\zeta(2)}{d^2}(w\log w-w)+\tfrac12\log w+\frac1{24w}
 -\frac{4\pi\sqrt w}{d}\sum_{n\ge1}\frac{\sigma_1(n)}{\sqrt n}
 e(-\bar a n/d)K_1(4\pi\sqrt{nw}/d).
\]
For \(w_\pm=-N\pm ih\), the regularized height trace is
\[
 \frac{\Phi_a(w_-)-\Phi_a(w_+)}{2i}
 =\sum_{n\ge1}\sigma_1(n)e(an/d)
   \left[\frac{h}{(n-N)^2+h^2}-\frac h{n^2}\right].
\]
The identity \(\Phi_a(w_-)=\overline{\Phi_{-a}(w_+)}\) supplies the lower half-plane from the same array. [Bessel derivative identities](https://dlmf.nist.gov/10.29)

## One dual sieve and the cost of the constants

Put \(p=b+C(L+\log(2q)+\log(b+2)+1)\) with a sufficiently large absolute \(C\). At \(w_+\), \(\Re\sqrt{w_+}\ge h/(3\sqrt N)\). Truncate the denominator-\(d\) Bessel sums at \(M_d=\lceil C'(1+d^2N/h^2)p^2\rceil\). Indeed for \(\Re z>0\) one has \(|K_1(z)|\le C_0e^{-\Re z}(|z|^{-1/2}+|z|^{-1})\). This follows from the normalized integral with integrand \(e^{-s}\sqrt{s}\sqrt{1+s/(2z)}\). Here \(|z|^{-1}=O(d)\). Using \(\sigma_1(n)\le n^2\), grouping \(l^2\le n<(l+1)^2\), and taking half the exponential for the tail bounds the discarded sum by \(e^{-c h\sqrt{M_d}/(d\sqrt N)}\operatorname{poly}(N,d)\). The same cutoff works for the third-order trace. For \(|z|\ge1\) the integral after \(s=t^2\) uses polynomial-precision Taylor quadrature on a fixed-width strip, as in the untwisted proof. For \(|z|<1\) the convergent integer-order series for \(K_1\) uses \(1/z\), \(\log(z/2)I_1(z)\), and factorially decaying coefficients involving harmonic numbers and Euler's constant. Both routes take polynomial work in \(p\) and the written input lengths, including phase reduction. [Normalized integral and quadrature](broad-height-product-resolvents-from-a-short-bessel-sum.md#the-finite-dual-length) · [Small-argument series](https://dlmf.nist.gov/10.31.E1)

Sieve \(\sigma_1\) once to \(M_q\) by adding each divisor to its multiples. For each \(d\mid q\), bin its retained scalar Bessel terms by \(n\bmod d\) and take one DFT, reading the entries at \(-\bar a\bmod d\) with the positive exponential convention. The costs sum using \(\sum_{d\mid q}d^2\le\zeta(2)q^2\), \(\sum_{d\mid q}d\le q(1+\log q)\), and \(\sum_{d\mid q}\varphi(d)=q\). Enumerating \(d\mid q\) by trial division costs at most \(O(q)\) integer tests. An arbitrary-length DFT uses a power-of-two convolution by the chirp identity. The absolute values of entries and partial sums are polynomially bounded in \(N,q,M_q\), and \(O(\log(M_q+2)+\log(2q))\) additional absolute precision bits absorb summation and transform errors.

For the constants use the two positive real anchors \(v=d^2,2d^2\). Their Bessel arguments are \(4\pi\sqrt n\) and \(4\pi\sqrt{2n}\), so \(O(p^2)\) terms suffice. The affine function \(C_a+D_aw\) follows by interpolation from the two values \(\Phi_a(v)-G_a(v)\). Its evaluation at \(w_\pm\) amplifies anchor errors by at most \(3+2|w_\pm|/d^2\). The direct computation of \(\Phi_a(v)\) uses the positive rational amplitude
\[
 x\,\frac{v^2}{(xy)^2(xy+v)}
\]
times the unit character \(e(axy/d)\). Truncation at \(x,y\le U=\lceil 2^{p+5}(1+v)^2\rceil\) costs less than \(2^{-p}\), since \(\sum_{x>U\ {\rm or}\ y>U}x/(xy)^3\le4/U\). The next paragraph gives polynomial bit work per numerator at these anchors and in the physical correction.

## Polynomial marks and the finite square

On a positive dyadic operand rectangle subdivide each side into 32 panels, clipping to its prescribed interval and assigning boundary integers once. At a panel center \(X,Y\) use complex radii \(X/16,Y/16\), so each real half-width is at most half the corresponding radius. On the polydisk \(|xy-XY|\le(2/16+1/256)XY\). In particular the anchor amplitude above has no pole and magnitude at most \(\operatorname{poly}(U,v+1)\). Bivariate Taylor truncation to degree \(O(p+\log U+\log(v+1))\) in each variable attains absolute error \(2^{-p-O(1)}/U^2\) per site with a sufficiently large implied constant. Rational Taylor coefficients are obtained by truncated arithmetic and have polynomial bit lengths. The number of panels is \(O((1+\log U)^2)\).

For each Taylor polynomial we sum its product with the bilinear character on that panel. The bounded bilinear rectangle algorithm accepts rational bilinear and linear phases. One elementary way to acquire its polynomial marks replaces \(x\) by \((e(\delta x)-1)/(2\pi i\delta)\) and likewise \(y\) before expanding a monomial. For coordinates \(\le U\), each substitution has error \(\le\pi\delta U^2\) and modulus \(\le U\). For a monomial of total degree \(j\ge1\) the error is thus at most \(\pi j\delta U^{j+1}\) per site. Taking dyadic \(\delta\) with polynomially many bits pays for all monomials, sites and their written coefficients. Binomial expansion adds polynomially many shifted linear phases per monomial. The extra precision from \(\delta^{-j}\) and the binomial coefficients is polynomial as well. A singleton axis is an allowed rectangle. [Bilinear rectangle algorithm](wimmelbilder/notes/bounded-bilinear-character-acquisition.md) · [Polynomial marks](semiprime-recovery-2026-12-01/inverse-paired-square-window-labels.md#cost-and-finite-precision) · [Barvinok–Pommersheim, Theorem 4.4, for the underlying generating functions](https://library.slmath.org/books/Book38/files/barvinok.pdf)

To obtain the finite sum, add the twisted baseline \(hx/(xy)^2\) inside \([1,N]^2\) to the regularized height trace, then subtract the regularized exterior. For \(n\ge4(N+h+1)\) the regularized bracket has absolute value \(\le C_1 h(N+h+1)n^{-3}\). Hence cutting the exterior at \(U=\lceil 2^{p+C_2}(N+h+2)^2\rceil\) costs less than \(2^{-p}\). The nonunit exterior is the disjoint union of \([N+1,U]\times[2,U]\) and \([2,N]\times[N+1,U]\). Its panel centers have \(XY\ge2(N+1)\). The same disks give \(\Re(xy)-N\ge XY/4\), which bounds both factors \(xy-N\pm ih\) away from zero. All baseline and exterior rational amplitudes have polynomial size in \(U,N,h\) on their disks, so the same polynomial-marked summation applies. The two unit axes contribute \(e(an/d)(n+1)[h/((n-N)^2+h^2)-h/n^2]\) for \(N<n\le U\). Panel the shifted coordinate \(n-N\ge1\) by dyadic magnitude. Its real part remains positive on the enlarged disk. This covers even the first exterior site. Keeping guard bits for the polynomial number of panels, the rational coefficients and the two anchor interpolations gives the asserted simultaneous absolute error. [Untwisted finite-square correction](regularized-divisor-traces-and-finite-product-resolvents.md)

All \(H_a\) concern the same finite operand square. The final inverse transform recovers the residue masses of its height-smoothed kernel. Suppression of false product integers within a residue would require an additional argument.
