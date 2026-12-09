# Signed residual exponentials and divisor windows

Let \(r(x,y)=xy-N\), \(N>1\), on a bounded convex polygon in the positive plane intersected with a supplied affine integer lattice. Count each admitted lattice site once. Consider a coherent complex amplitude
\[
       F(x,y)=\sum_{i=1}^k P_i(x,y)e^{-q_i(x,y)/2},
       \qquad q_i=q_0+c_i r ,
\]
with finite real \(c_i\), \(k\ge1\), independent complex polynomials \(P_i\) of total degree at most \(d\), and finite quasiconvex energies \(q_i\) on the polygon. Assume \(Z=\sum |F|^2>0\), and that ordered proper pairs \(xy=N,\ x,y>1\) carry at least \(\eta Z\), \(0<\eta\le1\). One such pair carries an individual fraction polynomially bounded below in \(\eta,1/k,1/(d+1)\). Given a paid catalog of monotonicity intervals of \(x\mapsto q_0(x,N/x)\) on the admitted real divisor curve, the divisor-window search has polynomial bit cost in the written geometry, catalog and its acquisition cost, \(k,d,1/\eta\). It uses degree bounds and endpoint enclosures; it needs neither the individual polynomial coefficients nor the numerical range or separations of the \(c_i\). The signed amplitudes can cancel. All assertions below use their actual nonzero squared norm.

The argument combines the chord multiplicity and sheared-lattice window theorem with a one-sided inequality for residual exponentials along those chords. The earlier reciprocal-product work uses gamma transforms, sign changes and cardinal interpolation on two-sided windows. Here the residual is quadratic in the ray index. A common gamma rate and shifted square-root kernels permit unrelated physical polynomial numerators and a one-sided window. [Divisor mass and downhill windows](individual-divisor-mass-and-downhill-curve-windows.md) · [Earlier transform and cardinal arguments](semiprime-recovery-2026-12-01/factor-candidates-from-two-factor-reciprocal-products.md#sign-changes-imply-discrete-energy-bounds)

## The one-sided grid estimate

For real \(C>0,\ U\ge K\), integer \(K>0\), and \(r(j)=Cj(U-j)\), suppose
\[
      E(j)=\sum_{i=1}^k p_i(j)e^{\lambda_i r(j)},\qquad
      \deg p_i\le d,\quad \lambda_i\ge0 .
\]
Define \(s=k(d+2)\), \(J=4(s+1)^2\), and \(E_0=128J^5\). If \(K\ge8J^3\), then
\[
          |E(0)|^2\le\frac{E_0}{K}
                         \sum_{j=1}^{\lfloor K/4\rfloor}|E(j)|^2.       \tag{1}
\]
There is no sample at the second zero \(U\), which can be nonintegral and outside the available ray.

**A cardinal bound.** Fix \(1\le h\le K/(4J^3)\) integral. Write \(r_i=r(hi^2)\) for \(1\le i\le J\); these are distinct, positive and strictly increasing. For any \(1\le l\le J\) and distinct nonnegative frequencies \(u_1<\cdots<u_l\), determine \(L_i\) from \(\sum_{i=1}^l L_i e^{u_jr_i}=1\) for every \(j\). Then
\[
 |L_i|\le\prod_{b\ne i}\frac{r_b}{|r_b-r_i|}
 =\frac{2(l!)^2}{(l-i)!(l+i)!}
        \prod_{b\ne i}\frac{U-hb^2}{U-h(b^2+i^2)}
 <4 .                                                            \tag{2}
\]
For the first inequality, expand \(\det(e^{u_j r_i})\) by Cauchy–Binet on the exponential series. After division by both Vandermondes the result is a sum over increasing \(0\le n_1<\cdots<n_l\) of products of two Schur polynomials, one in each list, divided by \(\prod n_j!\). This follows from the alternant formula. The tableau formula gives nonnegative coefficients, and the first summand is strictly positive. Truncating the exponential series and taking its limit establishes coordinatewise monotonicity on sorted nonnegative lists. Cramer's rule replaces \(r_i\) by zero and sorts, decreasing every sorted coordinate; the ratio of absolute Vandermondes gives the first bound. For the last inequality use \(U-h(b^2+i^2)\ge U/2\), so the product of correction factors is at most \(\exp(2hJ^3/U)\le e^{1/2}\). [Schur alternant and tableau formulas](https://www.symmetricfunctions.com/schur.htm)

**Signed Laplace transforms.** Suppose a real integrable density \(w(u)\) supported on \(u\ge0\) has finitely many sign switches and absolutely convergent exponential moments at \(0,r_1,\ldots,r_J\). Count at most \(J-1\) switches after bridging any intervals where it vanishes. To upper bound \(T(0)\) for \(T(r)=\int e^{ru}w(u)\,du\), put a frequency at each switch. If its first nonzero sign is positive, add the frequency zero; the switches themselves can be taken strictly positive. Use these \(l\le J\) frequencies in (2). The residual \(R(u)=1-\sum_i L_i e^{r_i u}\) tends to one at \(-\infty\). It has exactly the prescribed simple zeros and no others: a nonzero real combination of \(l+1\) exponentials with distinct real exponents has at most \(l\) zeros counting multiplicities, by division by the lowest exponential, differentiation and Rolle induction. Thus \(Rw\le0\) almost everywhere, by the alternating signs. If \(l=0\), the density is nonpositive or zero and \(T(0)\le0\) directly. Integration gives in either case
\[
                            T(0)\le 4\sum_{i=1}^J |T(r_i)|.       \tag{3}
\]
The frequencies and signs are used for the proof, with no numerical recovery of zeros or interpolation coefficients.

**Physical polynomial numerators.** On the sampled branch \(0\le j\le K/4\), put \(R_0=CU^2/4\). The inverse is \(j=(U/2)(1-\sqrt{1-r/R_0})\). Even and odd powers of the radical show that each \(p_i(j)\) can be written as
\[
                    A_i(r)+B_i(r)(1-r/R_0)^{-1/2}
\]
with polynomial degrees at most \(d+1\), using \(\sqrt{1-r/R_0}=(1-r/R_0)(1-r/R_0)^{-1/2}\). All retained \(r\)'s are strictly below \(R_0\). Rotate by the phase of \(E(0)\) to make its value nonnegative, and take real parts at all sites; this replaces the coefficients by real ones. The zero endpoint case is immediate.

For \(\epsilon>0\), replace each power \(r^j\) in these polynomials by \(((e^{\epsilon r}-1)/\epsilon)^j\). Expanding gives at most \(s=k(d+2)\) distinct nonnegative shifts \(\lambda_i+b\epsilon,\ 0\le b\le d+1\). Merge repeated shifts. The resulting transform is that of atoms at these shifts and translated gamma densities there. Specifically, the normalized density \(\sqrt{R_0/\pi}\,u^{-1/2}e^{-R_0u}\) on \(u>0\) has transform \((1-r/R_0)^{-1/2}\) for \(r<R_0\). Its rate is \(R_0\) in the \(r\) coordinate. [Euler's gamma integral, DLMF 5.9.1](https://dlmf.nist.gov/5.9.E1)

For fixed \(\epsilon\), replace every point mass at a shift \(a\) by its coefficient times a normalized density proportional to \(e^{-R_0(u-a)}\) on \([a,a+\xi]\), \(\xi>0\). On each of at most \(2s+1\) open intervals of \((0,\infty)\) cut by all shifts and their right endpoints, the resulting density, divided by \(e^{-R_0u}\), is a real constant plus a sum of at most \(s\) functions \((u-a)^{-1/2}\), with each active shift below \(u\).

On any such interval a nonzero linear combination of \(v\) distinct shifted powers \((u-a_i)^{-\alpha}\), with common \(\alpha>0\), has at most \(v-1\) zeros. Divide by the first power and differentiate. The derivative of a remaining ratio is \(\alpha(a_1-a_i)(u-a_1)^{\alpha-1}(u-a_i)^{-\alpha-1}\); remove the common positive factor and use induction, then Rolle's theorem. This argument also establishes linear independence, starting from a single nonzero power. For the constant-plus-powers density, differentiation first removes the constant and yields the family with exponent \(3/2\). Thus on each open interval the density has at most \(s\) sign changes or is identically zero. Vanishing intervals can be assigned connecting signs; in addition to the interior changes there are at most \(2s\) interval boundaries. The total is less than \(J-1\). All moments in (3) exist even at the integrable left singularities, because \(r_i<R_0\).

Apply (3), first send \(\xi\downarrow0\) at fixed \(\epsilon\), then send \(\epsilon\downarrow0\). Both limits are pointwise on the finite set of required arguments. The uniform bound by the sum of all \(J\) absolute values removes dependence on the particular switch locations and counts. Bounding the rotated real parts by the original moduli gives
\[
                      |E(0)|\le4\sum_{i=1}^J |E(hi^2)|.
\]
Cauchy–Schwarz and summation over \(1\le h\le\lfloor K/(4J^3)\rfloor\) prove (1): each positive sample index has at most \(J\) representations as \(hi^2\), every such index is at most \(K/4\), and there are at least \(K/(8J^3)\) choices of \(h\). These limits do not impose a conditioning, magnitude or separation premise on the physical coefficients. For constant numerators one can use \(J=k\) directly by (2) at the distinct frequencies \(\lambda_i\), without the gamma-density argument.

## Actual divisor mass and search cost

Choose \(c_{\max}\) among the presented slopes and let \(q_{\max}=q_0+c_{\max}r\), where \(c_{\max}=\max_i c_i\). Factoring \(e^{-q_{\max}/2}\) from \(F\) leaves exponents \(\lambda_i=(c_{\max}-c_i)/2\ge0\). Only quasiconvexity of this chosen \(q_{\max}\) is needed in what follows. On every true point \(q_{\max}=q_0\). The step is analytical; the receiver does not evaluate these exponentials.

Choose a proof prime \(8J^3<m<16J^3\) by Bertrand's postulate. In rank two, write the sites as \(z_0+Bu\) in lattice indices and divide the quadratic \(xy-N\) in \(u\) by the gcd of its integer coefficients. The resulting primitive quadratic stays nonzero modulo \(m\); the true sites therefore have at most \(2m\) colors \(u\bmod m\) by the degree-two finite-field zero bound. In each color sort targets by decreasing \(e^{-q_0}\). For an earlier target \(B_1\) and later \(A_1\), the chord \(z_j=A_1+(j/m)(B_1-A_1)\) is legal at every integer \(0\le j\le m\). The residual is exactly \(r(z_j)=Cj(m-j)\) with \(C=-(B_{1x}-A_{1x})(B_{1y}-A_{1y})/m^2>0\). Quasiconvexity supplies \(e^{-q_{\max}(z_j)}\ge e^{-q_0(A_1)}\) along the chord. The restriction of each numerator is a polynomial in \(j\). Multiplying (1) by this endpoint envelope gives
\[
               |F(A_1)|^2\le \frac{E_0}{m}\sum_{j=1}^{m-1}|F(z_j)|^2.
\]
For each fixed \(j\), a site has at most two ordered chord preimages on the positive hyperbola, by eliminating one operand between the two specified affine averages. Consequently the sum of \((i-1)|F(A_i)|^2\) over the ordered lists in all colors is at most \(2E_0 Z\). For total true mass \(H\) and largest individual mass \(f_*\), the color Cauchy–Schwarz argument gives \(H^2/(4mf_*)-H/2\le2E_0Z\). This proves the promised individual fraction, for example
\[
                         \frac{f_*}{Z}\ge
                \gamma=\frac{\eta^2}{64J^3(2E_0+1)} .           \tag{4}
\]
The rank-zero and rank-one cases have at most two true sites and can be checked directly. [Primitive colors, pair multiplicity and weighted summation](individual-divisor-mass-and-downhill-curve-windows.md#from-total-visibility-to-one-heavy-pair)

For the downhill argument put \(K=\lceil\max(8J^3,2E_0/\gamma)\rceil\). Swap coordinates as needed so the heavy pair is \((p,q)\), \(q=N/p\ge p\), testing both orientations. In physical row Hermite form let \(a\) be the first stride and \(B_v\) the vertical period; the shear is arbitrary. The downhill-arc geometry gives two alternatives. Either \(p\le2^{16}Ka\) or \(q\le2^{16}K B_v\); otherwise, an available downhill distance exceeding
\[
                     32(Ka+\sqrt{K B_v}\,p/\sqrt q)
\]
gives a legal \(K\)-step ray from \((p,q)\) through the convex hull of the downhill arc. Along this ray \(q_{\max}\le q_0(p,q)\); its integer steps are \((\Delta,-v')\) or \((-\Delta,v')\) with \(\Delta,v'>0\). The residual is a quadratic with zero constant term and quadratic coefficient \(-C=-\Delta v'<0\). Its value at \(K\) is nonnegative since the ray lies above the real hyperbola. Thus it is \(Cj(U-j)\) for real \(U\ge K\). Applying (1) on the first quarter of the ray gives \(|F(p,q)|^2\le E_0 Z/K<\gamma Z\), a contradiction. No upper bound on what happens near the other intersection, nor an integer point there, entered the argument.

The search therefore uses exactly the endpoint intervals and small-coordinate branches in the downhill-window theorem, with this \(K\). In a smaller-operand band of bit length \(h+1\), the unfactored-period receiver covers physical intervals of length \(b\) in \(O(1+b/[\max(a,\sqrt{B_v})\,2^{\lfloor h^2/L\rfloor}])\) polynomial-bit blocks after its preprocessing, \(L=\operatorname{bitlen}N\). Large-index lattices use planar line reduction. If \(J_0\) endpoints have been acquired across the orientations, including the polygon and proper-range boundaries, the total is \(O((J_0+1)L(1+K+\sqrt K))\) polynomial-bit tests. This includes failed blocks and both small-coordinate tests; verified incidental divisors are valid outputs. Reading any supplied numerical data, constructing any required endpoint enclosures, and the numerical \(1/\eta\) dependence are charged. For a written rational trace its poles and stationary points have the univariate isolation cost already specified in the window theorem. An arbitrary signed Gaussian mixture need not admit the stated common trace and constant residual slopes, and a visible input-specific mixture remains a separate premise. [Full sheared-ray construction and all band charges](individual-divisor-mass-and-downhill-curve-windows.md#from-a-heavy-pair-to-an-interval-endpoint) · [Unfactored-period block receiver](divisor-search-in-an-affine-lattice-with-unfactored-period.md)
