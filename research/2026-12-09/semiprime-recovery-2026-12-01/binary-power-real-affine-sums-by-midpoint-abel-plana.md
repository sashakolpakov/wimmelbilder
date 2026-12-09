# Binary-power positive affine sums by midpoint Abel–Plana

This note supplies a classical algorithm for a written family of positive affine denominators on a two-dimensional integer rectangle. Its cost depends on the **binary lengths** of the positive integer powers. The guarantee is absolute after a computed corner normalization, and hence relative for the unmarked positive sum. It does not supply the concentrated complex-affine product in [the binary-power construction](binary-powers-of-affine-factors-and-product-concentration.md), or its [single weighted factoring scalar](one-global-weighted-binary-power-sum-and-factorization.md).

## 1. Input and output

Let \(n_1,n_2\ge0\) be binary integers, and let
\[
 L_i(x,y)=a_i+b_ix+c_iy\quad(1\le i\le s)
\]
be explicitly written rational real affine forms. Require \(L_i>0\) at every distinct corner of \([0,n_1]\times[0,n_2]\); this is an exact rational test and implies positivity throughout the rectangle. Slopes may have either sign. Let \(m_i\ge1\) be binary integers and put
\[
 f(z_1,z_2)=\prod_i L_i(z_1,z_2)^{-m_i},\qquad
 S=\sum_{x=0}^{n_1}\sum_{y=0}^{n_2} f(x,y).                 \tag{1}
\]
An empty product is allowed. Let \(I\) be the complete binary input length, including bounds and powers. For any integer \(p\ge1\), a deterministic algorithm computes a rational \(U\) and a dyadic \(\widehat s\) such that
\[
 \log M\le U\le\log M+1/8,\qquad
 |\widehat s-e^{-U}S|\le2^{-p},\qquad
 M=\max_{\text{corners }v} f(v),                             \tag{2}
\]
in \(\operatorname{poly}(I+p)\) bit operations. The scale \(e^U\) is stored through \(U\), not expanded. Since \(e^{-U}S\ge e^{-1/8}>1/2\), increasing the requested precision by a constant gives a relative \(2^{-p}\) approximation to \(S\). It can be returned in ordinary binary scientific notation, with a binary exponent and a polynomial-length mantissa.

There is also a marked version. Given an explicit rational polynomial \(P(x,y)\) of total degree at most \(D\), the algorithm approximates
\[
 e^{-U}\sum_{x=0}^{n_1}\sum_{y=0}^{n_2}P(x,y)f(x,y)           \tag{3}
\]
to absolute error \(2^{-p}\) in \(\operatorname{poly}(I+p+D)\) work, where \(I\) now includes the written polynomial. Its numerical degree is charged. Cancellation or a zero marked sum prevents an automatic relative guarantee.

## 2. The bounded complex extension and its scale

For \(0\le\Re z_j\le n_j\),
\[
 |L_i(z_1,z_2)|\ge L_i(\Re z_1,\Re z_2)>0.
\]
Also \(\log f(x,y)=-\sum_i m_i\log L_i(x,y)\) is convex on the real rectangle. A point is a convex combination of its corners, so \(f(x,y)\le M\). Consequently
\[
 g=e^{-U}f\text{ is holomorphic on the open tube, and }|g|\le1
 \quad(0\le\Re z_j\le n_j).                                \tag{4}
\]
Restrictions to boundary rows or columns have the corresponding one-dimensional property. Degenerate dimensions are handled directly in the lower dimension.

Compute each of the at most four numbers \(-\sum_i m_i\log L_i(v)\) to absolute error \(1/16\); the maximum of these approximations plus \(1/16\) is a suitable \(U\). Computing a multiplied logarithm to this accuracy costs only \(O(\log m_i)\) additional precision bits. The magnitude of \(U\) can be exponential in \(I\), but its integer part has polynomial binary length. This distinction is essential to the output convention in (2).

## 3. Midpoint summation without a singular quotient

For positive integers \(m\le n\), set \(A=m-1/2\), \(B=n+1/2\), and \(\Delta_e h(t)=h(e+it)-h(e-it)\). The midpoint form of finite Abel–Plana is
\[
 \sum_{j=m}^{n}h(j)
 =\int_A^B h(x)\,dx
 -i\int_0^\infty
       \frac{\Delta_Ah(t)-\Delta_Bh(t)}{e^{2\pi t}+1}\,dt.     \tag{5}
\]
The sign follows from \(1/i=-i\) when converting the even divided differences to a positive-half-line integral. The formula holds for complex-valued holomorphic functions with the required strip growth, including a bounded function times a polynomial. See Milovanović, *Methods for the computation of slowly convergent series and finite sums based on Gauss–Christoffel quadratures*, Jaén J. Approx. 6(1) (2014), 37–68, the midpoint formula on [printed p. 43](https://www.mi.sanu.ac.rs/~gvm/radovi/Galleys-2-Milovanovic.pdf#page=7), following (2.10). The strip-contour hypotheses are given with (2.8), printed p. 41. The polynomial bit invoice below is proved here; it is not asserted as a complexity theorem of that source.

Partition each coordinate's integer set into its distinct boundary points and its interior \(1,\ldots,n_j-1\). For an interior interval, the cuts in (5) are \(1/2\) and \(n_j-1/2\). The boundary pieces reduce to dimension one or zero. Applying (5) in both remaining coordinates produces a constant number of integrals of dimension at most two. One expands the tensor product of the linear formulas; no reality assumption on an intermediate function is needed.

For a vertical parameter \(t\), use
\[
 K(t)=(e^{2\pi t}+1)^{-1}.
\]
It has no pole for \(|\Im t|<1/4\), and \(|K(t)|\le1\) there, since \(\cos(2\pi\Im t)>0\). For \(\Re t\ge0\), also \(|K(t)|\le e^{-2\pi\Re t}\). If \(|\Im t|<1/4\), both \(A\pm it\) and \(B\pm it\) remain strictly inside the original real-part interval. Thus each of the four terms in the vertical numerator, and each term after two-coordinate expansion, is bounded by (4). There is no division by \(t\), even at zero.

## 4. Certified quadrature and bit work

First take \(P=1\), and write \(V=(n_1+1)(n_2+1)\). Truncating every vertical integral at an integer
\[
 T=O(p+\log_2 V+1)                                         \tag{6}
\]
has total error at most \(2^{-p-3}\), by the exponential kernel tails. Other real integrals contribute only their lengths, bounded by \(V\); mixed vertical integrals have bounded total kernel mass.

Cover each real interval \([1/2,n_j-1/2]\) by geometric panels from **both** endpoints, splitting at its midpoint. On the left, a panel \([u,v]\) has \(v\le2u\) and \(v\le n_j/2\); reflect these panels for the right half. There are \(O(\log(n_j+2))\) panels. The Bernstein ellipse of parameter \(2\) over each panel has real part strictly between \(0\) and \(n_j\). Cover \([0,T]\) by panels of length at most \(1/8\). Their parameter-\(2\) ellipses stay inside \(|\Im t|<1/4\); the first extends only a fixed distance to the left of zero. All combinations of these ellipses preserve the original tube and the uniform bounds in (4)–(5).

For completeness, an analytic function bounded by \(B\) on a parameter-\(2\) ellipse has Chebyshev coefficients bounded by \(2B\,2^{-j}\), by the circle integral after the Joukowski substitution. Hence degree \(q\) polynomial approximation on the real panel has error \(O(B2^{-q})\). Tensoring this statement costs only a constant factor in dimension two. A Gauss–Legendre rule of \(q+1\) nodes is exact on that polynomial, has positive weights with sum equal to the panel length, and thus has error at most twice the length times the uniform approximation error. Its nodes and weights can be computed to any polynomial number of bits by rational polynomial root isolation and refinement for the degree-\(q+1\) Legendre polynomial; its coefficients have polynomial bit length. This is an ordinary finite-interval rule, not acquisition of a new nonclassical orthogonal-polynomial family.

Choose \(q=O(p+\log V+\log(T+2)+1)\), enlarged by the logarithm of the panel count. There are polynomially many tensor nodes. Positive quadrature weights bound propagation of point-evaluation errors by the total panel lengths, so polynomially many guard bits suffice. Thus all node construction, evaluations, and summation are polynomial in \(I+p\).

One evaluates \(g\) at these nodes through
\[
 g(z)=\exp\!\left(-U-\sum_i m_i\operatorname{Log}L_i(z)\right),\tag{7}
\]
using the branch on the right half-plane. Every affine reading there has positive real part. Its modulus has a lower bound of \(2^{-\operatorname{poly}(I)}\), from the rational positive corner minima, and its upper bound at the nodes has polynomial logarithm. Approximating the logarithms to an extra \(\log_2 m_i+O(\log(s+1))\) bits controls multiplication by the binary exponents. Cancellation against \(U\) is thereby explicitly paid. The final real logarithm is nonpositive. Values below the desired absolute floor can be discarded with a certified bound; otherwise exponentiation to the required precision is polynomial. The imaginary logarithm may have large magnitude, but only polynomial binary length; elementary range reduction to the required absolute phase accuracy remains polynomial. This avoids expanding either \(L_i^{m_i}\) or a huge scale \(e^U\).

To obtain scientific notation for \(S\), combine the positive normalized answer with \(U\). Compute its base-two logarithm to the requested absolute precision and select any nearby integer binary exponent with certified range reduction; an exact floor decision at an integer boundary is unnecessary. The mantissa has polynomial precision and the exponent polynomial binary length.

For (3), let \(C_P\) be the sum of absolute polynomial coefficients. On relevant complex arguments,
\[
 |P(z_1,z_2)|\le C_P(1+|z_1|+|z_2|)^D.
\]
The vertical tails are still exponentially integrable. For example \((1+t)^De^{-\pi t}\le\exp(O((D+1)\log(D+2)))\). Taking \(T\) a sufficiently large constant times
\[
 p+\log V+\log\max(1,C_P)+D\log(n_1+n_2+2)
 +(D+1)\log(D+2)+1
\]
controls all tails. On the retained ellipses the logarithm of the polynomial bound is polynomial in \(I+p+D\), so enlarging \(q\) and the point precision by that amount proves (3). No bound polynomial only in \(\log D\) is claimed.

## 5. A finite-strip limit for the actual concentrated readings

The normalization in (4) is substantive. Let \(h\) be holomorphic and bounded by \(M_0\) on \(0<\Re z<N\). Suppose \(y_0\in(0,N)\), put
\[
 d=\min(y_0,N-y_0),\qquad r=\lfloor d/4\rfloor\ge1,
\]
and assume \(|h(y_0)|\ge1\), while \(|h(y_0+j)|\le\delta\) for every integer \(0<|j|\le r\), with \(\delta\le1/[2(2r+1)]\). The central term of the finite difference gives
\[
 |\Delta^{2r}h(y_0-r)|\ge\binom{2r}{r}-4^r\delta
 \ge\tfrac12\binom{2r}{r}.
\]
The repeated-integral expression for a finite difference bounds this by the supremum of \(|h^{(2r)}|\) on \([y_0-r,y_0+r]\). Every point of this interval has distance at least \(d-r\) from the strip boundary. Cauchy's estimate, taking disk radii up to that distance, yields
\[
 M_0\ge\frac{(d-r)^{2r}}{2(r!)^2}\ge\frac{3^{2r}}2.          \tag{8}
\]
This proof permits complex values and does not assume that the interpolating function is the original rational expression.

On a true proper-factor row \(X=p\), the binary-power bank's \(\Phi_N(p,y)^2\) is at least one at \(y_0=N/p\) and exponentially small in \(L=\operatorname{bitlen}N\) at every other admitted integer. The required local window lies inside \([1,N]\). For balanced factors, \(d=\Theta(\sqrt N)\), so any bounded holomorphic extension matching those readings has \(\log M_0=\Omega(\sqrt N)\). An absolute measurement in the original units therefore cannot be obtained from this bounded-tube supplier simply by substituting an alternative small-bound analytic extension. This is a limitation of that route and its error invoice, not a lower bound for all approximation or scalar algorithms.

The positive theorem is an actual joint summation operation for the specified real-affine family, including binary powers and polynomial marks. It is broader in exponent encoding than [the complex-affine polygon supplier](complex-affine-reciprocal-measurements-on-lattice-polygons.md), but uses a rectangle, real positive affine forms, and a proved tube bound. It does not infer the missing all-input \(L[1/4,O(1)]\) factoring source.
