# Short conductor multipliers for marked relative units

Let \(N>1\) be odd and squarefree, \(h\ge3\) odd, \(m=h-1\), and \(b_i=2i-1\) for \(1\le i\le m\). For an integer \(c>0\) take an irreducible member of the nonmonic pencil. In reciprocal coordinates its equation, Cayley unit and marked order are
\[
 1+(Ny+c)Q(y)=0,\qquad Q(y)=\prod_i(y-b_i^2),\qquad
 z^2=y,\quad U=(z+1)/(z-1),\quad O=\mathbb Z[U].
\]
Write \(K=\mathbb Q(U)\), \(F=\mathbb Q(y)\), \(d=2h\), and let \(\iota\) send \(U\) to \(U^{-1}\). Supply a basis of an \(\iota\)-stable integral overorder \(O'\) of index \(D_0=[O':O]\). The squarefree marked-local theorem gives the canonical map \(\psi:O'\to\mathbb Z/N\), extending \(U\mapsto1\). The final order produced by the unit-saturation algorithm is an admissible input and carries the entire maximal-order relative-unit sign image under the hypotheses of that algorithm. [Marked local rings and growing orders](growing-orders-and-complete-maximal-unit-sign-images.md)

In polynomial time in the written data one finds an integer \(u\ne0\) with \(|u|\le 2^{(h-1)/4} D_0^{1/h}\). Every relative unit \(\gamma\in O'\), meaning \(\gamma\gamma^\iota=1\), has an integer representative \(r\) of a known multiple of its sign satisfying
\[
       r\equiv 2eu\,\psi(\gamma)\pmod N,\qquad
       \max(|r|,2e|u|)\le C_h D_0^{1/h},\qquad C_h=(128h)^{5h}.       \tag{1}
\]
Here \(e\) is a computed power of two at most \(2^{3h}\), independent of the unit. In particular, if \(C_hD_0^{1/h}<\sqrt N\), the single computed gcd \(\gcd(u,N)\) gives a proper factor or certifies that all signs are common. On inputs with least prime divisor greater than the bound on \(|u|\), only the common-sign conclusion occurs under this guard. The construction below can replace \(D_0\) in the bounds on \(u\) and \(r\) by \(D_F^2\), where \(D_F=[O'\cap F:\mathbb Z[U+U^{-1}]]\), with \(e\le 2^{5h}\), irrespective of the remaining quadratic index. No prime factorization of an index, of \(N\), or of a discriminant is required.

## A short polynomial with nonzero mark

Let \(\mu\) be the monic minimal polynomial of \(U\) and \(\mathfrak f=(O:O')\). The monogenic trace dual is \(O^\vee=O/\mu'(U)\). Indeed \(\operatorname{Tr}(P(U)/\mu'(U))\) is the leading coefficient in degree \(d-1\) of the reduced polynomial \(P\), by Lagrange interpolation. The coefficient pairing after multiplication in the power basis has ones on the antidiagonal and zeros below degree \(d-1\), and is unimodular. Consequently
\[
   \mathfrak f=\mu'(U)(O')^\vee,\qquad [O:\mathfrak f]=D_0.
\]
For the first identity, testing \(xO'\subset O\) is equivalent to testing \(\operatorname{Tr}(xO'O/\mu'(U))\subset\mathbb Z\), and \(O'O=O'\). The index follows by duality.

In the basis \(T=U-1\), consider the coefficient lattice of polynomials \(P(T)=\sum_{j=0}^{m}a_jT^j\) belonging to \(\mathfrak f\). Its index in \(\mathbb Z^h\) is at most \(D_0\), by the map into \(O/\mathfrak f\). The trace formula or the given multiplication matrices compute \(\mathfrak f\) by integer linear algebra, and Hermite reduction computes this preimage lattice. Ordinary LLL supplies a nonzero vector with
\[
     \max_j |a_j|\le \|(a_j)\|_2\le A:=2^{(h-1)/4}D_0^{1/h}.
\]
Remove its first \(k\) zero coefficients, writing \(P(T)=T^k B(T)\), \(u=B(0)\ne0\). All coefficients of \(B\) still have magnitude at most \(A\).

At each odd maximal ideal in the support of \(O/\mathfrak f\), \(T\) is a unit. Indeed an odd ideal containing \(T\) lies over a prime divisor of \(\mu(1)=2^dN\), and is precisely the marked ideal \((p,T)\). The equation there is \(N A_0(T)+T^2 A_1(T)=0\), where \(A_0(0)=2^d\). Squarefreeness gives \(p\in(T^2)\) in that local ring. Its maximal ideal is principal, so the equation order is already a DVR and every overorder agrees with it there. Thus \(B(T)\) belongs to the conductor at every odd prime.

At two, \(W=T/2\) satisfies the integral monic polynomial
\[
  2^{-d}\mu(1+2W)=W^d+
  (N(1+W)^2+cW^2)\prod_i((1+W)^2-b_i^2W^2).
\]
Its constant is odd and its degree is \(d\) with leading coefficient one since \(b_1=1\). Thus \(W^{-1}\in\mathbb Z_2[W]\) and \(2^{d-1}\mathbb Z_2[W]\subseteq O\otimes\mathbb Z_2\) by the power basis. For \(k>0\) take \(e=2^{d-1+k}\); then \(e/T^k=2^{d-1}W^{-k}\) belongs to the dyadic order. For \(k=0\) take \(e=1\). Local membership at all rational primes proves \(e B(T)\in\mathfrak f\).

## The interpolation that pays for the polynomial

There is a positive node \(y_i=x_i^2\) with \(|y_i-b_i^2|<1/4\) at each site, and one negative node \(y_0=-s\), \(s>0\). These brackets follow by the opposite signs at \(b_i^2\pm1/4\), using the gap of at least eight between sites, \(m\ge2\), and \(N\ge3\). The remaining root is negative by the signs at zero and negative infinity. In particular \(3/4<y_i<(2h)^2\) and different positive nodes differ by more than seven. The neutral units \(V_i=(z+b_i)/(z-b_i)\) have independent logarithmic vectors spanning the positive real coordinates of relative units, by strict row diagonal dominance as in the slope construction. Multiply \(\gamma\) by their integer powers to put its log coefficients in \([0,1)\), preserving its mark. The affine multiplier
\[
          M=\prod_i (z-b_i)/(z-1)
\]
belongs to \(O\) and has mark one. At each \(z=\pm x_i\),
\[
          \left|\gamma(z)\prod_j(z-b_j)\right|\le \prod_j(x_i+b_j).
\]
For each factor the centered exponent after multiplication is between \(-1/2\) and \(1/2\), and \((x_i+b_j)/|x_i-b_j|>1\). At \(z=\pm i\sqrt{s}\) one has \(|\gamma(z)|=1\). [Integral multipliers and full-power-basis interpolation](unit-signs-for-arbitrarily-spaced-integer-slopes.md)

Now \(eB(U-1)(U+1)M\gamma\) is in \(O\). Let \(r\) be its reduced integral polynomial in \(U\) evaluated at one. Its marked congruence is (1). The full Lagrange weight at the node associated to \(z\) is \((z-1)^{d-1}/\prod_{z'\ne z}(z-z')\). The factor \(U+1=2z/(z-1)\) cancels the denominator \(2z\) from the opposite node; this also works when the negative pair approaches zero. Putting \(y=z^2\), the contribution to \(r/e\) is exactly
\[
  \frac{\gamma(z)\prod_j(z-b_j)}
       {\prod_{y'\ne y}(y-y')}
       (z-1)^m B\!\left(\frac2{z-1}\right).                         \tag{2}
\]
The last polynomial expression has magnitude at most \(hA\max(2,|z-1|)^m\). At a positive node the numerator product costs at most \((4h)^m\), the denominator is at least \(3/4\), and \(\max(2,|z-1|)\le3h\). At a negative node \(\max(2,|z-1|)\le2\sqrt{1+s}\), \(|z-b_j|=\sqrt{s+b_j^2}\), \((s+b_j^2)/(s+y_j)\le4/3\), and \((1+s)/(s+y_j)\le4/3\). Summing (2) over the \(2h\) nodes gives \(|r|\le4eh^2(12h^2)^m A\), which implies (1). Under the stated guard both \(r^2\) and \((2eu)^2\) are less than \(N\), so their congruence is equality. If \(\gcd(u,N)=1\), division of the marked congruence proves \(\psi(\gamma)=\pm1\). Otherwise \(0<|u|<N\) gives a proper gcd.

## Removing the relative quadratic index

Put \(A_F=O'\cap F\), \(t=U+U^{-1}\) and \(A'=A_F[U]\). The decompositions \(O=\mathbb Z[t]\oplus U\mathbb Z[t]\) and \(A'=A_F\oplus UA_F\) give \([A':O]=D_F^2\). The fixed order \(A_F\) can be obtained by taking the kernel of \(\iota-1\) on the supplied lattice. For every \(\eta\in O'\),
\[
 (U-U^{-1})\eta=U\operatorname{Tr}_{K/F}(\eta)-
                          \operatorname{Tr}_{K/F}(U^{-1}\eta)\in A'.
\]
Thus \((U-U^{-1})O'\subseteq A'\). At odd primes where \(T\) is a unit, divide by \(T\) and multiply by \(U\); at odd primes containing \(T\) the marked DVR gives equality of the three orders. At two use \(2^d/T\in O\otimes\mathbb Z_2\) from the preceding argument with \(k=1\). Hence \(2^d(U+1)O'\subseteq A'\) globally.

Apply the short-polynomial construction to \((O:A')\), of index \(D_F^2\). The integer to interpolate is now the reduction at one of \(2^deB(U-1)(U+1)M\gamma\), still in \(O\). This uses the same factor \(U+1\) as (2). The extra \(2^d\) is a unit modulo odd \(N\); in (1) absorb it into the scalar \(e\), now at most \(2^{5h}\), and use \(D_F^2\) in the bound on \(|u|\). The displayed \(C_h\) covers this enlargement as well. Thus the square-root guard uses only the fixed-field index, with the same polynomial written cost. The hypotheses give an exact test in this range; they place no a priori bound of this size on the fixed-field index itself.
