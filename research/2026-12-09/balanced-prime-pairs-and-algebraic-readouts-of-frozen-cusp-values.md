# Balanced prime pairs and algebraic readouts of frozen cusp values

Draw primes \(p,r\) independently from fixed relative-width intervals of size \(\asymp X\), with \(X=\sqrt U\) and \(U<pr\le 2U\). Condition on \(p\ne r\). The two nontrivial proper divisors give \(\sigma_1(pr)-pr-1=p+r\). A readout may use the full input \(n=pr\) to choose any real root of any one of its predeclared equations. For the family specified below, its probability of recovering \(p+r\) to error \(U^{o(1)}\) is at most \(U^{-1/4+o(1)}\). On rectangles where \(r/p\ge1+\kappa\) for fixed \(\kappa>0\), the bound is \(U^{-1/2+o(1)}\).

## What the readings and readouts supply

For each of at most \(J\) banks use at most \(P\) disjoint input intervals covering its eligible inputs. On an interval take \(q(n)=2(n+C)\asymp Um\), \(m=\lceil\log_2(2U)\rceil\), a fixed positive integer \(M\mid C\), and a fixed \(8m\le V\le16m\). A real coordinate \(Z_i(n)\) is the real or imaginary part of a normalized partial cusp reading. On inputs with \((n,M)=1\), its complex site coefficients of modulus at most one are frozen in the coordinates \(c,y,k'\), where \(c\mid M\) is odd, \(1<c\le C_0 X\), \(y=[(q/2)h']_c\) runs over the units and \(|\xi|=|2k'+1-2y/c|\le C_1m\). Use the linked even-modulus normalization \(2e^{2\pi V n/q}/q\). The constants in the band and offset restrictions are fixed uniformly. There are at most \(k\) real coordinates. Each bank and interval has one prescribed equation
\[
 B(n,Z,s)=s^h+\sum_{\ell=0}^{h-1} A_\ell(n,Z)s^\ell,\qquad h\ge1.
\]
Repeated use of a bank with different equations counts toward \(J\). The \(A_\ell\) are ordinary polynomials of total degree at most \(D\) in \(n,Z_1,\dots,Z_k\), each with coefficient absolute sum at most \(2^H\), \(H\ge0\). These bounds also permit fixed complex coefficients. The choices of intervals, site arrays and equations may vary with \(U\). They are fixed for every input in their stated interval. [Even-modulus coordinates and elementary disk bound](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md) · [Balanced prime-pair setup](balanced-prime-pairs-and-frozen-even-modulus-cusp-readings.md)

Fix \(0\le E\le X\) as the desired error. With \(T=C_2 U(m+1)\) for a sufficiently large fixed \(C_2\), choose an integer \(b\ge1\) such that
\[
  2^{-b}h(D+1)2^H T^{D+h}\le1.                                      \tag{1}
\]
For example \(b=H+O((D+h+1)\log(2U)+\log(2h))\), rounded upward with a sufficiently large constant, suffices. The high-row hypothesis at this precision is that each whole coordinate's transformed nonconstant remainder has absolute value at most \(2^{-b-1}\) on every eligible coprime input. A sufficient site condition is
\[
    \frac{qV}{c^2(\xi^2+V^2)}\ \ge\ C_3(b+m+1)
\]
at every retained site, with a sufficiently large fixed \(C_3\). Indeed the absolute unnormalized tail per site at height \(Y\ge1\) is \(O(q^2 e^{-2\pi Y})\). There are \(O(mU)\) possible sites and the normalization is \(O(1/q)\). A height cutoff just proportional to \(m\) provides only the corresponding \(O(m)\)-bit guarantee. The probability bounds above assume \(J,P,k,h,D+1,H+1,b,E+1=U^{o(1)}\).

## Removing the need to track a root numerically

The elementary part before taking real or imaginary parts is analytic and \(O(Um)\) on each disk of radius \(U/10\) centered on the input interval. Split that interval into \(O(1)\) pieces of length at most \(U/20\). A Taylor polynomial about a piece midpoint gives error at most \(2^{-b-1}\) at degree \(d_z=O(b+\log U)\) by the geometric tail. Taking real or imaginary parts of its coefficients gives real polynomials \(\widetilde Z_i(n)\) with \(|Z_i-\widetilde Z_i|\le2^{-b}\) on the eligible integer inputs. The elementary Taylor polynomial on a piece exists regardless of how the bank is defined on adjacent pieces.

Write \(T_n(z)=B(n,\widetilde Z(n),z)\). It is monic of degree \(h\) in \(z\), with coefficient degree in \(n\) at most \(g=D\max(1,d_z)\). If a true reading has a real root \(s\) with \(|s-(p+r)|\le E\), then \(|s|,n,|Z_i|,|\widetilde Z_i|\le T\). Telescoping each coefficient monomial one factor at a time bounds the change from \(Z\) to \(\widetilde Z\) in \(B(n,Z,s)\) by the left side of (1). Thus \(|T_n(s)|\le1\). Its factorization into \(h\) monic linear factors gives a complex root \(\alpha\) with \(|\alpha-s|\le1\), including in the presence of repeated roots.

Let \(T_n^\#\) denote coefficient conjugation in the two formal variables \(n,z\). Form the normalized resultant
\[
 R(n,w)=2^{-h^2}\operatorname{Res}_z\bigl(T_n(z),T_n^\#(2w-z)\bigr).
\]
At real \(n\) its factors are \(w-(\alpha_i+\overline{\alpha_j})/2\), over all ordered pairs of roots of \(T_n\) counted with multiplicity. The coefficients are real for all real \(n\) and hence real polynomials. \(R\) is monic of degree \(h^2\) in \(w\), has degree at most \(2hg\) in \(n\) by the Sylvester determinant, and has every \(\Re\alpha_i\) among its real roots. Use the closed enlarged success condition that some real root of \(R(n,\cdot)\) lies in \([x+y-e,x+y+e]\), where \(e=E+1\). It can include further pairs of roots. Every actual success with \((n,M)=1\) satisfies this condition.

## Counting the enlarged regions

Put \(L_0=h^2+2hg\). Replace \(R\) by the product of its distinct irreducible factors in \(\mathbb R[n,w]\), scaling each factor to be monic in \(w\). This is possible since their leading coefficients multiply to a constant. The product retains the same specialized root set at every real \(n\) and has total degree at most \(L_0\). Its discriminant in \(w\) is a nonzero polynomial of degree \(O((L_0+1)^2)\) in \(n\), by squarefreeness over \(\mathbb R(n)\) and the resultant degree bound. Write \(R_0\) for this squarefree product.

For fixed \(x>0\), cut the eligible vertical section in \(y\) at zeros of the discriminant at \(n=xy\) and of \(R_0(xy,x+y\pm e)\), as well as at the rectangle and input-piece endpoints. The latter two polynomial tests have degree at most \(L_0\). If an endpoint polynomial vanishes identically on the line, that endpoint is always a real root and the entire eligible section satisfies the enlarged condition. Otherwise there are \(O((L_0+1)^2)\) cut points. Between them the ordered real roots continue without collisions and none crosses either endpoint. Adding the exceptional points separately gives \(O((L_0+1)^2)\) interval components, including isolated points. The horizontal argument uses \(y>0\) in the same way.

For fixed \(n\), at most \(h^2\) centers \(w\) occur. In coordinates \(n,x\) the area element is \(dn\,dx/x\). On a separated rectangle the derivative of \(x+n/x\) in \(x\) is at most \(-\kappa\), so each center contributes \(O_\kappa(e)\) length in \(x\). Throughout a balanced rectangle its second derivative is \(\gg1/X\). On either monotone half a segment of length \(l\) changes its value by at least \(c l^2/X\), so the length per center is \(O(\sqrt{Xe})\). Since one bank has disjoint \(n\)-pieces in a band of length \(U\), the sum of their areas is \(O_\kappa(h^2Xe)\) in the first case and \(O(h^2 X^{3/2}\sqrt e)\) in the second.

On each piece, rounding integer points in the vertical intervals, applying Fubini, and rounding the horizontal intervals bounds its lattice count by its area plus \(O((L_0+1)^2 X)\). Each original interval has only \(O(1)\) prime divisors of \(M\) comparable to \(X\), since \(M=O(Um)\). Including every pair with such a factor adds \(O(PX)\) pairs per bank. The prime number theorem gives \(\asymp X^2/\log^2 X\) ordered distinct prime pairs in the rectangle. Consequently the separated success probability is at most
\[
 O_\kappa\!\left(J\log^2 X
    \left[\frac{h^2e}{X}+\frac{P(L_0+1)^2}{X}\right]\right).
\]
For the general balanced rectangle replace \(h^2e/X\) by \(h^2\sqrt{e/X}\). These estimates prove the claimed exponents by taking a union over all banks and all roots. They require no algorithm for computing a root or certifying a discriminant sign. The count applies to input-dependent selection among the prescribed equations and branches. A new equation or site array chosen from the input requires its own coverage bound. [Lattice rounding and prime-pair denominator](balanced-prime-pairs-and-frozen-even-modulus-cusp-readings.md#how-many-products-can-fit-a-prescribed-sum)
