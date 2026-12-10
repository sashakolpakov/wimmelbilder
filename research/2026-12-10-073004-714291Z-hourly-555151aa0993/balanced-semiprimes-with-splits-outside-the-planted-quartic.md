# Balanced semiprimes with splits outside the planted quartic

Fix a balance constant \(C>1\). Among the odd semiprimes \(X\le N=pp'\le2X\) with \(p<p'\le Cp\), at most
\[
          \sqrt X\,\exp(O(Q)),\qquad L=\log(2X),\qquad
                         Q=(L(\log(2L))^3)^{1/4},                         \tag{1}
\]
admit even one global split outside its planted quartic in the union of the squarefree, screened native rank-two charts below. The field-height cutoff may have \(\operatorname{poly}(L)\) bits. The union includes every possible draw of the clean local polynomial and every allowed short perturbation. The proof constructs \(\exp(O(Q))\) rational lines and points in the plane of the **signed integer endpoint factors**, common to the entire dyadic input range. Every split outside its chart's quartic has its endpoints in that set. ROOT proposed the cross-input count and its fixed-coordinate refinement. [Clean rank-two planes](clean-rank-two-planes-for-fixed-critical-norm-fields.md) · [Integral norm residue listing](listing-integral-norm-residues-on-clean-field-planes.md)

## Charts and the list common to all inputs

Write \(Z=\xi(\xi-1),\ w=2\xi-1,\ l=w^2=1+4Z,\ \delta=-1/4\). The native degree is \(d=2k\), where \(k=3^j\ge9\) is of order \((L/\log(2L))^{1/4}\), and \(h=k-2\). The chart has a monic squarefree \(S\in\mathbb Z[Z]\) of degree \(h\), with \(S(0)=1,\ S(\delta)=\delta^h\). Its monic \(E\in\mathbb Q[Z]\) has degree \(k\), \(E(0)=0,\ E(\delta)=\eta=2^{-d}\). Its remainder \(e=E\bmod S\) is an integral polynomial prime to \(S\). The slope \(z_0\) is a nonzero rational. For rational field coordinates \(u,H\), put
\[
\begin{aligned}
    X_u&=E+uSl,\qquad D=(u^2-N)+(4u^2-H)Z+z_0^2 Z^2,\\
    F&=X_u^2-S^2lD .
\end{aligned}                                                            \tag{2}
\]
The planted quartic is \((4u^2-H)^2=4z_0^2(u^2-N)\). A global split of the irreducible field polynomial means \(F(\xi(\xi-1))=G(\xi)G(1-\xi)\), with \(G\) monic integral of degree \(2k\). The clean reduction ensures that \(G(0),G(1)\) are proper signed factors of \(N\). The identity at \(\delta\) gives \(G(1/2)=\pm\eta\).

Use fixed constants in \(q\le L^{O(1)}\), in the bounds \(\|S\|_\infty,\|e\|_\infty\le L^{O(1)}\), and in the field height \(\log(2+\|F\|_\infty)\le L^{O(1)}\) in the displayed \(Z\) coordinate. There are polynomially many choices of \(q,k\) and at most \(q^{2k}\) monic local polynomials \(J\) per choice. The binary reduction and \(J\) determine the centered CRT data, including the local endpoint choices up to orientation. The squarefree screen uses \(S_t=S_{\rm initial}+2qtZl\) on a grid of \(O(k)\) values, followed by reconstruction of \(E,z_0\). Its optional cubic correction adds \(2qZlP\) to \(E\), with four coefficients of \(P\) in a polynomial-size grid. The argument also applies to any chart family enumerable in \(\exp(O(Q))\) bit operations across the dyadic input range, with the same guards, polynomial-bit data and the clean factor readout. In (2) the possibly large translation used to define \(\xi\) does not enter \(S,E,z_0\). One can enumerate this superset throughout the dyadic range without knowing \(N\). [Squarefree screen and cubic perturbations](vertical-square-searches-and-a-fixed-trace-on-clean-norm-planes.md)

In each chart the monic quotient \(T(\xi)=S(\xi(\xi-1))\) is squarefree because \(S(\delta)\ne0\). The integral remainder \(g=G\bmod T\) has prescribed absolute norm \(|\operatorname{Res}(S,e)|^2\in[1,\exp(O(Q))]\), by (2) and the Sylvester determinant bound. The field-height guard gives a uniform coefficient cap for \(g\) with polynomially many bits. The residue listing enumerates these remainders in \(\exp(O(Q))\) bit work per chart, including the cases in which \(T\) is reducible. Use the relative norm test \(g(\xi)g(1-\xi)=e^2\bmod T\) and allow both choices of the oriented local factors. Thus the number and generation cost of all chart–remainder pairs are still \(\exp(O(Q))\). The two midpoint signs can be tried independently. [Norm, height and listing bounds](listing-integral-norm-residues-on-clean-field-planes.md#the-small-norm-and-height-on-the-whole-plane)

## The linear equations independent of the input product

Put \(R=\mathbb Q[Z]/S\). It is a product of number fields, and \(l,E\) are units in \(R\). Write the fixed remainder as \(a+wb\), with \(a,b\) represented in degrees \(<h\). In \(R\) it satisfies
\[
                            a^2-lb^2=E^2.                               \tag{3}
\]
Write the full \(G=A+wB\), with \(A\) monic of degree \(k\) and \(\deg B\le k-1\). Its midpoint sign fixes \(c=(G(1/2)-a(\delta))/S(\delta)-\delta^2\). Consequently
\[
       A=a+S[Z^2+\alpha(Z-\delta)+c],\qquad B=b+S(\beta Z+\gamma).
\]
Equate \(A^2-lB^2\) with (2) modulo \(S^2\), cancel their common term modulo \(S\), then divide by \(2l\) in \(R\). Since \(Z-\delta=l/4\), this gives
\[
         \tfrac14 a\alpha-(Zb)\beta-b\gamma-Eu=d_g,\qquad
 d_g=-\frac{a^2-lb^2-E^2}{2lS}-\frac{a(Z^2+c)}{l}\quad\text{in }R.     \tag{4}
\]
The numerator in the first quotient is divisible by \(S\) using the written representatives. Neither \(N\) nor \(H\) occurs in (4). The endpoints are \((U,V)=(A(0)-B(0),A(0)+B(0))\). If the four columns have rational rank at least three, the consistent solutions of (4) map to an affine line or a point in \((U,V)\). Inconsistent systems are discarded.

## The remaining ranks

Suppose \(S_0\mid S\) has degree at least \(h-1\) and \(B=0,\ A=\epsilon E\bmod S_0\) with one sign \(\epsilon=\pm1\). The full norm identity gives \(A^2=X_u^2\bmod S_0^2\), and the factor \(A+\epsilon X_u\) is a unit modulo \(S_0\). Thus \(A=\epsilon X_u\bmod S_0^2\), and this is equality of polynomials since \(k<2(h-1)\). It follows that \(D=(B/S)^2\) in \(\mathbb Q(Z)\). A quadratic polynomial with leading coefficient \(z_0^2\ne0\) that is a rational-function square has zero discriminant, giving the planted quartic.

If \(b=0\), equation (3) makes \(a/E\) a sign in each field factor of \(R\). A common sign gives the quartic by the observation with \(S_0=S\). With different signs the columns \(a,E\) are independent over \(\mathbb Q\), so (4) fixes \(\alpha,u\). Hence \(U+V=2A(0)\) is fixed, and we retain this one line.

Suppose \(b\ne0\) and the rank is at most two. If \(b,Zb\) are dependent, \((Z-\theta)b=0\) for some rational \(\theta\). As \(S\) is squarefree, \(b\) is supported only on the factor \(Z-\theta\). The columns \(E,b\) are independent, so \(a=sE+tb\) with rational \(s,t\). On \(S_0=S/(Z-\theta)\), equation (3) forces \(s=\pm1\). The degree observation applies. This deals also with screens that leave a rational root of \(S\).

If \(b,Zb\) are independent, there are rational affine polynomials \(L_1,L_2\) with \(a=bL_1,\ E=bL_2\) in \(R\). Both \(b,L_2\) are units. Equation (3) gives \(L_1^2-L_2^2=l\) as a polynomial identity since \(h>2\). One of \(L_1\pm L_2\) is a nonzero constant \(\lambda\), and the other is \(l/\lambda\). In \(R[w]/(w^2-l)\) this gives
\[
               a+wb=\epsilon E\,\frac{\lambda+w}{\lambda-w}.
\]
Indeed \(\lambda^2-l=\pm2\lambda L_2\) is a unit in \(R\). Write \((\lambda-w)^2G=A'+wB'\). Then \(B'=0,\ A'=\epsilon(\lambda^2-l)E\bmod S\). Its norm is \((\lambda^2-l)^2 F\), so the same difference-of-squares argument modulo \(S^2\) gives
\[
                     A'=\epsilon(\lambda^2-l)X_u .
\]
This equality is exact because \(\deg A'\le k+1<2h\). The norm identity now gives \(D=(B'/[(\lambda^2-l)S])^2\), again the quartic. These cases exhaust (4). Its rational linear algebra and all the endpoint projections use polynomial bit work per retained pair.

## Counting the inputs

A balanced semiprime split gives two signed integers of absolute value \(O_C(\sqrt X)\). On any retained nonconstant line, a coordinate varying along it determines the other coordinate. There are \(O_C(\sqrt X)\) choices of that integer. A point permits one product. Summing over the common list proves (1). There are \(\gg_C X/(\log X)^2\) such semiprimes, by taking primes in two disjoint fixed proportional subintervals of \((\sqrt X,\sqrt{2X})\) with the prescribed balance. Thus the exceptional proportion is at most \(X^{-1/2+o(1)}\). At the native coverage height the clean bank also supplies a planted split for each such semiprime. The proportion here counts inputs admitting an off-quartic split, even a single one. [Prime number theorem](https://dlmf.nist.gov/27.12#E5)

For unbalanced semiprimes an axis-parallel line with a fixed integer operand \(c\), \(1<|c|\le2X\), supplies a public gcd test. Collect all these \(c\)'s in the same \(\exp(O(Q))\) bit budget. For every actual endpoint on that line, \(\gcd(c,N)=|c|\) is proper. On all lines where both coordinates vary, at least one signed operand of a positive product at most \(2X\) has absolute value at most \(\sqrt{2X}\). Choosing that coordinate and its value counts \(O(\sqrt X)\) possibilities per line without a balance hypothesis. Isolated points still contribute at most one product. Therefore the bound (1) holds for all odd squarefree semiprimes left after the public gcd tests, with an absolute implied constant. The potentially numerous inputs caught by a fixed operand are accounted for by the tests themselves.

## Recovering a proper factor on an individual input

For any odd nonsquare composite \(N\in[X,2X]\) admitting a split outside the quartic in one of the height-bounded clean charts, the common list yields a proper factor in \(\exp(O(Q))\) bit work, for any balance of the operands. Intersect every listed line \(aU+bV=c\), with denominators cleared, with \(UV=N\). When \(ab\ne0\), an integer square-root test on the discriminant of
\[
                           aU^2-cU+bN=0
\]
and exact division give at most two integral candidates for \(U\). For an axis-parallel line, test its fixed coordinate directly. For an isolated point, test the two coordinates. Retain a signed integer operand only when \(1<|U|<N\) and \(|U|\mid N\), using the same test for \(V\). The clean readout guarantees such an operand on any line or point containing an actual off-quartic endpoint pair. Each test takes polynomial bit work, and divisibility alone certifies the factor even when a candidate has no field lift. The independent reviewer observed this consequence of the endpoint lines.
