# The full adjacent norm cover, its signed critical base, and integral lifts

The full adjacent norm cover is rational but has full generic sign degree. The signed critical value and reflection give separate halvings. The exact integral model below distinguishes this geometry from acquisition of useful lifts; no factoring algorithm or useful-point density is asserted.

This refines the [consecutive norm construction](consecutive-evaluations-in-an-exact-quadratic-norm-field.md) and [clean factor readout](removing-trivial-factors-from-consecutive-evaluation-norms.md). The [critical-square sampler](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md) pays a specific base law. The [selector audit](adjacent-planted-factors-and-square-selector-components.md) treats special subfamilies. Coordinate and degree proofs were developed with the parameter-height auditor. No experiments are used.

## 1. The exact integral cover

Fix integers \(N>1,s\), and put \(C=2s+1\), \(t_0=-s(s+1)\), \(P(X)=X^2-CX\). Let \(d=2k\), \(k\ge2\). The base consists of monic degree-\(d\) polynomials \(F(Y)\) with \(F(t_0)=N\). Its integral coefficient scheme is an affine space of dimension \(d-1\): any two such polynomials differ by \((Y-t_0)E(Y)\), \(\deg E\le d-2\).

The ordered norm cover has \(A\) monic of degree \(k\), \(\deg B\le k-1\), and
\[
 F=A^2+CAB-YB^2,\qquad
 G(X)=A(P(X))+XB(P(X)).                              \tag{1}
\]
Then \(G\) is monic of degree \(d\), \(F(P)=G(X)G(C-X)\). Set \(Z=Y-t_0\). All points of this cover are uniquely written
\[
 A=Z^k+(s+1)u-sv+Z a(Z),\qquad
 B=v-u+Z b(Z),\qquad uv=N,                            \tag{2}
\]
where \(\deg a,\deg b\le k-2\). Indeed \(u=G(s)=A(t_0)+sB(t_0)\), \(v=G(s+1)=A(t_0)+(s+1)B(t_0)\), and their product is \(F(t_0)\). The recovery is unique and uses no division. The exact integral scheme is
\[
       \operatorname{Spec}\bigl(\mathbb Z[u,v]/(uv-N)\bigr)
                       \times\mathbb A_{\mathbb Z}^{d-2}.         \tag{3}
\]
Over \(\mathbb Q\) this is \(\mathbb G_m\times\mathbb A^{d-2}\), using \(v=N/u\). Integral points require integer divisors \(u,v\) and integer remaining coefficients; rationality does not remove divisibility.

The map (1) to the coefficient base is finite. Every coefficient of the monic factor \(G\) is integral over the base coefficient ring, since its roots satisfy the monic polynomial \(F(P(X))\). The unique decomposition of a polynomial in \(X\) as \(A(P)+XB(P)\), obtained using \(X^2=P+CX\), recovers \(A,B\) integrally from \(G\). A finitely generated integral algebra is finite. No flatness or constant degree at singular fibers is claimed.

## 2. Full generic sign degree

Work over \(\mathbb C\). On the ordered-root cover of the base, write the roots as \(\alpha_i=t_0+z_i\). Since \(d\) is even, the sole value constraint is
\[
                    \prod_{i=1}^d z_i=N.              \tag{4}
\]
Its function field is \(M=\mathbb C(z_1,\ldots,z_{d-1})\), with \(z_d=N/(z_1\cdots z_{d-1})\). Permuting the roots gives the usual symmetric coefficient field of the generic monic polynomial with this fixed constant term. Exclude root collisions when making the ordered-root cover.

The squareclasses
\[
             \Delta_i=C^2+4\alpha_i=1+4z_i
\]
are independent in \(M^\times/M^{\times2}\). For \(i<d\), the prime divisor \(z_i=-1/4\) gives valuation one to \(\Delta_i\) and zero to every other \(\Delta_j\) at its generic point. For \(i=d\), use the prime divisor \(z_1\cdots z_{d-1}=-4N\). It is prime in the Laurent polynomial ring: a unimodular monomial change makes its defining monomial one coordinate. It is distinct from the preceding divisors, and the same valuation argument applies. With \(d\ge4\) these distinctness assertions are immediate from the different monomials. Root-collision loci do not contain these generic divisors.

Therefore adjoining \(\beta_i^2=\Delta_i\) gives all \(2^d\) independent signs. Each sign choice gives a monic factor
\[
             G_\epsilon(X)=\prod_{i=1}^d
                    \left(X-\frac{C+\epsilon_i\beta_i}{2}\right)
\]
of \(F(P(X))\). These factors are distinct: applying \(P\) to a selected root identifies its unique \(\alpha_i\), so equality of root multisets identifies every sign. Conversely a factor in the norm cover chooses exactly one root from each pair on this open set. The independent signs act transitively, and the generic degree of (1) is exactly \(2^d\).

Thus a rational total space can map finitely with large degree to a rational base. This differs from a planting whose coherent roots share one quadratic squareclass.

## 3. The signed critical base and the separate reflection quotient

Put \(c=-C^2/4=t_0-1/4\), and introduce the signed critical coordinate
\[
 t=2^dG(C/2)=2^d\bigl(A(c)+CB(c)/2\bigr),\qquad
                         t^2=4^dF(c).                 \tag{5}
\]
The integer \(t\) is well-defined for every integral \(G\), because its degree is \(d\). With \(\beta_i=2r_i-C\) for the roots \(r_i\) of \(G\), evenness of \(d\) gives \(t=\prod_i\beta_i\). Thus fixing this signed coordinate retains exactly the even-sign subgroup. The generic map from the full cover to the base with (5) has degree \(2^{d-1}\), and over the ordered-root field its remaining sign kernel is the full even subgroup. This is a generic statement over the signed base, not a claim about the monodromy of every fixed numerical \(t\) fiber.

The signed base itself is rational affine space over \(\mathbb Q\), of dimension \(d-1\). On the base \(F(t_0)=N\), the value \(F(c)\) is a nonconstant affine linear function: changing \(F\) by \(Y-t_0\) changes it by \(-1/4\). Use \(F(c)\) as one affine coordinate and eliminate it using (5); \(t\) and the other \(d-2\) coordinates are free rational coordinates. This does not identify its integral model with an unconstrained integer cube. Denominator and height conditions remain, and the linked critical-square sampler pays those for its stated laws.

Reflection is the distinct involution
\[
 G(X)\longmapsto G(C-X),\qquad (A,B)\longmapsto(A+CB,-B).
                                                               \tag{6}
\]
It swaps \(u,v\), flips every \(\beta_i\), and preserves \(t\) because \(d\) is even. Its fixed points have \(B=0\), and hence \(F=A^2\). On the open set
\[
                       \operatorname{Disc}(F)F(c)\ne0
\]
it is free, and the norm-cover map is unramified there over \(\mathbb Q\): distinct roots and the nonzero \(\Delta_i\)'s admit the independent simple square-root covers. Quotienting by (6) gives generic degrees \(2^{d-1}\) over the original base and \(2^{d-2}\) over the signed base. This quotient is separate from adjoining the signed critical coordinate.

## 4. Height and acquisition scope

In the shifted \(Z\) basis, if \(\|A\|_\infty,\|B\|_\infty\le H\), direct convolution and evaluation at \(Z=-1/4\) give
\[
 \|F\|_\infty\le(k+1)(2+|C|+|t_0|)H^2,\qquad
 |t|\le\tfrac43\,2^d(1+|C|/2)H.                     \tag{7}
\]
Coefficient work is polynomial in numerical degree and binary heights. These bounds do not supply integral points above a base slice.

An integral lift with \(1<|u|<N\) already gives a verified factor. Fixing \(u=1,v=N\) and freely sampling the remaining integer coefficients gives a cheap nonuniform norm law, but retains trivial endpoints. Rational coordinates do not bypass this: any rational monic factor \(G\) of integral monic \(F(P)\) is integral, hence its endpoints are integer divisors. A rational quotient point need not supply an integral lift.

The critical-square base can be sampled without selecting a global lift and still has the full generic even-sign degree. Thus the earlier small-component example is not universal. The missing composition is a paid integral base law with sufficient useful lifts, or a complete search of slices guaranteed to retain them at the target cost. Rationality and generic degree alone supply neither.
