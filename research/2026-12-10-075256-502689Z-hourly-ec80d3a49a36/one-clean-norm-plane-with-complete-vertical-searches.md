# One clean norm plane with complete searches on every vertical

One can choose a **single** small-coefficient perturbation of a clean rank-two norm plane such that, at every subsequently specified rational horizontal coordinate, all global square fields in a written height box can be listed completely. The perturbation is chosen and certified before that coordinate is given. Its expected setup cost is \(\exp(O(d\log d))\operatorname{poly}(\mathcal S)\), where \(d\) is the native field degree and \(\mathcal S\) is the written input length. The construction retains every compatible planted operand pair and the small absolute norm used by the residue-listing theorem. It does not choose a horizontal coordinate containing a useful field.

The fixed-pole right-factor menu, the disjoint-pair codimension argument and the small-coefficient extension were proposed by the external research thread in its 10 December 2026 coordination messages at 07:29–07:31 UTC. The present proof gives an explicit certificate and charges its algebraic-number-field computation. It extends the previously acquired [two-plane vertical contractor](vertical-square-searches-and-a-fixed-trace-on-clean-norm-planes.md); the [clean plane](clean-rank-two-planes-for-fixed-critical-norm-fields.md), [parity resolvents](complete-square-searches-on-norm-preserving-replacement-field-pencils.md) and [bounded norm-residue list](listing-integral-norm-residues-on-clean-field-planes.md) are used with their stated interfaces.

## 1. The preserved plane and its poles

Use a native chart with \(d=2k\), \(k=3^j\ge9\), \(h=k-2\), \(l=1+4Z\), \(\delta=-1/4\), and \(\eta=2^{-d}\). The supplied odd nonsquare input is \(N\). The integral monic polynomial \(S\) has degree \(h\), is squarefree, and satisfies \(S(0)=1\), \(S(\delta)=\delta^h\). The rational monic \(E\) has degree \(k\), with \(E(0)=0\), \(E(\delta)=\eta\), and \(\gcd(S,E)=1\). The supplied \(z_0\ne0\) is a half-integer with \(2z_0\) odd. These are the clean-plane data; if needed the finite squarefree screen in the two-plane source is performed first and the reference data reconstructed. The plane is
\[
 F_{u,H}=E_P^2+NS^2l-z_0^2S^2lZ^2+2uSlE_P+H B,
 \qquad B=S^2lZ,\qquad E_P=E+2qZlP.                         \tag{1}
\]
Here the local prime \(q>3\) is supplied, and now \(\deg P\le h-3\). Put \(m=h-2\), the number of coefficients of \(P\), and \(s=\lfloor m/2\rfloor\ge2\).

Every such perturbation preserves the endpoints, signed midpoint, binary reduction, complete local reduction and next-to-leading factor coefficient of each designated factor
\[
 G(\xi)=E_P(Z)+uSl+(2\xi-1)S(v+z_0Z),\quad
 Z=\xi(\xi-1),\quad v^2=u^2-N,\quad H=4u^2-2z_0v.             \tag{2}
\]
Indeed its change is exactly \(2qZlP\), of \(Z\)-degree at most \(h-1<k\), vanishing at \(0,\delta\). The field-height cap can be increased by the explicit coefficient bound from this formula for any written operand range; retaining the identity does not assert membership in an unchanged height box. In a native chart coprimality \(\gcd(S,E_P)=1\) holds for every integral \(P\): modulo \(q\), a common factor of \(S_q,E_P\) would, after substitution \(Z=\xi(\xi-1)\), divide the prescribed irreducible local factor of degree \(d\), with smaller positive degree. The possible denominator two is a unit modulo \(q\). The algorithm nevertheless checks this rational gcd explicitly.

For fixed \(P,u\), the map to the vertical parameter is
\[
 f_{P,u}(Z)=-F_{u,0}/B=a_P(Z)+u b_P(Z),\qquad
 a_P=z_0^2Z-N/Z-E_P^2/(S^2lZ),\quad
 b_P=-2E_P/(SZ).                                         \tag{3}
\]
Its degree is \(d\). Its pole set \(\Omega\) consists of \(0,\delta,\infty\) and the \(h\) roots of \(S\). The first two poles are simple and every other pole is double. The orders and locations do not depend on \(u\). At a root of \(S\) the double-pole coefficient is nonzero; the term linear in \(u\) has at most a simple pole. At infinity the leading term is \(-Z^2/4\), also independent of \(u\).

## 2. A finite list containing every possible right factor

Suppose for some complex \(u\) that \(f_{P,u}=A\circ g\) with \(\deg A,\deg g\ge2\). The outer rational function \(A\) has at least two poles. If it had just one pole, that pole would have order \(\deg A\), and all poles of the composite would have order at least two, contradicting the simple poles in (3).

Select two distinct poles of \(A\), and change the coordinate of \(g\) by a Möbius transformation so that they become zero and infinity. The two complete fibers of \(g\) over those values are disjoint effective divisors supported on \(\Omega\). Each point has multiplicity at most two, because the composite pole orders are at most two. Consequently \(g\), up to a nonzero scalar which does not change \(\mathbb C(g)\), belongs to the following fixed menu. Assign to each point of \(\Omega\) one of the five orders
\[
                         0,\ 1,\ 2,\ -1,\ -2;                         \tag{4}
\]
retain assignments of total degree zero whose positive and negative degrees agree in a number between \(2\) and \(\lfloor d/2\rfloor\). The corresponding ratio of linear factors has that divisor, including its assigned order at infinity. There are at most \(5^{h+3}\) menu entries. All coefficients lie in a splitting field of \(S\). Repeated representations are harmless. The menu depends only on \(S\), and includes every nontrivial right factor of every member (3), for every complex \(P,u\) having the stated pole set.

For a written menu entry \(g=a/b\) in lowest terms, set
\[
 \Gamma_g(X,Y)=a(X)b(Y)-a(Y)b(X).
\]
Use the common denominator \(D(Z)=S(Z)^2l(Z)Z\) in (3), and form the two polynomial numerators \(M_0,M_1\) of \(a_P(X)-a_P(Y)\) and \(b_P(X)-b_P(Y)\), respectively, on denominator \(D(X)D(Y)\). If \(f_{P,u}\in\mathbb C(g)\), then
\[
                       \Gamma_g\mid M_0+uM_1 .                         \tag{5}
\]
This follows by writing a rational function of \(g\) as a ratio of polynomials and clearing denominators. The fibers of \(g\) are generically reduced in characteristic zero, and \(\Gamma_g\) has no vertical or horizontal component. Thus denominators of (3) do not create a component on which the asserted divisibility could fail.

Our certificate requires that (5) have **no** complex solution \(u\), for every menu entry. This is an exact finite test. For example, compute the remainder of \(M_0+uM_1\) on division by the single polynomial \(\Gamma_g\), with any fixed monomial order. It has the form \(R_0+uR_1\). Its vanishing is a linear system for the one scalar \(u\). Equivalently, and avoiding coefficient growth from repeated division, solve the coefficient system
\[
                   M_0+uM_1=\Gamma_g W(X,Y)                            \tag{6}
\]
for \(u\) and the coefficients of \(W\) of total degree at most \(2d\). This bound is sufficient because \(M_i\) have total degree at most \(2d\). The system has \(O(d^2)\) rows and columns. Consistency over the written splitting field is equivalent to consistency over \(\mathbb C\). A passing certificate therefore proves geometric indecomposability of \(f_{P,u}\) for **all** complex \(u\), including exceptional values of its finite discriminant.

## 3. Polynomial-size coefficient grids have constant acceptance

Fix one menu entry \(g\). Choose \(s\) disjoint pairs \((x_i,y_i)\) of distinct nonpole points with \(g(x_i)=g(y_i)\), using distinct generic fibers. The choice is possible because \(\deg g\ge2\). All \(2s\) points are distinct and avoid zeros of \(ZlS\). Evaluation of \(E_P\) at these points is a surjective affine map in the \(m\) coefficients of \(P\): its linear part is ordinary interpolation at \(2s\le m\) points, followed by multiplication by nonzero scalars. These points are used only to prove the probability bound; the certificate does not construct or enumerate them.

For every fixed complex \(u\), each equality
\[
                         f_{P,u}(x_i)=f_{P,u}(y_i)                    \tag{7}
\]
is a nonconstant quadratic in its own two evaluation coordinates. In particular the coefficient of \(E_P(x_i)^2\) is a fixed nonzero scalar. The pairs use disjoint coordinates. Their common zero set in the \((P,u)\) space has dimension \(m+1-s\) and degree at most \(2^s\). One may see the dimension successively from the monic quadratic in each new evaluation coordinate; the degree bound is affine Bézout for these \(s\) equations of total degree at most two, including the terms \(uE_P\). Its projection closure in coefficient space has dimension at most \(m+1-s\) and degree at most \(2^s\). It contains every \(P\) for which (5) is consistent, since that divisibility forces (7) on the chosen fibers.

For completeness, a complex algebraic set of degree \(D_0\) and dimension at most \(v\) meets an integer Cartesian grid of side \(T\) in at most \(D_0T^v\) points. Apply the claim to its irreducible components. If a component has positive dimension, choose a coordinate nonconstant on it; each fixed-coordinate slice has dimension one less and degree at most that component's degree. Sum over the \(T\) slices and use induction. A zero-dimensional component contributes at most its degree. The same induction works for the remaining coordinate grids. The degree of a linear projection closure does not exceed the degree of its source; this follows by intersecting with generic linear spaces of complementary dimension and lifting those intersections.

Thus for independent uniform coefficients in \(\{0,\ldots,T-1\}\),
\[
 \Pr\{\text{some menu certificate fails}\}
                  \le 5^{h+3}\,2^s/T^{s-1}.                           \tag{8}
\]
Also impose the finite-branch guard at \(u=0\) from the two-plane source. With \(e_0=3k-1\) and \(\Delta(P,u,H)=\operatorname{disc}_Z F_{u,H}\), it is
\[
 C(P,0)\ne0,\qquad
 C(P,u)=[H^{e_0}]\Delta\,
                   \operatorname{Res}_H(\Delta,\partial_H\Delta).      \tag{9}
\]
The polynomial in the \(P\)-coefficients in (9) is nonzero: the cubic subspace already has this property by the one-site and two-site jet proof in the two-plane source, and \(m\ge5\). Its total coefficient degree is at most \(D_P=2e_0(4d-4)<12d^2\), irrespective of the number of coefficients of \(P\). Grid rejection for (9) is at most \(D_P/T\). One computes only (9) at the trial \(P\), not its full many-variable coefficient expansion.

For example choose the public integer \(T=(100(d+1))^6\). Since \(s\ge2\) and \(h\le2s+4\), the bound in (8) is at most \(195312500/T\) when \(T\ge50\). Together with \(D_P/T\) this is less than \(1/4\) for \(d\ge18\). Draw a uniform coefficient vector, test the rational gcd, (9), and all systems (6), and repeat on failure. Every accepted plane has the required universal certificate, and the expected number of trials is at most \(4/3\). The retained distribution is the exact grid law conditional on these public tests. There is no conditioning on a future horizontal address.

## 4. The exact field and bit invoice

All menu entries can be constructed in an explicit number field \(K\) containing every root of \(S\), with \([K:\mathbb Q]\le h!\). The degree bound is numerical and is charged. Here is a uniform way to keep the representation bounded. Factor over the current number field, adjoin a root of a remaining nonlinear factor of \(S\), and update a primitive element by \(\theta\mapsto\theta+c\alpha\). In a compositum of degree \(D_1\), at most \(D_1(D_1-1)/2\) integers \(c\) fail to distinguish all embeddings. Testing \(c=0,\ldots,D_1^2\), by squarefreeness of the characteristic polynomial of multiplication by \(\theta+c\alpha\), finds a primitive element. The current field is a field at every step because the adjoined polynomial is irreducible there. At most \(h\) additions are needed.

Let \(R=2+\|S\|_\infty\). The resulting primitive element is an integral linear combination of at most \(h\) roots of \(S\), each multiplier at most \((h!)^2\); each conjugate has magnitude at most \(h(h!)^2R\). Its monic minimal polynomial therefore has coefficient bit lengths polynomial in \(h!\) and the written data. Coordinates of the previously adjoined roots in the power basis have the same type of bound: use the integral trace-pairing matrix of \(1,\theta,\ldots,\theta^{D_1-1}\), whose determinant is nonzero, and solve for each integral root by Cramer's rule. The entries and determinants have polynomial bit lengths by the conjugate bound. This also bounds the tower conversions and the data supplied to each factoring step.

Polynomial-time factorization over a supplied number field is uniform in its degree and binary coefficients, as in [A. K. Lenstra, Theorem 4.5](https://ir.cwi.nl/pub/2541/2541D.pdf#page=9). The splitting-field bootstrap and its polynomial dependence on the numerical Galois-group order are also explicit in [Landau–Miller, Theorem 3.5, printed page 195](https://www.cs.cmu.edu/~glmiller/Publications/Papers/LaMi85.pdf#page=17). Thus the above construction and its written output take \((h!)^{O(1)}\operatorname{poly}(\mathcal S)\) bit work; no fixed-degree constant is used. This does not invoke an integer-factorization oracle or a class-group algorithm.

In that field each divisor ratio has degree \(O(d)\) and polynomial written length in \(h!\) and \(\mathcal S\). Fraction-free linear algebra over \(K\), or ordinary exact field arithmetic with determinant bounds, solves (6) in the same polynomial bound. There are at most \(5^{h+3}\) entries. Computing the single rational discriminant and resultant in (9) has polynomial cost in \(d\) and \(\mathcal S\). The full preprocessing invoice is consequently
\[
                    \exp(O(d\log d))\operatorname{poly}(\mathcal S).   \tag{10}
\]
The grid points, interpolation points in the probability proof and complex horizontal parameters are not numerically approximated by the algorithm. All actual tests are exact rational or number-field operations. The expected time in (10) includes rejected trials.

## 5. Primitivity and the full even sign kernel at every address

Fix any complex \(u\) after certification. The root monodromy of \(F_{u,H}\) over \(\mathbb C(H)\) is transitive. It is primitive because \(f_{P,u}\) is indecomposable: a nontrivial block corresponds to a proper intermediate field between \(\mathbb C(f_{P,u})\) and \(\mathbb C(Z)\); Lüroth's theorem writes that field as \(\mathbb C(g)\), giving precisely an excluded rational composition.

Finite branch values need not be simple at this address. Only the fixed poles are used next. Over the completed ordered-root field at \(H=\infty\), the ramification index is two, the least common multiple of the pole orders in (3). In its uniformizer, \(l(\alpha_i)=1+4\alpha_i\) has valuation \(+2\) on the branch approaching \(\delta\), valuation \(-1\) on each of the two escaping branches, and zero on every other branch. All local units over the complex Laurent-series field are squares. The extension adjoining the square roots of the \(l(\alpha_i)\) therefore contains an inertia element fixing all ordered roots and changing the signs of exactly the two escaping square roots.

Conjugate this pure pair flip by the root monodromy. Draw the graph on the \(d\) roots with the resulting pairs as edges. Its connected components form a block system for the transitive primitive root group. Since it has an edge, the graph is connected. Pair flips along a connected graph generate the full even subspace of \(\mathbb F_2^d\). Conversely
\[
                         \prod_i l(\alpha_i)=4^d F_{u,H}(\delta)=1      \tag{11}
\]
excludes every odd flip. Thus the kernel is exactly all even sign changes, without needing an \(S_d\) assertion at exceptional addresses.

For either prescribed product sign, the signed sums \(\sum_i\epsilon_i\sqrt{l(\alpha_i)}\) form a single orbit of size \(D=2^{d-1}\). They are distinct: under the full even kernel the individual square roots transform by distinct characters when \(d\ge3\), so they are linearly independent over the ordered-root field. The two parity resolvents are therefore absolutely irreducible over \(\mathbb C(H)\), each of degree \(D\) in the signed-trace coordinate. This conclusion is valid at **every** complex \(u\), not just where (9) evaluated at that address is nonzero.

## 6. The acquired query and the preserved native cost

Given a rational \(u\), impose integrality and the original binary and local coefficient conditions on (1). They give either an empty set or one rational arithmetic progression \(H=H_0+t j\), found by exact gcd and CRT. Here \(t\ne0\); its integral field slope is nonzero. The written field-height bound restricts \(j\) to an interval of length at most \(2H_F+1\). Form both parity resolvents on this progression by the existing cosh/sinh–Newton construction. Their absolute irreducibility follows from Section 5 and survives the invertible affine change of parameter. The complete unequal-box curve contractor, including the exact pullback-square postfilter and singular specializations, lists every eligible square field at this address with expected work
\[
 (2+2H_F)^{1/2^{d-1}}\exp(O(d))
       \operatorname{poly}(\mathcal S+\operatorname{bits}(u,H_F)).        \tag{12}
\]
The list includes all signed traces; it is not restricted to the designated trace \(-4z_0\). The coefficient and height filters are those of the held plane. Equations (10) and (12) give the claimed operation, with one preprocessing for arbitrarily many separately charged queries.

For native \(L=\log(2N)\), \(d\asymp(L/\log(2L))^{1/4}\), and \(Q_N=L^{1/4}(\log(2L))^{3/4}\), (10) is \(\exp(O(Q_N))\) when the written chart data have polynomial bit length. The longer perturbation has degree below \(h\) and coefficients \(\operatorname{poly}(d,q)\); hence \(E_P\bmod S\) still has that coefficient bound. Its nonzero resultant satisfies \(\log|\operatorname{Res}(S,E_P)|=O(d\log(dq))=O(Q_N)\). The acquired norm-residue inventory therefore keeps its quarter-scale cost. Moreover the entire possible perturbation grid has cardinality \(T^m=\exp(O(d\log d))\), so a native common-input census can include all its possibilities without changing that exponent. These facts would fail for an uncharged exponentially large coefficient perturbation; the polynomial grid is part of the construction.

The preserved identity (2) guarantees the same designated factor support, with the stated height adjustment. The theorem gives no useful horizontal coordinate, no additional split outside the designated quartic, and no mixing or incidence estimate. It is a complete vertical contractor on one publicly chosen plane. The all-input \(L_N[1/4,O(1)]\) factor-recovery target remains open.
