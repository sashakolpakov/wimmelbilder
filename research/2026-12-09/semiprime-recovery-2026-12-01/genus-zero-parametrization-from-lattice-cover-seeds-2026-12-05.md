# Parametrizing genus-zero plane components from smooth cover points

Let \(C\subset\mathbb P^2_{\mathbb Q}\) be a geometrically integral plane curve of degree \(d\), specified by a dense homogeneous rational equation. Suppose its smooth normalization has genus zero and a smooth rational point \(P\) on \(C\) is given. There is a deterministic algorithm that computes a basepoint-free integral binary parametrization of \(C\) and its finite list of rational singular points in polynomial bit time in the dense input and the written point. The parametrization covers all smooth rational points. The finite list accounts also for singular rational points with no rational preimage on the normalization. The bit bound includes the numerical degree. No restriction on the singularities is required.

Consequently a component of the lattice cover can use the existing binary listing theorem when it has a smooth seed and genus-zero normalization, even if its degree is greater than two. The binary listing count and cost continue to depend on the computed binary forms and their content and resultant bounds.

## Projection and normalization generators

The case of a line uses its saturated linear map. For \(d\ge2\), choose a rational linear coordinate system in which the original point is \(P=(0,0)\) on the affine chart and the transformed equation \(f(x,y)\) is monic of degree \(d\) in \(y\), with \(f_y(0,0)\ne0\). One way to do this is to take the projective point \([0:1:0]\) outside the union of the curve and its tangent line at \(P\). A small rational point outside that union is found by evaluating the product of the two equations on \(\{0,\ldots,d+1\}^3\). A polynomial of total degree \(d+1\) that vanishes on the entire grid is zero by univariate interpolation in succession. Complete the chosen point and \(P\) to a projective coordinate basis, using them as the second and third columns. The coefficient of \(y^d\) is constant and nonzero. The line \(x=0\) meets \(C\) simply at \(P\) since the chosen point is off the tangent line. These coordinate operations have polynomial written cost.

Write \(K=\mathbb Q(x)[y]/(f)\) and put \(u=1/x, v=y/x\). The equation in the other chart is \(u^df(1/u,v/u)\). It is monic of degree \(d\) in \(v\), and irreducible because the chart change is invertible after localization and the transformed equation has no factor \(u\). The two normalized coordinate rings are the integral closures \(A\) of \(\mathbb Q[x]\) and \(B\) of \(\mathbb Q[u]\) in \(K\). Indeed the original affine rings are already integral over the respective polynomial base rings. These charts cover the smooth normalization, since the projection center lies outside \(C\).

We use Chistov’s Theorem 3 for the following bit-complexity input. For the monic plane equation over \(\mathbb Q\), it constructs its normalization inside the function field in polynomial bit time and computes geometric genus. The proof on printed pages 148–149 constructs explicit \(\mathbb Q[x]\)-module generators, represented in the degree-\(d\) power basis over \(\mathbb Q(x)\). Remark 1 on printed page 132 gives precisely the reciprocal chart above. Applying the theorem to both polynomials thus supplies the two lists of generators in dense rational function coordinates. [Chistov, Theorem 3, Remark 1 and the proof in §4](https://www.mathnet.ru/eng/znsl4537)

## Linear chart membership without a basis conversion

Here is the membership calculation for \(A\). The calculation for \(B\) uses \(u,v\) in place of \(x,y\). Regard \(A\) as a module of coordinate vectors in \(\mathbb Q(x)^d\) using the powers of \(y\). Choose a nonzero common polynomial denominator \(D_0(x)\) for all entries of all supplied generators. The product of their denominators suffices. The module then satisfies
\[
       \mathbb Q[x]^d\subseteq A\subseteq D_0^{-1}\mathbb Q[x]^d
\]
because \(y\) is integral over \(\mathbb Q[x]\). Write \(g_j\) for the generator vectors and \(m_0=\deg D_0\). A vector \(h\) belongs to \(A\) exactly when \(D_0 h\) is polynomial and its residue modulo \(D_0\) belongs to the rational linear span of
\[
            x^k D_0 g_j\pmod {D_0},\qquad 0\le k<m_0.
\]
In fact these residues span the image of \(D_0A\) in \((\mathbb Q[x]/(D_0))^d\), since all multiplier polynomials reduce modulo \(D_0\). Its inverse image in \(\mathbb Q[x]^d\) is precisely \(D_0A\), which contains \(D_0\mathbb Q[x]^d\). If \(D_0\) is constant, the residue space is zero. Use \(D_\infty(u)\) for the denominator in the calculation for \(B\).

For an unknown vector linear in rational coefficients and with a fixed known polynomial denominator, both requirements of this test are linear equations. Polynomiality is a zero-remainder check. After that division, the coefficients of the second remainder must lie in the known rational span. These computations use dense polynomial division and rational linear algebra.

## A finite calculation of the degree-one function

We compute the space \(L(P)\) of functions on the normalization that are regular except for a pole of order at most one at the point over \(P\), again denoted \(P\). At that point \(x\) is a uniformizer. Let \(G(Y)=f(0,Y)/Y\) and put \(e=G(y)/G(0)\in A\). The denominator is nonzero by the projection choice. The image of \(e\) in \(A/xA\) is an idempotent, since \(G(Y)/G(0)\) is congruent to one modulo \(Y\) and to zero modulo \(G(Y)\). Its component is one at \(P\) and zero at every other point above \(x=0\). To see the latter assertion even when other branches are ramified, note that any other point lies above a root of \(G\). The idempotent reduces there to zero in the residue field and is therefore zero in that local Artin factor. The unique branch over the simple affine point \(P\) contributes a residue field \(\mathbb Q\) with ramification index one.

For \(t\in K\) and \(w=xt\), the exact conditions for \(t\in L(P)\) are
\[
        w\in A,\qquad w/x\in B,\qquad (1-e)w/x\in A.              \tag{1}
\]
On the finite chart the first condition makes \(w\) regular, and division by \(x\) is harmless away from its zero fiber. In that fiber the final condition says \((1-e)w\) is zero modulo \(xA\). It therefore requires that \(w\) vanish to the full order of \(x\) at every point except \(P\). At \(P\) the condition is automatic because \(1-e\) vanishes modulo \(xA\) there. The second condition imposes regularity on the other chart, in particular at the points over infinity. Conversely a function with the pole allowance of \(L(P)\) satisfies all three conditions.

Write the two chart representations of a solution as
\[
 w=\frac{1}{D_0(x)}\sum_{i=0}^{d-1} p_i(x)y^i,
 \qquad
 t=\frac{1}{D_\infty(u)}\sum_{i=0}^{d-1} q_i(u)v^i,
\]
where \(p_i,q_i\) are polynomials over \(\mathbb Q\). Uniqueness of the power-basis coordinates gives
\[
 p_i(x)=D_0(x)x^{1-i}\,\frac{q_i(1/x)}{D_\infty(1/x)}.
\]
At infinity \(q_i(1/x)\) is regular and the reciprocal of the denominator has pole order at most \(\deg D_\infty\). Thus every nonzero \(p_i\) has degree at most
\[
                   m=\deg D_0+1+\deg D_\infty.
\]
This finite search space contains every \(w\) needed. Use the coefficients of the \(p_i\) of degree at most \(m\) as unknowns and impose (1) by the chart membership tests. The chart change substitutes \(x=1/u, y=v/u\); multiplication by \(1-e\) is reduced modulo the monic equation. Both operations give rational function coordinates linear in the unknowns with fixed polynomial denominators. Conversely every solution of the linear system belongs to \(L(P)\) after division by \(x\).

The number of coefficients and the degrees of all fixed denominators are polynomial in the data already constructed. For bit bounds one may first clear the rational scalar denominators in the coefficient polynomials. Products of polynomially many polynomial-size factors have coefficient bit lengths bounded by the sum of logarithms of their coefficient \(\ell_1\) norms. Euclidean remainders with fixed divisors can be computed by a triangular linear system, so the reduced coefficients satisfy determinant bounds. Dense polynomial reductions modulo \(f\) take polynomially many degrees and only use powers of its fixed companion matrix of polynomial exponent. The resulting rational linear system therefore has polynomial written size, and exact rational elimination gives its full solution space with polynomial bit work.

By Riemann–Roch at genus zero the space has dimension two. Its constant subspace is one-dimensional, and the constant function one corresponds to \(w=x\) in the system. Choose any linearly independent solution and divide by \(x\) to obtain a nonconstant \(t\). Its polar divisor is exactly \(P\) of degree one. Hence the induced map to the projective line has degree one and \(K=\mathbb Q(t)\).

## Inverting the parameter and listing rational singular points

The affine coordinate functions \(x\) and \(y\) on the normalization have polar divisors of degree at most \(d\), since both have denominator the projective coordinate of the line at infinity. That line cuts a divisor of degree \(d\) on the normalization. Since \(t\) identifies the normalization with the projective line, each coordinate therefore has a rational function expression in \(t\) with numerator and denominator degrees at most \(d\). This also holds for a constant coordinate.

Find the expression for \(x\) by solving
\[
                 \sum_{j=0}^d a_jt^j -x\sum_{j=0}^d b_jt^j=0
\]
in the original power basis over \(\mathbb Q(x)\), clearing polynomial denominators and equating rational coefficients. Every nonzero solution has a nonzero denominator polynomial because \(t\) is transcendental over \(\mathbb Q\). Use the same calculation with \(y\) in place of \(x\). These two systems have polynomial written size. After a common denominator is cleared in the multiplication-by-\(t\) matrix, all powers through \(d\) are powers of one polynomial matrix divided by powers of one polynomial. Their dimensions, degrees and coefficient bits are polynomial by the same norm bound.

Clear denominators in \([x(t):y(t):1]\), divide the univariate gcd of the three coordinates, and homogenize to their maximum degree. A common geometric zero cannot occur at a finite parameter because the gcd was removed, nor at infinity because at least one leading coefficient at the common degree is nonzero. Undo the coordinate change and clear scalar denominators. The resulting basepoint-free map out of the projective line is the normalization map. It is an isomorphism over the smooth locus of \(C\), so every smooth rational point of \(C\) comes from a rational parameter.

For the rational singularities, choose one nonzero homogeneous partial derivative of the original equation. For \(d\ge2\) it is coprime to the irreducible equation and has lower degree. The rational projective intersection procedure for two coprime forms lists their intersections in polynomial bit work. Keep those at which all three partial derivatives vanish. This finite list is independent of the existence of a rational preimage in the normalization. [Rational projective intersection procedure](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#projective-directions-shared-by-several-factors)

## Obtaining the seed from the cover

Use the common curve and rational pairwise intersections as in the line and conic theorem. For each distinct rational irreducible factor \(F_i\), let \(W_i\) be the weight isolating its positive support away from all intersections and off-curve exceptions. Multiply \(W_i\) by the sum of squares of the three homogeneous partial derivatives of \(F_i\). Its positive support now consists exactly of the smooth points remaining on that component. A zero moment therefore leaves only rational singular points and already listed intersections. Keep the rational singularities using the same finite rational intersection test with a nonzero partial. A positive moment gives a smooth rational seed by integer bisection within a cell. The degree increase of the auxiliary weight is \(2(\deg F_i-1)\), and the additional expanded coefficient and exact moment costs are polynomial in the previous written bounds. [Moment and support calculation](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#testing-whether-a-component-has-a-point-away-from-intersections)

A rational irreducible factor with a smooth rational point is geometrically integral. Over \(\overline{\mathbb Q}\) its distinct geometric factors form a transitive Galois orbit. A rational point on one then lies on all, which is singular if there is more than one factor. Thus no separate absolute factorization is needed when a smooth rational seed was obtained. If its computed genus is zero, apply the parametrization above and pass the acquired map to the binary listing theorem. Include singular and intersection exceptions as well, and check the original box and value bounds on every primitive candidate. If the list must be confined to the weighted support, apply the same support check as in the line and conic result. Completeness holds provided every factor with positive smooth exclusive support has genus zero or has some other supplied complete listing. The proof pays the actual binary candidate bound and does not assume a residue lift for the acquired parametrization. [Binary listing and candidate cost](small-value-listing-on-supplied-rational-curves-2026-12-05.md)

The acquisition result extends the lattice-cover listing method. It gives no lower bound for the joint matching and saved-root probability under the original source law, so the all-input quarter-exponent goal remains open.
