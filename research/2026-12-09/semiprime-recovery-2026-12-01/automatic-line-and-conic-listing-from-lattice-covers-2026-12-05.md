# Automatic listing on line and conic components of a lattice cover

Use the [projective exception-list setup](projective-exception-list-from-vanishing-forms-2026-12-05.md). The input is a bounded integer-point cover in three variables with a nonnegative polynomial weight, together with a nonzero homogeneous vanishing space of degree \(D\) for its positive support. The vanishing space may be computed from the [lattice moments](vanishing-forms-from-lattice-point-moments-2026-12-05.md). The original small-value tests are a symmetric integer coordinate box and positive rational bounds on the absolute values of three supplied integral homogeneous forms of positive degree with no common nonzero geometric zero. Every desired primitive direction has a representative in the positive support. The support may contain extra points.

This note handles the finite exceptions, rational lines and rationally relevant conics without supplied parametrizations. It also detects curve factors that contain no positive point outside their intersections with other factors. The result lists the entire qualifying set if every factor with such a point is a line or a conic. The costs from [binary listing on a supplied map](small-value-listing-on-supplied-rational-curves-2026-12-05.md) still apply, including the enlarged bounds at nonsingular conics.

## Projective directions shared by several factors

Let \(G\) be the gcd of the vanishing space and let \(G_1,\ldots,G_h\) be its distinct nonconstant irreducible factors over \(\mathbb Q\), scaled to integral homogeneous polynomials. These can be obtained by fixed-variable polynomial factorization. First obtain the finite list \(E\) of actual directions of the cover away from \(G=0\), by the projective exception-list theorem. Also list the rational projective intersections of every pair \(G_i,G_j\), \(i\ne j\). Distinct rational factors have no common geometric component. Bézout's theorem bounds the total number of pairwise intersection occurrences by \(\sum_{i<j}\deg G_i\deg G_j\le D^2/2\).

For clarity, the rational intersection list can be acquired without an oracle. Given two coprime homogeneous forms \(F,J\) of positive degrees, choose a rational point where their product is nonzero and move it to \([0:1:0]\) by an integral unimodular change of coordinates. Such a point can be found on the integer grid with each coordinate between zero and \(\deg F+\deg J\) inclusive. A nonzero polynomial of that total degree cannot vanish on the whole grid, by successive univariate interpolation. Divide the chosen vector by its content and use it as the second column of the unimodular change.

In the affine chart \(Z=1\), the transformed forms have nonzero constant leading coefficients in \(Y\). Their resultant in \(Y\) is a nonzero polynomial in \(X\), by coprimality and Gauss's lemma. Every rational affine intersection projects to a rational root of that polynomial. For each such root, specialize at \(X\) and take the rational roots of the resulting gcd in \(Y\). The constant leading coefficients prevent a specialization from becoming identically zero. At \(Z=0\), the point \([0:1:0]\) is excluded by choice, so the chart \(X=1\) and one univariate gcd give the rational intersections at infinity. Univariate factorization over \(\mathbb Q\) gives exactly the rational roots, with polynomial bit work in the written dense polynomials. The elimination degrees and coefficient heights are polynomial in the input by the Sylvester determinant. This gives a full rational intersection list in polynomial written work. [Lenstra, Lenstra and Lovász, rational polynomial factorization](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

## Testing whether a component has a point away from intersections

Let \(W(x)\ge0\) be the original weight on the integer points of the supplied cells. For each direction in \(E\) take a primitive representative \(p\). For a fixed component \(G_i=0\), use the new weight
\[
        W_i(x)=W(x)
           \prod_{p\in E}\|x\times p\|^2
           \prod_{j\ne i}G_j(x)^2 .                              \tag{1}
\]
We restrict to nonzero points as in the projective exception-list setup. Each cross-product factor vanishes exactly on one of the off-curve directions. Every remaining point of the positive support lies on \(G=0\). The other polynomial factors in (1) then remove every point on any other component. The positive support of \(W_i\) is therefore exactly the part of the original support on \(G_i=0\) and on no other factor.

The degree increase is \(2|E|+2\sum_{j\ne i}\deg G_j\), polynomial in \(D\), since \(|E|\le D^2\). The written factor and point heights are polynomial by the earlier extraction. In fixed dimension the expanded weights have polynomial written length. Compute the exact sum of \(W_i\) over the cells by the moment theorem. If it is zero, no desired point on the component needs further work beyond its already listed rational intersections. Otherwise, retain a cell with positive sum and bisect integer coordinate ranges, using the same positive-sum test for each child, until an integer witness is found. Its normalized direction is a rational point on \(G_i=0\). This supplies a point from the cover even when that point does not pass the original small-value tests. It is used only to parametrize the conic.

Thus components of larger degree with zero exclusive support can be discarded after their intersections are paid for. A component of larger degree with positive exclusive support would need its own rational-point coverage for a complete list.

## Rational lines and conics

The saturated-line parametrization of the previous theorem is available for each rational line, with content bound one. For an irreducible rational quadratic factor, compute the rank of its symmetric matrix over \(\mathbb Q\). A rank-one quadratic is not irreducible. If the rank is two, the conic is a pair of conjugate lines over the algebraic closure and is irreducible over \(\mathbb Q\). Its only rational projective point is the vertex, which is the rational kernel of that matrix. Indeed a rational point on either line lies on its conjugate as well. The vertex can be tested directly.

If the rank is three and the exclusive support is nonempty, use the rational point obtained from (1) as seed. Choose its primitive integer representative and a unimodular coordinate change taking \([0:0:1]\) to that representative. In the new coordinates the conic has equation
\[
                    B(X,Y)+Z L(X,Y)=0,                              \tag{2}
\]
where \(B\) is an integral binary quadratic and \(L\) an integral binary linear form. Smoothness at the seed gives \(L\ne0\). If \(B\) and \(L\) shared a projective root, the corresponding line through the seed would lie on the conic, contrary to smoothness. Thus \(\Delta=|\operatorname{Res}(L,B)|\ge1\).

In these coordinates the map
\[
             [s:t]\longmapsto[sL(s,t):tL(s,t):-B(s,t)]               \tag{3}
\]
has no base point and covers the entire rational conic. The unique direction with \(L(s,t)=0\) maps to the seed. Away from the seed, the parameter is \([X:Y]\), and (2) gives its image under (3). Compose (3) with the unimodular coordinate change for the original coordinates. For each primitive integer pair \((s,t)\), the content removed from (3) is \(\gcd(L(s,t),B(s,t))\). It divides \(\Delta\) by the homogeneous resultant identities, and the unimodular coordinate change preserves that content. The supplied-map listing theorem can therefore use this \(\Delta\) in its value inflation. The argument covers rank-three conics even when determining a rational point from the coefficients alone would be costly.

## Lifting primitive residue points at good reduction

Here is a sufficient test that gives the sharper binary resultant bound without a separately supplied parameter lift. Suppose a primitive ambient residue point modulo \(q\) lies on (2) and gives common vanishing of the original forms. Assume \(\gcd(q,\Delta)=1\). This test also allows points that reduce to the seed at some primes dividing \(q\).

Use an integral unimodular change in \(X,Y\) to write \(L=kY\), where \(k>0\) is the gcd of its coefficients. Write \(B=\alpha X^2+\beta XY+\gamma Y^2\). In these coordinates \(\Delta=|k^2\alpha|\), by the binary resultant of a linear form and a quadratic. Hence \(k,\alpha\) are units modulo \(q\). For the given residue triple \((x,y,z)\) define
\[
                  r=-\alpha^{-1}(kz+\beta x+\gamma y)\pmod q.
\]
Equation (2) gives \(x^2=yr\). The change of coordinates \((x,y,z)\mapsto(r,x,y)\) is invertible modulo \(q\). Under it the map in (3) becomes \((ks^2,kst,kt^2)\).

Split \(q=q_0q_1\) into the prime-power part on which \(y\) is nonunit and its coprime complement. This split requires only \(q_0=\gcd(q,y^M)\) for \(M=\lceil\log_2q\rceil\), then exact division to obtain \(q_1\). On \(q_1\) use \((s,t)=(x,y)\). Its three quadratic products are \(y(r,x,y)\) because \(x^2=yr\). On \(q_0\), primitivity forces \(r\) to be a unit at every prime: if both \(y\) and \(r\) vanished modulo a prime then \(x\) would also vanish. Use \((s,t)=(r,x)\) in this part. Its three products are \(r(r,x,y)\). The Chinese remainder theorem glues the two primitive pairs and their unit scalars, omitting empty parts. Thus (3) evaluates to a unit multiple of the original residue point modulo \(q\). Homogeneity gives common raw pullback vanishing, which is the parameter condition in the binary theorem. If the good-reduction test fails, the supplied-map listing can still use the actual resulting binary resultant.

## Completion and cost

Collect the finite exceptions, the pairwise intersections and the singular vertices. For the remaining line and nonsingular conic factors with exclusive support, use the acquired parametrizations in binary listing. Normalize every candidate direction to its primitive representative, test the actual box and original form values on every candidate, and deduplicate the directions that pass. These steps give a complete list under the component coverage condition in the opening statement. If the direction must also have a representative in the original weighted support, intersect each supplied cell with the linear equations \(x\times p=0\) for the candidate direction \(p\) and test whether the original weight has positive sum on that intersection. This handles a cover with additional restrictions that are not preserved by scaling.

The off-curve work, factorization, pairwise intersections, moment tests and conic parametrizations have polynomial written cost at fixed dimension and numerical input degrees. In addition, the line and conic searches pay the exact binary listing bounds, including content inflation, expanded degrees and rejected candidates. This result removes the need to supply maps on the line and conic components of the locus. It supplies no incidence lower bound for useful inputs under the original joint matching and saved-root law. The all-input quarter-exponent goal remains open.
