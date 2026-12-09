# Listing bounded plane-curve points in a smooth residue class

Let \(F\in\mathbb Z[X,Y,Z]\) be a homogeneous polynomial of degree \(d\ge1\), irreducible over \(\mathbb Q\). Supply an integer bound \(H\ge1\), a modulus \(q\ge2\), and a projective residue represented by \(a\in(\mathbb Z/q)^3\). Require that the coordinates of \(a\) generate the unit ideal, that \(F(a)=0\) modulo \(q\), and that the three entries of \(\nabla F(a)\) generate the unit ideal. A point is in this class if its primitive integer vector reduces to a unit multiple of \(a\). Its height bound is on that vector in the original coordinates.

Fix a numerical degree \(D\ge1\) and let
\[
  r=\binom{D+2}{2}-\binom{D-d+2}{2},
\]
where the second term means zero for \(D<d\). If \(r\ge2\) and
\[
                    r^2 2^{r-1}H^{4D}<q^{2(r-1)},                \tag{1}
\]
there is a deterministic algorithm listing **all** points of height at most \(H\) on \(F=0\) in the supplied class. It uses polynomial bit work in the written inputs and the numerical degrees \(d,D\), and the list has at most \(dD\) directions. There is no genus or rational parametrization requirement. The algorithm constructs its auxiliary equation without first acquiring any bounded points in the class.

## One chart over the residue ring

Put \(R=\mathbb Z/q\) and \(g=\nabla F(a)\) in \(R^3\). Euler's identity gives \(g\cdot a=0\). Use extended gcd to find vectors \(u,v\in R^3\) with \(u\cdot a=1\) and \(g\cdot v=1\). Set \(w=g\times u\). The matrix over \(R\) with columns \(w,v,a\) has determinant
\[
           (g\times u)\cdot(v\times a)
           =(g\cdot v)(u\cdot a)-(g\cdot a)(u\cdot v)=1 .
\]
Lift its entries to integers to give a matrix \(M\) with integer determinant prime to \(q\). It is nonsingular over \(\mathbb Q\). In its affine chart write \(f(x,y)=F(M(x,y,1))\). The supplied class is now \((0,0)\) modulo \(q\), and \(f_y(0,0)=1\pmod q\). No integer unimodularity is required. All calculations use unit inverses modulo powers of the supplied modulus.

For a target primitive integer vector \(P\) in the original coordinates, write \((\xi,\eta,z)=M^{-1}P\). These coordinates are rational with denominators prime to \(q\). Since \(P\) reduces to a unit multiple of \(a\), \(z\) reduces to a unit and \(x=\xi/z\), \(y=\eta/z\) reduce to zero. The actual point satisfies \(f(x,y)=0\). The chart matrix will be used for local expansions and for solving intersections. The final auxiliary equation itself is in the original coordinates, so its height estimate does not pay the increase of the transformed coordinates.

## Local series and a coefficient lattice

Choose a positive integer precision \(t\), to be set below, and put \(R_t=\mathbb Z/q^t\). At \(x=0\) lift the root \(y=0\pmod q\) of \(f(0,y)\) to a root in \(R_t\). At each step from modulus \(q^j\) to \(q^{j+1}\), solve for the correction by the unit derivative modulo \(q\). Over \(R_t\) compute the truncated series \(Y(x)\) with that constant term and \(f(x,Y(x))=0\) modulo \(x^t\). The coefficient of order \(i>0\) can be solved successively, because the new coefficient enters linearly with multiplier the unit \(f_y(0,Y(0))\) in \(R_t\).

At a target point, reduction of the rational \(x,y\) is legal in \(R_t\), and \(x\equiv0\pmod q\). Evaluating the truncated identity gives \(f(x,Y(x))=0\) in \(R_t\), as \(x^t=0\) there. The difference \(f(x,y)-f(x,Y(x))\) is \((y-Y(x))\) times a divided difference. That difference factor reduces modulo \(q\) to \(f_y(0,0)\), since both inputs for \(y\) reduce to zero. It is a unit in \(R_t\). Thus the actual affine coordinate satisfies \(y=Y(x)\) in \(R_t\). This is the smooth local graph used in the determinant method. [Heath-Brown, Lemma 5](https://arxiv.org/pdf/math/0405392#page=17)

Choose the \(r\) homogeneous monomials of degree \(D\) that are not divisible by the leading monomial of \(F\) in a fixed monomial order. Any nonzero rational combination of them is outside the ideal \((F)\), since the leading monomial of a nonzero multiple of \(F\) is divisible by the leading monomial of \(F\). Denote these monomials in the original coordinates by \(m_1,\ldots,m_r\). Compute in \(R_t[x]/(x^t)\) the series
\[
                         m_j(M(x,Y(x),1)) .
\]
For a coefficient vector \(c\in\mathbb Z^r\), require that the coefficient of order \(i\) of the combined series vanish modulo \(q^{t-i}\) for each \(0\le i<t\). These are homogeneous linear congruences in \(c\). For the corresponding homogeneous form \(G=\sum_j c_jm_j\) and every target point, each term of the truncated series evaluates to zero modulo \(q^t\), since \(x\) is divisible by \(q\). Homogeneity gives \(G(P)=z^D G(M(x,y,1))\). Reduction of this identity shows that the integer \(G(P)\) is divisible by \(q^t\).

The coefficient lattice is the kernel of a homomorphism into \(\bigoplus_{i=0}^{t-1}\mathbb Z/q^{t-i}\). Its index and determinant are at most \(q^{t(t+1)/2}\). A basis can be computed by successive exact integer congruence restrictions and Hermite normalization. For a row in the coordinates of the current lattice, a unimodular column change reduces it to one coordinate with coefficient the gcd of the row entries. Enforce the resulting divisibility on that coordinate and renormalize the basis. Every intermediate index is bounded by the same product, which bounds the lengths of the Hermite entries. The local series, congruence coefficients and moduli have polynomial bit length in the inputs and numerical degrees when \(t\) is polynomially bounded. [Kannan–Bachem, integer Hermite algorithms](https://doi.org/10.1137/0208040)

## A short auxiliary and the complete list

The usual LLL first-vector bound gives a nonzero coefficient vector of Euclidean norm at most \(2^{(r-1)/4}q^{t(t+1)/(2r)}\). At height at most \(H\) in the original coordinates,
\[
                    |G(P)|\le \sqrt r\,2^{(r-1)/4}q^{t(t+1)/(2r)} H^D.
\]
Set \(t=r-1\). This bound is less than \(q^t\) precisely under (1), after raising the inequality to the fourth power. As the value is already divisible by \(q^t\), it is zero. One may also test the actual returned \(\|c\|_1H^D<q^t\). This is a sufficient certificate even if (1) fails. Failure of both tests leaves the listing step inconclusive. The exponent \(t-t(t+1)/(2r)\) in this particular estimate is maximized at \(t=r-1\) or \(t=r\). [Lenstra–Lenstra–Lovász, short-vector bound and bit complexity](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

The forms \(F,G\) have no common geometric component. Indeed, irreducibility of \(F\) over \(\mathbb Q\) and rationality of \(G\) would make every conjugate component common if any one were. This would make \(G\) a multiple of \(F\). Bézout bounds their intersection by \(dD\) directions. In the affine chart of \(M\), take the resultant of the two dehomogenized forms in \(y\). It is a nonzero polynomial in \(x\), because otherwise they have a common component of positive \(y\)-degree over \(\mathbb Q(x)\). The transformed defining curve has positive \(y\)-degree by its unit derivative. Every affine intersection has its \(x\)-coordinate among the roots of this resultant. List its rational roots by polynomial factorization over \(\mathbb Q\), and for each such value compute the rational roots of the gcd of the specialized equations in \(y\). Extra resultant roots are discarded by the equation tests. Both specialized equations cannot be identically zero at the same \(x\), because that would give a common vertical component. All target directions have the required chart denominator a unit modulo \(q\) and are therefore represented in this affine calculation. Transform back by \(M\), take primitive representatives with a fixed sign convention, and apply the exact height, class, and equation filters. [Earlier rational intersection calculation](automatic-line-and-conic-listing-from-lattice-covers-2026-12-05.md#projective-directions-shared-by-several-factors)

There are \(r=O((D+1)^2)\) coefficients and the working modulus has bit length \(t\log q\). The transformed polynomial, the truncated series calculations, the integer lattice operations and the resultant calculations all have polynomial bit cost in the written inputs and numerical degrees. The rational intersection routine has the same bound and outputs only the finite list. This pays all computations without enumerating integer vectors of height \(H\).

## Range and use in the existing curve cover

For fixed \(d\) and \(D\ge d\), one has \(r-1=dD-(d-1)(d-2)/2\), so the height exponent \(2D/(r-1)\) in (1) tends to \(2/d\). In particular, if \(q\ge H^{2/d+\varepsilon}\) for a fixed \(\varepsilon>0\), one can choose a fixed sufficiently large \(D\) depending on \(d,\varepsilon\) so that (1) holds for sufficiently large \(H\). Several supplied classes at pairwise coprime moduli can be joined by ordinary CRT. The joined vector and gradient still generate the unit ideal at the product modulus, and membership in the joined projective class is exactly simultaneous membership in the original classes. The same algorithm and criterion then use the product modulus.

On a supplied common-curve locus from the lattice-cover method, test each rational irreducible factor at the supplied residue. A homogeneous factor failing that residue equation cannot contain a point of the class. A factor passing the smoothness and height conditions can be listed by this proof even in positive genus. The previous finite exception and intersection lists remain available and can be checked against the same residue condition and original value tests. A factor without a passing certificate still needs another means of coverage. This extends the proved listing interface beyond the cases with supplied or acquired rational parametrizations. [Existing projective cover](/Users/sasha/rumor/semiprime-recovery-2026-12-01/projective-exception-list-from-vanishing-forms-2026-12-05.md) · [Genus-zero case](genus-zero-parametrization-from-lattice-cover-seeds-2026-12-05.md)

In the original matching problem, the required smooth common residues and a height bound satisfying this criterion have not been acquired on records of proved useful mass. This is a conditional listing advance. The joint matching and saved-root probability and the expected all-input quarter exponent remain open. [Original probability requirement](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
