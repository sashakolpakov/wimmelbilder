# A public point of order two on the two-line source

The [two-line family](two-horizontal-lines-local-two-characters.md) admits a fixed rational specialization with both horizontal triples, a public rational point of order two and two independent rational squareclasses visible on its marked points. For distinct sufficiently large primes \(p,q\), this gives an unconditional construction modulo \(N=pq\) using only rational constants. The resulting classes can differ at the two primes. For this fixed curve the exact test for generating the full 2-primary subgroup depends only on the prime residue classes modulo \(420\).

## The degree-two model

Write \(D=(r-1)(r^2+1)\). A point of order two is given by a root \(\alpha\) of \(4\alpha(\alpha-D)(\alpha+r)+r^2D^2=0\). Set \(v=\alpha/D\). On a dense open set put
\[
 t=\frac{r(2v-1)}{2v(r-1)},\qquad v=\frac{r}{2(r+t-rt)}.
\]
Substitution in \(4v(v-1)(vD+r)+r^2=0\) and cancellation of the common factors gives
\[
 (2t-1)r^2+L(t)r+2t(t-1)^2=0,\qquad L(t)=-2t^3+6t^2-6t+1.
\]
Thus putting \(y=2(2t-1)r+L(t)\) gives the birational model
\[
 y^2=4t^6-24t^5+44t^4-36t^3+16t^2-4t+1 .
\]
The sextic has discriminant \(2^{23}\cdot173\), so the smooth curve has genus two. The formula exhibits a degree-two map to the parameter line. A generic fiber over a chosen \(t\) requires a root of the displayed quadratic. In characteristic zero a projective line cannot map nonconstantly to this genus-two curve by Riemann–Hurwitz. Its set of rational points is finite by Faltings. These conclusions concern characteristic-zero acquisition. [Stoll on rational points on genus-two curves](https://www.mathe2.uni-bayreuth.de/stoll/papers/rank1.pdf)

## A fixed rational specialization

At \(t=1/2\) the coefficient of \(r^2\) vanishes. The linear equation gives \(r=1/3\). Then \(v=1/4,\ D=-20/27,\ \alpha=-5/27\). In the completed-square model \(y'^2=U(U-D)(U+r)+r^2D^2/4\), the public torsion point is \(T=(\alpha,0)\). The marked points \(P,Q\) have abscissas \(0,D\) and ordinate \(-rD/2\). In the earlier model with \(V^2-rDV=U(U-D)(U+r)\), the ordinate of \(T\) is \(rD/2\). The two horizontal triples and \(P,Q,T\) therefore have rational coordinates. The denominators, discriminant, distinctness and nonzero gates of the two-line construction specialize to nonzero rationals, excluding only finitely many small primes. For example \(h=9/20\), \(r^3-r+1=19/27\), and \(r^2-r+1=7/9\). All the required coordinates and unit checks have polynomial bit cost modulo \(N\).

The division cubic factors as
\[
 4U(U-D)(U+r)+r^2D^2=\frac{4}{6561}(27U+5)(243U^2+216U+20).
\]
The quadratic discriminant equals \(36^2\cdot21\). Thus \(E(\mathbb F_\ell)\) has exactly one nonidentity rational point of order two precisely when \((21/\ell)=-1\), for every sufficiently large prime \(\ell\). The character associated to \(T\) is the usual character of the abscissa minus \(\alpha\), extended at infinity and \(T\). Its two values on \(P,Q\) are the quadratic characters of
\[
 -\alpha=\frac{5}{27}=15(1/9)^2,\qquad D-\alpha=-\frac59=-5(1/3)^2 .
\]
Consequently a publicly computed negative Jacobi symbol for either \(15\) or \(-5\) certifies that the corresponding marked point gives opposite Kummer characters at \(p,q\). This certificate alone does not identify which prime gives the negative value or extract a divisor.

For \(\ell=p,q\), form the bit vector \(z_\ell\) of \((15/\ell),(-5/\ell)\), writing a minus sign as a one. If \((21/p)=(21/q)=-1\), the local quotients by doubling each have dimension one. The two points generate the entire 2-primary subgroup of the product precisely when \(z_p,z_q\) are independent. This is the mod-two surjectivity criterion for finite abelian groups. If either value of the \(21\)-character is positive, the sum of the dimensions of the two local quotients is at least three and two generators cannot suffice.

The three quadratic fields attached to \(21,15,-5\) generate an extension of degree eight. Independence follows successively from the exponent of prime seven, the sign, and the squarefree prime factors of \(15\). Their characters have conductors dividing \(420\); by quadratic reciprocity and the CRT all eight sign patterns occupy equally many reduced residue classes modulo \(420\). The prime number theorem in fixed progressions then gives limiting probability \(3/32\) of full 2-primary containment for two independent primes drawn uniformly in \([X,2X]\), conditioned distinct. Indeed exactly six out of the 64 ordered pairs of three-sign patterns have both unique-root characters negative and independent marked rows. This probability varies the primes while the curve is fixed. Computing the character of a named marked point modulo an individual hidden prime, or extracting a mixed involution at quarter cost, remains open here. [Prime number theorem in fixed progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)
