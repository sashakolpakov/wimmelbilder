# Richelot sections on a geometrically simple genus-two pencil

On the pencil \(C_z:y^2=x(x-1)(x-2)(x-4)(x-7)(x-z)\), the second Richelot step split three ordinary small controls on which every first-step section had missed. The matched scalar equations reproduced every split. The 28 historical RSA moduli, the 28 corrected hard moduli, and the 28 independent hard-size balanced controls each gave zero factors. Every one of the 56 disclosed historical prime factors admits additional, genuinely second-step parameter values. Finding such a value from \(N\) is the outstanding arithmetic problem.

## The local section

Use odd characteristic and six distinct branch points. Partition them into three pairs and write \(G_i=(x-a_i)(x-b_i)\). Their Weierstrass differences span a rank-two maximal isotropic subgroup of the Jacobian's two-torsion. Let \(\Delta\) be the determinant of the three quadratic coefficient rows, in descending order. The principally polarized quotient by the subgroup is geometrically a product of elliptic curves exactly when \(\Delta=0\). At other points it is the Jacobian of the Richelot curve whose branch factors are \(H_i=[G_j,G_k]\) in cyclic order, with \([A,B]=A'B-AB'\). The curve, its quotient and the corresponding Kummer surfaces use both subgroup generators. The elementary divisor test is \(\gcd(N,\Delta)\). See [Benjamin Smith, *Explicit Endomorphisms and Correspondences*, §§8.2–8.3](https://www.i2m.univ-amu.fr/perso/david.kohel/phd/thesis_smith.pdf).

For a fixed assignment of five points, a matrix representing an involution of the line is
\(\left(\begin{smallmatrix}A&B\\ C&-A\end{smallmatrix}\right)\).
It exchanges a pair \(a,b\) if \(Cab-A(a+b)-B=0\). Two disjoint pairs determine the involution: the equations are independent and a rank-one solution could only satisfy pairs sharing a point (its exchange equation factors with one repeated fixed point). The third equation gives \(\Delta=0\). The exceptional projective sixth point is therefore unique. Setting it to that rational formula makes the section vanish at every good prime.

For rows \((a,b,c),(d,e,f)\), the bracket row is \((ae-bd,2(af-cd),bf-ce)\). Cofactor expansion gives \(\det(H_i)=2\Delta^2\). Applying the canonical dual partition follows the dual isogeny and supplies no additional prime away from 2. The other fourteen partitions are the genuine choices tested below.

## Four scalar equations for fourteen second steps

When the three leading coefficients of the dual quadratics are units, scale all six abscissas by twice their product. The roots of dual quadratic \(i\) then have form \(a_i\pm\sqrt{d_i}\), with \(a_i,d_i\) polynomial functions of the original coefficients. More explicitly, write \(H_i=A_i x^2+B_i x+C_i\), put \(u_i=\prod_{j\ne i} A_j\), and take \(a_i=-B_i u_i\), \(d_i=(B_i^2-4A_i C_i)u_i^2\).

There are two nonbacktracking splittings retaining the \(i\)-th pair. With \(j,k\) the other indices, their discriminating section, up to a nonzero factor, is the product of the two determinants
\[
 d_j\big((a_k-a_i)^2-d_i-d_k\big)^2
 -
 d_k\big((a_j-a_i)^2-d_i-d_j\big)^2.
\]
Indeed the unsigned determinant is twice a signed sum of \(\sqrt{d_j}\) and \(\sqrt{d_k}\), with the two bracketed coefficients. The remaining eight splittings connect all three different pairs. Compute the determinant for \((0+,1+),(1-,2+),(2-,0-)\), and multiply over all eight sign choices. It is a base-ring polynomial. Successive operations \(u+v\sqrt d\mapsto u^2-dv^2\) evaluate it without extracting a square root.

On this pencil, exact factorization over \(\mathbb Z[z]\) of all 60 second-step polynomials removes powers of the current chart and first determinant. The three retained-pair equations per initial partition yield only the original fifteen distinct linear factors. The all-crossed equation yields one new irreducible degree-twelve polynomial per partition. All fifteen of these are different. Contents of the raw section and chart polynomials have prime support in \(\{2,3,5\}\). At any prime \(r>7\), the union in the stated regular charts therefore contains at most \(15+15\cdot12=195\) residue classes, whatever the search order. Singular-curve and chart gcds are separately attributable. The test concerns geometric outgoing splittings, including those defined only over an extension of the native field.

## The surface does not decompose in characteristic zero

At \(z=13\), reduction modulo 17 is smooth. Direct counts give 22 and 286 points over \(\mathbb F_{17}\) and \(\mathbb F_{17^2}\). The Frobenius polynomial
\[
 P(Y)=Y^4+4Y^3+6Y^2+68Y+289
\]
is irreducible over \(\mathbb Q\). Up to its nonzero constant factor, \(\operatorname{Res}_Y(P(Y),P(XY))/(X-1)^4\) equals
\[
 (17X^4+28X^3+38X^2+28X+17)^2
 (289X^4-68X^3+70X^2-68X+289).
\]
Both factors are primitive irreducible nonmonic integer polynomials. Consequently no quotient of distinct Frobenius roots is a root of unity. All powers have four distinct conjugate eigenvalues, so the Frobenius polynomial stays irreducible over every finite extension of the residue field. No elliptic subvariety can exist there. A characteristic-zero decomposition would specialize a nontrivial rational idempotent to this good reduction, by injectivity of specialization of endomorphisms. The Jacobian at \(z=13\) is therefore geometrically simple.

## Moving through more steps

For every \(k\ge1\), there is a nonzero \(F_k\in\mathbb Z[Z]\) such that, in good odd characteristic, a product quotient anywhere on a length-at-most-\(k\) Richelot path from this pencil forces \(F_k(z)=0\). One may include failures of the chosen affine coordinates among these roots. Both \(\deg F_k\) and \(\log |F_k(13)|\) are at most \(\exp(O(k))\); in particular \(F_k(13)\ne0\).

Use integral homogeneous branch coordinates. For each possible sequence of pairings, form paired binary quadratics, take brackets, and choose a common coordinate chart for the next six roots. In the new coordinate chart use the roots \((-B\pm T:2A)\) of each bracket with \(T^2=B^2-4AC\). A level uses at most three successive formal square roots. At \(Z=13\), all genuine paths remain isogenous to the simple surface and none can have a product quotient. Every branch configuration there is smooth. Choose the new chart's pole outside the six points on every sign assignment generated so far by this sequence. Among \(6\cdot8^j+1\) integer poles at level \(j\), one always works. The transformation \(x\mapsto1/(x-t)\) has integral unimodular matrix and logarithmic height \(O(j+1)\). This choice ensures that all three new \(A\)'s are nonzero at 13 on **all** sign branches.

Multiply the section determinants and chart \(A\)'s over all sign choices, proceeding outward through the tower of monic radical equations. These norms are integral polynomials even if radicands are dependent; the sign choices still describe legitimate root labellings. Include the original discriminant and the odd-characteristic guard. Take the product over the possible sequences of length at most \(k\), at most \(O(15^k)\) sequences. Each norm is nonzero at 13. At any specialization a vanishing chart has already been covered by its own factor. Otherwise every kernel choice has a sign branch in the construction and a product endpoint gives a zero determinant.

For the size bound on a complex value \(Z\), start with homogeneous magnitudes \(O(1+|Z|)\). A pairing, bracket, chart and radical update the maximum magnitude \(M\ge2\) to at most \(e^{O(j+1)}M^C\) for an absolute \(C\). The magnitudes therefore stay below \((2+|Z|)^{\exp(O(k))}\). Multiplication over \(8^k\) sign choices and \(O(15^k)\) sequences preserves this form. Taking \(|Z|\to\infty\) bounds the degree; setting \(Z=13\) bounds the integer specialization without any cancellation assumption.

For independent primes near \(P\), the fraction dividing \(F_k(13)\) is \(O(\exp(O(k))/P)\), using the prime count in a dyadic interval. At every other prime, an independent uniform \(z\) hits the entire tree with probability at most \(\deg F_k/r\). Thus even a policy choosing the next kernel adaptively has success at most \(\exp(O(k))/P\) for independent uniform sixth parameters and ordinary independent balanced primes, before accounting for the number of parameter trials. The same argument applies to a fixed menu of written integer \(z\)'s for which the corresponding integer certificates are nonzero and their sizes are controlled. It leaves open an \(N\)-dependent parameter selection concentrating on the exceptional set at one prime.

## Which choices of parameter change the local incidence?

In the depth-two regular charts, a nonconstant rational map of a uniform scalar of degree \(d\) gives at most \(195d/r\) mass at a native prime, provided that the map keeps that degree and avoids the excluded singularities. For a fixed rational formula \(z=A(N)/B(N)\) with \(B(0)\ne0\), every prime factor of \(N\) sees \(A(0)/B(0)\) outside denominator primes. No such fixed formula can choose a root of the genuine degree-twelve sections at arbitrarily many primes, since those polynomials have no rational root in characteristic zero. These statements allow coefficients independent of \(N\); arbitrary arithmetic feedback is outside them.

A way to increase the first-step density on a structured input is to select a known rational exceptional point \(z_0\) and write \(z=z_0+u^{N-1}-1\). At a good \(r\mid N\) with \(u\) uniform in the units, the selected equation has probability \(\gcd(N-1,r-1)/(r-1)\), and its gcd test is exactly the scalar power gcd. This explains why targeting that equation can yield many factors on structured examples without supplying a selector for the additional degree-twelve equations on independent prime pairs.

## Frozen test and independent grading

Each modulus had 64 SHAKE-derived parameters from the frozen modulus-only protocol. For every permitted comparison, the direct bracket and radical arithmetic agreed with evaluation of the precomputed scalar polynomial. Times include both calculations. All runs completed their caps even after a factor was found.

| Panel | Inputs | First-step splits | Through second step | Combined solver CPU |
|---|---:|---:|---:|---:|
| Independent balanced ladder, 12–512-bit prime factors | 96 | 9 | 12 | 15.95 s |
| Historical RSA controls | 28 | 0 | 0 | 6.38 s |
| Corrected hard RSA inputs | 28 | 0 | 0 | 11.32 s |
| Independent balanced controls at the 28 hard bit lengths | 28 | 0 | 0 | 11.37 s |

The three additional inputs all had 12-bit prime factors. For example \(7{,}001{,}333=2333\cdot3001\). At \(z=4{,}320{,}578\) the outgoing all-crossed determinant vanished at 2333; at \(z=4{,}368{,}134\) it vanished at 3001. Neither step-one nor setup gcds split this modulus over the entire menu. A second implementation actually extracted the six new roots in the quadratic extensions and checked every outgoing determinant at each of the five second-only reports on the three additional moduli. Each native hit had exactly one degenerate outgoing partition and the other native field had none. An independent exhaustive comparison in six small fields agreed on 47,362 outgoing determinants and all four base-ring tests at every retained site.

For the historical RSA prime factors, the number of distinct allowed sixth residues was exactly 15 at depth one, and 19–44, median 28, through depth two. Thus genuine new parameter values exist at every one of these native primes. At RSA-250 the counts were 29 and 30, respectively; a uniform parameter hits one of those two sets with probability at most \(29/p+30/q\). This grading used disclosed primes only after the modulus-only benchmark. In particular the historical incidence does not grade unseen prime factors on the corrected hard list.

The protocol, implementation, independent grader and JSON receipts are the adjacent files with prefix `genus-two-richelot`. No solver or factor-rate improvement on the hard inputs was observed.

