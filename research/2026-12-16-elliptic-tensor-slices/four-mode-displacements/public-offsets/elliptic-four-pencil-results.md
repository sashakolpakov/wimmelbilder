# Moving four-curve sections and testing the resulting elliptic curve

The integer input alone selected a section with a certified local difference on each of the 28 hard RSA moduli, on the 28 historical RSA moduli and on 28 size-matched generated balanced inputs. The resulting stage-one elliptic test returned zero factors on all three panels. An equal-budget hash-derived quartic selected the same type of contrast on all 84 moduli and also returned zero factors. On the 96-input balanced size ladder the respective scores were 27 and 29. For example the tensor split \(150408619429459=9292337\cdot16186307\), which the hashed choice missed. [Blind protocol](elliptic-four-pencil-protocol.md) · [Verified grades](elliptic-four-pencil-grade.json)

Take the two four-axis elliptic tensors \(A,B\) with modulus-dependent center in the protocol. For each of the three two-by-two partitions, a section in the pencil \(A+tB\) has rank below four precisely at the zeros of its homogeneous binary quartic determinant. For each of the 84 high-bit moduli, all nine quartics had unit discriminant and unit leading coefficient. The resultants were units as well. At either prime, every quartic therefore has four distinct geometric roots, while two partitions never drop rank at the same parameter for the same power. The preselected scalar parameters also gave unit determinants. This tests an entire parameter family over each algebraic closure without an explicit root search.

An invertible change of basis at each of the four axes multiplies the determinant by the square of the product of the four change-of-basis determinants. It preserves the selected rank at both prime factors. Moreover the three determinant polynomials satisfy \(F_0-F_1+F_2=0\) in the bit order of the solver. Expanding the three four-by-four determinants proves this coefficient by coefficient. As a result, the three pairwise common-root tests for a single pencil describe the same condition. The receipts contain all three evaluations for cross-checking. [Luque and Thibon, polynomial invariants of four qubits](https://doi.org/10.1103/PhysRevA.67.042303) · [Direct determinant and Sylvester calculation](elliptic-four-pencil.py)

## Turning the section into a fifth curve

For the first monic quartic \(f=x^4+b x^3+c x^2+d x+e\) whose discriminant has Jacobi symbol minus one, take
\[
R(y)=y^3-cy^2+(bd-4e)y+4ce-b^2e-d^2.
\]
Its three roots pair the four geometric roots of \(f\): for example, one is \(r_1r_2+r_3r_4\). The discriminants of the two monic polynomials coincide. At an odd unramified prime, Frobenius fixes the Vandermonde product exactly when its permutation of the four roots is even, which proves the sign criterion. The kernel of the permutation action of \(S_4\) on the three pairings is the Klein four group. An odd permutation acts on the pairings by a transposition. An even one acts by the identity or a three-cycle. Thus a negative Jacobi symbol proves, from a squarefree two-prime modulus alone, that the numbers of rational roots of \(R\) at its two primes form either \(\{0,1\}\) or \(\{1,3\}\). Those roots are exactly the abscissas of the nonidentity rational two-torsion points on \(Y^2=R(X)\).

A twist through abscissa two preserves the rational two-torsion count and supplies a numerical point. The solver multiplies it by \(\operatorname{lcm}(1,\ldots,256)\) with gcds on the exact denominators. On the 28 historical controls, factor-based grading of the selected tensor quartics found nineteen root-count pairs \(\{0,1\}\) and nine \(\{1,3\}\). On the size-matched controls these counts were eighteen and ten. The hard-input certificates use only the public Jacobi test. [Curve selection and group-law extraction](elliptic-four-pencil-resolvent.py) · [Independent prime-field factorization and root counts](elliptic-four-pencil-grade.py)

| Inputs | Moduli | Selected tensor / hash | Factors, tensor / hash | CPU seconds, tensor / hash |
|---|---:|---:|---:|---:|
| Hard RSA challenges | 28 | 28 / 28 | 0 / 0 | 5.45 / 5.33 |
| Historical RSA controls | 28 | 28 / 28 | 0 / 0 | 1.54 / 1.48 |
| Generated matched balanced | 28 | 28 / 28 | 0 / 0 | 5.49 / 5.30 |
| Balanced size ladder | 96 | 96 / 96 | 27 / 29 | 2.75 / 2.70 |
| Two original planted determinant controls | 2 | 2 / 2 | 0 / 0 | 0.52 / 0.52 |

The first-stage arithmetic gives base-field torsion information about the derived curve even on the hard inputs. The tested single-point multiplier reached usable orders mainly at small primes. Any claimed benefit from the tensor choice needs a downstream operation that exploits the selected four-root section more effectively than the hash comparator.

## Coverage of the isqrt-center pencil on ordinary balanced primes

Fix a prime \(p\in[P,2P]\). For \(q\) prime in the same interval, the input-dependent center \(C=\lfloor\sqrt{pq}\rfloor\) ranges over an interval shorter than \(p\) for sufficiently large \(P\). For each specified \(C\), the interval of possible integers \(q\) has length \((2C+1)/p<3\). Each residue of the center modulo \(p\) therefore occurs for at most three possible partners.

For a given power \(m\), each coefficient of a determinant quartic has degree at most \(D=4m+4\) in \(C\). A term in a matrix entry for a subset \(S\) uses at least \(|S|\) nonscalar picks. Across four entries in any determinant monomial these subtract eight from the bound \(4(m+3)\). The twelve individual scalar tests have degree at most \(D\) each. The three homogeneous quartic discriminants have degree at most \(6D\) each. The homogeneous resultant test has degree at most \(8D\). The relation among the three flattenings makes this one common-root condition. Hence the root count for the complete first-stage bank is at most \(\sum_{m=11,19,31}38(4m+4)=9,728\) whenever each test polynomial is nonzero modulo \(p\).

Evaluating the 48 integer test polynomials at \(C=1\) gives nonzero integers with a 33,102-bit product \(M\). A single public gcd with \(M\) was 1 on all 84 large inputs, all 96 ladder inputs and both constructed inputs. For every prime outside this explicit finite exceptional support, at most 29,184 integer partners in the dyad can cause *any* of the first-stage equations to vanish at \(p\), even allowing every parameter of the pencil in the repeated- and common-root tests. In particular the conditional incidence on uniform prime partners is \(O(\log P/P)\). This covers these determinant equalities, as distinct from the Jacobi-sign selection or subsequent elliptic stage. [Nonidentity and prime-support certificate](elliptic-four-pencil-incidence.json) · [Recomputation](elliptic-four-pencil-incidence.py)
