# Binary representations of powers of three and quaternary neighbor prefixes

Let \(G\) be a positive definite symmetric \(2\times2\) integer Gram matrix, and let \(s\ge0\) be an integer. There is a deterministic algorithm that lists every signed vector \(x\in\mathbb Z^2\) with
\[
                  x^tGx=3^s,\qquad \gcd(x_1,x_2)=1
\]
in bit work polynomial in the written length of \(G\) and in \(s+1\), the order of the bit length of the target. The list has at most four elements. The algorithm uses only the valuation at the known prime 3. In particular it applies when \(3\mid\det G\) or every entry of \(G\) is divisible by 3.

## Reduction to at most two lattices

Let \(e\) be the minimum 3-adic valuation of the entries of \(G\), with zero entries assigned infinite valuation. If \(e>s\), the list is empty. Otherwise put \(G_0=3^{-e}G\) and \(m=s-e\). For \(m=0\), use the norm-one procedure below on \(G_0\). For \(m>0\), one of the two coordinate vectors or their sum has norm prime to 3 under \(G_0\). Indeed, if both diagonal entries vanish modulo 3 then its off-diagonal entry is a unit. Extend the chosen vector to an integral unimodular basis, and write the new matrix as \(\left(\begin{smallmatrix}A&B\\B&C\end{smallmatrix}\right)\), where \(3\nmid A\). In its coordinates \((u,v)\) set
\[
       X=Au+Bv,\quad Y=v,\quad \Delta=AC-B^2>0,\quad \delta=v_3(\Delta).
\]
The identity \(A Q_0(u,v)=X^2+\Delta Y^2\), with \(Q_0(u,v)=Au^2+2Buv+Cv^2\), reduces divisibility tests to one congruence. The change \((u,v)\mapsto(X,Y)\) is invertible modulo every power of 3. We impose all congruences on the original integer pair \((u,v)\).

* If \(\delta\ge m\), take the one sublattice \(X\equiv0\bmod 3^{\lceil m/2\rceil}\). This condition is equivalent to \(3^m\mid Q_0(u,v)\).
* If \(\delta<m\), a primitive solution must have \(3\nmid Y\). Otherwise the congruence forces \(3\mid X\) and hence \(3\mid u,v\). For a unit \(Y\) the two summands in \(X^2+\Delta Y^2\) must have equal valuation, since the second has valuation \(\delta<m\). Thus an odd \(\delta\) gives an empty list. For \(\delta=2a\), compute the roots
  \[
                 \rho^2\equiv-\Delta/3^{2a}\pmod{3^{m-2a}}.
  \]
  The right side is a unit. Each root modulo 3 lifts uniquely, one digit at a time, because \(2\rho\) is a unit. For each of the at most two roots take the sublattice
  \[
                 X\equiv 3^a\rho Y\pmod{3^{m-a}}.
  \]
  Every primitive solution belongs to one of these lattices by applying the root condition to \((X/3^a)Y^{-1}\). Conversely, the displayed congruence implies \(3^m\mid X^2+\Delta Y^2\) on the entire sublattice, including vectors with \(3\mid Y\).

For each resulting sublattice \(\Lambda\), compute a basis matrix \(T\) with columns in \((u,v)\)-coordinates. These are single linear congruences with coefficient \(A\) invertible modulo their modulus, so a basis is obtained by solving for \(u\) modulo that modulus as a function of \(v\). Define
\[
                   G_\Lambda=3^{-m} T^t
                     \begin{pmatrix}A&B\\B&C\end{pmatrix}T .
\]
This is a positive definite **integral Gram matrix**. All norms on \(\Lambda\) are divisible by \(3^m\), and subtracting the two basis norms from the norm of their sum gives twice their pairing. Since \(3^m\) is odd, the pairing is also divisible by \(3^m\). Thus the scaled determinant is an integer, explicitly \(3^{-2m}[\mathbb Z^2:\Lambda]^2\Delta\).

## Listing, guards, and cost

Gauss reduction finds a shortest nonzero vector in each scaled binary lattice. If its squared norm exceeds one, that lattice contributes nothing. If \(w\) has norm one, the integral projection \(x\mapsto x-(x,w)w\) splits off \(\mathbb Zw\). Compute a generator of its rank-one perpendicular by the Euclidean algorithm. The units are \(\pm w\), together with both signs of that generator if its norm is one. Indeed a unit's pairing with \(w\) is \(0\) or \(\pm1\), with equality in Cauchy–Schwarz in the latter case.

In the single-lattice case this gives at most four signed vectors. In the two-root case each lattice has index \(3^{m-a}\), since \(A\) is a unit modulo that modulus. Consequently \(\det G_\Lambda=\Delta/3^{2a}\equiv 2\bmod3\) by the root test. Two independent units would split it as the orthogonal sum of two norm-one lines, with determinant one. Each root therefore contributes at most one opposite pair. The bound four is attained by \(G=3^s I_2\).

Map every candidate back through \(T\) and the initial unimodular basis change. Check the norm \(3^s\) with the original \(G\), test the gcd of the original coordinates, and discard repetitions while retaining both signs. For \(m=0\) perform the same final checks directly. The congruence moduli have \(O(s+1)\) bits, and all determinant, basis and scaled-Gram entries have bit lengths polynomial in \(s+1\) and the written length of \(G\). Exact Gauss reduction with basis tracking and the remaining gcd, lifting and norm tests have polynomial bit cost in those lengths. If all representations are requested, run the primitive algorithm at exponents \(s-2j\) for \(0\le j\le\lfloor s/2\rfloor\) and multiply each output by \(3^j\). The gcd of any solution divides a power of 3, so these lists are disjoint and exhaustive, with at most \(4(\lfloor s/2\rfloor+1)\) signed outputs altogether.

## A supplied quaternary neighbor prefix

Take \(n>1\) odd with \(3\nmid n\), the least \(h=3^k\ge24n\), and \(q=3^j\mid h\). Supply an address \(a_0\bmod q\) with \(1+n\,a_0\cdot a_0\equiv0\bmod q\). Write \(H=h/q\). The prefix construction gives an integral rank-four lattice \(L_a(q)\subset q^{-1}\mathbb Z^4\) with form \(Q(z,y)=z^2+n\,y\cdot y\). For \(q=1\) it is the original lattice. A physical shell point of norm \(h^2\) with \(3\nmid z\) has this prefix exactly when \((z,y)/q\in L_a(q)\). Bases and coordinate conversions there have polynomial bit cost in \(\log(2n)\). [Prefix construction and shell incidence](single-prime-power-addresses-for-a-quaternary-shell.md)

Suppose **\(q>h/n^{1/3}\)**, equivalently \(H^3<n\). For any three independent vectors of \(L_a(q)\), the Gram determinant is a positive multiple of \(n^2\). In fact, clear their coordinate denominators by multiplying each vector by \(q\). Cauchy–Binet for the diagonal form \((1,n,n,n)\) expresses the new Gram determinant as a sum of squares of three-rowed minors times products of three diagonal entries. Every product includes \(n^2\). Clearing denominators multiplied the original integral Gram determinant by \(q^6\), which is coprime to \(n\). Three independent vectors of length at most \(H\) would have Gram determinant at most \(H^6<n^2\) by Hadamard's inequality. Thus the rational span \(W\) of all vectors of length at most \(H\) has dimension at most two.

Compute \(W\) by the fixed-dimensional convex integer feasibility method of the prefix construction. Starting with zero span, seek a lattice vector in the closed ball outside the span already found. For each integral linear equation defining that span, test its two violations as linear inequalities with right sides \(1\) and \(-1\). Add a witness until the span is complete, and compute a basis of \(L_a(q)\cap W\) by integer kernel arithmetic. All these calls have polynomial bit cost in \(\log(2n)\). The zero span gives an empty shell. In rank one the only primitive candidates are the two signs of a lattice generator. In rank two use the binary algorithm on the Gram of this saturated lattice with exponent \(s=2(k-j)\). Every eligible vector is primitive there. A prime dividing all its lattice coordinates would divide \(H\) and could only be 3. Divisibility by 3 would make the physical numerator \(z\) divisible by 3 as well.

For each candidate restore the physical coordinates \((z,y)\) by multiplication by \(q\). Check integrality, \(z^2+n\,y\cdot y=h^2\), and \(3\nmid z\). Compute the full address \(a_h=z^{-1}y\bmod h\), and verify \(a_h\bmod q=a_0\). For mixed-sign descendants also require \(z\not\equiv\pm h\bmod n\) and verify \(1<\gcd(z-h,n)<n\) before emitting that divisor. Opposite vectors give the same full address, so deduplicate the addresses. This lists every eligible descendant of the supplied prefix in polynomial bit work in \(\log(2n)\), with at most four physical vectors and at most two distinct addresses. Finding a prefix that contains a mixed sign is a separate selection problem.
