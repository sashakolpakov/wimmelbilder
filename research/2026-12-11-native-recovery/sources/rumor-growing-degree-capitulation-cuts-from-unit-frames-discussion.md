# Growing-degree capitulation cuts from a supplied unit frame

LOCAL discussion only; not an archive manuscript. This is an independently developed variable-degree extension of the external [fixed-degree unit-cohomology source](/tmp/capitulating-ambiguous-classes-from-a-bounded-unit-frame-discussion.md), 8778 bytes, SHA256 `67fbf5bdd2164803c0bcf6548c243cda386cadb0260b47bcace40266c03c93a8`. The parity reduction and general two-group formulation arose in paired discussion with ROOT. The output is a redundant complete list of classes that capitulate in a **supplied** extension. The construction supplies neither that extension nor a useful input-prime partition.

## 1. Input and statement

Let K be an imaginary quadratic field and E/K a finite Galois extension, unramified at every finite prime, with a supplied two-group G=Gal(E/K). Write d=[E:Q] and n=|G|=d/2. Supply a monic irreducible equation for E, the embedding of K, the multiplication table of G, and exact rational matrices for its action. The unramifiedness is a proven property of the extension supplier or an explicit promise; it is not inferred from the field presentation. No maximal-order basis or discriminant factorization is supplied.

Supply r independent integral units e_1,...,e_r of full logarithmic rank, where r=d/2-1, and an integer H>=1 such that
\[
             |\log|\tau(e_i)||\le H
\]
for every embedding tau:E->C and every i. Their exact inverses can be computed in the field. Let S denote the full binary input length, including the group and action data. The numerical value of H is charged. The case r=0 has d=2 and trivial G, and can be returned directly; below r>=1.

There is a deterministic algorithm of bit cost
\[
                  \exp(O(d\log(dH)))\operatorname{poly}(S)             \tag{1}
\]
that returns rational numbers b!=0 representing a complete, possibly repeated, list of the classes in
\[
 C=\ker\bigl(\operatorname{Cl}(O_K)\longrightarrow
                         \operatorname{Cl}(O_E)\bigr)[2].              \tag{2}
\]
For each returned class, its ramified-prime representative is the product of the prime ideals over rational p with odd v_p(b). No factorization of b or of the discriminant is needed to return b. The list, and all its dense field and rational entries, have the cost bound (1). We do not claim an independent basis or an acquired maximal-order lattice.

When d log(dH)=O(Q), S is polynomial in L=log N, and Q=L^(1/4)(log L)^(3/4), this operation is within the required L_N[1/4,O(1)] budget. This is a conditional operation on the supplied extension and frame, not an all-input factoring theorem.

## 2. Only two-saturation is needed

List the full roots of unity mu(E). It is enough to factor the cyclotomic polynomials with index at most 2d^2 over E: if phi(m)<=d, then phi(m)^2>=m/2, as is seen prime by prime. The total number and degrees of these polynomials are polynomial in d. Their linear factors list all torsion; exact field arithmetic removes repetitions. The size of mu(E) is at most 2d^2.

Put U=O_E^times and A_0=<mu(E),e_1,...,e_r>. In the usual weighted logarithmic coordinates, an independent unit determinant gives
\[
             R(A_0)\le(2Hr)^r.
\]
Friedman's original printed page600 states R_E/w_E>1/10 apart from two explicit fields, whose ratios are approximately0.09058 and0.09624. Thus the weaker universal R_E>1/10 is sufficient here, including those exceptions. Consequently
\[
 [U:A_0]\le J:=10(2Hr)^r,
 \qquad \log J=O(d\log(dH)).                                          \tag{3}
\]
[Primary regulator statement](https://gdz.sub.uni-goettingen.de/fulltext/PPN356556735_0098/00000606?_format=xml). No numerical index or regulator is computed.

Maintain a free basis a_1,...,a_r modulo the stored full torsion. For every nonzero parity vector e in {0,1}^r and every zeta in mu(E), factor
\[
                 X^2-\zeta\prod_i a_i^{e_i}                           \tag{4}
\]
over E. A field root is an integral unit, since both its square and the inverse of its square are integral. It is outside the current group: its free coordinates, doubled, would otherwise force e=0 modulo2. Adjoining it increases the group by exactly2. Refresh its basis as below and restart the complete parity scan. A terminal scan with no root proves that the remaining index in U is odd. Indeed an order-two element in that quotient would give a root in (4) after reducing its square modulo squares; a zero free parity would make the missing element torsion, already included.

There are at most floor(log_2 J) successful enlargements. Each complete scan has at most (2^r-1)|mu(E)| tests. Only degree-two field factorizations are required, not a prime-kernel contractor for arbitrary fields. Polynomial factorization in the variable field degree is supplied by [A. K. Lenstra, Theorem4.5](https://ir.cwi.nl/pub/2541/2541D.pdf#page=9).

Call the terminal group A. It contains mu(E), has full rank, and [U:A] is odd. It need not be G-stable. The inclusion gives an isomorphism of ordinary abelian groups
\[
                           A/A^2\ \simeq\ U/U^2.                     \tag{5}
\]
For surjectivity, squaring is bijective on the finite odd group U/A. For injectivity, if a in A is a square of x in U, then the class of x in U/A has order dividing2, so x belongs to A. No G-module structure on U/A is used.

## 3. Bounded basis refresh without logarithmic coordinate recovery

All coordinates in this paragraph refer to the ORIGINAL independent frame e_i, modulo torsion. They are maintained exactly from algebraic root identities; no logarithmic linear solve or bounded-denominator search is needed. Initially the coordinate lattice is Z^r. If its current rational basis is B and a new root comes from (4), that root has coordinate Be/2. Let D be the product of successful factors2. The enlarged coordinate lattice L contains Z^r, has index D over Z^r, and DL is integral.

Compute a column HNF basis of DL and divide it by D. Use the upper-triangular convention with entries above a pivot reduced modulo the pivot in that row. Since DL contains D Z^r, all pivots divide D and all entries lie between0 andD. The resulting rational basis therefore has coordinates in [0,1]. HNF transformation matrices express these basis units as integer words in the old basis and the new root, with polynomial binary exponent lengths in r and log J. The coordinates and transformations have polynomial bit size.

Do not expand these words by naive powering. Each final word is an integral unit and, from its [0,1] coordinates, every conjugate logarithm has absolute value at most rH. There is an exact bounded-output modular evaluation that materializes this word in polynomial bit work in S,d,H and the word length, even when its intermediate powers are large.

Here are explicit bounds for that evaluation. Write E=Q(theta), with its supplied monic f, degree d, Delta=disc(f)!=0, and C_f=1+||f||_infinity. For any integral x with house at most exp(M), the trace system
\[
 \sum_{j=0}^{d-1}\operatorname{Tr}(\theta^{i+j})x_j
       =\operatorname{Tr}(x\theta^i),\qquad 0\le i<d
\]
has integer right sides and determinant Delta. Cramer's rule shows that Delta*x has integer power-basis coefficients bounded, for example, by
\[
                 B_M=d!d^d C_f^{2d^2}2^{2\lceil M\rceil}.             \tag{6}
\]
Choose a positive integer modulus M_0=1+k|Delta|>2B_M. All unit leaves have rational coefficient denominators dividing Delta. Their multiplication determinants are plus or minus1, so their reductions are units in (Z/M_0Z)[theta]/(f). Evaluate the circuit there by binary powering, multiply the result by Delta, and take centered coefficient representatives. Bound (6) reconstructs Delta*x exactly, hence x. This uses no primality or factorization of M_0 and no unbounded intermediate field element. Inversion of a unit residue is exact linear algebra over this finite ring; its determinant is a unit.

Use M=rH for every refreshed basis word. The basis units and inverses have polynomial dense bit size. A parity radicand in (4) has every conjugate log bounded by r^2H, so it and its degree-two roots also have polynomial dense bit size by the same trace bound. Thus all saturation calls have bounded inputs independent of the number of preceding successes. Torsion differences between different realizations of one coordinate do not alter the generated group because the full torsion is retained.

## 4. A bounded complete list of two-torsion cocycles

Form the list
\[
              a=\zeta\prod_{i=1}^r a_i^{e_i},
              \qquad e_i\in\{0,1\},\quad\zeta\in\mu(E).              \tag{7}
\]
It covers A/A^2, and by (5) also U/U^2. Every a is a dense integral unit with conjugate logarithms bounded by r^2H. For each sigma in G, factor
\[
                         X^2-\sigma(a)/a.                            \tag{8}
\]
If a root is missing, discard this a. Otherwise there are exactly two roots for each sigma. Set u_1=1 and enumerate the at most 2^(n-1) choices for the remaining u_sigma. Keep precisely those tuples satisfying every exact identity
\[
                 u_{\sigma\tau}=u_\sigma\,\sigma(u_\tau).            \tag{9}
\]
The group table is supplied; this takes at most n^2 field checks per tuple. The roots are integral units and have bounded conjugate logarithms because the radicands in (8) do. Applying a supplied automorphism permutes embeddings and has polynomial exact coordinate cost. The list has at most |mu(E)|2^(r+n-1) tuples before these checks.

Each retained tuple is a unit cocycle whose square is the coboundary of a, so its cohomology class is in H^1(G,U)[2]. Conversely, let u be any cocycle representing such a class. By definition there is v in U with
\[
                        u_\sigma^2=\sigma(v)/v.
\]
By (5), v=a w^2 for some a in (7) and w in U. Replace u_sigma by u_sigma/(sigma(w)/w). This changes the cocycle by a coboundary, and its square is now sigma(a)/a. It is one of the choices in (8), and it satisfies (9). Thus every class occurs, without computing w, a G-stable unit basis, a cohomology presentation, or large Smith-normal-form words. No H^2 vanishing is asserted or needed.

## 5. Rationalizing each retained cocycle

For a retained tuple, solve simultaneously
\[
                            \sigma(\beta)=u_\sigma\beta
                                      \quad(\sigma\in G)              \tag{10}
\]
by rational linear algebra in the written d-dimensional field basis. Multiplication by u_sigma and each sigma are rational linear maps. Hilbert90 for the finite Galois extension guarantees a nonzero solution; a rational nullspace basis supplies one. All coefficients and the resulting beta have polynomial bit size in S,d,H.

The maximal fractional ideal (beta)O_E is G-invariant. Since E/K is unramified at finite primes, it is the extension of a unique fractional O_K-ideal J: transitivity on primes makes its exponents constant over each base prime, and the ramification indices are1. Conversely every ideal that capitulates gives this unit cocycle. Two cocycles differing by a unit coboundary give the same ideal class, and a trivial cocycle class gives a principal ideal downstairs. This proves directly that
\[
             H^1(G,U)=\ker(\operatorname{Cl}(O_K)\to
                                      \operatorname{Cl}(O_E)).        \tag{11}
\]
No ideal contraction or maximal-order basis is computed by the algorithm.

Put A_*=beta^2/a. Equations (8) and (10) make it fixed by G, so A_* lies in K, and J^2=A_* O_K. Its rational norm is a positive rational square c^2. Obtain c>0 by an exact rational square-root test. Choose c'=c unless A_*+c=0, in which case use c'=-c. Then
\[
 b=\operatorname{Tr}_{K/Q}(A_*)+2c'\ne0,\qquad
                  (A_*+c')^2=A_* b.                                 \tag{12}
\]
The fractional ideal (A_*+c')J^(-1) has square b O_K and the same class as J. At an unramified rational prime, v_p(b) is even and the ideal contribution is rational. At a ramified prime, its prime-ideal exponent has parity v_p(b). This gives the stated rational representative. All operations in (10)--(12) use dense bounded-height data and have polynomial bit cost.

For a supplied integer N, gcds with the numerators and denominators of the returned b's give verified factors whenever they are proper. Repeated whole powers of N may be removed before further gcds. A returned mixed ramified parity on a squarefree input support necessarily yields a proper gcd. The list can be redundant, and no claim is made that the supplied extension makes any returned class useful for N.

## 6. Invoice and remaining acquisition

Torsion enumeration is polynomial in d and S. Saturation uses at most log_2 J successful additions and one terminal scan, with at most |mu(E)|2^r degree-two tests per scan. Each HNF computation and each bounded-output word evaluation is polynomial in S,d,H and log J. The final enumeration has at most |mu(E)|2^(r+n-1) candidates, each costing polynomial work in S,d,H. Thus the total is bounded by (1); in particular there is no J^r enumeration and no exp(O(d^2 log(dH))) dense-height penalty. The factor r+n is at most d.

This stronger variable-degree invoice concerns the redundant covering list only. Obtaining an independent cohomology basis can be treated separately and is not needed for the gcd readout. Neither a new extension, an independent small unit frame, nor a useful capitulating partition has been acquired. Unramifiedness, the full logarithmic rank, and the stated numerical height bound remain supplier obligations. The local fixed-degree source and all other unpublished discussion files remain unarchived.

## 7. The same bound for any supplied finite Galois group

The two-group condition on G in Section 1 may be dropped. More precisely, for ANY supplied finite Galois extension E/K of an imaginary quadratic field, unramified at every finite prime and supplied with the same independent integral unit frame, group table and action, the algorithm and bound (1) return a complete redundant list of the two-torsion capitulation classes (2).

Two-saturation is a statement about the finite unit quotient U/A. It gives (5) without any action on A and without a hypothesis on the order of G. For a two-torsion class in H^1(G,U), its square is a coboundary by definition, regardless of G. Thus the replacement v=a w^2 and the root/sign enumeration of Section 4 remain complete. Every candidate is checked against the full multiplication table; no cyclic presentation, averaging argument or annihilation of H^1 by a power of two is used. Hilbert90 and the invariant-ideal descent in Section 5 hold for every finite Galois extension with the stated unramifiedness.

Finally E is still totally imaginary, r=d/2-1 and |G|=d/2. The candidate bound |mu(E)|2^(r+|G|-1) and every height bound are unchanged. This enlarges the admissible extension suppliers; it does not acquire such an extension, its unit frame, or a useful ramified cut.
