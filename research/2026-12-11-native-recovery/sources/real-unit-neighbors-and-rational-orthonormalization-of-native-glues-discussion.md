# Real unit neighbors and rational orthonormalization of native glues

LOCAL static companion to the [five-variable isotropy contractor](/tmp/five-variable-isotropy-from-a-two-prime-border-and-a-binary-discriminant-form-discussion.md) and the [partial Hermitian glue compiler](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md). The first source supplies a rational norm-one vector in any positive rational four-dimensional form, in expected polynomial bit time and with linear logarithmic output height at fixed dimension. This note uses that exact contract. It acquires a real operation beyond the previously supplied K-linear phase rotations. It does not claim that the resulting orthonormal coordinates supply an ideal-class half.

## 1. A unit vector gives an exact unimodular neighbor

Let L be a positive integral REAL lattice of rank d with Gram determinant one. Suppose v lies in L tensor Q and has squared norm one. Let q be the least positive integer with w=qv in L; compute it from the coordinates of v in a written integral basis. Then w is primitive. Indeed, if w=cw0 for an integer c>1 and w0 in L, integrality of the norm gives c^2 dividing q^2, hence c divides q. This contradicts the minimal denominator q. Since L is unimodular, the pairing functional x mapped to <w,x> has image Z.

Define

    L0 = {x in L : <w,x> = 0 mod q},
    Lnew = L0 + Z v.                                  (1)

The first lattice has index q in L. The vector v pairs integrally with L0 and has norm one, so Lnew is integral. Its order modulo L0 is exactly q: membership of kv in L0 first requires kv in L, hence q divides k, and qv=w belongs to L0 because <w,w>=q^2. Therefore

    [Lnew:L0]=q,      det Lnew=1.                       (2)

The integral functional <v,-> on Lnew takes value one at v. Subtracting its value times v from each vector gives the literal orthogonal splitting

    Lnew = Z v perpendicular Y,
    Y = Lnew intersection v-perp,
    det Y=1.                                          (3)

HNF, Bezout and integer linear algebra compute all these lattices and bases. For example, complete the primitive coordinate column of v to an integral basis of Lnew, then replace every other basis vector b by b-<v,b>v. No factorization of q, local maximalization, rational isometry oracle or unspecified selfdual-lattice completion occurs in (1)-(3).

The two containments

    q Lnew subset L,          q L subset Lnew           (4)

follow directly from (1). Thus the modification is supported only at primes dividing the WRITTEN denominator q. The case q=1 is ordinary integral unit-line splitting.

## 2. Iteration with controlled heights

At every stage retain the already acquired orthogonal unit lines and apply (1)-(3) only to their positive integral unimodular complement. For a current rank d>=4, LLL-reduce that complement and use its first four basis vectors. Their independence gives a positive four-dimensional rational form.

Its coefficient height is small in terms of d alone. Write lambda_i for the Euclidean successive minima. Integral positivity gives lambda_i>=1. Minkowski's second theorem, with covolume one, gives

    product_i lambda_i <= (C sqrt(d))^d,
    lambda_4^2 <= (C sqrt(d))^(2d/(d-3)).               (5)

The LLL bound for the first four vector lengths contributes a factor 2^(O(d)). Consequently every entry of their four-by-four Gram matrix has O(d) bits. The quinary contractor applied to this block supplies a rational unit vector whose four coordinates, and in particular its minimal denominator q, have O(d) bits. Its coordinates in the short integral basis are the relevant denominator coordinates; the earlier ambient basis height does not enlarge q.

After the neighbor and orthogonal splitting, re-LLL the new complement. This also gives a uniform bound on its entire current Gram matrix. If B_i are squared Gram--Schmidt lengths, then B_1>=1, the LLL inequalities give B_i>=2^(-(i-1)), and product B_i=1. Hence B_i<=2^(O(d^2)); size reduction bounds all Gram entries by 2^(O(d^2)). Thus the current reduced Gram has O(d^2)-bit entries even if the original coordinates were large.

The neighbor is computed using one index-q congruence and one rational vector of O(d)-bit short-basis coordinates. Its HNF, the primitive-column completion and the orthogonal kernel have polynomial written height in the current reduced Gram and q. Re-LLL therefore costs polynomial work. Each new rational change of basis has polynomially many bits in the current rank; keep its product with the earlier transformations explicitly. There are at most r stages from initial rank r, so the cumulative rational transformation has polynomial bit height in r and the original Gram height. Matrix products add these bit bounds; the entire growing coordinate matrix is not resubmitted as a fixed-dimensional norm equation.

For remaining rank at most three, Minkowski's first theorem gives a nonzero vector of squared norm strictly less than two in a determinant-one lattice. Its positive integer norm is therefore one. Fixed-dimensional exact enumeration after LLL finds it in polynomial written work. Split it integrally and finish.

Under the cited quinary contract this constructs, in expected polynomial bit time, a rational matrix C with

    C^t G C = I_r                                     (6)

for ANY supplied positive integral unimodular Gram G. It does not give an integral isometry between the original lattice and Z^r: the intermediate neighbors are actual changes of lattice. For example, the assertion does not identify all positive unimodular integral lattices with the standard lattice.

## 3. The optional factored-support invoice

Write Q=product_i q_i for the denominators used in the successive neighbors, with the unit lines retained in the full real space. Equations (4) compose to

    Q Lfinal subset Linitial,       Q Linitial subset Lfinal.

Each log q_i=O(d_i), so log Q=O(r^2). Factoring Q as one large integer is unnecessary. If the application needs a factored support list, factor the individually written q_i and combine their prime powers. For r=O(sqrt(log N)), every q_i has O(sqrt(log N)) bits. The rigorous small-integer factoring invoice already used in the partial-glue source therefore prices this optional support acquisition within L_N[1/4,O(1)], including the polynomial number of calls. The orthonormalization itself did not need these factorizations.

Any gcd of a denominator with N is computed directly. A proper gcd is a verified factor exit. A full gcd N is retained as such: it neither factors N nor makes that denominator a unit at N. The general real construction still applies, while local agreement is claimed only away from Q. Known helper primes are recorded separately. No distribution of the q_i, no smoothness conditioning and no useful gcd probability are asserted.

## 4. What happens to the quadratic-order action

Suppose the initial even-rank real lattice also has a written integral skew-adjoint operator T with

    T^2=-n I,

representing theta in O=Z[theta]. This is the additional native structure; it is not part of the proof of (1). In the rational orthonormal coordinates of (6), retain

    Tfinal=C^(-1) T C,
    Tfinal^t=-Tfinal,       Tfinal^2=-n I.             (7)

The full-space containments above imply that the denominators of Tfinal divide Q^2. More explicitly, the original theta-stable module remains the written lattice C^(-1)Linitial in Q^r, lying between Q Z^r and Q^(-1)Z^r. The final standard lattice Z^r need not be theta-stable at primes dividing Q. At every prime not dividing Q, the two full lattices agree, so the original local action and local module are retained exactly. These assertions are basis/lattice containments and remain valid at unknown conductor primes.

Real line deflation is not Hermitian line deflation. In particular T sends v to its real perpendicular complement, while the complement generally has a component sent back into Z v. The intermediate complements in (3) are not asserted to be O-modules. The retained original O-module has exactly its original determinant class; the rational real change of coordinates has not principalized it. No O-determinant is assigned to a new real neighbor that is not theta-stable.

Thus this is an acquired non-K-linear rational standardization with controlled, optionally factored denominators. It is outside the earlier K-linear phase-loop invariant. Its present output is the full rational skew matrix (7) and the transported original O-lattice, not a public half or an odd-incidence principal relation. A further operation using that retained structure would require its own certificate and invoice. The construction applies once an integral unimodular real glue is actually supplied; it does not assert that every partial glue of determinant n is already unimodular or that a missing full-glue discriminant condition can be ignored.

The direct neighbor proof was independently checked with the ramified supplier. No arithmetic experiments, executable mathematical tests, archive changes or Git operations were used.
