# Unit-denominator compression of marked Hurwitz lattices

9 December 2026. Reviewed source. An integral unimodular Hurwitz lattice containing an order-primitive vector of odd norm N can be compressed to quaternion rank two, or a proper factor of N is returned. The algorithm has expected polynomial bit cost in the written input and rank. It changes the ambient lattice through explicitly computed unimodular neighbors; it is not an integral isometry of the original lattice. All neighbors are unchanged locally at primes dividing N, and the known discriminant marking is transported without introducing mixed signs. No probability of a useful terminal comparison is proved. No arithmetic experiment was used.

Write O for the Hurwitz order in the rational Hamilton quaternions. Modules are right O-modules, the Hermitian form H is conjugate-linear in its first variable, and ||x||^2=H(x,x). An integral lattice L satisfies H(L,L) subset O; unimodular means L=L#, where L#={x:H(x,L) subset O}. Its quaternion rank is n and real rank is r=4n. The input gives an exact Z-basis, its Hermitian pairings, the integer matrices of the right O action, and coordinates of v in L with ||v||^2=N>1 odd. This representation does not require an O-basis or a standard ambient lattice.

The all-denominator pairing and fixed-rank standardization are proved in [Three-block quaternionic integralization with an unfactored denominator](three-block-quaternionic-integralization-with-an-unfactored-denominator.md), 10019 bytes, SHA256 `2afe7d8acd11cea9be64afc832011a90e3c7f773885fd21b4ea2800639ac110c`. Its bound on ambient rank is needed to STANDARDIZE an integral unimodular lattice, not to construct the neighbor. The present note proves the latter operation in every rank and uses a computed unit line instead of standardizing the intermediate lattices. For an integer A>0, one verified ordinary four-square representation of A has unconditional expected polynomial bit cost, as recorded with the Pollack--Trevino primary reference in [Uniform integer four squares and useful orthogonal twins](semiprime-recovery-2026-12-01/uniform-four-square-and-orthogonal-twins.md). No uniform law is required for that representation here.

## 1. Order primitivity and the content exit

The relevant primitive condition is

    H(v,L)=O.                                           (1)

It is stronger than requiring the real coordinates of v to have gcd one. The image is an explicitly generated right ideal. Hurwitz Euclidean division computes its generator q, so H(v,L)=qO. Put g=Nm(q). Unimodularity gives

    w=v conjugate(q)^(-1) in L,
    ||w||^2=N/g in Z,                                   (2)

because H(w,x)=q^(-1)H(v,x) lies in O for every x in L. Thus g divides N. If 1<g<N, return this proper factor. If g=N, w has norm one and v=w conjugate(q) is already a known unit line carrying an ordinary Hurwitz norm-N quaternion. This is a degenerate content outcome, not a factor or an order-primitive compression claim. If g=1, condition(1) holds.

All image-ideal operations use the displayed pairings and the fixed Hurwitz multiplication table. They do not factor N. An all-input initial order-primitive example is v=(1,a,0,...) in O^n with Nm(a)=N-1, when n>=2. The construction of a does not impose a useful distribution on v.

## 2. A unit core from finitely many gcd tests

Assume(1) and n>=3. Integer linear algebra computes a Z-basis b_1,...,b_d of

    K={x in L:H(v,x)=0}, d=4n-4.                       (3)

Test gcd(||b_i||^2,N) and then gcd(||b_i+b_j||^2,N), i<j. A proper nontrivial gcd is a factor. A gcd equal to one supplies a nonzero beta in K with

    A=||beta||^2>0, gcd(A,N)=1.                         (4)

At most d(d+1)/2 tests are needed. It is impossible for every tested value to be divisible by N.

Here is the proof, without computing any prime divisor or a split matrix algebra. At each odd p dividing N, the Hermitian unimodularity of L makes the real norm polar form nondegenerate on L/pL. The map x to H(v,x) is surjective, by(1), and its kernel is the reduction of K: the integral exact sequence splits as abelian groups because its image is the free group O. The right O/pO submodule v(O/pO) has dimension four over F_p. Indeed, choose z with H(v,z)=1; then H(z,v a)=a proves that a to v a is injective. Since ||v||^2=0 modulo p, this four-dimensional subspace is totally isotropic. Its real orthogonal complement is exactly K modulo p, by the nondegenerate quaternion trace pairing. Hence the radical of the norm on K modulo p is precisely v(O/pO), and the quadratic rank is

    (4n-4)-4=4n-8>=4.                                 (5)

If no test gave a unit or a proper factor, every tested norm would vanish modulo N. The diagonal coefficients and the coefficients recovered from ||b_i+b_j||^2-||b_i||^2-||b_j||^2 would then all vanish modulo p. Because p is odd, that is the zero quadratic form, contradicting(5). This proves the finite algorithm. It uses no hidden residue-field choice or root modulo N.

## 3. The neighbor lemma in arbitrary rank

Let E be a rational vector of norm one in the same Hermitian space as L, and suppose D E belongs to L for a supplied positive integer D. Put

    M={x in L:H(E,x) in O},
    W=E O,
    Lambda=M+W.                                        (6)

Then Lambda is an explicitly computable integral unimodular right O-lattice of the same rank as L. No rank bound or factorization of D is required.

The index equality is worth making explicit at the prime two as well. On O use the integer pairing B(a,b)=f(conjugate(a)b), where f(x)=x_0+x_1. In the basis 1,i,j,omega, omega=(1+i+j+k)/2, its matrix is

    [ 1  1  0  1 ]
    [-1  1  0  0 ]
    [ 0  0  1  0 ]
    [ 0  1  1  1 ],                                    (7)

with determinant one. On L the corresponding pairing is f(H(x,y)); it is perfect because L is Hermitian self-dual and(7) is perfect on O. Define maps modulo D

    S:O/DO --> L/DL,       a to D E a,
    T:L/DL --> O/DO,       x to H(D E,x).              (8)

Associativity gives B_L(Sa,x)=B_O(a,Tx). The perfect finite pairings therefore imply |im S|=|im T|, including composite and even D. Now

    [L:M]=|im T|,
    [W:W intersect L]=|im S|.                          (9)

Since W is integral and norm one, W intersect L is contained in M; hence W intersect M=W intersect L. Equations(9) show that Lambda has the same real covolume as L. It is integral: M is contained in L, W has Gram one, and their cross pairings are integral by the definition of M. An integral lattice of this covolume is self-dual. This proves the assertion.

The operation is concrete. Clear the written denominators in H(E,x), use integer Hermite/Smith forms to compute M, adjoin the four Z-generators of E O, and compute a Z-basis of Lambda. The denominator D is charged only through its bit length. Right-O stability and all pairings can be checked exactly.

Moreover Lambda splits orthogonally as

    Lambda=E O perpendicular L',
    L'=Lambda intersect E perpendicular.               (10)

For lambda in Lambda, H(E,lambda) lies in O; subtracting E H(E,lambda) gives the splitting. An exact kernel computation writes L', its Hermitian form, and its right action. The complement L' is integral unimodular of quaternion rank n-1. If H(E,v)=0 and v belongs to L, then v belongs to M and survives in L'.

## 4. One rank drop with denominators prime to N

Use beta and A from(4). Acquire a quaternion alpha in O of norm A and set

    E=beta alpha^(-1)=beta conjugate(alpha)/A.          (11)

Then E has norm one, is orthogonal to v, and A E belongs to L. Apply Section3 with D=A and delete the unit line. This gives the next explicitly written unimodular lattice L' containing the same rational vector v of norm N.

At every p dividing N, A is a p-adic unit. Thus E belongs to L_p, and H(E,L_p) is integral. Consequently

    Lambda_p=L_p,
    L_p=E O_p perpendicular L'_p.                      (12)

The long vector remains order-primitive locally at these primes. Its global image ideal in L' has norm dividing N by Section1, so local primitivity at every prime of N implies global condition(1) again. This proves that the next iteration has the same hypothesis.

All local maps are explicit reductions of matrices with denominators coprime to N. In particular any already supplied N-primary marking of v-perp is transported by the identity at the neighbor step and by deleting a unimodular orthogonal unit summand. The normal-line class represented by v/N follows the same named vector. Its associated class in the orthogonal-complement discriminant is the ANTI-GLUING class, not v/N itself: locally at p dividing N it is represented by z-v/N, where (z,v)=1 and z lies in the common self-dual local real lattice. The right-quaternion normal-line classes and their anti-gluing partners are tracked in the same way. This procedure does not choose different signs independently at the unknown prime factors of N.

Iterate while n>=3. Each iteration either outputs a proper gcd or drops the quaternion rank by one. At rank two use the fixed-rank standardization from the dependency to write the terminal lattice as O^2 and the image of v as an explicit order-primitive norm-N vector. Intermediate standardness is never assumed. The algorithm constructs a sequence of changed lattices and rational maps, not an integral isometry from the original lattice to a smaller one.

## 5. Polynomial bit height through lattice reduction

Here the rank dependence can be polynomial; no growing-rank exact shortest-vector computation is used. Apply ordinary LLL with parameter3/4 to the underlying Z-lattice in its exact rational norm metric after each rank drop. Its real rank is r=4n. Every nonzero squared norm is an integer at least one. Hermitian self-duality gives metric covolume2^(-n), the covolume of O^n; equivalently the perfect pairing(7) has determinant one and its conversion from the real metric has determinant2^(2n).

Let g_i be the Gram--Schmidt lengths of an LLL basis. Then

    g_1>=1,
    g_i>=2^(-(i-1)/2),
    product_i g_i=2^(-n).                              (13)

The LLL inequality g_i^2>=g_(i-1)^2/2 proves the second bound. Combining all the lower bounds with the product gives g_i<=2^(O(r^2)) for every i. Size reduction then bounds every basis norm by2^(O(r^2)). The real Gram entries have denominator at most two and O(r^2) bits. Determinant and cofactor bounds give an inverse metric of O(r^3) bit height. Thus the coordinates of v have O(log N+r^3) bits. The matrices for right multiplication by the fixed norm-one Hurwitz units also have O(r^3) bits: these operations preserve norm, and the same inverse-metric bound controls their coordinates.

The Hermitian pairings can be recovered from these real pairings and right-action matrices. Therefore each next image-ideal, kernel, gcd selection, four-square call, rational neighbor, and lattice reduction starts with polynomial-size data. Integer normal-form algorithms, exact rational arithmetic and LLL have polynomial bit cost. A four-square seed has expected polynomial bit cost in log A, and log A is polynomial in the current input size. There are at most n-2 iterations. Initial LLL preprocessing and the same bounds show total expected work is

    poly(initial written input bit length, n, log N).  (14)

If maps back to the original rational space are retained, they are products of at most n polynomial-bit matrices. Their bit heights remain polynomial as well. The N-primary marking may alternatively be tracked modulo N using the verified unit denominators. No numerical denominator, determinant, or prime-factor inventory is hidden in(14).

## 6. Why the unit selector ends at rank two

This stopping point has an exact lattice explanation. In quaternion rank two, condition(1) makes the map H(v,L) onto O. The coarea determinant of x to H(v,x) is N^2, because its four singular values are sqrt(N). Therefore the real covolume of K=v-perp intersect L is

    covol(K)=covol(L) N^2/covol(O)=N^2/2.               (15)

The rank-one right-O lattice K is principal, say K=e O. Its covolume is ||e||^4/2. Thus ||e||^2=N, and EVERY vector in K has norm N times a quaternion integer norm. No orthogonal core has norm prime to N. A fixed four-dimensional shortest-vector computation can exhibit e; this is the ordinary norm-N orthogonal companion, not a factor output.

Similarly, in quaternion rank three the full orthogonal kernel has covolume N^2/4. Two independent integral cores there with Hermitian Gram determinant delta span a sublattice of covolume delta^2/4. Its integer index is(delta/N)^2. Since delta/N is rational, integrality of its square forces delta/N to be an integer. Hence N divides delta. This is the precise terminal obstruction to removing a nondegenerate rank-two unit frame with N-unit denominators. Scalar-coordinate primitivity would not justify either coarea statement.

For comparison, in any rank a supplied integral two-column frame V with positive Gram G can be normalized by a rational two-row realization C with C*C=G. The columns of V C^(-1) are orthonormal; the same finite-pairing proof makes a unimodular neighbor containing them, and they can be deleted. A rational realization comes from four-square quaternions of norms A and delta, with denominators supported on A delta. This costs polynomial written bits but preserves the N-local lattice only when those denominators are units at N. The single-core procedure above acquires that unit condition directly and avoids an appended free block or a sampled pair.

## 7. Transport scope and the unresolved comparison

This is an acquired all-input geometric transport, conditional only on its explicit lattice/vector input. It may expose a factor through a computed gcd, but no lower bound for that exit probability is asserted. The terminal rank-two vector is not proved uniform or biased toward any useful family. The changing ambient lattices are retained exactly; they are not silently replaced by the original standard lattice, and no stationary sampler is carried across the changes.

Every constructed N-local correspondence follows the same long vector and its named discriminant classes. A later independently supplied integral comparison of terminal complements is a different operation. Neither its existence frequency nor a mixed-sign success probability follows from the present compression. The all-input classical L_N[1/4,O(1)] factoring objective remains open.

A separate [prescribed four-square endpoint construction](prescribed-four-square-endpoints-through-unimodular-lattice-changes.md) makes this scope concrete in the real standard setting: an N-unit rational reflection and a pullback unimodular lattice can send the long vector to an endpoint chosen in advance, with the same synchronized cyclic mark. The present theorem retains the right-Hurwitz structure throughout, but compression and local marking alone do not acquire the original integral-complement comparison.

Review receipt: author, ROOT, and dyadic-affine independent whole reads passed the 14296-byte predecessor, SHA256 `4f18af3791f644cb4f1074139d00fb5ee6632fdcc9fab3f88132398af0124f0c`; the primary-supplier reader also checked its entire text and requested the same anti-gluing clarification as ROOT. The complete clarification and prescribed-endpoint scope diff to 15394 bytes, SHA256 `a2d5d8a0f9ff00c2b867309ff4d56633d7a030eb502ae1d03eb8beb0acdec591`, passed ROOT and independent dyadic-affine review. Final publication changes only status and this receipt.
