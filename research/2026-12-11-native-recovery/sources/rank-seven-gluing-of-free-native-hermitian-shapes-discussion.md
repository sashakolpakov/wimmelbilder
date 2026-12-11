# Rank-seven gluing of a free native Hermitian shape

This LOCAL constructive continuation starts with an actual positive Hermitian matrix H in M_3(O), det H=1, where O=Z[theta], theta^2=-n and n=2M with M odd. The [free rank-three shape source](/tmp/free-odd-rank-hermitian-shapes-from-a-prescribed-prime-carrier-discussion.md) supplies this input with its original embeddings and public transcript. The construction below has expected polynomial bit cost in the written matrix and log n. It works for arbitrary odd M, including prime powers and mixed powers; no squarefree promise or factorization of M is used.

The output retains an isometric copy of the original real rank-six lattice, a primitive vector v in Z^7 of squared norm n, and an integral skew-symmetric matrix K in M_7(Z) satisfying

    K v=0,       K^2=v v^t-n I_7.

It therefore also supplies an integral skew-symmetric matrix Gamma in M_8(Z) with Gamma^2=-n I_8. This is a constructive gluing and standardization, not a uniform law on all gluings or a factor readout. The proposal and its independent algebra audit were supplied in the paired discussion with ROOT and the quadratic reviewer. No arithmetic experiments, executable mathematical tests, archive changes or Git operations are used.

## The exact discriminant module

Write H=A+theta B, with A symmetric integral and B skew-symmetric integral. On z=x+theta y, the Hermitian norm is the ordinary positive quadratic form with Gram

    G_6 = [ A     -nB ]
          [ nB     nA ],       det G_6=n^3.

Adjoin a vector e of norm n orthogonal to this rank-six lattice. The resulting integral positive rank-seven lattice L_0=Z^7 has Gram G_7=diag(G_6,n) and determinant n^4. Since det(A+theta B)=det(A-theta B), its determinant polynomial has only even powers of theta; det H=1 therefore gives

    det A=1 mod n.

Every vector (0,y,z)/n, with y in Z^3 and z in Z, belongs to L_0^*: multiplication by G_7 gives (-B y,A y,z). These classes form a subgroup of order n^4, hence the WHOLE discriminant group. Its exact bilinear pairing is

    L_0^*/L_0 = (Z/nZ)^4,
    <(y,z),(y',z')> = (y^t A y'+z z')/n mod Z.       (1)

Put q=diag(A,1). It is nonsingular modulo n and det q=1 modulo n. This derivation uses the integral norm Gram, not twice that Gram. There is no missing factor of two in (1).

## An acquired free isotropic summand

First work over R=Z/MZ. The [paid unit modular norm solver](/tmp/mixed-and-ramified-quadratic-stability-in-hurwitz-lattices-discussion.md) and fixed-rank linear algebra construct a rank-two isotropic DIRECT SUMMAND W_M of R^4 for q. Here is an explicit construction, including the determinant certificate for the second line.

Diagonalize the nonsingular symmetric form over R by successively choosing a vector of unit norm and splitting it off. A uniform vector succeeds with inverse-polynomial probability: over each odd residue field at most 2/p of vectors have zero quadratic value, and the product of the complementary probabilities is at least an inverse polynomial in log M. The orthogonal complements have free bases acquired by Smith form. All entries can be reduced modulo M after each operation.

On three diagonal unit coefficients d_1,d_2,d_3, solve x^2+(d_2/d_1)y^2=-d_3/d_1 modulo M. The vector (x,y,1,0) is primitive isotropic. Choose a vector pairing to one with it, and subtract half that vector's norm times the isotropic vector. This gives a hyperbolic plane with Gram [[0,1],[1,0]]. Take a free basis of its rank-two orthogonal complement. If S is the resulting full change-of-basis matrix, then the complement C satisfies

    -det C=(det S)^2 mod M.                           (2)

This is a KNOWN square, not merely a square-existence assertion. Diagonalize C as diag(a,d), recording the additional determinant. Both diagonal entries are units, and (2) supplies a written unit c with c^2=-ad. The vector (c/a,1) is a primitive isotropic vector in this complement. Together with the first hyperbolic plane's isotropic vector it spans W_M. All operations work over odd prime powers simultaneously. No square root at an unknown prime is requested.

At two, A modulo 2 is nonsingular symmetric of odd dimension. Split off a norm-one vector. Its binary complement is either alternating hyperbolic or nonalternating diagonal, so q=A direct-sum [1] is congruent to H_2 direct-sum I_2 or to I_4. Each has a two-dimensional totally isotropic subspace for its BILINEAR form: in the first case use one hyperbolic coordinate and the sum of the two unit coordinates; in the second use (1,1,0,0) and (0,0,1,1). Constant-size F_2 linear algebra acquires such a plane W_2. Only integrality of the gluing is required; an even overlattice is not asserted.

CRT combines bases of W_M and W_2 into a free rank-two isotropic direct summand

    W <= (Z/nZ)^4,       W=W^perp.                    (3)

For M=1 only the dyadic step is needed. This algorithm selects an actual gluing. It does not sample independent choices of the two local rulings at every hidden odd prime, and no uniform-all-gluings contract is claimed.

## Integral unimodular gluing and its standardization

For written basis lifts w_1,w_2 of W, adjoin (0,w_i)/n to L_0 and compute the rational HNF lattice L. Equation (1) and (3) make L integral, positive, and of index n^2 over L_0. Therefore det L=n^4/(n^2)^2=1.

This integral positive unimodular lattice is explicitly standardized in polynomial bit time. In every dimension j<=7 the Hermite constant gamma_j is less than two. Exact fixed-dimensional shortest-vector computation consequently finds a vector of positive integer norm one. Integral orthogonal projection onto its complement splits off a Z summand, and the complement remains integral unimodular. Repeat to obtain a written orthonormal Z-basis. This is a constructive proof of standardization and invokes no unpriced isometry search or classification oracle. The Hermite normalization, the values through dimension seven (gamma_7=64^(1/7)<2), and fixed-dimensional exact shortest-vector algorithms are recorded in [Nguyen, Definition 14, the table on p. 15, and Section 1.8](https://www.di.ens.fr/~pnguyen/Nguyen_HermiteConstant.pdf#page=15). The numerical dimension is fixed throughout.

The image v of the appended e is primitive for this chosen free gluing. Indeed e/d in L would force d|n and (n/d)e_4 in W. But the image of e_4 in the free quotient (Z/nZ)^4/W has order n: at every p|n its reduction is outside W mod p, because q(e_4,e_4)=1 whereas W mod p is isotropic. Hence d=1. This uses the free direct-summand choice in (3); arbitrary nonfree selfdual glue would not justify that argument.

The original rank-six lattice lies in v^perp. Since v is primitive in a unimodular lattice, v^perp has Gram determinant n; the original lattice, whose determinant is n^3, has index n in v^perp. Its actual inclusion and metric remain written. No claim of Hermitian integrality for the larger orthogonal-complement lattice is needed.

## Integral transport of the complex structure

Multiplication by theta on the original six coordinates, extended by zero on e, is the rational operator

    J(x,y,z)=(-n y,x,0).

It is integral on L_0. More strongly, on every glue representative it gives

    J((0,y,z)/n)=(-y,0,0),                            (4)

which is already in L_0. Thus J preserves the full glued lattice L. It is skew-adjoint for G_7, kills e, and squares to -n on e^perp. In the acquired orthonormal Z-basis its matrix K is integral and skew-symmetric, and

    v^t v=n,       Kv=0,       K^2=v v^t-nI_7.        (5)

Consequently the explicit block matrix

    Gamma = [ 0   -v^t ]
            [ v     K  ]

satisfies Gamma^t=-Gamma, Gamma^2=-nI_8, and Gamma Gamma^t=nI_8. The construction retains the original public Hermitian lattice inside these coordinates, rather than merely supplying a seven-square representation of n. All matrix heights and HNF transformations have polynomial bit size in the written input; the only randomized work is the already priced modular norm solver and unit-vector selections.

The matrix Gamma is not asserted to be multiplication by a vector in a fixed integral octonion algebra, nor to lie in a single orbit under signed permutations. A useful compatible class relation or factor statistic from this noncentral integral norm matrix remains a separate task. Every choice is a function of public input and fresh public randomness, so the canonical private-half transcript condition is preserved.

## Two exact readouts of the acquired matrix

The following appendix retains the compiler above unchanged. The quadratic reviewer supplied the local-chain calculation, and the determinant-module construction was independently derived in the paired discussion.

Fix p dividing n. The last-coordinate projection W->Z/p^a is surjective: otherwise W mod p would be a two-dimensional totally isotropic space in the nonsingular three-dimensional form A, which is impossible, also at two. Choose a local basis (u,0),(t,1) of W. The vectors u,t are independent modulo p, because u is isotropic whereas t^t A t=-1 modulo p; complete them by w. In the glued lattice put g_1=y_u/n and g_2=(y_t+e)/n. Together with e,x_u,x_t,x_w,y_w they form a local basis. Reducing J modulo p gives the chains

    g_2 -> -x_t -> e -> 0,
    g_1 -> -x_u -> 0,
    x_w -> y_w -> 0,

with harmless nonzero sign changes. Thus K has Jordan type (3,2,2) and rank four at EVERY p dividing n. At primes not dividing n it has rank six by (5). The adjugate identity following from (5) is adj(K)=n^2 v v^t. The signed vector of maximal Pfaffians is consequently plus or minus n v. Since v is primitive, their gcd is n.

The nonzero alternating Smith invariants of K are therefore exactly 1,1,n, each occurring twice in its ordinary Smith form, with one zero. The usual integral alternating-form algorithm acquires a unimodular congruence to J_2 direct-sum J_2 direct-sum n J_2 direct-sum [0]. This congruence is not orthogonal and is not a CM or Hermitian diagonalization. Its divisibility labels are synchronized across the primes of n.

For Gamma the length-three chain and the added scalar coordinate become two length-two chains, so its rank modulo each p|n is four. The equality Gamma^{-1}=-Gamma/n bounds every local Smith exponent by v_p(n), and det Gamma=n^4 then forces its ordinary Smith invariants to be

    1,1,1,1,n,n,n,n.                                 (6)

These canonical Smith readouts therefore do not themselves supply a proper gcd. Other statistics of the full retained matrices are not bounded by this calculation.

There is also an exact O-module description, valid at all powers. Add the scalar coordinate e_0 to L. On the old sublattice, Gamma makes e_0,e into the free O-line with theta e_0=e and theta e=-n e_0, alongside the original free O^3. In this old O^4 chart the glue vector is

    (0,y,z)/n = -theta^{-1}(z,y).

Hence the new quotient is precisely (O/(theta))^2, not merely a module of the same cardinality. Its Fitting ideal is (theta)^2=(n), and the new determinant ideal is (1/n)O with a written generator.

In fact an actual free O-basis is acquired without any further conductor test. Reorder the coordinates of W as W'=(z,y) and form its integer preimage in Z^4. Its integer Smith invariants are (1,1,n,n). The Smith transformations give an S in GL_4(Z) whose first two columns modulo n span W'. Consequently

    S diag(theta^{-1},theta^{-1},1,1)                  (7)

is a literal O-basis of the new rank-four module: differences of lifts by n become O-elements after division by theta, and S itself is unimodular. Its determinant is plus or minus theta^{-2}, a generator of (1/n)O. This is a fully priced principal determinant record; no new root choice or ideal principalization is hidden in it. The Hermitian metric on this enlarged O-module need not be O-integral, despite the integral Euclidean metric on Z^8.
