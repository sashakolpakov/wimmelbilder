# Approximate spinor-genus mass sampling by paired neighbors

Let G be a positive definite integral Gram matrix of rank r>=5, D=det G, and b>=1 an accuracy in bits. Without factoring D, an algorithm outputs an integral Gram matrix whose law on ordinary integral isometry classes is within total variation 2^(-b) of the distribution on the starting spinor genus proportional to 1/|Aut(K)|. Its expected bit cost and output length are polynomial in the written input, r, and b. A rational basis in the original quadratic space may also be returned. No class list or mass is computed. This is a mass law on classes, not a uniform law on bases or shell vectors.

## The explicit spectral input

For an odd prime p not dividing 2D, let P_p choose a uniform embedded integral p-neighbor and then retain its class. Every class in the genus has the same neighbor count c(p). The operator is self-adjoint for class weights 1/|Aut(K)|.

[Chenevier, Statistics for Kneser p-neighbors, Proposition 6.5 and the second proof of Theorem 6.3, printed pages 27-28](https://arxiv.org/pdf/2104.06846v2) give the following explicit bound on the orthogonal complement of spinor characters:

    ||P_p|| <= p^(-1)(2p/(p+1))^2 <= 4/p.                 (1)

The proposition applies to every non-one-dimensional unramified unitary local constituent at a unimodular prime. The second proof uses strong approximation, Lemma 3.4, to exclude a one-dimensional good local constituent outside global spinor characters. Thus (1) is uniform at a fixed prime, not just an asymptotic with an unknown input-dependent threshold.

Sections 3 and 5 identify spinor genera with fibers of an elementary abelian 2-group quotient. A p-neighbor multiplies the label by a fixed delta_p. Spinor characters have eigenvalues chi(delta_p) in {+1,-1}. Therefore P_p^2 preserves each spinor genus and contracts its mean-zero space by at most (4/p)^2. For p>=7 this is at most 16/49<1/2. Constants on spinor fibers are exactly the uncontracted space. These are ordinary orthogonal classes, with no determinant-square or orientation assumption.

## Public mass and height bounds

Define the explicitly computable integers

    B=rD 2^[r(r-1)/2],
    J=(2B+1)^[r(r+1)/2],
    M=3^[r^2] J.                                         (2)

Every rank-r positive integral lattice of determinant D has a size-reduced 3/4-LLL basis. Its squared Gram-Schmidt lengths satisfy d_1>=1, d_(i+1)>=d_i/2, and product_i d_i=D. Hence d_i>=2^(-(i-1)) and d_i<=D2^[r(r-1)/2]. Every basis norm is at most r times the last bound. Cauchy-Schwarz gives integral Gram entries of absolute value at most B. There are at most J symmetric integer matrices in that box, bounding every genus's class count. None are enumerated.

The finite automorphism group injects into GL_r(F_3). Indeed the principal level-three kernel has no nonidentity torsion. Otherwise it contains an element T of prime order ell. Write T=I+3^a A, a>=1, A nonzero modulo three. If ell differs from three, expansion modulo 3^(a+1) contradicts T^ell=I. If ell=3, dividing T^3-I by 3^(a+1) gives A modulo three, again a contradiction. Apply this to a quotient of two automorphisms. Thus |Aut(K)|<3^[r^2].

The mass of any component is at most J, since each reciprocal automorphism weight is at most one. Every normalized class probability is at least 1/M. Ordinary bit lengths in (2) are O(r^4+r^2 log(2D)).

## Exact steps and the finite walk

Choose the first prime p>=7 not dividing 2D by sieving and gcd tests. The elementary Chebyshev lower bound on the product of primes up to x gives p=O(1+log(2D)); otherwise all primes from seven to a sufficiently large constant multiple of 1+log(2D) would divide D. The search is polynomial and does not factor D.

Draw v uniformly in F_p^r until it is nonzero and v^T G v=0 modulo p. A nonsingular quadratic form has p^(r-1)-1 nonzero zeros for odd r; for even r it has p^(r-1)+epsilon(p-1)p^(r/2-1)-1, epsilon in {+1,-1}. This is at least p^(r-1)/2 here. Thus expected attempts are at most 2p. Every isotropic projective line has p-1 representatives, so the line is uniform.

Lift v to w with Q(w)=0 modulo p^2. A coordinate of Gv is a unit modulo p. Changing that coordinate by p times a suitable residue solves the single linear correction equation. Put

    A={x in Z^r:x^T G w=0 modulo p},
    K'=A+Z(w/p).                                         (3)

The first lattice has index p in the current lattice; K' is integral of index p over A and determinant D. Isotropic lines biject with embedded integral p-neighbors. Hermite or Smith normal forms compute its basis after clearing p. This is the prime case of the [unfactored cyclic-neighbor source](../unfactored-cyclic-lattice-neighbors.md), with the isotropic seed acquired explicitly by rejection.

Apply LLL after each step. Formula (2) again bounds all reduced Gram entries. Unreduced matrices have polynomial bit height in r,log(2D),log p; normal forms and reductions cost polynomial bit work. No isometry test is used. An optional rational embedding is tracked by multiplying the basis transformations; over a polynomial number of steps its height remains polynomial in that number and the original input.

Reduce the input, compute (2), and perform t=bitlen(M)+b+2 pairs of exact steps (3). Output the final Gram matrix and optional embedding. All paired endpoints are in the initial spinor genus, although the intermediate point of a pair need not be.

Write mu for its normalized mass law and x for the starting class. The L2(mu) norm of point-mass density minus one is at most sqrt M. A mean-zero function supported on this spinor fiber is orthogonal to every spinor character. After t pairs its norm is at most sqrt M(16/49)^t<=sqrt M 2^(-t). Cauchy-Schwarz bounds total variation by half this number, less than 2^(-b) for the stated t. No value of mu, spinor label, or mass formula is evaluated.

The number of pairs is O(b+r^4+r^2 log(2D)). The small prime, vector rejection, lift, normal forms, and LLL have polynomial expected bit cost. The only approximation is this proved finite-length mixing error; every transition is exact. The guarantee concerns class projection, not a canonical Gram-representative distribution.

## Remaining selection requirement

This is an acquired distribution over lattice classes. It gives neither a shell vector nor conditioning on return to a specified integral isometry class. A rational embedding in the original quadratic space is not an integral isometry to the original lattice. Desired classes or marked properties may have very small mass; no probability sufficient for L[1/4,O(1)] factorization is inferred.

The [five-square receiver](factorization-from-one-scaled-five-square-shell.md) still requires mixed-root mass on its physical shell. The separate [four-free-square sampler](flatness-and-uniform-shells-with-four-free-squares.md) does not convert this class law into that scaled-shell law. The present source replaces an unspecified neighbor-mixing premise with an explicit bit invoice, while leaving arithmetic selection open.

ROOT derived the explicit walk, mass and height bounds from the cited spectral estimate. Analytic and geometric reviewers independently checked the theorem interface and bit invoice. No arithmetic target run, simulation or numerical experiment was used. The all-input classical L[1/4,O(1)] factorization goal remains open.
