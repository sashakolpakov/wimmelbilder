# Quadratic Hermitian projection of a stable Hurwitz completion

LOCAL static corollary of [simultaneous quadratic stability](/tmp/simultaneous-quadratic-stability-in-two-row-hurwitz-completions-discussion.md), 13540 bytes, SHA256 `c881c17c2f4d008bf0aa94c91479e8652e529bc29bd675545b4f48324dc4ff7d`. The construction and local determinant calculation were independently checked by the native-class reviewer before this writeup. No experiments, executable mathematical tests, archive edits or Git operations were used.

Use that source's notation, and now assume that z_0,z_1,z_2 are primitive optimal native poles, as obtained from the proper quadratic-ideal compiler. Thus K=Q(z_0), O=H intersection K=Z[z_0], with z_0^2=-n and n=2M, M odd. Arbitrary nonprimitive poles in the more general completion statement would not justify the projectivity assertions below. Let T=diag(z_1,z_2), B=n+1, S'=the acquired stable overlattice, C* C=B I_2, and T'=C T C^(-1).

## The acquired rank-two object

Solve the rational linear equations

    V={v in H_Q^2:T'v=v z_0},
    Lambda_out=V intersection H^2.                       (1)

The space V has dimension two over K, with K acting on the right. A K-basis and the Z-HNF of Lambda_out are acquired by fixed-rank linear algebra. Its Hermitian pairing is h(v,w)=v* w in K: from T'*=-T' and the two intertwining equations one obtains z_0(v* w)=(v* w)z_0. The pairing is positive and exact. The output is a projective O-lattice given by its Z-lattice, K-basis and K-Hermitian Gram; an integral free O-basis is not asserted.

For the underlying module, put

    V_0={v:T v=v z_0},
    Lambda=V_0 intersection S,
    Lambda'=V_0 intersection S'.                         (2)

Then C identifies Lambda' with Lambda_out, and multiplies its Hermitian form by B. The old lattice Lambda is the direct sum of two rank-one intertwiner lattices. The primitive optimal relative-class theorem makes each locally free of rank one over O, including the odd nonmaximal conductor places and the native dyadic place. Hence Lambda is projective. Since S'=S away from B, and O is etale at all primes dividing B, Lambda' and Lambda_out are projective as well. No unknown maximal-order extension or factorization is used in these assertions or their lattice construction.

## The actual determinant correction

At p^a exactly dividing B, use the acquired split matrix coordinates and diagonalize right multiplication by z_0, whose eigenvalues are +1 and -1 modulo p^a. For v in V_0, the first matrix column must lie in the left eigenspace E_+, and the second in E_-. If the stable Morita plane is U direct-sum Ann(U), with U of type (alpha,beta), intersecting its full right-Hurwitz module with V_0 therefore leaves U on the first column and Ann(U) on the second. The two O-branch lengths of Lambda'/Lambda are

    2a-alpha-beta,       alpha+beta.                     (3)

These are the undoubled lengths of this rank-two K-module, proved by the column intersection; they are not substituted for the doubled lengths of the full Hurwitz quotient in the source. Consequently, writing P_+,P_- for the two quadratic primes with z_0=+1,-1, respectively,

    Q=Fitt_O(Lambda'/Lambda)
      =product_(p^a|B) P_+^(2a-alpha-beta) P_-^(alpha+beta)
      =(B) A/bar(A),
    A=product_(nongeneric p) P_+^(a-alpha-beta).          (4)

The ideal A can be fractional. Every nonzero exponent occurs at a discovered nongeneric prime from the full-law gate, so A and the displayed equality are acquired with polynomial written cost. At untouched generic primes alpha=0,beta=a and the contribution is just (p)^a. The constant-type sublaw has Q=(B) and A=O. All conductor places are unchanged, so (4) invokes a DVR only at the etale primes dividing B.

Taking determinant lines gives the exact relation

    det_O Lambda'=(det_O Lambda) Q^(-1),
    [det_O Lambda']=[det_O Lambda] [A]^(-2),
    Norm Q=B^2.                                        (5)

The metric is also retained: C scales the rank-two Hermitian Gram by B, so its determinant scales by B^2, exactly matching Norm Q. After the public rational B normalization, the determinant-line ratio is bar(A)/A. This is a known square-class change, not a newly supplied half of either canonical input ideal.

The output nevertheless retains the whole positive rank-two Hermitian shape. Its written vectors, orthogonal lines, exact module intersections and fixed-dimensional lattice comparisons are now legitimate further operations. A useful odd-incidence relation or factor readout from those data has not been proved. In particular neither a free integral O-basis nor an integral unitary diagonalization follows from the construction. All inputs and random choices must obey the original public-transcript guard; canonical squared classes are allowed, private halves and their cochains are not.
