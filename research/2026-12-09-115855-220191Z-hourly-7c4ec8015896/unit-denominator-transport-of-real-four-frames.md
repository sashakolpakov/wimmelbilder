# Unit-denominator transport of real four-frames in nine coordinates

9 December 2026. Reviewed source. Two supplied primitive equal-norm four-frames in nine real coordinates can be aligned by an exact rational special orthogonal matrix whose denominator is coprime to the odd norm, or a proper factor is found. This gives an actual rational unit axis perpendicular to a supplied frame with the same denominator property. It does not supply a component-randomizing compression: a corresponding change of integral lattice returns a prescribed endpoint. The algorithm has fixed dimension throughout. No arithmetic experiment was used.

The finite-module reflection idea is related to [Isotropic flags over an unfactored modulus](isotropic-frames-over-unfactored-moduli.md). Here the reflections act on the ACTUAL rational vectors and preserve their exact integer Gram, rather than only a residue Gram. The endpoint distinction is the same one retained in [Prescribed four-square endpoints through unimodular lattice changes](prescribed-four-square-endpoints-through-unimodular-lattice-changes.md). The new full and half real-frame operations do not replace this distinction: [Full real eight-frames and component readout](full-real-eight-frames-and-orthogonal-component-readout.md).

## 1. Fixed-dimensional input and output

Let N>1 be odd. Trivial primality and small-prime tests may first remove N=3,5 and return any proper divisor3 or5. We state the transport algorithm on the remaining input gcd(N,30)=1. Supply X,Y in Z^(9 by4), with

    X^t X=Y^t Y=N I_4,
    rank(X mod p)=rank(Y mod p)=4 for every p dividing N.       (1)

The rank conditions are checked by integer Smith form without factoring. They also imply that the two column lattices are saturated over Z: outside N the Gram is invertible, and at primes dividing N use(1).

In expected polynomial bit work in log N, the algorithm returns either a verified proper divisor of N or a rational matrix T with

    T^t T=I_9, det T=1, TX=Y,
    gcd(D,N)=1 for a written denominator D of T.               (2)

All matrix and output bit lengths are polynomial in log N. The dimension9 and the number4 of columns are constants. No polynomial dependence on a variable number of reflected columns is asserted.

## 2. One exact column step

Suppose k earlier columns have already been aligned, with 0<=k<=3. Let W contain the first k target columns. Compute an integer basis of

    K={z in Z^9:W^t z=0}.                                    (3)

Its rank is9-k. Write v for the next transformed source column, and w for the next target column. Both lie in K tensor Q, have squared norm N and are orthogonal to the earlier columns. The current rational transformation is integral and invertible modulo every prime dividing N, since its denominator is a unit there. Thus all four transformed source columns remain independent modulo those primes.

For each p dividing N, the pairing rows W^t are surjective over Z_p: their reductions are independent. Consequently K/pK is exactly the kernel of those rows modulo p. Its radical is the span of the k reduced target columns, and its regular quotient has rank9-2k>=3. The images of v and w in this quotient are nonzero, since otherwise one of the two four-frames would lose independence. Both have norm zero modulo p.

Draw z by independent uniform coefficients modulo N in the integer basis(3). Define

    Q(z)=z dot z,
    H(z)=(v dot w)Q(z)-2(v dot z)(w dot z).                    (4)

All denominators in H are already units modulo N. Test both Q(z) and the numerator of H(z) by gcd with N. A proper gcd is an immediate factor. If either test is nonunit without giving a proper factor, retry z. If both are units, the two reflections

    u=R_z v,
    T_step=R_(u-w) R_z,
    R_a(x)=x-2(a dot x)a/Q(a)                                (5)

are well-defined rational maps with denominators coprime to N. Indeed u dot w=H(z)/Q(z) is a unit modulo N, and Q(u-w)=2N-2u dot w is therefore a unit there. The first denominator is Q(z), also a unit. Both reflection normals lie in the rational orthogonal complement of W, so(5) fixes every earlier column. Equal norms give R_(u-w)u=w exactly. Each reflection has determinant-1, hence T_step has determinant+1.

## 3. Exact acceptance and height invoice

For each p dividing N the two factors of Q(z)H(z) are nonzero polynomials on K/pK. The first is nonzero because the regular rank is at least three. If v dot w is nonzero modulo p, the quadratic part (v dot w)Q has rank at least three whereas 2(v dot z)(w dot z) has rank at most two, so H is nonzero. If v dot w is zero, H is the nonzero product of the two nonzero pairing linear forms. This is a polynomial argument over the residue field; it requires no local decomposition in the implementation.

The product has degree at most four. Since every p dividing the preprocessed N is at least seven, uniform z succeeds at that prime with probability at least1-4/p. CRT independence holds for the uniformly sampled basis coefficients. Moreover

    1-4/p >= (1-1/p)^8     for p>=7,

by the quadratic upper Bonferroni bound (1-x)^8<=1-8x+28x^2 at x<=1/7. Therefore one trial has success probability at least

    product_(p|N)(1-4/p)
       >=(phi(N)/N)^8 >=(1+log_2 N)^(-8).                     (6)

Stopping on a proper gcd can only decrease the required work. Thus every column step has polynomial expected trials, without factoring N or evaluating the product.

Each basis(3) is the kernel of at most three fixed integer target columns, all with entries bounded by sqrt N. Fixed-dimensional HNF/SNF gives polynomial bit height. The sampled coefficients lie in[0,N), so z has the same polynomial height uniformly on EVERY trial. Starting with T=I, the rational arithmetic in(4)--(5) increases the current height by a constant multiple plus a polynomial in log N. There are exactly four accepted stages. Hence the accumulated numerator, denominator and every written intermediate have polynomial bit length. Rejected trials do not alter T. This proves the actual expected bit invoice in(2), not just a number-of-reflections bound.

The same polynomial nonvanishing argument is algebraically valid for m-by-s primitive frames when m>=2s+1. It does not by itself supply a polynomial-in-(m,s) height bound for repeated rational composition, and no such variable-rank complexity claim is used here.

## 4. A unit axis, and the unchanged component question

Acquire an integer quaternion alpha of norm N-1 using the existing unconditional four-square source, and let A_alpha be its4-by4 left-multiplication matrix. The explicit target

    Y=(I_4; A_alpha; 0)

is a primitive9-by4 frame with Gram N I_4. It is supported in the first eight coordinates. The four-square seed is a one-point operation supplied, for example, by [the integer sphere source in dimension four](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md); no factorization of N-1 is requested.

Apply(2). On its transport branch, u=T^t e_9 is a written rational unit vector perpendicular to X with denominator coprime to N. Thus the pole condition for this particular rational unit-axis problem is acquired. It required neither a generic rational-isotropy oracle nor a prescribed-prime-power search.

There is an exact integral-lattice interpretation. Put Lambda=T^t Z^9. This is a supplied integral unimodular lattice, contains X=T^t Y and the unit u, and agrees with the original Z^9 at every prime dividing N. Delete its unit line Zu. Applying T identifies the remaining integral lattice with Z^8 and sends the retained four-frame EXACTLY to the first eight rows of Y. This is a prescribed physical endpoint with its known component. It is not an integral isometry between the old and new complements in the original Z^9, nor a normalized random output across maximal components. In particular the randomness used to find the reflection chain does not change that endpoint or its component.

The algebra pinpoints the critical dimension. In dimension m=2s, the last regular quotient has rank two. If its current and target isotropic vectors lie on opposite axes, choose hyperbolic coordinates v=e,w=f with e dot f=1. For z=x e+y f one has Q(z)=2xy and H(z)=Q(z)-2xy=0 identically. The preceding acceptance argument therefore fails exactly on that local opposite-component branch. If the vectors lie on the same axis H is a nonzero square multiple. Passing from proper partial frames to a free half-frame thus retains the component choice; the above fixed9-by4 transport does not remove it.

Review receipt: author, ROOT and the independent structured-frame reviewer whole-read the8758-byte draft,SHA256 `446ac282213985188be59aeebed9ea30d8ff2fd0aab3fe1bd111d26e3a6f60da`. Both reviewers checked the exact reflections, saturated-kernel reduction, degree-four acceptance, fixed-four-stage height invoice, unit-axis endpoint interpretation and critical binary failure. Final publication changes only status and this receipt. No arithmetic experiment was used.
