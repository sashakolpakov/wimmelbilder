# Uniform physical two-row quaternion frames

9 December 2026. Publication manuscript. For every positive-semidefinite binary Hurwitz Gram matrix G, this note decides whether the two-row frame fiber has ordinary integer quaternion coordinates and, when nonempty, samples that FULL physical fiber exactly uniformly in expected polynomial bit work. Positive-definite fibers also have a written equal-point raw ticket with inverse-polynomial success. Both columns may change. No factorization, mixing theorem, or useful factor-readout probability is assumed. No arithmetic experiment was used.

The two acquired dependencies are [Dyadic lattice trees and full binary Hurwitz frames](dyadic-lattice-trees-and-full-binary-hurwitz-frames.md),13659 bytes,SHA256 `0d8bb3f56328baf3fa69993db979721298f3b1e6f76a5a45c9a1fdf9af1dc798`, and [Positive-semidefinite two-row Hurwitz conditionals](positive-semidefinite-two-row-hurwitz-conditionals.md),6744 bytes,SHA256 `0837ef408187038bc5668c716e45a40b1e6e3bbfb56d7b570aaebf36ab48b60c`. They remain unchanged. The first gives all positive Hurwitz frames with a known raw point denominator and polynomially bounded retries; the second gives the singular Hurwitz fibers and the full Hurwitz eight-sphere.

Write O for the Hurwitz order, O_L for its integer-coordinate Lipschitz suborder, Pi=1+i, P=Pi O=O Pi, and

    G=[[A,q],[conjugate(q),B]], delta=AB-|q|^2>=0.

A,B are nonnegative integers. The target is

    F_L(G)={C in O_L^(2 by2): C* C=G}.                 (1)

The finite facts O/P=F_4 and O_L/P=F_2 are used with the fixed standard quaternion coordinates. In particular P consists of integer quaternions with even coordinate sum. A quaternion has odd norm exactly when its residue modulo P is nonzero. The24 Hurwitz units map onto the three nonzero elements of F_4, with eight lifts each. These facts and the odd-column phase repair are recorded in [Physical-coordinate repair of quaternionic pairs](physical-coordinate-repair-of-quaternionic-pairs.md).

## 1. Phase eligibility and the exact obstruction

The cross product of two Lipschitz columns lies in O_L, so return EMPTY immediately if q is not in O_L. Assume henceforth q is in O_L. Reduction modulo P gives qbar in F_2 and the two diagonal norm residues A,B in F_2.

A row(a,b) in F_4^2 can be multiplied by a nonzero scalar to lie in F_2^2 precisely when it is zero or its projective slope is one of the three F_2-rational directions. When possible and the row is nonzero, exactly one of the three scalar phases works. Thus a Hurwitz frame that is eligible row by row has at least1/9 probability of being physical after independent uniform Hurwitz-unit phases on its two rows. A zero row imposes no phase condition. Eligibility is unchanged by those phases and by row permutation.

If A is odd, exactly one coordinate of the first column is nonzero modulo P. Phase that row so its first entry becomes1. The cross product qbar in F_2 then forces its second entry into F_2. The other row has zero first entry and can be phased independently to make its second entry physical. Thus EVERY Hurwitz frame with this Gram is eligible. The same proof applies if B is odd.

If A and B are even and qbar=1, there is NO physical two-row frame. In F_2^2 a vector of even norm is either(0,0) or(1,1). Any two such vectors have dot product zero, contradicting qbar=1. Equivalently the reduced Gram is the nonsingular alternating matrix. This is an exact rank-two existence obstruction, not a rejection bound. For example G=[[2,1],[1,2]] is rejected by this test.

It remains to acquire the physical fiber when A,B are even and qbar=0, namely Gbar=0. For any Hurwitz frame C with this Gram, Cbar has rank at most one over F_4. If it has rank one, its column image is an isotropic line and its two nonzero row vectors have the same projective direction. Therefore it is phase-eligible exactly when its DOMAIN kernel is one of the three F_2-rational lines

    ell_1=<(1,0)>, ell_2=<(0,1)>, ell_3=<(1,1)>.       (2)

Rank zero is always eligible. These assertions also follow by writing Cbar=w r, with w an isotropic nonzero column and r a nonzero row. The two coordinates of w are nonzero, and the rationality of the row slope is equivalent to rationality of ker(r).

## 2. Three actual superlattices cover the eligible frames

For now assume delta>0. Let S=s_1 O+s_2 O be the abstract labeled binary lattice with Gram G. In the remaining case Gbar=0 all its Hermitian pairings lie in P and every vector of S has even norm. Set

    v_1=s_1, v_2=s_2, v_3=s_1+s_2,
    S_i=S+(v_i Pi^(-1))O, i=1,2,3.                    (3)

Each S_i is an integral Hurwitz lattice. Pairings of its added vector with S are integral because h(v_i,S) lies in P, and its norm is |v_i|^2/2, an integer. Its index over S is4. An explicit O-basis is given by the columns of the following right coefficient matrix relative to(s_1,s_2):

    R_1=diag(Pi^(-1),1), R_2=diag(1,Pi^(-1)),
    R_3=[[Pi^(-1),0],[Pi^(-1),1]].                      (4)

Their inverse matrices are Hurwitz-integral. For example R_3^(-1)=[[Pi,0],[-1,1]]. Compute the positive integral Gram G_i=R_i* G R_i. Its Moore determinant is delta/2; all these are written fixed-size rational operations, with no local-basis oracle.

A Hurwitz frame for S_i restricts to the original labeled frame by

    C=C_i R_i^(-1).                                   (5)

For a fixed i this is a bijection onto those Hurwitz G-frames satisfying C v_i in P^2, where v_i now denotes its coefficient vector in(2). Conversely C R_i is the unique extended frame. Define the finite multiplicity

    m(C)=#{i in{1,2,3}: C v_i in P^2}.                 (6)

If Cbar=0 then m(C)=3. If Cbar has rank one and rational kernel then m(C)=1. The other rank-one frames have m(C)=0. Consequently the union of the three actual images(5) is EXACTLY the phase-eligible frame set, and covers every physical frame. This is a condition on the labeled columns, not a claim that the entire right-O span is contained in a Lipschitz sublattice.

## 3. Raw-ticket mixing and physical selection

For each G_i preprocess the frozen positive-definite source. It supplies a written integer B_i such that one raw call outputs each individual Hurwitz frame with probability exactly1/B_i, and succeeds with probability p_i bounded below by an inverse polynomial in the input bit length. Its explicit denominator is1152 Z_2 L_a^2 L_b a^2 b in the notation of that source. The preprocessing and the denominator's bit length are polynomial; no unknown representation count is evaluated.

Put B_sum=B_1+B_2+B_3. One physical raw attempt is:

1. Select i with probability B_i/B_sum and make ONE raw call for G_i; on failure reject the whole attempt.
2. Restrict by(5), compute m(C), and accept with probability1/m(C).
3. Retain only if every quaternion entry of C has ordinary integer coordinates.

Every frame in the eligible union has pre-correction mass m(C)/B_sum. The correction in step2 cancels this multiplicity exactly. Hence EVERY physical frame has one-attempt mass

    1/B_sum.                                          (7)

All tests and the correction are exact finite arithmetic. In particular the procedure does not retry inside a source fiber whose count would alter the label weight.

The success probability is polynomially bounded. Within each underlying overlattice, the frozen raw source uses a uniform1152-element ambient automorphism, which includes independent uniform row units and permutation. Restriction(5) commutes with their left action. Each resulting original frame is eligible by construction; eligibility and m(C) are constant under that ambient action. Conditional physical probability is at least1/9 by Section1, and1/m(C)>=1/3. Thus total success is at least

    (1/27) sum_i [B_i/B_sum] p_i
       >=(1/27) min_i p_i.                             (8)

Retrying whole attempts gives the exact uniform physical law in polynomial expected bit work. Nonemptiness in this case is proved constructively: each positive G_i has Hurwitz frames, their restrictions are eligible, and some row phases make them physical. No constant lower bound on unrestricted physical rejection was presumed.

In the odd-column cases from Section1, simply run the original Hurwitz raw source for G and test physical coordinates. Every frame is eligible and its uniform ambient phase orbit passes with probability at least1/9. Every physical point retains the original common point mass1/B_G. Thus these cases also have both a normalized supplier and a written raw ticket, with inverse-polynomial success.

We have proved the exact positive-definite feasibility criterion

    F_L(G) nonempty iff q in O_L and
       NOT(A,B both even and qbar=1 in O/P).            (9)

The criterion is specific to two quaternion rows. It is not imported into higher-rank Gram representability.

## 4. Singular physical fibers

The rank-one boundary can be selected directly, without a new raw count. If A>0 and delta=0, the frozen PSD source writes r=q/A and computes the principal LEFT ideal

    I={x in O:x r in O}=O d,
    D=|d|^2 divides A, e=d r in O, n=A/D.               (10)

It proves that all Hurwitz frames are uniquely parameterized by

    row_i(C)=(x_i d,x_i e),
    x_i in O, |x_1|^2+|x_2|^2=n.                      (11)

Compute the F_2-subspace of F_4

    W={z in F_4:z dbar in F_2 and z ebar in F_2}.        (12)

Bars here denote residues modulo P, not quaternion conjugation. This is a four-element enumeration. A coefficient x makes its row in(11) physical exactly when its residue belongs to W. There are three possibilities.

* W=F_4. There is no coefficient restriction. Use the acquired full Hurwitz eight-sphere of norm n.
* W is a one-dimensional F_2-line. Choose a Hurwitz unit u whose residue generates W, by testing the fixed24 units. Its inverse image is u O_L. Draw a uniform integral eight-sphere of norm n and multiply its two quaternion coordinates on the left by u.
* W=0. Its inverse image is P=Pi O. If n is odd the fiber is empty. If n is even, draw a uniform Hurwitz eight-sphere of norm n/2 and multiply both coefficients on the left by Pi.

Each map is a literal bijection onto the corresponding coefficient sphere, so(11) gives the exact uniform physical frame law. There is no rare conditioning. The full Hurwitz eight-sphere and the ordinary integral eight-sphere are both acquired by the frozen PSD source and its cited sphere theorem.

For the present input assumption q in O_L, the empty subcase W=0,n odd cannot occur. Indeed W=0 forces dbar and ebar both nonzero with conjugate(dbar) ebar outside F_2. But q=n conjugate(d)e, so odd n would put qbar outside F_2. This also verifies that every integral rank-one Gram with q in O_L has a physical representative. If q=0, the same coefficient test works; its ideal is O and no valuation of zero is needed.

If A=0, semidefiniteness forces q=0. The first column is zero and the second is a uniform ordinary integer eight-sphere of norm B. At G=0 return the unique zero frame. These cover all singular cases in polynomial expected bit work. They assert normalized sampling; no new common raw boundary denominator is needed or claimed.

## 5. Explicit physical count ratios and constant rejection

There is a stronger consequence using the already acquired dyadic counts. It supplies a simpler physical sampler while leaving the count-free mixture in Section3 valid. Write R(G)=#F_H(G) for the full Hurwitz count and Z(G) for its explicitly computed dyadic maximal-isotropic count. The remaining odd factor need not be evaluated.

First suppose A or B is odd. If delta is odd, Cbar has rank two, so both rows are nonzero and every ambient phase orbit has exactly1/9 physical fraction. If delta is even, Cbar has rank one and its column image is anisotropic, so exactly one row is nonzero; the fraction is exactly1/3. Consequently

    #F_L(G)/R(G)=1/9 if delta odd,
                  1/3 if delta even                    (13)

in these nonempty odd-column cases. The fractions count ambient phase fibers, not independent arithmetic heuristics.

Now suppose Gbar=0 and delta>0. Put N_i=R(G_i), with G_i as in(4), and let N_0 count the frames whose every entry lies in P. Every such frame is already physical. The remaining eligible frames have rank one modulo P, both rows nonzero, and exactly1/9 of each ambient phase orbit is physical. Multiplicity(6) gives

    N_1+N_2+N_3=3N_0+T,
    #F_L(G)=N_0+T/9
            =(N_1+N_2+N_3+6N_0)/9,                    (14)

where T is the number of rank-one eligible frames. No physical frame is omitted from this decomposition.

If G is not centrally divisible by2, then N_0=0: all entries in P would force every Gram entry into2O. If G is centrally divisible by2, put

    G_down=conjugate(Pi)^(-1) G Pi^(-1).               (15)

It is integral and positive. The map C=C_down Pi, meaning right multiplication of every entry, is a bijection from its Hurwitz frame fiber onto the all-P frames. Thus N_0=R(G_down). Each change from G to G_i or G_down is an integral invertible basis change at every odd prime. Their odd discriminant modules, and hence their unknown odd frame-count factor, are identical. Writing Z_i=Z(G_i), and Z_0=Z(G_down) or0 as appropriate, (14) yields the ACTUAL computable ratio

    #F_L(G)/R(G)=(Z_1+Z_2+Z_3+6Z_0)/(9 Z(G)).          (16)

All Z values use only the central2-content, the finite odd-pivot test and the explicit dyadic formulas of the frozen source. They have polynomial bit length. Thus (13),(16), together with the emptiness test, price the entire physical/Hurwitz count ratio without knowing or factoring the odd count.

For completeness this ratio has a uniform positive lower bound. In the Gbar=0 case put t=v_2(content G). If t=0, G is primitive even: Z(G)=5 and Z_1=1, so the injection from G_1 already gives ratio at least1/45 (formula(16) in fact gives1/15). If t>=1, every entry of G_1=R_1*G R_1 is divisible by2^(t-1). Its dyadic count is therefore at least the smaller diagonal-type count at that content, while the original count is at most the even-type count:

    Z_1 >=(12 times8^(t-1)-5)/7,
    Z(G)<=5(8^(t+1)-1)/7,
    Z_1/Z(G)>=1/45.                                   (17)

The last inequality follows by putting x=8^(t-1)>=1 and checking45(12x-5)>=5(64x-1). All frames in the G_1 image are eligible, so at least1/9 of them are physical. Equations(13),(17) prove, for EVERY feasible positive G,

    #F_L(G)/#F_H(G)>=1/405.                            (18)

Therefore one may simply draw a uniform full Hurwitz G-frame and reject unless it is physical. This now has at most405 expected attempts, with exact output uniformity. Alternatively make ONE original Hurwitz raw call and apply the same test: each physical frame retains its original common mass1/B_G, and the raw success is at least p_G/405. These are actual bounded-overhead suppliers; the bound was proved from the exact lattice counts, not presumed from feasibility or local solvability.

The count identities also hold FIBERWISE over each fixed odd-primary maximal-isotropic label of the discriminant module. Before the physical restriction every such label has1152 Z(G) frames. The superlattices S_i and, when present, S Pi^(-1) agree with S at every odd prime, so their injections and the all-P bijection preserve that same written odd label. Ambient unit phases leave the pulled-back overlattice unchanged. The preceding proof therefore gives exactly128 Z(G) or384 Z(G) physical frames per odd label in the two cases(13), and exactly128(Z_1+Z_2+Z_3+6Z_0) per odd label in(16). These numbers do not depend on the label. Consequently conditioning the full uniform Hurwitz frame law on physical coordinates leaves its odd-gluing-label marginal exactly uniform. No statistic depending only on that label gains a new bias from this2-adic restriction; this statement does not cover arbitrary coordinate-dependent observations.

## 6. Actual physical block updates and scope

In the uniform finite law of physical quaternion frames with fixed two-column Gram, fix all rows outside a named pair. The residual binary Gram is positive semidefinite and has q in O_L. Sections1--4 supply its exact physical conditional, including degenerate fibers. If the residual came from an existing physical state it passes the stated feasibility tests automatically. Both columns may change, and the expected bit invoice is polynomial in the written residual data.

This is a genuine physical coupled heat-bath kernel. It supplies neither a mixing bound nor a useful factor-readout probability. The construction's new selector is confined to the prime2; its outputs retain the quaternion companion structure. No new odd-prime chirality or component-sign statistic is inferred. A comparison that additionally marks an N-local lattice must separately account for the induced map and its denominators.

Review receipt: author, ROOT and independent primary-supplier whole reads passed the complete16124-byte draft,SHA25638af24e93be68d61f180621b402c9d2b8172401ab5ccad4cafda6a52e6ced3de, after earlier whole reads of the12312-byte predecessor. ROOT and the independent reader then checked the sole fixed-odd-label append to17061 bytes,SHA256661bdaad773393d8c927228d2cc7d85024938211e6c4a50d6f6df25b6370f766. Publication changes only the opening status and this receipt. The complete final bytes were read back and local links checked. This separate physical refinement leaves the frozen Hurwitz positive-definite and PSD suppliers unchanged.
