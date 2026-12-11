# Joint polynomial shell tilts and quaternion collinearity

LOCAL constructive extension. For two arbitrary unfactored odd positive norms n,m, a written rational complex polynomial F(alpha,beta) in all eight physical quaternion coordinates has an exact joint norm-shell sampler with weights |F|^2, in expected polynomial work in its numerical degree D, log(nm+2) and coefficient data. The coefficients may be chosen from the entire input; this is a joint operation, not a sequence of unpriced conditional refreshes. For nonsquare n=m=N, however, its probability of Im(alpha) cross Im(beta)=0 is at most O((D+1)^3 tau(N)/N) in the large-norm regime. This includes every joint coherent coefficient choice. Signed readouts and rational or non-polynomial filters are not covered.

## 1. Fixed dependencies and notation

Use the frozen LOCAL source [Polynomial tilts on all unfactored odd Hurwitz shells](/tmp/rumor-polynomial-tilts-on-all-unfactored-odd-hurwitz-shells-discussion.md), 9492 bytes, SHA256 cf61a9090965658f52a7af341a027d533c4015fa9df66db3d048dc201389affb, and its two bound dependencies. Write S_l for the full Hurwitz norm-l shell, with signs and all 24 unit associates distinguished, and nu_l for its uniform angular measure. The exact uniform reference sampler for every odd l costs expected poly(log(l+2)) work without a factor list; its rare trial-division branches are included.

Let D bound the degree of F in each operand separately. Total degree D is a sufficient input format; allowing bidegree at most (D,D) changes no argument. Define

    K_D=(D+1)(D+2)(2D+3)/6,
    A_D=K_D (K_(2D)-1),
    eta_l=32 l^(-1/4) sqrt(A_D).

A norm l is in the large regime if l>=(4096 A_D)^2, equivalently eta_l<=1/2. The gate is tested by integer arithmetic. Otherwise l=poly(D); for D=0 the gate always holds. The dependency proves the relative Gram inequality on every physical coefficient direction,

    (1-eta_l) H_l <= G_l <= (1+eta_l) H_l,                   (1)

where H_l is Haar integration on the real sphere of radius sqrt(l), and G_l is the normalized shell Gram. It also proves the pointwise bound |f|^2<=K_D H_l(|f|^2) on that sphere for every degree-D polynomial f.

## 2. A genuinely acquired joint positive law

Suppose first that both norms are large. The joint polynomial belongs to the tensor product of the two restricted polynomial spaces. Tensoring the positive Gram inequalities (1) gives

    (1-eta_n)(1-eta_m) Z_0
       <= E_(nu_n x nu_m) |F|^2
       <= (1+eta_n)(1+eta_m) Z_0,                            (2)

where Z_0 is the product-Haar integral of |F|^2 on the two physical spheres. This can equivalently be proved by applying (1) to one variable at a time, retaining the other as an arbitrary coefficient parameter, then integrating. It is uniform over all joint coefficients, not just sums of separated positive functions. In particular the relative error need not be estimated by a loose full-dimensional spectral bound.

The tensor reproducing kernel gives the pointwise envelope

    |F(alpha,beta)|^2 <= K_D^2 Z_0.                           (3)

Product-Haar monomial moments factor into the rational even moments of the two spheres. Thus Z_0 and the envelope are exactly rational and computable in polynomial bit work. If Z_0=0, F vanishes on the product of the real spheres, so report the zero law. Otherwise draw independent uniform alpha in S_n and beta in S_m and accept with rational probability |F(alpha,beta)|^2/(K_D^2 Z_0). Equation (2) gives acceptance at least 1/(4K_D^2). The expected number of reference pairs is O(K_D^2)=O((D+1)^6), and the result has precisely the requested JOINT law. No exact shell normalizer is acquired or used.

If only n is small, enumerate S_n, which has poly(D) elements even by the four-coordinate containing-box count. For each alpha compute the rational nonnegative number

    Z_alpha=int_(beta on the real radius-sqrt(m) sphere)
                         |F(alpha,beta)|^2 d Haar(beta).

Let S=sum_alpha Z_alpha. If S=0, all actual joint weights vanish. Otherwise propose alpha with probabilities Z_alpha/S, propose beta uniformly from S_m, and accept with rational probability |F(alpha,beta)|^2/(K_D Z_alpha); zero Z_alpha values are never proposed. The accepted pair has density proportional to |F|^2 because the Z_alpha factor cancels, and average acceptance is at least 1/(2K_D). Each proposal and all preprocessing cost poly(D,log(nm+2),coefficient data). Interchange the operands when only m is small. If both are small, enumerate the Cartesian product and draw directly from its exact rational weights, detecting zero total mass. These branches price every conditional-zero case without assuming that a nonzero physical polynomial has nonzero finite-shell mass.

The same construction works for a rational real G(alpha,beta) of bounded bidegree supplied with the premise of nonnegativity on the WHOLE product of the two real spheres. One-variable nonnegative Gram estimates can be applied successively, the tensor envelope is K_D^2 times product-Haar mass, and the small-regime proposals use the corresponding nonnegative Haar integrals. The premise is retained explicitly; nonnegative finite-shell values or marginal totals alone do not supply it.

## 3. Conditional leverage used only in the proof

Assume the joint law is nonzero and m is large. At every alpha that has positive marginal mass, its mathematical conditional beta law is exactly the degree-D square law with polynomial F(alpha,beta). The dependency's uniform Gram bound applies to this coefficient vector, even though it depends on alpha and the full input. Therefore, for every actual beta in S_m,

    Pr(beta | alpha) <= K_D/[24 sigma_1(m)(1-eta_m)].          (4)

If F(alpha,.) is zero on S_m then alpha has zero marginal mass and is excluded from this assertion. No division by its unknown conditional normalizer is performed by the joint algorithm.

If n is large, its marginal also has a pointwise bound

    Pr(alpha) <= K_D/[24 sigma_1(n)(1-eta_n)].                 (5)

Indeed that marginal is proportional to sum_(beta in S_m)|F(alpha,beta)|^2. For each beta, its alpha-polynomial satisfies the pointwise Haar envelope and the lower Gram inequality; summing these inequalities proves (5). This sum is used only in the proof. It is not materialized or asserted to be a cheaply supplied marginal normalizer. The same arguments for globally nonnegative G use the supplied global positivity premise and its one-variable nonnegative error bound, which is at most eta_l.

## 4. Counting the actual commutator-zero fibers

For real quaternions,

    alpha beta-beta alpha = 2 Im(alpha) cross Im(beta).

If alpha is noncentral, its centralizer in Hamilton's rational quaternion algebra is the imaginary quadratic field K=Q(alpha). Any commuting beta in the Hurwitz order is an algebraic integer of K: it satisfies its monic reduced characteristic polynomial, whose trace and norm are integral. It therefore lies in the maximal integer ring O_K, regardless of whether O intersect K is a smaller order.

There are at most tau(m) integral O_K-ideals of norm m. Locally, a split prime with exponent a offers a+1 choices, an inert prime offers at most one, and a ramified prime offers one; multiply these upper bounds. Every principal ideal of norm m has at most |O_K^times|<=6 generators. Hence for EVERY actual noncentral alpha,

    #{beta in S_m: alpha beta=beta alpha} <= 6 tau(m).          (6)

This counts all commuting norm-m elements, including the possible central ones. No quadratic order, ideal list or factorization of m is computed; (6) is solely a cardinality bound.

The central alpha in S_n exist precisely when n is a square, and then they are the two scalar quaternions plus or minus sqrt(n). Every beta commutes with them. Combining (4)-(6), when both norms are large the joint law obeys

    Pr(Im(alpha) cross Im(beta)=0)
      <= 1_(n square) K_D/[12 sigma_1(n)(1-eta_n)]
         + K_D tau(m)/[4 sigma_1(m)(1-eta_m)].                 (7)

The symmetric inequality with n,m exchanged is also valid, so the smaller bound can be used. These formulas explicitly retain the central cases for either or both square norms. If one norm is small, (4) and (6) still give the noncentral conditional bound when the other norm is large, but a high central marginal may occur; no uniform smallness claim is made there.

For nonsquare n=m=N in the large regime, (7) simplifies to

    Pr(Im(alpha) cross Im(beta)=0)
       <= K_D tau(N)/[4 sigma_1(N)(1-eta_N)]
       <= K_D tau(N)/(2N).                                   (8)

Thus at D=exp(O(Q_N)), with Q_N=(log N)^(1/4)(log log N)^(3/4), the exact joint sampler costs exp(O(Q_N)) expected work, but this particular commutator-zero event has probability at most N^(-1+o(1)), using the standard subpower divisor bound. Even the elementary bound tau(N)<=32N^(1/4) already makes the right side negligible compared with exp(-O(Q_N)). Arbitrary coherent coefficients depending on N and on written earlier data do not change the statement. A sequence of fresh draws with such adaptive choices is charged by its number of trials via the same conditional bound.

## 5. Scope

The acquired operation is a fully joint positive polynomial law on two norm shells, with exact rational coins and every small-regime inventory paid. The count (6) rules out useful collinearity visibility from this family at the stated degree; it is not a lower bound on signed fine readouts, rational profiles with sharp poles, non-polynomial marks, or an independent joint zero-set contractor. It also supplies no mixing theorem for a chain of separate coordinate updates. All work is LOCAL and symbolic, with no arithmetic experiment, executable mathematical test, Git mutation or publication.
