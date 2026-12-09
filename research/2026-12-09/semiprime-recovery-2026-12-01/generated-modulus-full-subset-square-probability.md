# Full-subset literal squares under the acquired common-modulus law

Date: 2026-12-06. This note concerns the completed shared-modulus source and one specified decoder. It does not change the source, assume a uniform generated modulus, or supply residual factorizations. All logarithms without a subscript are natural.

## 1. Source, event, and conclusion

Let N=pq be an odd balanced semiprime, p<q<2p, and let the integer height satisfy H<=p<2H and H<=sqrt(N). Put n=ceil(log_2(2N)), Q=n^(1/4)(log n)^(3/4), and, for sufficiently large n, choose the largest integer s>=2 with

    2^s <= (n/log n)^(1/4),             X=H^s.

Use the exact source in `independent-fourier-readings-at-one-generated-modulus.md`, with its permitted restriction gcd(D,N)=1. It returns D in [X,2X), factored h_i, and signed nonzero factored t_i=k_i/D, i=1,...,s. No distinctness condition is imposed on the t_i. The source costs exp(O(Q)) expected bit work. For large n, X>N, which will be assumed below.

For a nonempty subset I of {1,...,s}, write

    L_I = product_(i in I)(N-D t_i),
    R_I = product_(i in I)(-D t_i).

The decoder under consideration requires both displayed integers to be positive integer squares. It then compares their positive integer square roots Y_I and X_I modulo N. Define E_use to be the event that this gives a proper gcd, on records with

    gcd(D product_i t_i,N)=1.                                      (1)

Either sign comparison is allowed. Subsets may be chosen adaptively after reading the entire record. All individual nonunit exits, all other computations on the h_i or their factors, and all changed record/source policies are outside E_use.

There is an absolute-constant bound under this exact source law

    Pr(E_use) <= N^(-1/16+o(1)).                                   (2)

The o(1) is uniform over the stated balanced inputs and matched heights. In particular exp(O(Q)) fresh tuples from this fixed source do not give an inverse-quarter probability through this decoder. This is not a factoring-runtime lower bound, an upper bound on every factor exit, or a statement about other joint decoders.

We prove a finite inequality first. It in fact bounds the larger event E_nd that some subset has a nonempty odd-multiplicity support of signed t-values and has L_I an integer square. The condition that R_I also be a square and the mixed-sign comparison are not used to bound E_nd.

## 2. Literal source measure and an actual truncated point mass

Let w_(h,k) be the original unnormalized joint Fourier weight, Z_k=sum_h w_(h,k), and mathcal(T)=sum_(h,k) w_(h,k). The completed original source proves

    mathcal(T) asymp H,
    Z_k <= C tau(|N-k|) min(1,H^2/k^2)       for k != 0,N.           (3)

Here tau is the divisor-count function; C is absolute. Put

    u_D = mathcal(T)^(-1) sum_(t!=0) Z_(Dt),
    U = {D integer: X<=D<2X, gcd(D,N)=1}.

The acquired D marginal is exactly u_D^s/sum_(e in U)u_e^s. Conditional on D, the s records are independent copies of the original pair conditioned on its nonzero angular label being divisible by D. Thus the D law is not uniform. The completed unit-pool lower bound and Jensen give, for an absolute c>0,

    sum_(D in U)u_D^s >= X(c H/X^2)^s.                             (4)

One can apply Jensen on all X original moduli to the variable u_D 1_(D in U); this is why no unstated comparison between uniform and unit-modulus probabilities is needed in (4).

Fix an integer cutoff T>=1, used only in the analysis, and set

    u_D^[T] = mathcal(T)^(-1) sum_(0<|t|<=T) Z_(Dt),
    Y = N+2XT,
    Delta(Y)=max_(1<=m<=floor(Y)) tau(m).

Because D>=X>N and t!=0, Dt is neither 0 nor N and N-Dt is nonzero. Also |N-Dt|<=Y. Formula (3), D>=X, and sum_(t!=0)t^(-2)=pi^2/3 show that

    u_D^[T] <= C_1 Delta(Y) H/X^2.

Disintegrating the ACTUAL tuple law, rather than conditioning and then treating D as uniform, now gives, for d in U,

    Pr(D=d, max_i|t_i|<=T)
       = (u_d^[T])^s / sum_(e in U)u_e^s
       <= C_0^s Delta(Y)^s / X.                                  (5)

This is a subprobability bound on the capped records. It does not assert a pointwise upper bound for the untruncated u_D. No condition on the spatial rows has been inserted.

The completed shared-source tail bound also supplies a number A_N<=exp(C_2 Q), with an absolute C_2, such that

    Pr(max_i|t_i|>T) <= min(1,A_N/T).                              (6)

The bound includes the actual acceptance weighting and all failed source proposals; it is not a tail estimate under an unconditioned reference proposal. We use (5) and (6) together without claiming that the capped and uncapped events have the same D distribution.

## 3. Repeated signed labels and the square-specialization event

Fix a signed tuple (t_1,...,t_s). Multiplicities here distinguish t and -t. If every distinct signed value occurring in a subset I has even multiplicity, there are nonzero integers R,S with

    L_I=R^2,             R_I=S^2,             R congruent S mod N.

Indeed form R and S from half of each multiplicity. Their positive roots are |R| and |S|, so |R| is congruent to either |S| or -|S| with ONE global sign. Under (1) these roots are units; because N is odd, both gcd comparisons therefore lie in {1,N}. Such repetitions are defining dependencies and do not contribute to E_use. No independent random-sign probability is attached to them.

For any other subset let J be the nonempty set of signed t-values with odd multiplicity, q=|J|. Canceling the even multiplicities writes

    L_I = R^2 P_J(D),       P_J(Z)=product_(t in J)(N-tZ),

with R a nonzero integer, since X>N. If L_I is an integer square, P_J(D) is a rational square and an integer; it is consequently an integer square. Hence

    E_use subset E_nd,

where E_nd requires Y_0^2=P_J(D) for some nonempty J. This reduction does not require factoring any N-Dt_i, D, or a residual part. The distinct linear factors N-tZ have distinct rational roots N/t because N!=0 and the signed t-values are distinct. Thus P_J is squarefree and is not a square in Q(Z), and

    F_J(Z,Y_0)=Y_0^2-P_J(Z)

is irreducible over Q[Z,Y_0]. Its degrees are d_Y=2 and d_Z=q<=s. Since the Y_0^2 coefficient is 1, it is a primitive integral polynomial. If |t_i|<=T, its projective Q-height is bounded by

    H_Q(F_J) <= max(1,(N+T)^s).                                  (7)

For (7), the sum of absolute coefficients of P_J is at most product_(t in J)(N+|t|). This also covers negative t and all signs of P_J(D). Negative values simply cannot be integer squares.

## 4. The imported counting theorem and the finite union

The only Diophantine counting import is Paredes--Sasyk, *Effective Hilbert's irreducibility theorem for global fields*, arXiv:2202.10420v2, Theorem 1.2 at the fixed base field Q:

For irreducible F in Z[Z,Y] with degrees d_Z,d_Y, the number of integer z with |z|<=B for which F(z,Y) has an integer root is at most

    C_PS d_Y^12 d_Z^5 (log H_Q(F)+1)^6 B^(1/d_Y).                 (8)

C_PS is an absolute constant because the base field is fixed. The theorem statement, characteristic-zero convention, and box/height definitions on printed pages 2--5 were read directly at https://arxiv.org/pdf/2202.10420v2. Its complete determinant-method proof and all external inputs were not independently re-proved here. This is an existing theorem, not a new counting principle. The repository previously used its effective-Hilbert input in the completed `quarter-anchor-quadratic-family-2026-12-04` checkpoint; that different source is not used in this argument.

Apply (8) to F_J with B=2X. The number of D in [X,2X) for a fixed tuple and nonempty support J is at most

    C_3 s^5 (1+s log(N+T))^6 sqrt(X).                             (9)

There are at most (2T)^s signed capped tuples, and at most 2^s subsets per tuple. These are counting bounds, not an instruction to enumerate this analytical cutoff. The union of all possible exceptional D therefore has size at most

    C_3 (4T)^s s^5 (1+s log(N+T))^6 sqrt(X).

Use (5) on that union, then add (6). For every integer T>=1, the actual output law satisfies the finite inequality

    Pr(E_nd) <= min(1, A_N/T
       + C_3 (4 C_0 T)^s Delta(N+2XT)^s
           s^5 (1+s log(N+T))^6 / sqrt(X)).                      (10)

A D can occur in many exceptional tuples; the union bound only overcounts. Conditional independence was used solely for the exact capped submass in (5), not to assume independence among arithmetic square events. All nonempty subsets, including those chosen from the full observed record, are covered simultaneously.

## 5. An elementary uniform divisor bound

For any Y>1 and 1<y<=Y, put L=log Y. For each integer m<=Y, primes at most y contribute at most floor(y) factors to tau(m), each at most 1+L/log 2. For primes greater than y, the sum of exponents is at most L/log y; use a+1<=2^a. Hence

    log Delta(Y) <= floor(y) log(1+L/log 2)
                       + (log 2)L/log y.                         (11)

Choose y=L/(log L)^3 for sufficiently large Y. The first term is O(L/(log L)^2), and log y=log L-3 loglog L. Therefore

    log Delta(Y) <= (log 2+o(1)) log Y/loglog Y.                   (12)

This is a uniform elementary upper, not a distributional hypothesis or an average over N.

## 6. A concrete analysis cutoff

Choose T=floor(H^(1/8)), only for (10). The parameter schedule gives

    s=(log n-loglog n)/(4 log 2)+O(1),
    log H=(log 2)n/2+O(1),          log X=s log H,
    loglog X=log n+loglog n+O(1).

Consequently s log 2/loglog X tends to 1/4. Since X>N and s grows,

    log(N+2XT)=(1+1/(8s)+o(1/s))log X.

It follows that

    Delta(N+2XT)^s <= X^(1/4+o(1)),
    T^s = X^(1/8+o(1)).                                         (13)

All remaining factors in the second term of (10) are X^o(1), including constants to the power s and the polynomial degree/height factors. That term is at most X^(-1/8+o(1)). Since Q=o(log H), the source tail is at most

    exp(C_2 Q)/T = H^(-1/8+o(1)).                                (14)

The X term is smaller than the latter bound as s tends to infinity. Thus

    Pr(E_use) <= Pr(E_nd) <= N^(-1/16+o(1)).                     (15)

The cutoff and tuple union are analytical devices, not instructions to enumerate or modify the source. A union bound over exp(CQ) fresh output tuples, for any fixed C, still gives N^(-1/16+o(1)). This applies only to the stated growing-s, X=H^s, balanced matched-height bank and this literal-subset decoder after the unit gate.

## 7. Scope, contributions, and exact inputs

The source is an acquired expected-quarter classical source. This result bounds one decoder's probability under that source; it neither retracts the sampler nor asserts a factoring-runtime lower bound. In particular:

* Individual gcd exits are excluded by (1). In particular factors found while rejecting nonunit D during acquisition, or by other internal source diagnostics, are not bounded by conditioning the final output to the unit pool. Existing accepted-label estimates remain separate; no bound for arbitrary additional factor routines is asserted.
* Even repetitions of each signed t are defining on unit rows. No independent sign probability is inferred from them or from a nontrivial square relation.
* The second literal square and mixed CRT signs are necessary for success. The upper bound ignores those additional tests and counts only the first square and nonempty odd-multiplicity support.
* N is fixed, and the law retains its u_D^s weighting. There is no uniform-D replacement, random-class assumption, or average over N.
* Other heights, changed X, different sources, records pooled across moduli, determinant methods, renewed offsets, and other uses of the factored h_i are not covered.
* No residual-factor oracle, source or factoring instance, numerical search, build, Git operation, or new sampler was used.

The author read all three source files below in their entirety. Direct team exchanges contributed checks: `expected_lattice_transfer` supplied the truncated-D submass formulation and independently checked the divisor split and primary statement; `shared_coefficient_joint_yield` checked signed-repetition cancellation and the unit comparison; ROOT independently checked the denominator and primary degree/height bound. These contributions are disclosed so later whole reviews are not represented as independent of every derivation. At freeze, this author does not claim that those later whole reviews have already occurred.

Completed input bindings (SHA-256):

1. `/Users/sasha/rumor/semiprime-recovery-2026-12-01/independent-fourier-readings-at-one-generated-modulus.md`, 12,862 bytes: `3658a3b67c95d969ce6e794f5f5cb17d5fd9c82b8fb735605c7a59a22b5fe4a7`.
2. `/Users/sasha/rumor/semiprime-recovery-2026-12-01/exact-sampling-of-nonzero-angular-multiples.md`, 8,118 bytes: `a03670851ef7542bc6d109303b9f313ac08c60a6e63f5a2724e87224818a077c`.
3. `/Users/sasha/rumor/semiprime-recovery-2026-12-01/joint-angular-and-spatial-fourier-power-sampling.md`, 10,561 bytes: `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c`.

Primary import: Marcelo Paredes and Roman Sasyk, [arXiv:2202.10420v2, Theorem 1.2 and Section 2](https://arxiv.org/pdf/2202.10420v2), version dated 24 August 2022. The literal statement and definitions were inspected; no new audit of its entire proof is claimed.
