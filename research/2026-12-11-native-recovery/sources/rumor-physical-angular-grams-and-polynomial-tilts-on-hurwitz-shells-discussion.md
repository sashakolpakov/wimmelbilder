# Physical angular Grams and polynomial tilts on Hurwitz shells

LOCAL source and scope theorem. On the entire Hurwitz shell of a prime or an UNFACTORED product of two distinct odd primes, arbitrary coordinate-polynomial Grams of degree D are uniformly comparable to the Haar Gram on the real three-sphere, with relative error O((D+1)^3/sqrt(M)), where M is the norm. This includes coherent coefficients and full coordinate banks, not just zonal trace moments. It gives an exact polynomial-cost sampler for rational polynomial-square tilts when that error is bounded below one. Conversely, such tilts give each physical point probability O((D+1)^3/M), and each prescribed reduced-trace slice probability O((D+1)^3 log^2(M)/sqrt(M)). These are statements about the specified positive physical laws; no all-input classical expected L_N[1/4,O(1)] factoring algorithm follows.

## 1. Fixed order, physical shell and normalization

Let O be the Hurwitz maximal order in Hamilton's rational quaternion algebra, with unit group U of order 24. Let P be a supplied certified odd prime, and put

    S_P={alpha in O: Nr(alpha)=P},  s_P=24(P+1),
    nu_P=(1/s_P) sum_(alpha in S_P) delta_(alpha/sqrt(P)).       (1)

The unit sphere of real quaternions is SU(2), with Haar probability sigma. We distinguish all elements, including left unit associates and signs. There are P+1 norm-P left ideals, each with 24 shell generators, proving the count in (1). In particular, this is the whole Hurwitz shell, including half-integral coordinates; it is not a silently substituted integer-coordinate shell. Left and right multiplication by U preserve (1), as does quaternion conjugation.

Write V_D for the restrictions to S^3 of complex polynomials in the four real coordinates of total degree at most D. Spherical harmonic decomposition gives

    K_D=dim V_D=sum_(j=0)^D (j+1)^2
       =(D+1)(D+2)(2D+3)/6.                                   (2)

The dimension is that of the restricted space, rather than the larger formal monomial list. Coefficients, the chosen subspace or bank, and the ultimate integer N may all influence the input polynomial. Only the fixed physical order and the prime or distinct-semiprime shell hypothesis are retained. Input-dependent suborders, ideals, cosets or hard clips are not included for free.

## 2. The full SU(2) operator bound

For n>=0, equip rho_n=Sym^n(C^2) with its SU(2)-invariant Hermitian inner product. The homogeneous quaternion representation is

    X_n(alpha)=Nr(alpha)^(n/2) rho_n(alpha/sqrt(Nr(alpha))).

For even n>0 put B_n(m)=(1/24) sum_(Nr(alpha)=m) X_n(alpha), with B_n(0)=0. The transpose convention in polynomial Brandt matrices can be replaced by its dual throughout; operator norms and the following argument are unchanged. The Hurwitz order has class number one. [Pizer, Definition 2.13, Theorem 2.14 and Proposition 2.23](https://wstein.org/papers/bib/pizer-algorithm_for_computing_modular_forms_on_gamma0.pdf) identify the entries of Theta_n(z)=sum_m B_n(m) exp(2 pi i m z) as cusp forms of weight n+2 at level 2, and give the good-prime identity

    T_(n+2)(P) Theta_n=B_n(P) Theta_n.                          (3)

These are the imported weighted-theta and Hecke statements. In particular, they concern actual order elements, not an uncomputed change of basis to a growing quaternion order.

The first coefficient is not assumed to be the identity on the whole representation:

    B_n(1)=Pi_U=(1/24) sum_(u in U) rho_n(u).

This is the orthogonal projector to the U-invariant subspace. Bi-invariance gives B_n(m)=Pi_U B_n(m) Pi_U. The shell is closed under alpha -> conjugate(alpha); hence B_n(P) is Hermitian. If v is a unit eigenvector of B_n(P) on im(Pi_U), then f_v=v* Theta_n v is a nonzero cusp form: its coefficient at q is v*Pi_U v=1. Equation (3) makes it a T(P)-eigenform with that same eigenvalue. [Deligne, Theorem 8.2](https://www.jmilne.org/math/Documents/DeligneWeilI.pdf) bounds each normalized newform eigenvalue of weight n+2 by 2P^((n+1)/2). The entire cusp-space bound at level 2 follows as well: away from 2, oldforms from level 1 inherit their underlying newform eigenvalues. Thus every eigenvalue under consideration satisfies this bound. On ker(Pi_U), B_n(P) is zero.

Consequently the Fourier matrix of the probability measure (1) satisfies

    ||nu_hat_P(n)||_op <= epsilon_P=2 sqrt(P)/(P+1), n>=1.       (4)

For odd n the left side is zero, since -1 belongs to U. For n=0 the Fourier coefficient is exactly one. This deals explicitly with parity, the unit multiplicity and the projector kernel. Peter--Weyl decomposition then gives, on the entire mean-zero L2(SU(2)),

    ||T_(nu_P)-Pi_constants||_(2->2) <= epsilon_P.              (5)

For example, take T_(nu_P)g(x)=int g(xy) dnu_P(y); its value at the identity is nu_P(g). The convolution convention can transpose the Fourier blocks, but not their norms. No assertion about only S^2, a zonal family, or one scalar Hecke trace is used to infer (5). Nor is an eigenbasis computed: its use above is a proof of an operator inequality.

### The unfactored semiprime extension

Let N=pq be the product of distinct odd primes, not supplied to the algorithm. Every norm-N Hurwitz element has exactly 24 ordered factorizations alpha=beta gamma with Nr(beta)=p and Nr(gamma)=q. Indeed the norm-p divisor ideal is fixed by the local image of alpha at p, hence unique; its 24 generator choices give the 24 factorizations, related by (beta,gamma)->(beta u,u^(-1)gamma). This is the ideal-divisor uniqueness used in the uniform-shell source below. Multiplication of independent uniform prime-shell elements is consequently uniform on the norm-N shell, which has 24(p+1)(q+1) elements. Thus

    nu_N=nu_p * nu_q,
    ||nu_hat_N(n)||_op <= 4 sqrt(N)/[(p+1)(q+1)] <= 4/sqrt(N)

for n>=1. The proof uses the factors only to establish the law and the bound. Neither factor, a quaternion factorization, nor a shell normalizer is computed by the sampler. From now on M denotes either a certified odd prime P or an input promised to be a product N of two distinct odd primes. Set

    epsilon_M=2 sqrt(P)/(P+1) in the prime case,
    epsilon_M=4/sqrt(N) in the semiprime case,
    s_M=|S_M|, which is at least 24M.

Equation (5) holds with these bounds. The semiprime formula is an input-computable upper bound; its exact shell size need not be known.

## 3. Relative comparison of every polynomial Gram

The reproducing kernel of V_D has constant diagonal K_D by rotation invariance. Therefore

    ||f||_infinity <= sqrt(K_D) ||f||_(L2(sigma)), f in V_D.    (6)

Fix any f in V_D. The function g=|f|^2 belongs to V_(2D). Since (T_(nu_M)-Pi_constants)g has mean zero and remains in V_(2D), evaluation at the identity, (5), and (6) give

    |nu_M(|f|^2)-sigma(|f|^2)|
      <= epsilon_M sqrt(K_(2D)-1) ||g-sigma(g)||_2
      <= epsilon_M sqrt(K_(2D)-1) ||g||_2
      <= delta_D(M) sigma(|f|^2),

    delta_D(M)=epsilon_M sqrt(K_D (K_(2D)-1)).                  (7)

The middle inequality uses orthogonal projection away from constants; the last uses ||f||_infinity ||f||_2. For D=0 the error is zero. For general D, delta_D(M)=O((D+1)^3/sqrt(M)). The inequality is valid even when the displayed bound exceeds one, though a positive lower comparison is useful only below one.

Given any finite list f_1,...,f_r in V_D, its physical and Haar Grams therefore satisfy the PSD inequalities

    (1-delta_D) G_Haar <= G_shell <= (1+delta_D) G_Haar.         (8)

This follows by applying (7) to every linear combination with arbitrary complex coefficients. It includes dependent banks, tiny coefficient directions and coefficients chosen from the full input. No coefficientwise absolute error is substituted for this relative statement.

If f is nonzero on the sphere and delta_D<1, its normalized shell-square law is pi_f(alpha)=|f(alpha/sqrt(M))|^2 / sum_(beta in S_M)|f(beta/sqrt(M))|^2. Equations (6)-(7) give

    pi_f(alpha) <= K_D/[s_M(1-delta_D)]
                <= K_D/[24M(1-delta_D)].                      (9)

The same bound multiplied by |E| applies to every actual subset E of the shell, regardless of how E is specified. The bank may be chosen adaptively before the draw; (9) is uniform over that choice. Conditioning the draw afterward on E changes the law and is not priced by (9).

## 4. Exact rational polynomial-square sampling

Input now is F in Q(i)[a_0,a_1,a_2,a_3], a numerical total degree D, and M with either of the two formats above; the distinct-semiprime format does not include its factors. Assume delta_D(M)<=1/2; this condition is checked exactly by squaring, since the square of the displayed bound is rational. On physical radius-sqrt(M) coordinates define

    Z_0=int_(g in S^3) |F(sqrt(M)g)|^2 d sigma(g).

This is an exactly computable nonnegative rational number. With multi-index a of nonnegative integers and |a|=sum a_i, the necessary moments are

    int (sqrt(M)g)^(2a) d sigma(g)
      =M^|a| prod_i (2a_i-1)!! / prod_(j=0)^(|a|-1) (4+2j),   (10)

while a monomial having an odd coordinate exponent integrates to zero. Empty products equal one. Expansion of |F|^2 and exact rational arithmetic cost polynomially in D, log M and the written coefficient data; the moment numerator and denominator heights are O(D log(M+D+2)). If Z_0=0, continuity and nonnegativity show that F vanishes on the real sphere and hence on this shell; report the zero law. Otherwise M_F=K_D Z_0 is a rational pointwise upper bound for |F|^2 on that sphere.

The acquired [uniform four-square sampler](/Users/sasha/rumor/semiprime-recovery-2026-12-01/uniform-four-square-and-orthogonal-twins.md), Sections 1-2, handles an unfactored distinct odd semiprime and applies at a certified odd prime as well: obtain a norm-M seed, sample a uniform quaternion unit modulo M, take the Hurwitz right gcd with M, and select a uniform left unit associate. Here all 24 associates are selected, giving the whole Hurwitz shell, instead of retaining the eight integral associates. Its seed contract is unconditional expected polynomial bit work; modular-unit rejection has acceptance prod_(ell|M)(1-1/ell)(1-1/ell^2), bounded below by (16/27)^2 for these formats, and Hurwitz Euclidean division takes O(log M) norm contractions. No factor list or uniform conditional completion is used.

Draw alpha by that exact sampler, and accept with rational probability

    |F(alpha)|^2/M_F.                                         (11)

Exact rational Bernoulli sampling is polynomial-bit work. Equations (7) and (10) show that the average acceptance is at least 1/(2K_D). Thus this algorithm returns exactly the |F|^2-tilted physical shell law with expected O(K_D) proposals and total expected poly(D,log M,coefficient data) bit work. In particular, normalization of F does not cause hidden numerical conditioning: common scaling cancels in (11), and there is no sqrt(M)-valued coin. The occurrence of sqrt(M) in the proof is removed by the rational physical moments (10).

The prior LOCAL [fixed-quaternary-shell moment source](/tmp/rumor-polynomial-moments-on-fixed-quaternary-norm-shells-discussion.md), SHA256 c1d8c43441a206d6c6e56693b1462e101c91bc7e06089395c989009f31f3a2d3, separately acquires exact entries of the shell Gram at exp(O(D)) poly(log M) cost when the index is supplied factored. No such exact normalizer claim is imported for the unfactored semiprime input. The present sampler needs only its written polynomial, Haar arithmetic, the spectral inequality and the uniform reference draw; it does not run that exponential-degree coefficient algorithm. Numerical D is charged in either contract.

## 5. Globally nonnegative polynomial marks

A slightly wider input contract is a rational real polynomial G of degree at most D, supplied with the premise that it is nonnegative at EVERY point of the real radius-sqrt(M) sphere. This is stronger than nonnegativity on the finite shell; no general positivity test is supplied here. Put Z_0=int G(sqrt(M)g)d sigma(g). Reproduction by V_D and Cauchy--Schwarz for its kernel imply |K_D(x,y)|<=K_D, so nonnegativity gives

    sup G <= K_D Z_0,   ||G||_2 <= sqrt(K_D) Z_0.

Repeating the mean-zero evaluation argument yields

    |nu_M(G)-Z_0| <= epsilon_M sqrt(K_D(K_D-1)) Z_0.            (12)

If this relative bound is at most 1/2 and Z_0>0, the rational rejection probability G(alpha)/(K_D Z_0) again gives exact sampling in O(K_D) expected uniform-shell draws. The point-mass and subset estimates have the same form as (9), using the error in (12). A sum of polynomial squares is one explicit source of such a positivity premise. Merely nonnegative prefix sums of a signed function are not enough.

## 6. Reduced-trace slices

For a prescribed integer t, each alpha=(a_0,a_1,a_2,a_3) in S_M with Tr(alpha)=t has 2a_0=t and

    (2a_1)^2+(2a_2)^2+(2a_3)^2=4M-t^2.

The parity constraints can only decrease the count, so the slice has at most r_3(4M-t^2) elements when the argument is positive, and is empty otherwise. The zero argument cannot occur for either allowed nonsquare norm M. Uniformly for n>=1,

    r_3(n) <= C sqrt(n) log^2(2n).                             (13)

For completeness, [Mortenson, Theorem 1.4, equation (2.2) and Lemma 2.4](https://arxiv.org/pdf/1702.01627) give Gauss's formulas in Hurwitz class numbers, the order-conductor relation and H(m)=sum_(d^2|m) h'(-m/d^2). The Dirichlet class-number formula also for an imprimitive quadratic character gives h'(Delta)=(sqrt(|Delta|)/pi)L(1,chi_Delta). Since this nonprincipal character has period |Delta| and zero period sum, partial summation gives |L(1,chi_Delta)|<=log(|Delta|)+O(1). Hence H(m)<=C sqrt(m) log(2m) sum_(d^2|m)1/d<=C sqrt(m) log^2(2m). Gauss's formulas, including removal of factors of 4, prove (13). Only upper bounds are needed; no class number is computed.

Combining (9) and (13), every prescribed trace slice obeys

    pi_f(Tr(alpha)=t)
      <= C K_D log^2(2M)/[(1-delta_D(M)) sqrt(M)].              (14)

For a list of T trace values, multiply the right side by T, capped at one. The same statement holds for the globally nonnegative law in Section 5 with its own relative error. Thus at D=exp(O(Q_N)) and log M=Theta(log N), all these positive laws have point leverage at most M^(-1+o(1)) and a single trace-slice probability at most M^(-1/2+o(1)). The result does not prohibit signed fine moment readouts, a different bank with larger degree, or a separately acquired conditioned slice.

For the existing orthogonal-twin receiver, fix any supplied integral-coordinate alpha of norm N=pq. The linked uniform-shell note proves that its integral norm-N orthogonal twins number at most 24. Applying (9) to that actual subset gives probability at most K_D/[N(1-delta_D(N))] that a polynomial-square draw beta from the full Hurwitz shell is any such twin. This remains true when all coefficients of the bank are chosen after seeing alpha. Useful twins are a subset, so they satisfy the same bound. This application neither assumes an unproved count of additional half-integral targets nor acquires a conditional twin law.

## 7. Acquisition boundary and review status

The new paid operation is an exact physical coordinate-polynomial tilt of the full fixed Hurwitz prime or unfactored distinct-semiprime shell with polynomial degree dependence, together with its uniform Gram and visibility bounds. Fixed-order moment acquisition remains available separately under its factored-index contract. Growing orders, composite shell indices outside the stated promise, hard coordinate restrictions, and useful trace-atom acquisition require additional arguments; they are not consequences of the spectral estimate. In particular, no claimed all-input L_N[1/4,O(1)] completion is hidden in a low-dimensional Brandt matrix or a favorable Haar comparison.

The cited primary passages were read directly. This draft is LOCAL, symbolic and untested numerically; no arithmetic experiments, executable mathematical tests, Git changes or archive publication were performed.
