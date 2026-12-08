# Constructive aggregate calculations for the public progression records

This note records calculations on the actual law in [the progression search proof](progression-jacobi-interval-search.md). They do not establish the required classical all-input expected bound L_N[1/4,O(1)]. In particular, numerical N^(1/4) work is not that bound. The missing step remains an aggregate computation or a protected-path pruner with the stated unconditional total cost.

Let N be odd and composite, L=ceil(log_2 N), B the least power of two at least 16N, m=2(L+3), and W_i=1+Nz_i for independent uniform 0<=z_i<B. Candidates are odd nonsquares 1<c<N. Write chi_i(c)=Jacobi(W_i,c), H(c)=1 when all m signs are positive, and Z(c)=product_i chi_i(c)^2. All interval sums below restrict to eligible candidates. No factorization of N is supplied.

## A signed certificate with a constant additive gap

Put D=2^m and

    a(c) = [D H(c)-Z(c)]/(D-1).

This equals 1 on an all-positive transcript, -1/(D-1) on every other zero-free transcript, and 0 on transcripts containing a zero. For every dataset at least one proper prime divisor contributes 1. With n<N candidates the total is at least (D-n)/(D-1)>0. On the previously proved probability-at-least-7/8 event, every positive coefficient gives a checked proper gcd. That purity is not asserted for every dataset.

There is an exact character expansion:

    a(c) = (D-1)^(-1) sum_{empty != A subset [m]}
           Jacobi(product_{i in A} W_i product_{i not in A} W_i^2, c).

For a zero-free transcript, sum of all Walsh characters is D H; removing the empty character gives D H-1. If a sign is zero, every displayed Jacobi product vanishes. This proves the identity including zeros. On the full Boolean transcript cube all D-1 nonempty Walsh coefficients are nonzero; this is a statement about this representation, not a lower bound for arithmetic processing of the attained transcripts. Here 64N^2<=D<256N^2, so a literal expansion has Theta(N^2) indexed terms.

For any interval I, let C(I)=sum_I H and U(I)=sum_I Z. Then

    A(I)=sum_I a = [D C(I)-U(I)]/(D-1).

If C(I)=0, A(I)<=0. If C(I)>=1, A(I)>3/4, since D>=64N^2 and U(I)<N. Consequently an additive-error-at-most-1/4 evaluation, compared to threshold 1/2, decides interval nonemptiness. Exact signs of arbitrary marked sums are a stronger requirement than this particular decision needs. Nevertheless, the aggregate A(I) has not been evaluated at the target cost.

Sampling the character terms has a separate variance. Write n_v for the number of zero-free candidates in I with nonzero sign-pattern vector v in F_2^m, and V=sum_{v!=0}n_v. For a uniform nonempty A, let T_A be the unnormalized interval sum of its displayed Jacobi character. Orthogonality with the empty A removed gives exactly

    Var(T_A)=D/(D-1) [sum_{v!=0} n_v^2 - V^2/(D-1)].

The all-positive candidates contribute the same constant to every T_A. This identity prices the variance of the literal iid mean if such readings are available. It neither supplies a cheap interval reading T_A nor bounds every possible estimator.

## Analytically averaging the public progression variable

Split c=c_parallel c_perp by prime support: all primes in c_parallel divide N and gcd(c_perp,N)=1. The full-period average is

    mu_N(c)=E_{z mod c} Jacobi(1+Nz,c)
           =1{c_perp is square} phi(c_perp)/c_perp.

At a prime dividing N the local symbol is always 1. At a prime outside N, an odd exponent in c has signed average zero; an even exponent contributes 1-1/p. CRT independence proves the formula. The function of z has period P=rad(c_perp). If B=qP+r, the exact finite-law error is

    mu_B(c)-mu_N(c)=B^(-1) sum_{0<=z<r}[Jacobi(1+Nz,c)-mu_N(c)].

The total variation of a uniform length-B progression modulo P from uniform is r(P-r)/(BP)<=P/(4B). Hence |mu_B-mu_N|<=P/(2B). On a positive ray, where the symbol is 0 or 1, the improved bound is P/(4B).

For an eligible c, the ideal average is positive precisely on a ray c=d s^2 with d>1 squarefree and d dividing rad(N). On that ray it is phi(s_perp)/s_perp. A specified candidate's support can be tested without factoring it: c_parallel=gcd(c,N^ceil(log_2 c)), computed by modular powering, and c/c_parallel is tested for being a square. This is a pointwise test, not a way of finding the rays.

Since m is even, independence of the m public records gives

    E product_i Jacobi(W_i,c) = mu_B(c)^m >=0.

Every proper prime divisor has this weight 1. Outside the supported rays, mu_N=0 and |mu_B|<=1/32; their combined weight on I is at most |I|32^(-m). This is the expectation of a signed product, not a nonnegative sample supplied at each draw.

## A supplied ray has a paid mass computation

Fix a supplied eligible squarefree d supported on N, and an interval I. The positive integers s with d s^2 in I and 1<d s^2<N form an exactly computable square-root interval. Let h be its number of integers before imposing odd parity. Define the ideal ray mass

    R_d(I)=sum_{s in that interval, s odd} [phi(s_perp)/s_perp]^m.

It admits a factor-two rational enclosure in exp(O((log log N)^2)) bit work. The same holds for the actual ray mass with mu_B(d s^2)^m. Supplying such a d already supplies a proper divisor of N; the lemma isolates the within-ray computation and does not acquire d.

Here is a construction with constants. Put Y=ceil(16mL), let P_Y be the primes p<=Y with p not dividing 2N, and set

    rho_p=1-(1-1/p)^m,
    h_Y(s)=product_{p in P_Y, p|s}(1-rho_p),
    K=product_{p in P_Y}(1-rho_p/p).

Trial division through Y takes polynomial work in log N. For every relevant s, omitted large primes lose at most mL/Y<=1/16, so

    (15/16) h_Y(s) <= [phi(s_perp)/s_perp]^m <= h_Y(s).

Also K>=product_{j=2}^Y(1-1/j)=1/Y. The numerator and denominator of K can be written with O((m+1)Y log Y) bits: each local denominator divides p^(m+1).

Take even k=32(2+ceil(log_2 Y)) and the adjacent odd order k-1. The two Bonferroni truncations of product_p(1-rho_p 1{p|s}) bracket h_Y(s). For every odd squarefree q formed from these primes, the number of odd multiples in the s interval is h/(2q)+r_q with |r_q|<=1. The sum of absolute floor errors in either truncation is at most E=(2Y)^(k+1). For the corresponding principal sums, put U=sum_p rho_p/p<=1+ln Y. The gap between the two truncations is at most

    U^k/k! <= (e/32)^k <= 1/(64Y).

It follows without enumerating these subsets that

    |sum_{s odd} h_Y(s) - hK/2| <= E+h/(128Y).

If h>=128YE, compute C=hK/2. The right side is at most C/32. If h<128YE, enumerate the s interval and compute C=sum_{s odd}h_Y(s) exactly using its known small primes. A common denominator dividing product_{p in P_Y}p^m bounds the accumulation bit length. The short-case length and the long-case threshold are exp(O((log log N)^2)); every prime, gcd, parity count and rational operation is included.

For finite B on a ray, P=rad(s_perp)<=sqrt(N), so |mu_B-mu_N|<=1/(64sqrt(N)). Since mu_N>=1/(L+1), the condition m(L+1)<=2sqrt(N) gives

    (15/16) mu_N^m <= mu_B^m <= (17/16) mu_N^m.

For example, use Bernoulli's inequality on the lower side and exp(1/32)<=32/31 on the upper side. The condition fails only on a fixed finite range for the present m; direct exact evaluation handles that range. On the displayed condition the interval [3C/4,5C/4] encloses either ideal or actual ray mass and has endpoint ratio 5/3<2. C=0 detects an empty ray exactly. No independence between candidates was used.

The full ideal aggregate still sums these masses over unknown d|rad(N), d>1. The number or description of rays is not supplied. Replacing a candidate sum with this divisor sum therefore does not yet give the required algorithm.

## A paid nonunit test across several progressions

Consider S explicitly supplied arithmetic progressions c=A_s+h_s j, of total length H, whose entries satisfy 1<c<N and whose strides are units modulo N. Assume O(log N)-bit progression descriptors, or separately charge their actual reading and modular-reduction costs. Empty collections return immediately. Choose a positive power of two K. A single polynomial family can test all their entries for being units. For each power of two b<=K, build

    P_b(X)=product_{0<=i<b}(X+i) in (Z/NZ)[X].

Use blocks of length K and binary tails in each progression. A length-b block starting at j_0 has product

    h_s^b P_b(A_s h_s^(-1)+j_0) mod N.

Batch evaluation points of equal block length in a monic product/remainder tree. The total polynomial degree built is O(K); the number of evaluation points is O(H/K+S log K). Polynomial multiplication by integer packing and monic division both work over Z/NZ without assuming that differences between evaluation points are units. In particular, reversed monic division has constant term 1, so its series inverse exists even over this composite ring. Duplicate points cause no problem.

Products and gcds of block outputs detect a nonunit. A proper gcd is returned immediately; a block with gcd N can be scanned in at most K additional candidate gcds. Every actual candidate lies strictly between 1 and N, so a nonunit leaf gives a proper factor. The bit work is

    soft-O((K+H/K+S) polylog N),

with the stated descriptor costs included and soft-O hiding logarithms of the displayed parameters. For H>0, K can be chosen near sqrt(H). This is genuine reuse across the supplied progressions. It does not establish that only a quarter-cost collection of them covers a factor-bearing candidate.

A unit-stride progression with at least ceil(sqrt N) entries contains a multiple of the least prime divisor within that many consecutive entries. Truncating there and using this construction gives numerical N^(1/4+o(1)) work. This is the familiar factorial-block scale, not the research target. Bostan--Gaudry--Schost's Theorem 11 gives the historical deterministic bound O(M_int(N^(1/4) log N)); Costa--Harvey explain the product-tree and multipoint-evaluation construction and its later logarithmic refinement. These citations establish this baseline, not a current-best claim. [Bostan--Gaudry--Schost, Section 5](https://mathexp.eu/bostan/publications/BoGaSc07.pdf#page=14) [Costa--Harvey, introduction](https://arxiv.org/pdf/1201.2116v1#page=1)

## Why an artificial power-full modulus does not pay the character sums

Hiary's Theorem 4.4 accepts a factored modulus q=product p_j^a_j and an explicit local character presentation. For a length-T sum with monomial mark (k/T)^j, shift v, and absolute error epsilon, put nu=(j+1)log(qT(|v|+1)/epsilon). Its shifted character sums, including quadratic-phase marks, cost product p_j^ceil(a_j/3) times nu^O(1) arithmetic operations on O(nu^2)-bit numbers. It includes imprimitive characters and states a q-dependent precomputation of (sum p_j)polylog(q) time and storage. A cheap Jacobi evaluator can avoid the generic point-evaluation table; this alone does not remove the outer progression decomposition. [Hiary, Section 4 and Theorem 4.4](https://arxiv.org/pdf/1205.4687v5#page=9)

Separately, Jacobi(W^(2r+1),c)=Jacobi(W,c), including zeros. The primitive conductor of a quadratic character has squarefree odd part and 2-part at most 8. Imprimitive presentations can retain extra zero restrictions from square factors, but artificially taking odd powers changes neither those zeros nor the underlying character. Enlarging the written modulus this way does not improve the displayed theorem's absolute cost. This is a limitation of that proposed application, not an impossibility result for other algorithms.

## The next theorem must price the aggregate

The calculations separate three concrete operations. A specified candidate and a specified ray are cheap to process; a collection of supplied progressions has an explicit reusable product algorithm; and constant absolute accuracy suffices for the original interval decision. None of these acquires the unknown supported rays or a small covering collection. A successful next theorem must compute the interval aggregate under the actual public record law, or prove a cheap pruning rule with protected-path survival and fully charged adaptive work. The complete all-input L_N[1/4,O(1)] result remains unproved.
