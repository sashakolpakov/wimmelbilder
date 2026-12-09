# What the public Jacobi records do and do not make cheap

This note analyzes the actual all-input record construction in `weighted-jacobi-interval-sum-research-target.md`. Its public sampling and conditional reduction are available; a quarter-cost interval algorithm is still missing. The statements below concern explicit representations and particular certificates, not a lower bound on all factoring or interval algorithms.

Write L=ceil(log_2 N), m=128(L+4), and chi_i(c)=Jacobi(W_i,c) for positive odd c. Candidates satisfy 1<c<N and are odd nonsquares. On a rank-good public setup there is a squarefree proper divisor D of N such that every record has chi_i(D)=1. All records are independent conditional on the retained setup.

## The exact character expansion

Write W_i=2^(nu_i) w_i with w_i odd. Quadratic reciprocity, including common-factor zeros, gives

    chi_i(c) = (-1)^[nu_i(c^2-1)/8 + ((w_i-1)/2)((c-1)/2)] Jacobi(c,w_i).

On odd c this is a real Dirichlet character with a modulus dividing 8w_i; extend it by zero on even c. For values -1,0,1, the exact identity is

    2^[chi_i(c)=1] = 1 + (chi_i(c)+chi_i(c)^2)/2.

Consequently 2^S(c) expands into 3^m indexed terms. An index a in {0,1,2}^m has coefficient 2^(-|supp a|) and character product product_i chi_i(c)^(a_i), omitting zero exponents. The empty term is one on odd candidates. The coefficient sum is 2^m. Squares of characters are coprimality indicators, not constants.

A term has a modulus dividing the least common multiple of the used 8w_i, with O(m log N)=O(log^2 N) bits. Its numerical size can be N^O(m). This upper bound is not a claim that every term has a large primitive conductor. Explicitly listing 3^m terms already costs exp(Theta(log N)), before their incomplete sums are evaluated. A short modulus description does not pay for summing a character on an interval of length at most N.

The nonsquare restriction also matters. On c=s^2 with s odd, each nonempty character factor contributes one if gcd(s,w_i)=1 and zero otherwise. Thus each interval character sum needs its square-candidate contribution removed. That contribution is an additional counting problem, not a reason to replace chi_i^2 by one.

## The surviving candidates lie on one square ray

Here sf(c) means the product of primes whose exponent in c is odd. Conditional on a rank-good setup, every eligible c with sf(c) different from D satisfies

    Pr(Jacobi(W,c)=1) <= 9/16.

To see this even when c shares a factor with N, split c=c_N c_perp by prime support, with gcd(c_perp,N)=1. The symbol at c_N depends only on X modulo the primes of N and hence is fixed conditional on X. If c_perp is nonsquare, W modulo c_perp is within 1/16 of uniform conditional on X, so either required sign has probability at most 9/16. If c_perp is square, its symbol is zero or one. The remaining nonprincipal local character has a vector different from the annihilator w of the sampled sign subgroup; it is balanced on that subgroup. It cannot have zero vector, since that would make c square. Thus the plus probability is at most 1/2 in this case. The argument uses prime support for characters and therefore includes repeated prime powers.

The same Hoeffding union bound as in the target note shows, with probability at least 7/8 conditional on a rank-good setup, that every off-ray eligible c has S(c)<3m/4. If sf(c)=D, write c=D s^2. Then exactly

    Jacobi(W_i,c) = 1 if gcd(W_i,s)=1, and zero otherwise.

For every interval I, simultaneously on that event,

    Z(I) = sum_{s: D s^2 eligible and in I} 2^[number of i with gcd(W_i,s)=1] + E(I),
    0 <= E(I) <= |I| 2^(3m/4).

The root interval's off-ray mass relative to its total mass is at most N 2^(-m/4), since D itself contributes 2^m. This describes the location of the mass in terms of an unknown divisor. It does not evaluate the ray or discover D.

## A limitation of positive symmetric truncations

Put s0=3m/4 and T_k(t)=sum_{j=0}^k binom(t,j). Replacing 2^S by T_k(S) supports the original one-third-mass-per-level proof if T_k(m)/T_k(s0)>3^L.

For k<=s0, the ratios R_j=binom(m,j)/binom(s0,j) increase with j. Every nonzero mixture with nonnegative binomial-basis coefficients through degree k therefore has its ratio at m and s0 at most R_k. When k<=3L,

    R_k <= [m/(s0-k+1)]^k <= (128/93)^(3L) < 3^L.

Such a mixture fails this particular sufficient certificate. Conversely k=4L suffices for the literal truncation: q=k/(s0-k+1)<1/23, the downward geometric bound on binomial coefficients gives

    T_k(m)/T_k(s0) >= (1-q)R_k > (22/23)(4/3)^(4L) > 3^L.

Thus this certificate requires degree Theta(log N). Expanding T_k(S(c)) as a sum over conjunctions of at most k record indicators has sum_{j<=k}binom(m,j) indexed terms. A successful such truncation has at least binom(m,L)>=128^L terms and at most 2^m terms. Literal enumeration is a numerical power of N. Pointwise evaluation of T_k(S(c)) is nevertheless polynomial in log N; these counts do not exclude a compressed interval method.

## A simpler sufficient search theorem

One conjunction avoids that expansion entirely. Define H(c)=1 for an eligible c precisely when every record has Jacobi(W_i,c)=1, and zero otherwise. On the good dataset D survives and every coprime candidate is rejected; the stronger statement above rejects all off-ray candidates as well.

Correct interval nonemptiness decisions for C(I)=sum_{c in I}H(c) allow binary descent to a survivor and a checked proper gcd. Numerical approximation of the weights is unnecessary for this alternative. The missing theorem must bound the total expected bit work of the entire adaptive attempt by exp(O(Q_N)), counting all setups, failed searches and record generation, with almost-sure termination. Returning a checked factor early is allowed. On a bad dataset, the procedure may find no survivor or a survivor with gcd one; it retries on a fresh setup. The unconditional probability of a good dataset is at least 7/(16L), so this cost theorem would again imply the all-input goal by renewal and recursive checked splitting.

There is also a smaller random conjunction conditional on the original good dataset. Choose a uniform subset of t=ceil(log(8N)/log(4/3)) records. A coprime candidate survives with probability binom(S(c),t)/binom(m,t)<=(3/4)^t. The union bound rejects all such candidates with probability at least 7/8, and D always survives. The entire subset selection and point evaluation are paid polynomial operations. No interval nonemptiness algorithm at quarter cost is presently supplied by either version.

The useful theorem target is therefore an actual interval acquisition or nonemptiness procedure for these joint arithmetic records. Score separation, a succinct conjunction, and the square-ray description identify what it must preserve; none prices its evaluation.
