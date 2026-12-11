# A rational critical-trace filter and its two normalization interfaces

LOCAL static continuation of the [joint polynomial residual-torus source](/tmp/joint-polynomial-tilts-of-native-residual-norm-tori-discussion.md). This note tests one explicit rational positive mark. Its raw total has a cheap certified approximation, while a fine UNIFORM-PROBABILITY expectation or a normalized sampler would supply additional arithmetic. Pointwise evaluation and the raw approximation do not supply that stronger operation.

Assume N=pq is a product of two distinct odd primes, and the written etale algebra E=(Z/N)[eta]/(eta^2+d), with d a unit, is split at both primes. This is the squarefree native branch of the promised Hamilton order. No factors, split basis or root of -d are supplied. The balanced subcase is used only when comparing costs with the quarter-scale target. Trial removal of 3 permits the fixed choice lambda=2 below.

## 1. A single rational mark on canonical trace

Use the actual finite norm-one residue source in canonical-trace coordinates

    T={(x,y) in {0,...,N-1}^2 : x^2+d y^2=4 modN},
    v=(x+y eta)/2,       Tr(v)=x modN.

Because E is split at p and q,

    |T|=(p-1)(q-1)=phi(N).                              (1)

Supply a unit lambda with lambda^2-1 also a unit, and let tau be the canonical representative of lambda+lambda^-1 modulo N. The choice lambda=2 is available after the preceding elementary trial. Its discriminant is

    tau^2-4=(lambda-lambda^-1)^2 modN,

a unit square. The trace tau therefore has exactly four points in T. Every other trace has AT MOST four points, since a quadratic in y has at most two roots over each prime field. These statements are used only for the promised squarefree two-prime input; no corresponding bound on singular fibers at arbitrary powers is imported.

For a written rational 0<epsilon<=1/4, define

    W_epsilon(x,y)=epsilon^2/(epsilon^2+(x-tau)^2).       (2)

The difference in (2) is the ordinary integer difference of the two canonical trace representatives, not a modular quotient or an angle. This is one rational function of numerical degree two and ordinary coefficient height O(logN+height(epsilon)). It equals one on the critical fiber and lies strictly between zero and one everywhere else. Its value and an acceptance coin can be computed exactly in polynomial bit work.

For A=-lambda and B=1, the critical trace is precisely -(A^2+B^2)/(AB). Thus a point in that fiber gives the primitive idempotent (A+Bv)/Tr(A+Bv) IN E; the denominator is a unit because lambda^2-1 is. This is the exact residual zero-norm incidence under discussion, not a rational Hamilton idempotent.

## 2. The raw total is already cheaply approximable

Write Z_raw=sum_T W_epsilon. The four central points contribute exactly four. For each nonzero integer displacement k=x-tau there are at most four points, so

    4 <= Z_raw <= 4 + 4 epsilon^2 sum_(k in Z, k!=0) k^-2
               = 4 + (4 pi^2/3) epsilon^2
               < 4 + 14 epsilon^2.                    (3)

There is no boundary assumption on tau: truncating the allowed positive or negative displacements only decreases this bound. Returning the rational number 4 therefore acquires a certified raw scalar interval of width 14 epsilon^2. Choosing epsilon sufficiently small gives any requested absolute accuracy with logarithmic written cost. This changes the filter parameter; it is not a claim of arbitrary-accuracy evaluation for a fixed epsilon. In particular epsilon=N^-2 gives the explicit interval [4,4+14N^-4] without finding a point of the critical fiber.

Despite (3), uniform-torus rejection with envelope one has acceptance probability

    mu=E_uniform(T) W_epsilon=Z_raw/phi(N).              (4)

Since phi(N) is bounded above and below by absolute constant multiples of N, its expected proposal count is Theta(N), uniformly for epsilon<=1/4. The conditioned critical-fiber probability under the desired weighted law is 4/Z_raw, at least 1-(7/2)epsilon^2. The mark concentrates the desired mass, but the particular acquired rejection implementation pays for the unmarked fiber mass. Knowing a good raw scalar approximation does not change that calculation.

## 3. A fine normalized expectation would factor this input

Fix epsilon=N^-2 and suppose an additional operation returns mu_tilde with

    |mu_tilde-mu| <= 1/(64N^2).                         (5)

This is an O(logN)-bit absolute-accuracy request on the NORMALIZED expectation (4), not on Z_raw. Since mu>=4/N and mu_tilde>=3/N,

    |4/mu_tilde-4/mu| <= 1/192.

Equation (3) also gives

    |4/mu-phi(N)| <= (7/2)N^-3.

For the admitted composite inputs their sum is less than 1/2. Hence rounding 4/mu_tilde recovers phi(N) exactly. Then p+q=N+1-phi(N), and the integer roots of X^2-(p+q)X+N recover p and q. All postprocessing is polynomial bit work. Thus the cheap raw interval in (3) cannot be substituted for the interface (5): their conversion divides by the unknown cardinality phi(N).

An exact sampler for the rationally weighted law would also suffice, without evaluating mu. Check the trace of each draw and retain critical ones; their probability is bounded below by an absolute constant, and their conditional law is uniform over the four points because their weights are equal. Two independent retained y-coordinates solve the same unit quadratic. With probability 1/2 they agree in exactly one CRT component, and gcd(y_1-y_2,N) is a proper factor. This describes an actual receiver IF the normalized sampler is acquired; no such sampler follows from (3).

The explicitly split example d=-1 makes even a single-sample receiver visible: t=(x+y)/2 is a unit and x=t+t^-1. At the critical trace two of the four roots are the known lambda and lambda^-1; the other two mix these values across p and q. A uniform critical draw gives a proper gcd(t-lambda,N) with probability 1/2. Thus this normalization distinction persists even with a globally written split torus, rather than an unknown splitting of E.

Likewise, uniformly fine raw sums restricted by a y-coordinate prefix would be additional information. With epsilon=N^-2, each such sum is within 14N^-4 of the number of critical points in that prefix. Constant-accuracy prefix readings could recover an actual critical y by binary search. A prefix solely in x would not do so: the four critical points all have the already written trace tau. The unrestricted raw total deliberately forgets these root locations.

Given p and q, the exact weighted sampler is conversely acquired in polynomial expected bit work. First sample a canonical trace with weight W_epsilon(x). For an explicit envelope, propose tau with probability 1/2; otherwise choose a sign fairly and K>=1 with probability 1/[K(K+1)], and propose tau plus or minus K. Reject points outside [0,N). At the center the proposal mass is 1/2; at a nonzero displacement k it is 1/[4|k|(|k|+1)]. Twice that proposal dominates W_epsilon because epsilon<=1/4. Accept by their exact rational ratio. Central proposals always accept, and K=floor(1/U) for one uniform tape has finite expected binary length, so this trace draw is paid. Now solve d y^2=4-x^2 modulo each supplied prime, let m<=4 be the total CRT root count, accept with probability m/4 and choose one root uniformly. The central trace has m=4 and retains an absolute constant fraction of the trace proposal, so this second rejection is also paid. The output weight per torus point is exactly (2). This converse uses the supplied factors and ordinary randomized prime-field square roots; it does not supply an unfactored trace-prefix contractor.

## 4. Existing contractor interfaces and the exact remainder

The [joint polynomial theorem](/tmp/joint-polynomial-tilts-of-native-residual-norm-tori-discussion.md) supplies numerical-degree polynomial tilts and a relative Gram envelope. It does not compute finite polynomial moments to arbitrary absolute accuracy and hence is not automatically an input to the [denominator-moment reciprocal contractor](/Users/sasha/rumor/joint-reciprocal-sums-from-denominator-moments.md). That latter source explicitly requires those acquired moments and a charged approximation degree or successful residual certificate.

The [cyclic rational trace contractor](/Users/sasha/rumor/rational-traces-on-cyclic-phase-grids.md) and [affine-grid rational sampler](/Users/sasha/rumor/exact-sampling-of-rational-products-on-affine-cyclic-grids.md) do provide fine sums or sampling on their written cyclic grids and affine phase orbits. Here the trace distribution is the nonlinear canonical image of the native norm torus. Neither a short affine image histogram nor its prefix version has been supplied. The elementary rational parametrization of the conic involves modular inversion and retains a norm-unit restriction; writing that parametrization is not an instance of the affine-phase hypothesis. No extension to this trace push-forward is inferred from inexpensive pointwise evaluation of (2).

Consequently this specific test produces a genuine positive raw scalar approximation, the exact numerical cost of the uniform-rejection sampler, and two explicit stronger arithmetic interfaces. It does not prove that every rational mark is costly or that a different contractor cannot acquire the normalized law. Residue draws, if acquired, can subsequently be attached to the [smooth exact norm-one lifts](/tmp/exact-native-quaternion-normalizers-from-smooth-quinary-targets-discussion.md); as in the polynomial source the completed residue sample is retained with its factor-or-lift outcome, without reconditioning its law on successful lifting. No rational-point distribution, experiments, executable mathematical tests, archive edits or Git operations were used.

## 5. An all-input extension on the explicitly split torus

The preceding cheap raw value 4 remains specific to two distinct prime factors. A separate stronger receiver is available on the single explicit choice d=-1, lambda=2, epsilon=N^-2. Strip 2 and 3, and handle prime powers by integer-root and primality algorithms. For arbitrary remaining odd N, including unequal prime powers, the critical trace tau=[5/2]_N has

    C=2^omega(N)

points: in the coordinate t=(x+y)/2, each prime-power component chooses independently t=2 or t=1/2. Their difference is the unit 3/2, so these are the only roots at every exponent. Uniform torus size is phi(N). Although other trace fibers can now be larger, the ordinary integer trace gap gives the pointwise bound

    W_epsilon <= 1_critical + epsilon^2,
    Z_raw=C+delta,       0<=delta<=epsilon^2 phi(N)<=N^-3. (6)

Here C is NOT assumed known without factors, and (6) does not claim that returning 4 approximates this raw total.

An exact weighted sample is critical with probability at least C/(C+N^-3). Its conditional CRT signs are uniform. Therefore gcd(t-2,N) is proper with conditional probability 1-2/C, at least 1/2 whenever N has at least two distinct prime factors. Fresh samples, verified gcds and recursion give full factorization; the modulus and filter still have O(logN)-bit descriptions. This proves an all-input reduction to this fixed rational sampling interface, not an acquired unfactored sampler.

Conversely, supplied factors price an even simpler exact sampler, valid at all powers. The envelope in (6) has total C+epsilon^2 phi(N). Propose from its explicit mixture: critical roots of total mass C, sampled by independent prime-power CRT signs, and the uniform torus of total mass epsilon^2 phi(N). At the resulting point accept with probability W_epsilon/(1_critical+epsilon^2). Its overall acceptance is Z_raw/(C+epsilon^2 phi(N)), at least C/(C+N^-3). No list of the C roots is written. This gives the stated normalized sampling operation in polynomial expected bit work when the factorization is supplied.

The fine NORMALIZED scalar interface also extends to all inputs without first learning C. For odd N the number

    E=phi(N)/C

is an integer. If mu_tilde approximates mu=(C+delta)/phi(N) to 1/(64N^2), then mu>=2/N, mu_tilde>=1/N, and

    |1/mu_tilde-1/mu|<=1/128,
    |1/mu-E|<=N^-2/4.

Thus rounding 1/mu_tilde recovers E. With L the bit length of N, the written integer M=2^L E is a multiple of phi(N), because C=2^omega(N) divides 2^L. Its bit length is O(L).

For completeness this multiple yields an unconditional randomized polynomial-bit splitter. Write M=2^s m with m odd, choose a uniform unit a modulo the current composite, and form the repeated squares of a^m. At each odd prime-power component, a^m is uniform in the cyclic 2-primary subgroup: m kills the odd part and acts invertibly on the 2-part. For any two distinct prime components the probability that their 2-primary orders coincide is at most 1/2, since each order distribution has largest atom at most 1/2. If the orders differ, the squaring ladder exposes a nontrivial square root of one and a proper gcd. A nonunit proposal can itself give a proper gcd. Prime powers are treated separately; the same M is a multiple of the totient of every divisor, so it supports the entire recursive factorization. This argument uses random trials, not an unproved deterministic small-witness claim.

The resulting all-input scalar reduction asks only O(logN) absolute bits and performs polynomial additional work. Conversely, given factors, returning C/phi(N) has error at most epsilon^2=N^-4, already below (5) on the preprocessed inputs; any smaller input is directly enumerated. Thus this particular fine normalized-scalar interface and the normalized sampling interface are each equivalent to factoring up to polynomial expected additional work. They still do not follow from the acquired polynomial tilt, cheap pointwise rational evaluation, or the two-prime raw interval (3). These displayed normalized operations remain unacquired on unfactored input.
