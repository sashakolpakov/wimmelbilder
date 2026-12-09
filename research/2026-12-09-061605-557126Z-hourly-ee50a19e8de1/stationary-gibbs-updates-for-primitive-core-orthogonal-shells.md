# Stationary expected work for both primitive-core shell conditionals

This prices both exact Gibbs conditionals under an acquired joint law. It gives neither mixing from a prescribed long vector nor a factor-revealing event. Put L=bitlen(N), k=ceil(sqrt(L)), h=2^(16k), R=2^(8k), and T=sqrt(N), with N odd and sufficiently large. Then k>=9, R>=64k^3 and N>=4096k^6h.

Use the uniform law on

    J={(a,x,b,y): a,b in Z^k; x,y in Z^4;
        a dot b=0; ||a||^2+||x||^2=N;
        ||b||^2+||y||^2=h; gcd(b_1,...,b_k)=1}.

Its independent initialization is acquired by [the direct joint sampler](uniform-joint-orthogonal-shells-with-a-primitive-short-core.md), 9369 bytes, SHA256 b7f592476f095e3cc2f1e91a34a7deab03459d47414f7dfd05951c1459644ea2. Every exact Gibbs half-step has polynomial expected bit cost in L when the current state has law J. Consequently a prescribed t-step stationary run costs t poly(L) in expectation. No factorization, hidden normalizer, equidistribution heuristic or arithmetic experiment is used.

The long conditional is already paid by [sparse orthogonality shells](sparse-orthogonality-shells-with-four-free-coordinates.md). The reverse conditional retains (a,x) and samples (b,y). A cheap LLL certificate handles most states; a fully priced fallback handles every other state in the support. The point of the proof is the exceptional probability under the actual joint law.

## Certificate and failure witness

If a=0 the short-core lattice is Z^k and its standard cell passes the certificate below. Otherwise let a0 be the primitive part of a, choose a maximal absolute coordinate m=|(a0)_i|, and write c for its other r=k-1 coordinates. Projection identifies its physical kernel Lambda with

    Lambda0={z in Z^r: c dot z=0 mod m},
    Lambda0*=Z^r+(c/m)Z.                                      (1)

The Euclidean norm of the lift inserting coordinate -(c dot z)/(a0)_i is at most sqrt(k), since each |c_j|<=m. The projected lattice has index m because gcd(m,c)=1.

Compute HNF then ordinary delta=3/4 LLL on Lambda0, and lift its basis to c_1,...,c_r in Lambda. The exactly computable rational number

    mu_bar=(1/2)sum_i ||c_i||_1                               (2)

bounds the centered physical basis-cell radius. Declare the fast branch if

    mu_bar<=R/(2^20 r).                                      (3)

All operations have bit cost polynomial in k,L. For a=0 use the identity basis, rank k and mu_bar=k/2.

An LLL basis satisfies max_i||b_i||<=2^((r-1)/2)lambda_r(Lambda0). Indeed the last Gram--Schmidt length is at most lambda_r, since r independent short vectors cannot all have zero last coordinate; the LLL inequalities propagate backward, and size reduction plus the geometric sum gives this bound. Also lambda_r<=2mu: balls with radius larger than the covering radius cover space, and their intersection graph connects lattice centers, giving spanning lattice differences of length at most twice that radius. The Banaszczyk transference inequality mu(Lambda0)lambda_1(Lambda0*)<=r/2 is sourced in [the general four-free-squares sampler](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md).

These facts and both factors sqrt(k), for the lift and physical l1 norm, give

    mu_bar<= k r^2 2^((r-1)/2)/(2lambda_1(Lambda0*)).

Thus failure of (3) implies

    lambda_1(Lambda0*)<epsilon,
    epsilon=2^19 k r^3 2^((r-1)/2)/R.                         (4)

For large k, epsilon<1/2. No shortest vector or covering radius is computed.

## Count all bad cores, with contents and rational rays

Fix m, its coordinate position and sign. A nonzero vector of norm less than epsilon in (1) has the form n+s c/m, with s nonzero modulo m. Its additive order d=m/gcd(s,m) satisfies d>1/epsilon. Otherwise every coordinate, with denominator dividing d, must be zero; that forces d|c_j for all j, contradicting gcd(m,c)=1.

For fixed s, each condition ||s c_j/m||_(R/Z)<epsilon permits at most 2epsilon d+1<=3epsilon d residues modulo d. Each has at most 2m/d+1<=3m/d representatives in [-m,m]. Thus there are at most 9epsilon m choices per coordinate. With at most m values of s and 2k maximal-coordinate choices, the number of bad primitive cores at magnitude m is at most

    2k m (9epsilon m)^r.                                     (5)

This permits zero coordinates and all primitive rational directions. When m<=1/epsilon no such s exists, so the same upper bound remains valid.

Every nonzero full core is a=j a0 with 1<=j<=T/m. Sum this content and 1<=m<=T. The total number B of bad full cores of norm at most T satisfies

    B<=2k 9^r epsilon^r T^(k+1).                             (6)

For each m the bound is 2k 9^r epsilon^r T m^r; at most T terms, each at most T^r, give (6). Floors only decrease the count. The zero core is a separate fast case.

## The actual joint probability

Let V_j be the volume of the unit j-ball. The direct sampler proves

    |J|>=V_k V_(k-1) R^(k+1)T^(k+1)/(16(k-1)^2).             (7)

This is a lower bound, not an evaluated normalizer. Its per-point attempt probability is 1/(192 L_h L_N h N A Z C_N); its acceptance is at least 1/(3072 A L_h L_N k(k-1)). Divide these and use Z>=k V_k R^(k-1)/(k-1) and C_N>=V_(k-1)T^(k-1) to obtain (7).

For all u>=0, Jacobi gives r_4(u)<=C(u+1)(1+log(u+1)), including r_4(0)=1. A fixed long core therefore has at most O(N log(N+2)) completions x. There are at most (3R)^k short cores, each with O(h log(h+2)) completions y. These bounds may ignore both orthogonality and primitivity. Combining them with (6) and (7),

    Pr_J(bad)<=N R epsilon^(k-1) exp(O(k log k)).              (8)

The volume denominator is paid by V_j>=(2/sqrt(j))^j. Polynomial factors in L and log h are absorbed because L<=k^2 and log h=O(k). Since log_2 N<=k^2, log_2 R=8k and log_2 epsilon=-(15/2)k+O(log k),

    Pr_J(bad)<=2^(-(13/2)k^2+O(k log k)).                     (9)

This concerns the actual acquired joint distribution, not a surrogate random-core model.

## Primitive filtering on the fast branch

Use the supplied physical basis-cell version of the direct thick-leaf sampler at radius R in Lambda, with four free coordinates y. Reject b unless primitive before its ticket. Lambda is saturated (the kernel of a primitive integer functional, or Z^k), so nonprimitive points are precisely zero and multiples d Lambda, d>=2.

Write s for the rank, either k-1 or k. With cell radius at most R/(2^20 s), the source has E=vol(B_s(R_+))/det(Lambda), R_+=R(1+1/(128s)), and at least E/16 good inner prefixes. Their residual is at least h/(2s), and their residual-valuation ticket accepts with probability at least 1/(6L_h s).

For d<=R/(s mu_bar), cell counting bounds the points in d Lambda by e vol(B_s(R))/(det(Lambda)d^s). For larger d write a nonzero point as d z with ||z||<s mu_bar. Integral Lambda has ||z||>=1, hence d<=R. Counting z by cells bounds this second contribution, relative to E, by

    R((s+1)mu_bar/R)^s<=R 2^(-19s).                          (10)

For s>=8 and R=2^(8k), e sum_(d>=2)d^(-s) plus (10) is less than 1/32. Zero is already included in the small-d count. Therefore at least E/32 of the original good prefixes are primitive. The filtered one-attempt acceptance is at least 1/(192L_h s). Its point probabilities remain equal. Repetition gives the exact primitive reverse conditional in polynomial expected work on every fast state, with exact finite-bit rounding supplied by the thick-leaf source.

## Full fallback cost

On a failed certificate invoke the general rank-s sampler for Lambda direct-sum Z^4 at norm h, then reject until its core is primitive. Each unfiltered sample costs (s+1)^(O(s))poly(L,log h), including basis heights. This is the explicit theorem and final invoice in the frozen general source, including its (s+1)^(O(s)) affine-height growth. The given state witnesses nonempty primitive support.

Map a nonzero b=c beta to its primitive ray beta. Saturation puts beta in Lambda. There are at most R multiples per ray. If c>=2 occurs, ||beta||^2<=h/4 and h-||beta||^2 has at least one four-square completion. Every multiple has at most O(h log(h+2)) completions. Ray by ray, total nonzero completion weight is consequently at most O(h^(3/2)log(h+2)) times primitive weight. Zero contributes only r_4(h)=O(h log(h+2)), and the primitive total is at least one. Thus primitive rejection loses at most O(h^(3/2)log(h+2)), uniformly over compatible states.

Since h=2^(16k), the entire fallback costs at most

    2^(O(k log k))poly(L)                                    (11)

in expectation, is exact, and terminates almost surely. Multiplying (11) by (9) pays all rare work. Together with the fast branch, this proves polynomial stationary expected work for the reverse conditional.

## Scope of the stationary operation

Initialize exactly from J and alternate either conditional in a predetermined schedule. Each half-step preserves J, so (9) applies at every reverse update. Linearity pays every prescribed finite run; independence of bad-state indicators is unnecessary. The long conditional is uniformly polynomial, and the reverse one has the proved stationary expected invoice.

A prescribed atypical compatible state still has the finite fallback bound (11), not the polynomial stationary invoice. There is no convergence claim from such a start. No factor-revealing statistic, mixed-discriminant probability or all-input L_N[1/4,O(1)] factorization follows from stationarity alone.

The joint-shell author supplied the certified reverse conditional and rare-state count. ROOT and the independent structured-frame reviewer whole-read this proof and its general shell-sampler dependency, including the actual joint-law bound, primitive filtering, rare-work invoice and stationary schedule scope.
