# A reversible short-vector bridge on the uniform integer sphere

This is a paid bridge between norm-N vectors through an actual shared short orthogonal vector. It preserves the original uniform long-sphere law. It supplies no factor visibility or arithmetic mixing conclusion.

Let N be odd and sufficiently large, L=bitlen(N), k=ceil(sqrt(L)), h=2^(16k), R=2^(8k), T=sqrt(N), and r=k-1. The state is alpha=(a,x) in Z^k direct-sum Z^4 with squared norm N. A positive label is v=(b,y), with primitive b in Z^k, y in Z^4, squared norm h, and a dot b=0. The two four-coordinate completing blocks are disjoint in the common ambient space.

The sources [uniform sphere sampling](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md) and [sparse orthogonality shells](sparse-orthogonality-shells-with-four-free-coordinates.md) acquire the stationary sphere and every uniform long conditional at fixed b. We reuse the LLL certificate and bad-core count from [the stationary two-shell source](stationary-gibbs-updates-for-primitive-core-orthogonal-shells.md), 9785 bytes, SHA256 cd9f469a62e6c256fabf1e5f2271add3f8b342789b3769862d4c0bac77880575. No arithmetic experiment is used.

## One short attempt

For a nonzero a let a0 be its primitive part. Construct the deterministic HNF/LLL basis of a0-perp intersect Z^k as in the stationary source, and call a good when its rational l1 cell bound satisfies

    mu_bar<=R/(2^20 r).                                      (1)

Zero is not good. The certificate is polynomial-bit and uses no shortest vector.

Let kappa(a)=1 if all coordinates of a0 are odd, and zero otherwise. The exact minimum 2-adic valuation of the residual polynomial h-||b||^2 is kappa(a). Pair an odd coordinate of a0 with an even one to get a kernel vector of odd norm. If all are odd, all kernel norms are even, and a vector supported on two coordinates with values (a0_j,-a0_i) has norm two modulo four. Since h is divisible by four, the assertion follows. Integer Mahler coefficients and integer values have the same minimum valuation by finite differences.

Put g(a)=2^kappa(a)||a0||<=2T, C_h=vol(B_r(R(1+1/(128r)))), and L_h=ceil(log_2(h+1))+1. If a is not good, hold. Otherwise toss a fair gate, holding on failure. On passage run exactly ONE primitive-filtered basis-cell short-shell attempt, with the residual-valuation ticket and eventual uniform four-square block y. Failure holds the state; success retains v=(b,y). The fast primitive-filtered attempt is proved in the stationary source. Do not internally repeat it.

For every particular compatible positive label,

    q(v|alpha)=1_good(a) g(a)/(48 L_h h C_h).                  (2)

Indeed W=h/2^kappa(a), the kernel covolume is ||a0||, and the source's one-attempt point scale is 1/(24L_h W E), where E=C_h/||a0||. The fair gate gives (2). The remaining mass is the null label. Every good core produces a positive label with probability at least 1/(384L_h r). No volume is evaluated.

## The return conditional and balance

Given positive v, sample alpha'=(a',x') uniformly on

    S_b={alpha': ||a'||^2+||x'||^2=N, a' dot b=0}

by the sparse source, and repeat until it passes the probability

    w(a')=1_good(a') g(a')/(2T),       w(0)=0.                 (3)

This is at most one. The square-root coin is exact by lazy comparison, with polynomial input heights. The accepted distribution is proportional to 1_good(a')g(a') on S_b, without evaluating its normalizer. Below we prove a constant acceptance lower bound uniformly in every primitive b with ||b||<=R.

The product of (2) and this return probability is symmetric in alpha and alpha'. The common denominator depends only on b, while the numerator is 1_good(a)1_good(a')g(a)g(a'). Summing over all full labels v, including y, preserves symmetry. The null outcome only adds diagonal mass. Hence the transition is reversible for the uniform original long sphere. It differs from the uniform-joint Gibbs kernel precisely by retaining the proposal scale in (3).

## A return bound uniform in the supplied b

Set D=||b||. The sparse source provides a basis cell for Lambda_b=b-perp intersect Z^k with radius

    mu_b<=k^2D/2<=k^2R/2.

It also gives the full shell count lower bound

    |S_b|>= V_r T^(r+2)/(4rD),                              (4)

where V_r is unit-ball volume: divide its acceptance 1/(96L_N r) by its per-point scale D/(24L_N N C_N), and use C_N>=V_rT^r. Again (4) is a proof bound, not an acquired normalizer.

Write eta=mu_b/T. The number of cores a' of norm at most T/2 is at most V_r(T/2+mu_b)^r/D by cell volume. Each has at most O(N log(N+2)) completing blocks x', by Jacobi. Dividing by (4),

    Pr_(S_b){||a'||<=T/2} <= C r log(N+2)(1/2+eta)^r=o(1).    (5)

The estimate is uniform in b since eta<=k^2R/(2T)=2^(-L/2+O(k)).

The saturated lattice Lambda_b also has few nonprimitive cores. For 2<=d<=T/(r mu_b), cell counting bounds d-multiples by e V_rT^r/(D d^r). For larger d, write a'=d z, with nonzero z of norm less than r mu_b. Since Lambda_b is integral, ||z||>=1 and d<=T. Counting z by its cells gives, relative to V_rT^r/D, a further term at most T((r+1)eta)^r. Zero is included in the small-d count. Weighting each core by the same Jacobi upper bound and dividing by (4) gives

    Pr_(S_b){a' not primitive}
      <= C r log(N+2)[ e sum_(d>=2)d^(-r)
                         +T((r+1)eta)^r ]=o(1).              (6)

The first term is poly(L)2^(-k); the logarithm of the second is -Omega(kL), uniformly in b.

Finally, the stationary source counted all certificate-bad long cores, with every primitive ray and content included:

    B<=2k 9^r epsilon^r T^(k+1),
    epsilon=2^19 k r^3 2^((r-1)/2)/R.

We may discard the extra constraint a' dot b=0 in this upper bound. Multiply B by O(N log(N+2)) completions and divide by (4). Uniformly for D<=R,

    Pr_(S_b){a' certificate-bad}
       <=N R epsilon^r exp(O(k log k))
       <=2^(-(13/2)k^2+O(k log k))=o(1).                     (7)

This is a conditional bound for every supplied b, not an average over b. The zero core is already covered by (5).

For all sufficiently large N, (5)--(7) show probability at least one half that a' is primitive, has norm at least T/2, and is good. On this event g(a')>=T/2, so (3) accepts with probability at least one quarter. Thus each return attempt accepts with probability at least 1/8, uniformly in the label. The uniform long-shell proposal has polynomial expected work by the sparse source; every certificate and algebraic coin does too. This pays the exact return without a normalizer.

## Invoice and scope

The transition has polynomial expected work from every supplied long-sphere state: bad cores simply hold, a good-core proposal runs once, and every positive label has the uniform return bound just proved. Uniform initialization is paid independently. A stationary prescribed sequence of transitions therefore keeps the original uniform long-sphere law exactly. On a positive step, the old and new long vectors share the written norm-h orthogonal label; h is an already factored power of two.

There is no claim that every state admits a positive move, nor that these bridge moves mix from an arbitrary starting vector. Certificate-bad states can be absorbing. One can read exact orthogonality and norms from the output, but no mixed-discriminant or factor-success probability is proved. The auxiliary four-coordinate block used by the short label also does not give an automatic rank descent of the original long vector. The requested all-input L_N[1/4,O(1)] factorization remains unproved.

The joint-shell author supplied the explicit proposal scale and weighted return. ROOT and the independent mixed-component reviewer whole-read the proof, including the parity content, fixed-label acceptance bounds, exact symmetry and every-state work invoice.
