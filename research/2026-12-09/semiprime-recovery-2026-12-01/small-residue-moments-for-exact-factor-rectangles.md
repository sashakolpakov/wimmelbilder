# Small residues of joint moments suffice for exact factor search

The canonical count on a factor rectangle need not be returned as a large integer. A single deterministic odd output modulus of size `O(log N)` suffices on every odd composite, including repeated prime factors. This weakens the required output precision to `O(log log N)` bits. It does not reduce the dyadic modulus inside the constraint being counted. This note proves the receiver, gives a paid baseline for genuinely small constraint moduli, and states where the needed quarter-cost supplier is still absent.

## Two integer products on one coarse rectangle

Let `N` be odd and composite, `L=ceil(log2(N+1))`, and `H=2^(L-1)`. Then `H<N<2H`. Partition `2<=x<=floor(sqrt(N))` into the nonempty dyadic intervals `I=[a,b]` with `b<2a`, and set

`J=[ceil(N/b),floor(N/a)] intersect [2,N-1]`.

There are `O(L)` such boxes. Every proper divisor with its smaller member in `I` supplies exactly one ordered pair in `I x J`. Every pair in the box satisfies

`N/2 < xy < 2N`.

On pairs satisfying the coarse congruence `xy=N mod H`, only the integer products `N` and `N+H` are possible: `N-H<N/2` and `N+2H>2N`. Define `D` and `E` to be their respective counts and define the moments on exactly the same coarse set by

`C = sum 1 = D+E`,

`S11 = sum xy = ND+(N+H)E`.

Consequently the exact selector is

`D=((N+H)C-S11)/H`.                                                              (1)

All these identities remain true on every subrectangle of the initial box. In particular, one may bisect the input interval while leaving `J` fixed. The two moments must use the same interval restriction, the same coarse congruence, and the ordinary integer representatives of the coordinates.

## One small odd output modulus, without reconstructing the count

Fix once for this input

`m=2L+1`.

Since `H` is a power of two, it is a unit modulo `m`. Thus `C mod m` and `S11 mod m` determine

`d_box = H^(-1)((N+H)C-S11) mod m = D mod m`.                                     (2)

Equivalently one may request only the combined weighted sum

`Z = sum_(x in I,y in J, xy=N mod H) (N+H-xy) mod m`,                             (3)

and multiply it by `H^(-1) mod m`. The requested mark has degree two and polynomial description length. Each returned residue has `O(log L)` bits. Neither channel requires a real-valued relative-error estimate, the whole integer count, or a reconstruction modulo a product of many output moduli.

Why must some scanned box have a nonzero residue? Let `p` be the least prime dividing `N`, used only in this proof. It lies in one of the initial intervals because `p<=sqrt(N)`. On that interval,

`b<2a<=2p<p^2`.

Every composite divisor of `N` is at least `p^2`, so every divisor in this band is a prime. At least `p` is present, and the number of distinct prime divisors is at most `L`. Therefore this particular box has

`1<=D<=omega(N)<=L<m`.                                                            (4)

Repeated factors do not change this argument: a prime value is counted once, with its uniquely determined complementary factor. Other occupied boxes may have count zero modulo `m`; the receiver does not need to identify them. Equation (4) guarantees that at least one of the `O(L)` boxes will have a nonzero channel.

Choose any initial box with `d_box!=0`. Bisect its `I` into two disjoint integer intervals. The two child counts add to the parent count modulo the same `m`. Query the left child. If it is nonzero, keep it; otherwise keep the right child, whose residue equals the nonzero parent residue. Repeat with `J` unchanged. A nonzero modular count is always a positive integer count, even when it is larger than `m`. After `O(L)` steps `I={x}`; there can be at most one exact product-`N` pair with this `x`, so its nonzero residue is one. Integer division checks the returned proper divisor. This takes `O(L)` residue queries, including the initial scan, and polynomial additional bit work.

Any deterministically chosen odd `m>L` with `log m=O(log L)` works. For example, the least power of three greater than `L` has size at most `3(L+1)`. Here the output is in the ring `Z/mZ`. An extension field of characteristic three would retain the integer count only modulo three and is a different contract.

## Expected work and the actual sufficient source theorem

The sufficient source is defined on the original input `N`, the fixed `H,m`, each initial box, and its input-interval descendants. It returns either the two residues in (2) or the one residue in (3). Its cost must include acquisition, all failed internal attempts, computation, and its written reply. A bound uniform over every such query is required. An evaluator on changed targets or shifted boxes can be useful, but it is not silently supplied by this narrower contract.

An exact deterministic source of cost `exp(O(Q_N))`, where `Q_N=(log N)^(1/4)(log log N)^(3/4)`, immediately gives that same factorization bound. An always-correct expected source also suffices by summing the uniform per-query expectations.

A randomized exact-residue source also suffices if, for every fixed legal query, a fresh call has correctness at least `2/3` and expected bit work at most `exp(O(Q_N))`, uniformly. Map each malformed raw reply to a single failure symbol and include that symbol in amplification. Repeat `O(log(L+2))` times and take the most frequent symbol to make each amplified error at most `1/(100(L+1))`. Amplify each channel if using two separate residues. Conditional on the earlier transcript, the next query is fixed and the fresh-call guarantee still applies, so a union bound covers the bounded adaptive scan and descent. One attempt succeeds with probability bounded below by a positive constant. If an amplified result is invalid, if no nonzero box is found, or if the final candidate fails division, restart the attempt. An individual invalid raw reply does not cause a restart before amplification. Only verified proper factors are returned.

Strip powers of two and use polynomial-time primality testing before requesting a split. Thus primes do not cause endless unsuccessful searches. A proper split reduces the input even when its children share factors, and a complete factorization has only `O(log N)` recursion nodes counted with multiplicity. Fresh attempts and the uniform expected cost bound give the usual renewal bound, even when a call's work is correlated with its answer. Polynomial overheads do not change the quarter exponent. This is an all-input conditional reduction; the source bound itself remains unproved.

## A paid canonical-moment baseline at a small constraint modulus

For comparison, let the congruence modulus actually be a supplied `M=2^s` with `s>=1`, and keep odd `N`. There is an elementary exact canonical-moment evaluator costing `O(M poly(B))` preprocessing and `poly(B)` per positive integer rectangle, where `B` is the combined bit length of `N,M`, the endpoints, and the output modulus if used. It returns both `C` and `S11` for `xy=N mod M`, as integers or modulo a supplied output modulus. The numerical `M` is charged.

Enumerate the `M/2` odd residue pairs

`(r,t_r)`, where `1<=r<M` and `t_r=[N r^(-1)]_M`.

For each such pair, eligible `x` and `y` lie in independent arithmetic progressions within their respective intervals. This alone gives an `O(M poly(B))` algorithm per rectangle using progression lengths and sums; it requires no scan of the large integer endpoints.

Preprocessing also makes subsequent queries cheap. For a nonnegative prefix endpoint `X=A M+u`, `0<=u<M`, define `alpha_A=M A(A-1)/2`. The number and sum of positive integers `x<=X` in residue class `r` are exactly

`n_r(X)=A+1_(r<=u)`,

`s_r(X)=alpha_A+A r+1_(r<=u)(AM+r)`.                                               (5)

Use the analogous formulas for `Y=B0 M+v` and `t_r`. Then

`C([1,X],[1,Y])=sum_r n_r(X)n_(t_r)(Y)`,

`S11([1,X],[1,Y])=sum_r s_r(X)s_(t_r)(Y)`.

Expanding (5) expresses both in the four weights `1,r,t_r,r t_r`, summed over each of the four regions: the full residue set, `r<=u`, `t_r<=v`, and their intersection. A persistent binary segment tree on `t_r`, with versions inserted in increasing `r`, stores these four weighted sums. There are `O(M log(M+1))` stored nodes; building them costs polynomial bit work per node. A two-dimensional prefix query takes `O(log(M+1))` node operations. Four endpoint-prefix combinations give any positive rectangle by inclusion-exclusion. All accumulated integers have polynomial bit length in `B`; reducing them modulo the supplied output modulus can be done afterward or during the arithmetic. Exact integer progression formulas are used before any division that is not invertible in the output ring.

This is a genuine same-box source with canonical coordinate weights. Choosing a small output modulus alone, however, does not shorten the residue table for the congruence modulus `M`. At the required `M=H`, this implementation enumerates `H/2` pairs. Choosing `M=exp(O(Q_N))` does give a quarter-cost table, but its predicate has many integer product aliases instead of the two used in (1). No refinement or combination of those smaller-modulus tables has been priced here at the target cost.

## Modular values are not canonical mixed moments

On the coarse `H`-pairs, every product moment reduced modulo `H` satisfies `sum (xy)^k = N^k C mod H`. These reductions erase the alias. Reducing the *canonical integer* moment modulo the small odd `m` in (2) is different: `H` is invertible there and the lift is retained. Independently reducing the original coordinates modulo `m`, or imposing only a congruence modulo `m`, does not select the original jointly clipped `H`-pairs.

The existing [inverse cell formulas](inverse-coordinate-ranges-and-boolean-degree.md) evaluate a specified inverse entry in polynomial work. Their polynomial representative differs from its canonical value by a multiple of the dyadic modulus, multiplied here by the same output-window indicator. Ordinary interval power sums do not provide that correction. The [marked bilinear rectangle calculation](inverse-paired-square-window-labels.md#cost-and-finite-precision) prices supplied character frequencies, while the [Witt alias contraction](sharp-witt-sections-and-kloosterman-alias-contraction.md) leaves a remaining inverse-carry aggregate. The [nilpotent-stride interval-product algorithm](nilpotent-stride-interval-products-and-modulus-transfer.md) does not introduce this missing joint selection. These are precise domain distinctions, not lower bounds on another arithmetic algorithm.

The least-prime-band precision refinement arose in the Socratic review with the companion thread. The note and its cost accounting are algebraic; no arithmetic target runs or factoring fixtures were used. The remaining theorem to prove is the uniform quarter-cost acquisition of (2) or (3), not a receiver with a different exponent.
