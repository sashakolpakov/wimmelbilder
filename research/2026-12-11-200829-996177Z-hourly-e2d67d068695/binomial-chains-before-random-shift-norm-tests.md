# Binomial chains before random-shift norm tests

Fix a large real X, put L=log X and Q=L^(1/4)(log L)^(3/4), and consider distinct primes p,q in (X,2X]. The input is N=pq. A scalar obtained by a short chain of binary-power binomials need not be uniform modulo either prime. We bound the concentration that such preprocessing can create and then apply the existing finite-algebra norm estimate. The coefficients, algebra and other public data can depend arbitrarily on N, provided the applicable dictionary is fixed before the fresh uniform seed.

The main consequence concerns growing depth. Fix C0>0 and 0<kappa<1/2. Allow exponents N^j with 1<=j<=J, finite algebras of rank at most R, and dictionaries of at most M maps and B terminal tests, where

    J,R,M,B <= exp(C0 Q).

For any integer 0<=k<=(1/2-kappa)log_2 L, outside a fraction

    exp(-Omega(L log L/(Q 2^k)))                            (1)

of the balanced prime pairs, every allowed depth-at-most-k decision tree has probability at most

    exp(-Omega(L/2^k))                                     (2)

of returning a proper factor through an intermediate operand gcd or a terminal norm gcd. Both estimates are uniform over the input-dependent dictionaries. Their constants and sufficiently-large-X threshold may depend on C0,kappa. Both probabilities are exp(-omega(Q)) in the stated depth range. The operations themselves can be evaluated at quarter cost when their full descriptions and branching rules have that cost; the bounds show that this particular preprocessing does not make the norm test an all-input quarter-cost supplier.

No arithmetic experiments are used. The exact finite bounds below precede the asymptotic specialization.

## The allowed operations and the terminal estimate

A dictionary map is

    T(z)=a(z+d)^(N^j)+b(z+d)+e mod N,                     (3)

where a,b are units modulo N, d,e are arbitrary residues, and 1<=j<=J. Thus every stage has both of its displayed nonzero terms and a positive exponent N^j>1. Coefficient gcds are checked before the seed; a proper coefficient gcd is already an independently acquired factor. Constant maps, arbitrary seed-dependent coefficients and new maps constructed from the current operand are not part of this format. An accidental constant reduction of (3) at a native prime forces gcd(N^j-1,p-1)=p-1 and is included in the exceptional pairs below, rather than treated as a mixing operation.

Start with z_0 uniform on Z/N. A path repeatedly chooses a map from the fixed dictionary and sets z_i=T_i(z_(i-1)). The choices may use all earlier observations. At any visited depth the algorithm can test gcd(z_i,N), or select one of the B fixed terminal tests. A terminal test consists of a supplied finite free commutative unital algebra A over Z/N, of rank at most R, supplied u,v in A, and 1<=j<=J. Its integer reading is

    Delta(z)=det m_((z+u)^(N^j)-(z+v)),                    (4)

with multiplication taken on the free module A. The useful event is 1<gcd(Delta(z),N)<N. A whole-modulus zero is not counted as a factor, and this manuscript makes no claim about a further unlisted operation applied to it. We upper-bound the larger event of nonunit Delta; doing so is safe for every listed terminal.

All dictionaries are acquired before z_0. A dictionary may be chosen using N and independent randomness, including previous attempts whose next seed will be fresh. There is no requirement that different inputs choose the same dictionaries. Their numerical sizes and description costs remain charged.

The [finite-algebra shift theorem](random-scalar-shifts-in-finite-algebra-power-tests.md), valid even with nilpotents, bounds the proportion of scalar z in F_p for which (4) is nonunit by

    R gcd(N^j-1,p-1)/(p-1)+5R/sqrt(p).                    (5)

This is an estimate for a subset of the entire prime line. It does not assume that the preprocessed z has the uniform law. The argument below pulls that actual subset back through (3). The original [balanced-pair census](power-exponents-and-balanced-pairs-in-random-shift-norm-tests.md) counts large annihilator densities under uniform shifts. We need a harmonic divisor tail because even a much smaller terminal set might acquire mass after a chain.

## A collision bound for a binomial

Let p be an odd prime, a,b nonzero in F_p, and n,m>=1. For f(x)=a x^n+b x^m put

    t=gcd(n,m,p-1),       g=gcd(n-m,p-1),                 (6)

where gcd(0,p-1)=p-1. Write a collision on F_p^* as x=zy. If z^n=z^m=1, there are p-1 choices of y, and exactly t such z. If exactly one equality holds, there are no choices. In every other case the collision equation is

    y^(n-m)=-b(z^m-1)/(a(z^n-1)),

with at most g solutions. Consequently

    #{(x,y) in (F_p^*)^2:f(x)=f(y)}
       <=t(p-1)+(p-1-t)g <=(p-1)(t+g).                  (7)

There are at most g nonzero roots of f, including the case n=m. Adding x=0 or y=0 therefore adds at most 2g+1 collisions. In particular the collision count on all F_p is at most p(t+g+2). Input and output translations leave this bound unchanged.

For any S subset F_p, let delta=|S|/p and r_f(s)=#{x:f(x)=s}. Cauchy--Schwarz gives the exact density consequence

    |f^(-1)(S)|/p <=sqrt((t+g+2)delta).                  (8)

No estimate of the numerical degree n is used. For (3), m=1, so t=1. On the p-component N^j is congruent to q^j modulo p-1. Thus (8) has constant g+3 with

    g=gcd(q^j-1,p-1).                                    (9)

For fixed maps T_1,...,T_s with constants C_i=t_i+g_i+2, repeated pullback gives

    |(T_s o ... o T_1)^(-1)(S)|/p
       <=delta^(2^(-s)) product_(i=1)^s C_i^(2^(-i)).    (10)

Here T_1 is the first map evaluated. If all C_i<=C, the right side is at most C^(1-2^(-s))delta^(2^(-s)). The bound may be capped by one. The square-root loss at every level is explicit; it is not silently replaced by an unchanged uniform law.

## Counting large common divisors uniformly over the exponent menu

Fix a partner prime q in (X,2X]. Define the proof-only integer

    D_q=product_(j=1)^J(q^j-1),
    S_J=ceil(J(J+1)log(2X)/(2log 2)).                     (11)

Its distinct prime support has size at most S_J. Suppose some 1<=j<=J has gcd(q^j-1,p-1)>G, for G>=2. The gcd itself is a divisor d of D_q, satisfies d>G, and divides p-1. For each such d<=2X there are at most floor(2X/d)<=2X/d possible integer partners p<=2X. Hence, for 0<rho<=1/2,

    #{integer partners p with such a witness}
       <=2X sum_(d|D_q,d>G) 1/d
       <=2X G^(-rho) product_(ell|D_q,ell prime)
                            (1-ell^(-1+rho))^(-1).      (12)

The last product allows all powers of each support prime, so it is an upper bound even though D_q has finite valuations. All input-adaptive choices of j are already in the single product (11).

List the support primes increasingly. The i-th is at least i+1. Since -log(1-u)<=4u for 0<=u<=2^(-1/2), and x^(-1+rho) is decreasing,

    log product_(ell|D_q)(1-ell^(-1+rho))^(-1)
       <=4 sum_(n=2)^(S_J+1) n^(-1+rho)
       <=E_rho:=4((S_J+1)^rho-1)/rho.                   (13)

This elementary bound avoids assumptions about the prime factors of q^j-1.

Let P_X be the number of primes in (X,2X], with P_X>=2. Call a pair exceptional if (9) exceeds G in either orientation for any j<=J. Summing (12) over the partner prime and allowing both orientations gives the finite bound

    exceptional fraction
       <=min(1, 4X/(P_X-1) · G^(-rho) exp(E_rho)).       (14)

The same fraction applies to ordered or unordered distinct prime pairs. This counts the existence of any large-g witness for the input, not merely one chosen exponent. The integer D_q is not supplied to an algorithm and need not be constructed; it is used only in the counting proof.

## Exact success bounds on every nonexceptional pair

Take a pair outside (14). Then (9) is at most G at both native primes, for every permitted exponent. Define

    C=G+3,
    delta_*=min(1, R(G/(X-1)+5/sqrt X)),
    F_s=C^(1-2^(-s)) delta_*^(2^(-s)),  s>=0.            (15)

Each terminal bad set has uniform density at most delta_* by (5). Thus a fixed path of length s, followed by a fixed terminal, has probability at most 2 min(1,F_s) of a nonunit norm modulo N, by (10) and the union over p,q. Its probability of a proper gcd is no larger.

An intermediate operand gcd has local target {0}, of density 1/p<=delta_*. The same bound applies. Because C>=1 and delta_*<=1, F_s is nondecreasing in s. A fixed chain, with any listed tests at its visited depths, can therefore be handled by the same maximum-depth bound and an ordinary union over those tests.

For the decision-tree formulation, let M>=1 and B>=1 bound the fixed map and terminal dictionaries. At depth s there are at most M^s possible map sequences. For every such sequence, disregard its branching constraints and count the larger preimage event under its fixed composition. There are at most B terminal labels plus the operand-gcd label. Summing over all sequences of length at most k yields

    Pr[any useful listed gcd in one attempt]
       <=min(1, 2(B+1)(k+1)M^k F_k).                    (16)

This does not assume uniform conditional seeds inside branches. The factor M^k is a proof union over possible paths, not an uncharged claim that an exponentially written decision tree has been acquired. A routine may use a short branching program and a fixed dictionary; all actual construction and evaluation costs are paid separately.

Free address-dependent coefficients are materially different. When x is a unit, setting b=(w-a x^n)/x can force a chosen output w at that address, and it need not come from any fixed small dictionary. Formula (16) supplies no bound for such a new map. Likewise, an algebra or exponent newly built as an arbitrary function of the current seed is outside the terminal menu.

## The growing-depth specialization and its cost

Fix C0,kappa as in the opening statement, and choose

    G=X^(1/(16·2^k)),      rho=log L/(C1 Q),             (17)

where C1 is a sufficiently large constant depending on C0,kappa. These are proof parameters, not quantities an evaluator must compute. For large X, G>=2, rho<=1/2, and log(S_J+1)<=C2 Q for a constant C2 depending only on C0. Choose C1 so that

    (S_J+1)^rho <= L^(kappa/2).

Then

    E_rho=O(Q L^(kappa/2)/log L),
    rho log G= L log L/(16 C1 Q 2^k).                   (18)

For k<=(1/2-kappa)log_2 L the first quantity is little-o of the second. The prime number theorem gives P_X asymptotic to X/log X; the factor O(L) in (14) is also absorbed by (18). This proves (1).

Since G<=X^(1/16), the terminal density in (15) is at most 6R X^(-1/2) for large X. Also log(G+3)<=log G+log 4. Therefore

    log F_k
       <=L/(16·2^k)+log 4
                       +2^(-k)(log(6R)-L/2)
       <=-c L/2^k                                      (19)

for an absolute c>0 and sufficiently large X. The branch union in (16) contributes only O(Q(k+1)+log(k+1)) to the logarithm, which is little-o of L/2^k in this range. This proves (2). At the largest permitted depth, the exponent in (1), divided by Q, tends to infinity like at least a positive constant times L^kappa/(log L)^(1/2). The exponent in (2) is larger still. Thus exp(O(Q)) repeated attempts preserve a vanishing, indeed exp(-omega(Q)), success bound on each nonexceptional input.

The latter conclusion remains valid when each attempt uses a different N-dependent dictionary chosen from previous results, provided its next seed is fresh and uniform and all common caps hold. The nonexceptional condition is uniform over all coefficient choices, ranks, algebras, dictionaries and exponents under those caps. Conditioning on the past therefore permits the same per-attempt bound, followed by a union over the capped number of attempts. This statement concerns only the specified operand and norm gcd outputs, not every computation the routine might otherwise perform.

The numerical work is visible. The map exponent E=N^j has written bit length Theta(j log N); computing x^E by binary powering costs polynomial work in this length. A binary description of j alone does not replace that charge. A supplied rank-R multiplication table, its elements, binary powers and multiplication determinants can be handled in polynomial work in their actual numerical rank, description size and log E. If all dictionaries, branching rules, descriptions and preprocessing have exp(O(Q)) cost, then M,B,J,R<=exp(O(Q)) and k=O(log L) retain that total scale for each attempt. Acquisition of the dictionaries is not supplied by the probability theorem. Conversely, the proof's large products and collision censuses are not part of the evaluator.

## Comparison and remaining scope

The dependence of binomial behavior on both gcd(n,m,p-1) and gcd(n-m,p-1) is classical. Cochrane and Pinner's *Explicit bounds on monomial and binomial exponential sums*, Theorem 1.3, gives an additive-character estimate for a nonconstant binomial with precisely these arithmetic parameters; their proof uses higher solution counts. Shparlinski and Voloch's *Binomial exponential sums* studies further curve and solution-count estimates. The elementary pair-collision bound (7) is proved here in full and is not represented as a new general binomial exponential-sum theorem. [Cochrane--Pinner, Theorem 1.3](https://math.k-state.edu/about/personal/pinner/binsumRevised.pdf#page=2) · [Shparlinski--Voloch, introduction](https://arxiv.org/pdf/1811.00765#page=1)

The archive's [sparse sums of several random powers](exponent-differences-in-sparse-sums-of-several-random-powers.md) bounds zero events on an independently uniform tuple and turns frequent zeros into a scalar order multiple. The present statement instead follows a single, increasingly nonuniform operand through successive maps, keeps the loss at each level, and combines it with the harmonic divisor tail (12). The earlier norm theorem already supplies the finite-algebra bad-set estimate; no new algebra decomposition or hidden-prime root extraction is assumed here.

The depth restriction is part of the result. A chain with far more levels is still cheap to evaluate in some cases, but repeated square-root loss makes this proof ineffective. There is also no conclusion for arbitrary other binary exponents, arbitrary new address-dependent maps, conditioned seed laws, nonleading polynomial pivots, or unrestricted scalar readouts. These are separate supplier questions. The current theorem establishes a quantitative limitation for the stated acquired preprocessing, not an impossibility theorem for factoring and not an all-input L_N[1/4,O(1)] algorithm.
