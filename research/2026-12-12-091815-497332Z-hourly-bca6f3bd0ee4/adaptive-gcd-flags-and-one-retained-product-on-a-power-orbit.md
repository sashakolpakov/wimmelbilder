# Adaptive exact gcd flags and one retained product on a coherent orbit

This is a finite arithmetic result for a specified posterior, not an all-input factorization algorithm. Let n>1 be odd, let U be a uniform unit modulo n, and let f be uniform monic of degree k>=2. At the k addresses U^i, set z_i=f(U^i). At every p^e exactly dividing n the observation is z_i V_i^2 when z_i is a unit and the independent fill W_i otherwise. All original V_i,W_i are independent Haar units before conditioning. Condition on written unit observations in one common square class. The existing [joint-output source](https://github.com/sashakolpakov/wimmelbilder/blob/bca1a66af2f46882a0e75ca09d41e85c686fb607/research/2026-12-12-090354-574048Z-hourly-1b2755d6a590/joint-evaluation-gcds-and-a-signed-product-on-one-power-orbit.md), frozen at SHA-256 `3ef310cad270638ccec7a2d02fc9794d9c0e5f608cb378d09991be3bd774b41b`, supplies the named-prime posterior and constructive bounded-odds sampler used below.

## Exact adaptive flags on a single hidden draw

Predeclare a numerical budget B for the sum of deg(P)+1 over all requested polynomials. A client may adaptively request gcd(P(z),n), including all valuations, where each P is an explicitly written ordinary polynomial and its full diagonal P(T,...,T) has coefficient content coprime to n. The client sees all previous gcd answers, the actual local posterior configurations at every prime power flagged by an answer, and public randomness. It sees no evaluation, scrambler product, or other hidden value at an unflagged prime. There is an exact single-draw sampler for this complete interaction, of expected bit work polynomial in k,B,log n and the written descriptions along the realized path. No tree of possible queries is enumerated.

At a named prime p, conditional on the field parent, the distinct address-block values are independent and have largest atom at most 2/(p-1). Identifying variables according to any order leaves P nonzero: its further diagonal restriction was nonzero. The ordinary polynomial root bound therefore gives

    Pr[P(z)=0 mod p] <= 2 deg(P)/(p-1).                         (1)

This is an unconditional local-posterior bound, uniform in the parent order. On a fixed realized adaptive history, the queries at every as-yet-unflagged prime are now fixed polynomials. The local conditioning is exactly that every earlier query was nonzero there. Before conditioning, their union has probability at most 2B/(p-1). Thus for p>4B+1 this conditioning has probability greater than 1/2, and the next conditional zero probability is at most

    theta_p <= 4 deg(P)/(p-1).                                 (2)

CRT independence persists after fixing the transcript: its conditions on the unflagged primes are a product of these local nonvanishing events. Adaptivity through the returned named-prime data does not add an unseen cross-prime condition once the actual transcript is fixed.

Trial-handle all primes through a sufficiently large polynomial cutoff, for example 4096(B+1)(k+1)^2(log_2(2n)+1). Their full local states can be kept privately for the whole interaction. At each later query use J=256(deg(P)+1) fresh ordinary random-residue gcd tickets. At an unknown resident prime the proposal probability is

    h_p = 1-(1-1/p)^J >= J/(2p).

Hence theta_p/h_p <= 1/16 after the cutoff. A genuine named-prime posterior draw, rejected unless it satisfies all the previous nonvanishing queries, has expected constant repetition cost by (1). It supplies the exact theta_p coin. The bounded-odds construction thins a proposal by theta_p/h_p: race this coin against a rational h_p coin and apply the fixed-gap odds factory. Its O(1/h_p) local work on a proposal is paid by proposal probability h_p. At a retained prime sample the same conditional local law until the new polynomial vanishes; its inverse theta_p cost is paid by retention probability theta_p. Store the resulting full original configuration. Later requests there are evaluated on that stored state, including prime-power valuations, with no resampling.

Each ticket gcd can be trial-factored at unconditional expected polynomial cost: at most 1+sum_{p proposed} p trial divisors suffice when the remaining integer is divided as factors are found, and p is proposed with probability at most J/p. The bound is summed over at most log_2 n resident primes and the actual queries. Internally learning a factor from a failed proposal does not entitle the sampler to disclose it as a posterior flag. It may be ignored or retained privately with the appropriate conditional local state. All costs just stated are uniform conditional on the previous transcript, so they sum under adaptive stopping with the declared budget. The sampler returns exactly the original local witnesses at the primes eventually flagged, not a new compatible collection.

## One final homogeneous product

Suppose every adaptive query was homogeneous, include the k coordinate tests z_i, and let C be the remaining product of prime powers. Choose binary signed c_i after the flag interaction, with sum c_i=1. On C all z_i are units. Conditional on the complete returned transcript, the actual single pair

    T = product_i V_i^{c_i},       Z = product_i z_i^{c_i}

has T Haar on (Z/CZ)^*, and Z=(product_i r_i^{c_i})T^{-2}. Its exact law is supplied by one Haar draw and modular powering; the original local data give its defined components at flagged prime powers.

For proof, for any unit g on C apply

    f' = g^2 f + (1-g^2) product_i (X-U^i),
    V_i' = V_i/g,                  W_i'=W_i.

Extend g by 1 at every recorded prime power. This bijection preserves the observations, every homogeneous zero flag and valuation, and every previously recorded local value. It consequently follows the same adaptive query path. It sends T to T/g, proving the claim. The same reasoning permits one final unit-valued homogeneous polynomial/scrambler monomial of gauge weight +1 or -1, after its zeros have been included among the tests. It does not permit an arbitrary collection of such products on the same draw: only one gauge direction has been identified.

General inhomogeneous flags do not preserve this symmetry. Nor does a previously exposed evaluation allow its value to be reused as a new public translate without changing the hidden conditional law. For example, after observing z_1=a, the polynomial z_2-a vanishes identically on the order-one component. Its pre-observation diagonal T-a was nonzero, but (1) no longer applies under that extra conditioning. Thus the adaptive theorem above is genuinely flag-only before its one final product.

## A single degree-zero scrambler ratio is different

Take identical target readings r_i=1. An additional same-draw output R=V_1/V_2 would already allow factor recovery at logarithmic k. At a native prime p, let alpha_p be the posterior probability that U has field order one, and put

    tau_p = 1/[1+(p-1)2^{k-1}],       b_p=2/(p-1).

Conditional on order one and a nonzero common evaluation, R modulo p is uniform on {+1,-1}. Conditional on order one and a zero common evaluation, the original V_1,V_2 remain independent Haar, so R is Haar. On order greater than one, the first two sites are distinct; their independently conditioned blocks each have an individual scrambler marginal that is Haar, so R is again Haar. Consequently

    Pr[R^2=1 mod p] = b_p+(1-b_p) alpha_p(1-tau_p).              (3)

This includes the original unused scramblers on zero components. It is not a claim that all block scramblers are jointly independent.

Here are uniform constants for the receiver. If k>=ceil(log_2 n), the order-one weight is at least (1-1/p)2^{k-1}, while the full normalizer is at most p+2^{k+1}. Thus alpha_p>=(1-1/p)/6. Write c=1/p, a=1-c, A=2^{ceil(k/2)-1}, B=2^{floor(k/2)-1}. The order-two and order-one weights obey

    W_2=(c+aA)(c+aB),   W_1=c+2aAB,
    W_2-(a/2)W_1=c^2+ac(A+B-1/2)>0.

It follows that alpha_p<=2p/(3p-1). After stripping 3, every remaining p>=5 therefore has

    8/75 <= Pr[R^2=1 mod p] <= 6/7.                            (4)

CRT makes the local events independent. If n has at least two native prime bases, a draw of gcd(R^2-1,n) is a proper factor with an absolute positive probability (at least 8/525 follows just by prescribing different outcomes at two bases). Small primes and pure prime powers use elementary preprocessing. This is a receiver for the extra ratio, not a sampler for that ratio. Two separate samplers for permitted products do not furnish their ratio on the same posterior draw.

## Exact finite controls

The companion finite evidence files are `protocol.md`, `check.py`, and `results.json` in the `rumor-relative-jacobi-panels-20261212` evidence directory. They check 57,364 relative complete Jacobi autocorrelations, 640 exact field-difference distributions, 390 binary and 656 three-colour Polya domination instances. Independent literal enumeration of all monic quadratics, parents and compatible original scramblers at p=5 and 7 confirms (3): the probabilities are respectively 2/3 and 1/2. These finite controls concern identities, not the asymptotic cost theorem. Their frozen JSON has SHA-256 `646d73740179d0e957abe9b5d03871de1dadd2712e3888d78cc94cc27c94b990`.
