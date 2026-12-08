# Rare favorable encodings suffice for the progression filter

The structural hypothesis in [the encoding note](progression-jacobi-encoding-and-short-record-obligations.md) can be weakened substantially. A constant fraction of cheap encodings is unnecessary: a fraction exp(-O(Q_N)) suffices, where Q_N=(log N)^(1/4)(log log N)^(3/4). This is a conditional reduction for the actual full-range progression records. It does not prove that such encodings exist or occur with the required probability.

For every odd composite N let L=ceil(log_2 N), B the least power of two at least16N, and m=2(L+3). Draw independent uniform z_i in [0,B) and set W_i=1+Nz_i. The candidate predicate retains precisely the odd nonsquares1<c<N for which every Jacobi(W_i,c)=1. A proper prime divisor survives every dataset. Write G for the event that every survivor has a proper gcd with N.

The existing pointwise false-survival estimate is (9/16)^m. Its union bound gives more than the previously used constant success probability. Put q=9/16 and kappa=log_2(128/81)>0. Since N<=2^L,

    Pr(G fails) <= delta_N := N q^(2(L+3))
                   <= q^6 (81/128)^L
                   <= q^6 N^(-kappa).                    (1)

Consider a uniform exact encoding constructor, possibly randomized, with a computable public parameter cap J_N=O(Q_N). Its outputs must have exactly the stated projection onto candidate bits, including after original-candidate prefix restrictions. Nonempty auxiliary fibers suffice. An abort is treated as failure. Let E_N be the event that a non-aborted output has mixed quadratic parameter t_*<=J_N. Its probability is taken under the actual joint law of the records and the constructor's randomness; in particular the record marginal above must be preserved.

Assume that absolute constants A,C give, uniformly on all sufficiently large odd composite N,

    Pr(E_N) >= rho_N := exp(-A Q_N),                     (2)

and that every whole attempt has deterministic bit-work at most exp(C Q_N). The latter includes record generation, construction and writing its full output, all unsuccessful parameter-search branches, every prefix-count call, candidate readout, gcd verification and every abort. The finite quadratic procedure in the encoding note supplies the search and count portion when the written input size and constructor work satisfy the cap. The constants must be uniform; a favorable encoding with no charged construction does not meet this premise.

The events E_N and G need not be independent. Equation (1) implies

    delta_N/rho_N <= q^6 exp(-kappa log N + A Q_N) -> 0.

Consequently, for all sufficiently large N,

    Pr(E_N and G) >= Pr(E_N)-Pr(G fails) >= rho_N/2.      (3)

On E_N the exact budget search and prefix decisions find a survivor. On E_N and G its checked gcd is a proper factor. A bad-filter attempt may also succeed; it is not counted in (3). A failed verification starts a fresh whole attempt. Independent fresh records and constructor coins on retries therefore give at most2exp(AQ_N) expected attempts and at most2exp((A+C)Q_N) expected bit-work at that recursion node. No answer/time independence assumption is needed because every attempt is capped.

There are two ways to handle finite exceptions. If a sufficient fixed cutoff is explicitly available, use deterministic factorization below it. Otherwise interleave the capped-attempt computation with deterministic trial division, giving each one elementary bit-work step in turn and accepting only a checked split. Trial division terminates on every composite. Above the eventual cutoff this interleaving uses at most twice the charged execution steps until the capped-attempt algorithm succeeds. Keeping the two computation states and charging scheduling and verification preserves the exp(O(Q_N)) bit bound, including a polynomial-log simulation overhead if needed. Below the cutoff, the maximum deterministic cost over the finite exceptional set is an absolute constant. Thus an unknown cutoff does not require knowing when to switch. Exact even-number and primality handling precedes this race.

Recursively factor both verified factors. Every child satisfies the same uniform premise; no coprimality of the two children is assumed. The recursion has O(log N) nodes, and the largest-node exp(O(Q_N)) bound absorbs that factor, with small inputs handled as above. Thus (2), together with the exact construction and deterministic work caps, would imply the original all-input classical expected L_N[1/4,O(1)] complete-factorization target.

The new sufficient target is a rare but constructibly discoverable good encoding under the actual records. A mean bound E t_*=O(Q_N), or the earlier constant-probability cap event, remains sufficient but is stronger than required here. This theorem does not establish any of these structural bounds for the explicit Jacobi circuit. In particular the literal gate encoding's parameter is its AND-input graph vertex-cover number, and no needed actual-law bound for that number has been proved.
