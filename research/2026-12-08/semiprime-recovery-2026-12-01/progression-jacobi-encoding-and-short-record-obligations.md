# Two concrete obligations for accelerating the progression filter

The [public progression filter](progression-jacobi-interval-search.md) already supplies the correct candidate population with constant probability. This note separates two ways of trying to make its search affordable: a structural bound on a written encoding of the actual predicate, and a short-record replacement law. Neither missing bound is proved here. The goal remains all-input classical expected L_N[1/4,O(1)] complete factorization, with Q_N=(log N)^(1/4)(log log N)^(3/4) for sufficiently large N.

## A fully specified structural target on the actual records

For odd composite N put L=ceil(log_2 N), let B be the least power of two at least16N, and draw m=2(L+3) independent records W_i=1+Nz_i with z_i uniform in [0,B). Let H(c) be one exactly for odd nonsquares1<c<N satisfying Jacobi(W_i,c)=1 for every i. The existing proof gives an event G of probability at least7/8 on which every survivor has a proper gcd with N. At least one proper prime survives on every dataset, whether or not G occurs.

There is a uniform polynomial-bit construction of a Boolean circuit for H that keeps the L candidate bits as its inputs. The constants N and W_i have O(L) bits. Comparisons, parity and integer square root test eligibility in polynomial work. A safe odd positive denominator is substituted inside the Jacobi subcircuit when eligibility fails, and the final output is conjoined with eligibility. Thus no division by zero or undefined Jacobi request is used on a rejected bit string.

Each numerator is first reduced modulo the safe denominator. The ordinary binary Jacobi computation strips powers of two, applies the mod8 and reciprocity sign rules, and replaces the remaining pair by its Euclidean remainder pair. Every two active Euclidean steps at least halve the positive denominator; stripping powers of two only helps. Consequently O(L) padded rounds suffice, with inactive rounds doing nothing. Fixed-width arithmetic, the zero test and the final gcd/sign test give a circuit of size polynomial in L for all m signs. This is a pointwise predicate construction, not a parallel evaluation over all candidates.

Use AND, XOR and NOT gates. Over F_2 a gate with fresh output y is encoded respectively by

    y+xz=0,   y+x+z=0,   y+x+1=0.

Add the affine equation requiring the final output to be one. Squares and constants are reduced by the Boolean identities. Every candidate assignment has a unique extension to all gate variables before that last equation; afterwards it has one extension if H(c)=1 and none otherwise. The quadratic system is explicit and has polynomially many variables, equations and coefficient bits. Adding any original-candidate prefix adds only affine equations. This concrete encoding strengthens neither the record law nor the unknown structural bound. The older [finite-field count discussion](uniform-finite-field-point-counts-and-encoding-costs.md) also explains why graph encodings must charge all gate variables.

For any such written quadratic system, label each unordered variable pair e by the vector v_e of its cross-term coefficients across all equations. Omit zero labels and define

    t_* = min_S [ |S| + rank_F2{v_e : e disjoint from S} ].

The [reviewed finite rank theorem](external-read-snapshot-counting-written-boolean-quadratics-9693-2026-12-07.md) supplies an exact parameter search. At a public budget J, maintain chosen coordinates S and a permitted label span W. For an edge disjoint from S with label outside W, branch on choosing either endpoint or adding that label to W. Each branch spends one unit of |S|+dim W. A completion of cost at most J must permit at least one branch. Thus in 3^J times polynomial input work the procedure either finds S with |S|+s(S)<=J, or correctly rejects this budget. All failed branches are included.

After fixing S, row operations separate the residual quadratic equations from affine ones. Solve the affine equations and evaluate the remaining exact count using at most2^s(S) Boolean quadratic Gauss sums in each branch. This costs 2^J times polynomial work. The original chosen coordinates are conditioned before affine elimination; deleting a protected variable without tracking its affine image is not justified. The same S works after every candidate-bit prefix because the new equations have zero cross-term labels. Exact counts use at most one more bit than the total number of variables. No approximation to a normalized count is substituted for a zero-versus-positive decision.

Here is a sufficient theorem to prove about the arithmetic encoding. Suppose there is a uniform, exact, candidate-prefix-preserving constructor for all N and all datasets from this law, with construction work and full written sizes bounded by exp(O(Q_N)). Let J_N=O(Q_N) be a computable public integer cap. Assume, uniformly over all odd composite N,

    Pr_actual records, constructor coins(t_*<=J_N) >= 1/4.       (1)

Every completed non-aborting constructor output must have the stated exact projection onto the candidates; its construction cost includes any rejection. A direct checked-factor exit is also harmless. An abort can be regarded as t_*=infinity. The generic gate construction proves exactness and polynomial size, but does not prove (1) for its parameter or for another encoding.

Run the budget-J_N parameter search once. Abort the attempt if the budget fails. Otherwise use exact counts and at most L candidate-prefix tests to obtain a survivor, then compute and check gcd(c,N). Every attempt, including rejected datasets and unsuccessful searches, has a deterministic exp(O(Q_N)) work cap. A successful rank event and G intersect with probability at least1/4-1/8=1/8; no independence is assumed. On that intersection a checked proper factor is returned. Fresh complete attempts therefore have at most8 expected trials. Exact even-number handling and primality testing, followed by recursive splitting of both proper factors, finish the conditional proof: the number of recursion nodes is O(log N), and the uniform per-node bound is absorbed by exp(O(Q_N)). Prime powers require no separate probabilistic assertion. The result also tolerates non-coprime child factors because each product identity is checked.

This is a sufficient structural hypothesis for the already specified source, not evidence that it holds. An unconditional bound E t_*=O(Q_N) under the actual law would also suffice: Markov gives (1) after enlarging the public cap by an absolute constant. That mean alone does not bound the cost of an uncapped exponential-time search; the cutoff is essential to that inference. Bounds for a different record law or an uncharged favorable encoding do not establish the needed hypothesis. A full exact count of original addresses is not needed in the abstract transfer: nonempty auxiliary fibers suffice for prefix decisions, provided their projection is exact. The particular gate encoding happens to have unique fibers.

For the literal AND/XOR/NOT graph encoding, the parameter has a simple exact interpretation. Distinct unordered AND-input pairs have coefficient labels with disjoint supports among the separate AND equations. Those nonzero labels are linearly independent. If G_AND has one edge for each distinct such pair, then s(S) is exactly the number of edges not met by S. Hence

    t_* = min_S (|S|+|E(G_AND[V minus S])|) = tau(G_AND),

where tau is the minimum vertex-cover size. A cover gives the upper bound. Conversely, adding one endpoint of each remaining edge to S gives a cover of size at most the displayed objective, proving the lower bound. Repeated input pairs are consolidated; equal inputs or constant inputs give affine gates and no edge. This identity concerns the specified variables before arbitrary affine substitutions. Equivalent circuits or encodings can change the parameter. No bound tau(G_AND)=O(Q_N) on a positive fraction of the actual datasets has been established.

## A short-record law would force short prime-character sign changes

Now change the law, rather than the representation: z is uniform on0,...,Z(N), with

    Z(N)+1 <= exp(C_z Q_N)

for a fixed constant C_z. A proof for these records must be separate from the full-range proof. Fix also a screening constant C_s and a number eta<1. Consider the proposed uniform premise that, for every sufficiently large odd composite N whose prime factors all exceed exp(C_s Q_N), and every eligible odd nonsquare c<N coprime to N,

    Pr_z(Jacobi(1+Nz,c)=1) <= eta.                           (2)

The implication below uses only the false prime candidates c=p. It applies even if (2) is asserted only on all sufficiently rough, non-power semiprimes. It does not assume those semiprimes are balanced or that the false candidate lies in a fixed band [aN,bN].

For every sufficiently large odd prime p and every nonzero residue a mod p, there exists an odd semiprime N=qr with distinct primes q<r such that

    N congruent to a mod p,   p^2<N<=p^A,   q,r>p,           (3)

for an absolute constant A. To prove this, choose a prime q congruent to1 mod2p. Then choose a prime r in the simultaneous class

    r congruent to a mod p,   r congruent to1 mod q,
    r congruent to1 mod2.

The CRT class is a unit modulo2pq. Linnik's theorem supplies q<=C(2p)^ell and r<=C(2pq)^ell with absolute effective C,ell, so N<=p^A after enlarging a fixed A. Also q>p and r>q: the only positive integer at most q congruent to1 mod q is1, which is not prime. This proves (3). The finite-exponent Linnik premise is stated in [Xylouris, pp.65–66](https://www.impan.pl/shop/en/publication/transaction/download/product/83078); its sharp numerical exponent is not needed here.

For every fixed C_s, (3) implies q,r>exp(C_s Q_N) once p is sufficiently large, because log N is between2log p and A log p while Q_N=o(log p). Thus these existential inputs survive the proposed screen and are not perfect powers. No quarter-cost construction or search for q,r is asserted. The elementary choice (2p+1)(4p+1) would not suffice for this screened claim: it is divisible by3 when p is not3.

Let b=a^(-1) mod p, chi=(./p), and K=Z(N)+1. Then K<=exp(O(Q_p))<p and

    chi(1+Nz)=chi(b)chi(b+z).

All arguments on the right are interpreted modulo p. If (2) holds, the length-K circular window beginning at b therefore contains at most eta K signs equal to chi(b). It contains at most one zero. Consequently

    #{0<=z<K : chi(b+z)=-chi(b)} >= (1-eta)K-1,
    chi(b) sum_{0<=z<K}chi(b+z) <= (2eta-1)K+1.             (4)

For eta=9/16 these bounds are7K/16-1 and K/8+1. For b=1 there is no zero because K<p, giving at least(1-eta)K nonresidues among1,...,K. In particular the least positive quadratic nonresidue is at most exp(O(Q_p)). Every nonzero starting point b receives a window satisfying (4); its chosen length can depend on b through N. A common exp(O(Q_p)) upper envelope bounds the length of every constant-sign run. This is not a claim that the same fixed length has the stated density for every b.

For comparison, the stated density theorem in [Banks–Garaev–Heath-Brown–Shparlinski, Theorem2.1](https://arxiv.org/pdf/math/0607692v3) applies above a specified polynomial-in-p threshold. That theorem does not establish (2) at the present subexponential length. This comparison does not assert a current best bound or rely on unverified later claims.

The conclusion is a necessary consequence of this particular uniform short-source premise. It proves no factoring hardness, no impossibility of another source, and no lower bound for arbitrary candidate processing. A source promised only on balanced inputs, only on a restricted candidate band, or only after additional special input handling needs its own quantifier analysis. Even a proof of (2) would leave the full-depth processing cost of the short records unresolved; the previous first-quotient partition pays only its first layer.

These two obligations are distinct. The structural hypothesis keeps the proven full-range source and must establish a small, discoverable encoding parameter on its actual law. The short-source hypothesis changes that law and must supply a new arithmetic estimate as well as processing costs. Neither is supplied by an inexpensive pointwise Jacobi computation, a generic quadratic graph encoding, or a toy compression theorem alone.
