# Support peeling and factor-witness recovery

Witness search can preserve existence directly. It need not first make a solution count odd or acquire a signed aggregate. This note prices an elementary local reduction on explicitly written Boolean tables and states the remaining all-input quarter-cost hypothesis on the actual factor compiler. That arithmetic hypothesis is not proved here.

## Written input and exact elimination

There are M binary pins. Each occurs in exactly two distinct local tables; parallel pins are allowed. Each table is an explicit sparse list of allowed words. Written size includes all ports and all bits of listed words. A global assignment is accepted exactly when every table accepts its restriction.

At a pin b, a nonempty table T has separable support precisely when its two slices coincide or one slice is empty. Write

`T(b,z)=a(b) AND T'(z)`, with `a` one of `10,01,11` and T' nonempty.

For the other incident table U, delete b and replace the two tables by T' and

`U'(w)=OR_(b:a(b)=1) U(b,w)`.

This is exact existential elimination: for every assignment of all remaining pins, `exists b: T(b,z) AND U(b,w)` equals `T'(z) AND U'(w)`. Other pins shared by the two tables keep their same assigned values, so parallel edges cause no exception. A fixed profile propagates a value; profile 11 takes the union of the neighbor's slices. Each new support has at most as many words as its predecessor. An empty table certifies unsatisfiability.

Store the elimination and its reversal data. Given a satisfying remaining assignment, choose b such that BOTH a(b)=1 and the original U(b,w)=1. Such a bit exists because U'=1; T'=1 then makes T(b,z)=1 as well. Reversing all eliminations yields an actual original assignment.

## Discovery, confluence, and cost

Separability is tested by comparing two explicitly listed slices, treating unlisted entries as zero. Scanning all remaining ports after each of at most M deletions is polynomial in written size; support sizes and word lengths never increase.

On a feasible network, every maximal elimination sequence gives the same labelled residual tables and pin set. A separable axis retains its profile under either a slice or existential union on another axis. When two axes of a table are separable, the table factors as their two profiles times a common support. Thus distinct-axis operations commute, including opposite orientations at a shared table and parallel pins. If both endpoints of the same pin split with profiles a,c, their Boolean inner product is one: otherwise the entire network would be infeasible. Both orientations then leave the same two residual tables. Global feasibility rules out zero tables during these comparisons. Termination and this local diamond prove confluence. An infeasible network may instead terminate with a verified empty table; the feasible-case confluence claim is not needed to justify that report.

Let r be the remaining pin count. The pass computes r before enumeration. Testing all 2^r residual assignments and reversing one accepted assignment costs `2^r poly(written size)` bit work. A capped algorithm can skip a large residual, but a skip does not certify emptiness. No uniqueness, odd parity, random isolation, or count oracle is used.

## A compatible exact-count reduction

For nonnegative integer tables, a nonzero rational-rank-one port has a unique factorization `T_b=a_b T'` with a nonnegative primitive integer profile `(a_0,a_1)` and integer T'. Obtain a from any nonzero column of the two-row flattening. Every other column is proportional; Bezout's identity for the primitive profile makes its multiplier integral. Contract the neighbor to `a_0 U_0+a_1 U_1`. The integer partition function is exactly preserved and supports do not grow.

This has a polynomial bit invoice. With H_T the maximum entry,

`H_T=max(a_0,a_1) H_(T')`, and `H_(U') <= 2 max(a_0,a_1) H_U`.

The product of all table maxima grows by at most two per removed binary pin. Every intermediate entry, profile, and final count therefore has `O(M+sum_T log(1+H_T))` bits. Include any extracted global scalar in this product bound. Gcds, rank tests, sparse contractions, and stored reversal data are polynomial work.

On a positive-count system, rank-one profiles persist under other contractions. Competing steps commute up to positive scalar placement. If both endpoints split, the orientations place their positive scalar inner product on different endpoints. Extracting each table's entrywise gcd into a global scalar makes the normalization canonical. Enumeration gives the exact weighted count; reversing a positive contribution gives a supported original assignment.

For a witness, Boolean support peeling can be stronger. Nonnegative rank one implies separable support; the support of each nonnegative contraction is exactly its existential union. Simulate every numerical elimination on supports, then continue Boolean peeling. Feasible-case confluence gives `r_support <= r_count`. No containment is asserted between either residual and characteristic-two XOR peeling. In particular, the characteristic-two ordering comparison does not automatically apply to this existence-preserving algorithm.

## The actual sufficient arithmetic statement

For odd composite N, let L be its bit length and `Q_N=(log N)^(1/4)(log log N)^(3/4)`. Use the O(L) nonempty dyadic bands `I=[a,b]`, `b<2a`, partitioning `2<=x<=floor(sqrt(N))`, and `J=[ceil(N/b),floor(N/a)] intersect [2,N-1]`. Some box contains a proper factor pair. The [small-residue factor note](small-residue-moments-for-exact-factor-rectangles.md) proves the interval facts; no moment source is assumed here.

Compile each box into a fixed polynomial-size Boolean circuit checking the ranges and exact integer equality `xy=N`. Bounded-fanin gates and wire-equality tables give the two-endpoint network. A wire table has at most two words even at large fanout, and each bounded-fanin gate has constantly many. The required accepting output is fixed. Ordinary deterministic gates provide unique auxiliary values, but witness recovery needs only soundness and a paid decoder from an accepted record to a proper factor pair.

The sufficient hypothesis is:

> A specified polynomial-time compiler has, for every sufficiently large odd composite N, at least one NONEMPTY box whose Boolean support-peeling residual is at most C Q_N for a fixed constant C. Any additional preprocessing is explicitly specified and charged and supplies a paid lift of every returned witness. It must either preserve satisfiability, or the hypothesis must guarantee that the qualifying transformed instance itself is nonempty and has the stated residual bound.

Under this hypothesis compile and peel all boxes, enumerate suitably small residuals, reverse a successful assignment, and verify division. Thresholds 1,2,4,... allow a uniform algorithm without knowing the numerical constant C. The first threshold reaching a qualifying residual is at most twice that residual when it is positive. All failed enumerations are bounded by `exp(O(Q_N)) poly(L)`; a zero residual is handled by table checks and reversal. Large skipped cores and empty boxes are not mistaken for positive certificates.

A more flexible hypothesis can use a predetermined, priced menu of original-variable restrictions. All patterns on at most `ceil(log2 L)` original factor bits have `exp(O((log L)^2))` total size, negligible at the quarter scale. Recompile or propagate each restriction explicitly. It suffices that some member, after all specified preprocessing, is NONEMPTY and has a small support residual; it need not isolate a unique witness. Every attempted member, including empty and large-core members, is charged. Neither existence of such a member nor preservation of a small residual under restriction is inferred.

Strip powers of two and use polynomial-time primality testing before searching for a proper factor. Recursively split verified factors; there are O(log N) nodes counted with multiplicity, and their quarter scales do not exceed that of N. Handle finitely many small inputs directly. Thus the stated structural hypothesis would prove complete all-input classical `L_N[1/4,O(1)]` factorization.

## Scope

The finite theorem pays discovery, propagation, even multiplicities, enumeration, and physical witness recovery. Raw essential gate tables and unpinned copy wires with at least two occurrences have no free axis. Merely changing a wire to a fixed singleton does not start free-only parity peeling. The support pass here actually propagates the fixed profile into its neighboring tables, so its post-reduction parameter is different and target-dependent.

No `r=O(Q_N)` estimate for the multiplication/range compiler is proved. A large core is not a lower bound on every algorithm for the same witness. This isolates a sufficient arithmetic theorem and removes unnecessary parity and counting requirements; it does not replace the quarter target with a finite-model result.

The support/count distinction arose in the Socratic exchange after the companion's [binary pin-order theorem](../choosing-binary-pin-orders-by-parity-peeling.md). Proofs here are algebraic; no arithmetic target runs, factoring fixtures, or git changes were used.
