# Exponent differences in sparse sums of several random powers

Suppose evaluating a short sum of monomials in several independent random units and taking a gcd frequently produces a factor. The integer vectors of exponents give an alternative construction of an explicit multiple of a local group order. Conversely, on balanced semiprimes a family of sparse sums with coefficients and exponents from either of two previously counted arithmetic programs has low success probability. Both assertions use the same finite-group estimate.

## A root bound on a product of cyclic groups

Let \(G\) be a cyclic group of order \(h\) embedded in the multiplicative group of a field. Take independent uniform \(g_1,\ldots,g_r\in G\). Fix nonzero field coefficients \(c_i\) and distinct integer vectors \(e_i\in\mathbb Z^r\), \(1\le i\le t\), \(t\ge2\). Set

\[
 f(g)=\sum_{i=1}^t c_i\prod_{a=1}^r g_a^{e_{ia}},\qquad
 d_{ij}=\gcd_a|e_{ia}-e_{ja}|>0,\qquad
 L_{ij}=\frac{h}{\gcd(h,d_{ij})}.
\]

For every integer \(B\ge1\) the root probability \(\rho=\Pr[f(g)=0]\) satisfies

\[
 \sum_{i<j}\frac1{L_{ij}}<B^{-(t-1)}
 \quad\Longrightarrow\quad \rho\le 2/B. \tag{1}
\]

The corresponding one-variable argument shortens powers modulo \(h\) while keeping them distinct. Here the exponent differences can point in different directions in \(\mathbb Z^r\). [Earlier cyclic argument](semiprime-class-masks/shared-point-torus-relations.md#sparse-identities-and-a-local-inverse-bound) · [Kelley, degree reduction for sparse univariate polynomials, §4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/0B4BB0B58AF86C34B8D12395335A3958/S1461157016000334a.pdf#page=6)

Draw independent uniform \(v,w\in(\mathbb Z/h)^r\). Map each \(v\) to the least nonnegative representatives of \((e_i-e_1)\cdot v\bmod h\) for \(i=2,\ldots,t\). Partition each coordinate interval \([0,h)\) into \(B\) equal half-open intervals. The two images land in the same box with probability at least \(B^{-(t-1)}\), by Cauchy–Schwarz on the box probabilities. For \(u=v-w\), a pair \(i,j\) has equal projected powers exactly when \((e_i-e_j)\cdot u=0\bmod h\). The dot product is uniform in an additive subgroup of size \(L_{ij}\), so the probability of any equality is at most \(\sum_{i<j}1/L_{ij}\).

The strict hypothesis of (1) gives one \(u\) for which all projected powers are distinct and every \((e_i-e_1)\cdot u\) has an integer representative of absolute value less than \(h/B\). Fix any offset \(y\in G^r\) and substitute \(g_a=y_a X^{u_a}\) with a scalar \(X\in G\). Removing a common monomial and shifting these representatives by their minimum gives a nonzero ordinary polynomial in \(X\) of degree less than \(2h/B\). Indeed the projected exponents are distinct and each coefficient \(c_i \prod_a y_a^{e_{ia}}\) is nonzero. Its zero fraction on \(G\) is at most \(2/B\). With independent uniform \(X\) and \(y\), conditioning on \(X\) shows that the tuple \(g\) is uniform on \(G^r\). This proves (1) for any \(h\) without computing \(u\).

Two consequences will be used. If \(\rho>2/B\), some \(L_{ij}\le\binom t2 B^{t-1}\). If every \(L_{ij}>Y\), then \(\rho\le C Y^{-1/(t-1)}\) with an absolute \(C\). For the latter take \(B=\lfloor(Y/\binom t2)^{1/(t-1)}\rfloor\) when the expression inside the floor is at least two. The strict hypothesis in (1) follows from \(L_{ij}>Y\), and \(\bigl(\binom{t}{2}\bigr)^{1/(t-1)}\le2\). Otherwise the trivial bound one suffices, for example with \(C=8\).

## Converting a frequent proper gcd into a local multiple

Let \(N\) be an odd composite, \(n=\operatorname{bitlen}N\). For this fixed \(N\) acquire a list of at most \(J\) sums with written integer coefficients and exponent vectors, each of width at most \(t\). All sums are evaluated on a tuple of independent uniform units modulo \(N\). The list must be fixed independently of that tuple, though its members can reuse the same bases and the choice of which members to test can depend on their readings. Assume a known lower bound \(\delta>0\) on the probability of a proper gcd for at least one list member. List acquisition, including all unsuccessful attempts, is a separate cost.

Merge identical exponent vectors in each sum by adding coefficients. Take the gcd of each merged coefficient with \(N\). Any proper gcd already gives a factor. Remove coefficients zero modulo \(N\), so every surviving coefficient is a unit. Empty sums and one-term sums give gcd \(N\) and \(1\), respectively. The proper-gcd promise on the remaining sums implies that one of them vanishes modulo some prime \(p\mid N\) with probability at least \(\delta/(Jn)\). This uses only a union bound over the list and the distinct prime divisors. Uniform units reduce to a uniform local tuple also for nonsquarefree \(N\).

Take \(B=\lceil 4Jn/\delta\rceil\), \(K=\binom t2 B^{t-1}\), with \(t\ge2\). Applied in \(G=\mathbb F_p^\times\), (1) gives a pair from the written list for which \(L_{ij}\le K\). Compute

\[
 V=\prod_{\text{sums}}\prod_{i<j}d_{ij},\qquad M=V\,K! .
\]

For that pair \((p-1)/\gcd(p-1,d_{ij})\) divides \(K!\), while \(\gcd(p-1,d_{ij})\) divides \(V\). Thus \(p-1\mid M\). The group direction, prime and successful term pair need never be identified. Forming \(M\) takes polynomial bit work in \(K\) and in the actual written lists of coefficients and exponent coordinates, including construction of all pair differences. The factorial argument is charged numerically. The usual modular squaring and gcd scan with \(M\) has bounded expected repetitions after a perfect-power check. In particular the construction retains the quarter index when list acquisition and written sizes fit \(\exp(O(Q_N))\) and \(t\log(2Jn/\delta)=O(Q_N)\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). [Local-multiple extraction and its bit cost](local-order-multiples-and-polynomial-exponent-coverage.md#converting-a-hit-probability-into-a-divisibility-guarantee)

## Testing actual arithmetic sources on balanced semiprimes

Now take \(N=pq\) with distinct primes in \([R,2R)\), \(R=2^n\), and put \(L=\log R\), \(s=\sqrt{L\log L/2}\), \(Y=e^s\). Allow rational expressions for the integer coefficient and exponent readings of each proposed sum, using either \(N,\lceil2\sqrt N\rceil\) or the \(k=O(Q_N)\) equal-width limbs of \(N\). Take a fixed family of at most \(J\) sums, including all possibilities for any transcript-dependent selections. Its degree and coefficient-height budgets are precisely those of the short arithmetic transcript count below, measured **after** the following operations.

Within each sum merge rationally identical exponent vectors and add their coefficients. Discard formally zero coefficients. For each remaining distinct term pair include the numerator of one formally nonzero coordinate difference in the exponent catalog. Include the post-merge integer coefficients in the direct gcd catalog. A sum is used only where its arithmetic is defined and its prescribed readings are integers. Count numerical zeros of the selected difference numerators as exceptional. Different powers of a common sampled unit can also be represented by one exponent coordinate.

Assume the resulting catalog aggregates satisfy \(d+A_0\le\exp(O(Q_N))\) in the notation of the [short arithmetic transcript count](short-arithmetic-transcripts-for-exponents-and-gcd-tests.md). Outside at most an \(\exp(-(1-o(1))s)\) fraction of pairs, both of the following statements hold. For each \(r_0=p,q\), some \(\ell>Y\) divides \(r_0-1\) and misses every difference numerator. Every integer difference whose numerator is missed by \(\ell\) is also nonzero modulo \(\ell\). Thus \(L_{ij}>Y\) in the local group at \(r_0\) for all the term pairs, by the definition of \(d_{ij}\). Also, the post-merge coefficients have identical zero supports at \(p\) and \(q\) by the direct gcd bound. The latter exception, of size at most \(\exp(O(Q_N)-L/k)\) on limbs or \(\exp(O(Q_N))/R\) on the rounded interface, is smaller than the stated fraction.

For each fixed remaining semiprime and a jointly uniform tuple of bases, a sum with at least two effective terms has local zero probability \(O(Y^{-1/(t-1)})\) at each prime by (1). Zero effective terms at both primes give gcd \(N\) and a sole surviving term gives gcd \(1\). Therefore the probability of a proper gcd on any of the sums is at most

\[
 \min\{1,\ C' J \exp(-s/(t-1))\},\qquad t\ge2 .
\]

All sums can share the same random bases. Their joint law within a single tuple matters. For example, equal bases can cause two different formal monomials to cancel identically. A base-dependent choice among the counted list is covered by the union bound. When \(\log(2+J)=O(Q_N)\) and \(t=o(s/Q_N)\), the probability bound for each nonexceptional semiprime is \(\exp(-\omega(Q_N))\). The same conclusion holds after a further \(\exp(O(Q_N))\) prebounded attempts with the required base marginals. More general arithmetic-dependent coefficients or bases, and dense sums represented by a separate computation, have other acquisition and coverage questions.

There is a useful distinction when selecting a support from a fixed dictionary of exponent vectors. Charge one difference numerator for every pair of distinct dictionary vectors up front. On a semiprime passing that test, any \(t\)-term support and coefficients chosen **before** drawing fresh bases obey the same per-sum bound \(C'Y^{-1/(t-1)}\), conditional on the choice, provided the merged coefficients have the same zero support at both primes. The latter condition can be checked by taking their gcds with \(N\), with any proper coefficient gcd returned separately. Averaging over a randomized support selector costs no factor for the number of available supports. Thus a sketch can assist the search for a sparse vector in a fixed dictionary while the order of the exponent differences still controls its chance of exposing a factor on an independent modular evaluation. This statement concerns that specific use of the sketch. [Sparse recursive tensor JL and its original lattice readout](../morerumor/research-audits/global-unconditional-audit-2026-12-06/SPARSE_RECURSIVE_TENSOR_JL.md)
