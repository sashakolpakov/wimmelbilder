# Prescribing mutual Legendre symbols while holding the input records fixed

Given two supplied unit records, one can lift each to a factored integer with its requested binary prefix and suffix and prescribe either sign of the Legendre symbol \((W_2/W_1)\) between the two fresh prime factors. This takes \(O(F)\) expected prime proposals in total, where \(F\) is the chosen bit scale. There is also a simultaneous construction for a simple graph. In a clique on \(k\) records with \(k=O((\log N)^{1/4}(\log\log N)^{3/4})\), it realizes any specified pattern on the \(\binom{k}{2}\) oriented pairs within expected quarter-scale work, under the good-table and written-size assumptions below.

## One pair of prime readings

Fix an odd semiprime \(N\) with distinct prime factors, a good two-tag table, and a realized bank of the two labeled pivot primes from the held-record construction. Fix a dyadic modulus \(M=2^b\), \(b\ge3\), write \(Q=NM\), and let \(B\) bound the pivots' bit lengths. Hold the supplied units \(x_i\bmod N\) fixed. They may coincide, be correlated, or have been chosen after seeing the bank. For each vertex specify an odd suffix modulo \(M\) and a prefix of length at most \(g\) after the leading one, before generating its prime candidates. The results below condition on all these data. In particular, if the supplied records have a joint law, the bounds are uniform over its realizations. [Held-record construction and conditional cost](prime-readings-that-preserve-the-original-record.md)

Use independent calls at a common bit scale \(F\), with
\[
 F\ \ge\ 4(B+1)+C\bigl(\lceil\log_2(2QH)\rceil+g+1\bigr)^3
\]
for the preceding construction's candidate bound \(H\ge N\) and sufficiently large absolute \(C\). A returned vertex record is \(Z_i=(c_i,W_i)\), where \(c_i\) is 1 or a pivot and \(W_i\) is the fresh prime. The integer \(c_iW_i\) lies in the requested prefix interval, has the requested suffix, and equals \(x_i\bmod N\). For any supplied quadratic label \(\chi(x_i)\), one has \(\chi(W_i)=\chi(x_i)\chi(c_i)\). Neither this identity nor the pair construction supplies a missing label at \(x_i\).

Put \(X=2^{F+1}\). Every returned prime is at most \(X\). Uniformly over the held data and every odd prime \(w\), its probability in one completed call satisfies
\[
 \Pr(W_i=w)\le \kappa,\qquad \kappa=C_0 FQ\,2^{g+B-F}.
 \tag{1}
\]
Indeed, for any proposed \(c_i\), the progression from which the prime candidate is drawn has length in integers at least \(2^{F-g}/(c_i Q)-1\). Its reciprocal is \(O(Q2^{g+B-F})\). Average this bound over the pivot choice and divide by the per-trial success probability, which is \(\gg 1/F\) for every supplied unit. This argument includes the bias in the accepted pivot. It requires no lower bound on the success of each separate pivot.

On an edge directed from \(i\) to \(j\), read \(S_{ij}=(W_j/W_i)\). This symbol is zero when the two actual primes coincide. For independent vertex records, that event has probability at most \(\kappa\). For any functions \(|u(Z_i)|,|v(Z_j)|\le1\) and fixed \(\eta>0\),
\[
 \big|\mathbb E\,u(Z_i)v(Z_j) S_{ij}\big|
 \le C_\eta X^{1/2+\eta}\kappa .
 \tag{2}
\]
To prove (2), aggregate the weighted masses over each possible value of its prime. The two coefficient arrays have squared \(\ell^2\) norms at most \(\kappa\), by (1) and their \(\ell^1\) norms at most one. Their supports are odd and squarefree. Apply Heath-Brown's quadratic large sieve to the inner character sum with both ranges bounded by \(X\), then apply Cauchy–Schwarz to the outer coefficient array. The earlier mixed-Pell argument used this same inequality for uniform draws from dense disjoint prime sets. Here the coefficient arrays incorporate the actual pivot and prime laws, and their supports may overlap. [Heath-Brown, Theorem 1, p. 237](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=3) · [Earlier prime-set estimate](pointwise-polynomial-conductor-mixed-pell-fields.md)

For \(s=+1,-1\), define \(A_{ij}^s=1_{\{S_{ij}=s\}}\). The identity \(2A_{ij}^s=1+sS_{ij}-1_{\{W_i=W_j\}}\) gives
\[
 \left|\mathbb E\,u(Z_i)v(Z_j)(A_{ij}^s-1/2)\right|\le\epsilon,\qquad
 \epsilon=(C_\eta X^{1/2+\eta}\kappa+\kappa)/2.
 \tag{3}
\]
With \(\eta=1/16\), increasing the absolute lower bound on \(F\) gives \(\epsilon\le2^{-F/8}\). Indeed \(B\le F/4\), while \(g+\log_2 Q+\log_2 F=O(F^{1/3}+\log F)\). Either sign occurs with probability at least \(1/2-\epsilon\). Retry the two independent completed calls on the same pair of input records until the requested sign occurs. The expected number of pairs is bounded, and the expected number of raw proposals is \(O(F)\), including discarded pairs. The input units and any original labels persist through every retry. The new sign concerns the two public primes. Equation (2) also bounds its correlation after applying arbitrary separate bounded weights to the two lifted records.

## Reading all edges of an independent sample

Order \(m\) vertices, and direct every edge of a fixed simple graph from its earlier endpoint to its later one. Let \(d\) bound the number of predecessors adjacent to any vertex. Initially take just one independent lift per vertex. Write the transcript in vertex order, grouping together the signs into each new vertex. The comparison law assigns independent fair signs to all edges and probability zero to the symbol zero.

Consider a vertex with \(j\le d\) neighbors among its predecessors. Fix a requested \(j\)-tuple \(s\) of signs. Given the \(j\) predecessor records \(z\), let \(p_s(z)\) be the probability over the new independent vertex record that all \(j\) signs match. For \(j\ge1\),
\[
 \left|\mathbb E p_s-2^{-j}\right|\le j\epsilon,\qquad
 \left|\mathbb E p_s^2-2^{-2j}\right|\le 2j\epsilon,\qquad
 \mathbb E(p_s-2^{-j})^2\le4j\epsilon .
 \tag{4}
\]
For the first estimate take the product of the edge indicators of the star on these vertices. Replace its factors successively by \(1/2\). For the edge being replaced, condition on every vertex except its two endpoints. Each remaining factor then depends on at most one of these endpoints, by simplicity. The product of these factors is a bounded function of the first endpoint times a bounded function of the second. Equation (3) bounds the error of each replacement. For the second estimate use two independent copies of the new vertex with the same predecessors. The resulting simple bipartite graph has \(2j\) edges. The same replacements give the bound. Expanding the square proves the last inequality. For \(j=0\), the empty pattern has probability one.

The probability of at least one zero among a vertex's \(j\) incoming edges, averaged over the predecessors, is at most \(j\kappa\). For its \(2^j\) nonzero sign patterns apply Cauchy–Schwarz to (4). The expected total variation distance of this conditional sign law from \(j\) independent fair signs is at most \(\tfrac12(j\kappa+2^j\sqrt{4j\epsilon})\). Conditioning only on the earlier observed signs can only reduce the expected distance, by convexity. Successively replacing conditional laws, or coupling at each vertex, therefore gives the bound for the whole transcript
\[
 d_{\rm TV}\ \le\ \frac m2\left(d\kappa+2^d\sqrt{4d\epsilon}\right).
 \tag{5}
\]
The comparison is about the observed edge signs. It makes no assertion of independence after revealing both primes of an edge.

## Constructing a prescribed graph

For \(0<\delta\le1/2\), let
\[
 h=\left\lceil100\,2^d\bigl(d+\log(m/\delta)+2\bigr)^2\right\rceil
\]
where \(\log\) is natural. Generate \(h\) independent lifted records at each vertex, independently across all vertices, while holding the original inputs and pivot bank fixed. At each vertex choose the first candidate whose signs to the already chosen predecessor candidates match the requested pattern. A vertex with no predecessors uses its first candidate.

For a fixed choice of one candidate index at each of \(j\ge1\) predecessors, those \(j\) candidate records have independent laws. For a fixed sign pattern, (4) gives
\[
 \Pr\{p_s<2^{-j-1}\}\le 16j\,4^j\epsilon .
\]
Conditional on all predecessor records with \(p_s\ge2^{-j-1}\), the probability that all \(h\) independent candidates at the new vertex miss the pattern is at most \(\exp(-h/2^{j+1})\). A union bound over vertices, candidate index choices, and sign patterns bounds the probability of any such failure by
\[
 m(2h)^d
 \left(16d\,4^d\epsilon+\exp(-h/2^{d+1})\right).
 \tag{6}
\]
The factor \(2^d\) in the union bound covers all sign requests on the same bank. This uniform event justifies the greedy choices even though they depend on earlier candidates. Every edge is between distinct selected primes, since its requested value is nonzero. Nonadjacent vertices may have equal primes.

For \(d\ge1\), choose \(F\) large enough also to ensure
\[
 16m d(8h)^d\,2^{-F/8}\le\delta/2 .
\]
The second term of (6) is at most \(\delta/2\) for the stated \(h\). In detail, with \(s=d+\log(m/\delta)+2\) one has \(h/2^{d+1}\ge50s^2\), \(\log h\le 5+d+2\log s\le6s\), and \(\log(2m/\delta)+d\log(2h)\le 9s^2\). These estimates also show that the extra number of bits required in \(F\) is \(O(\log(m(d+1)/\delta)+d\log(8h))\). When \(d=0\) the algorithm succeeds on its first bank.

Only the greedy search is executed. It uses at most \(mhd\) evaluations of the publicly computable symbols per bank. The proof counts all \((2h)^d\) choices without enumerating them. Candidate generation uses \(O(mhF)\) expected raw prime proposals, with polynomial bit cost per proposal and per symbol evaluation. On a failure repeat with fresh candidate banks, retaining the *same* held records and pivot bank. Each new bank succeeds with probability at least \(1-\delta\) conditional on those data, so total expected cost is at most the per-bank expected cost divided by \(1-\delta\). The distribution of the original inputs is preserved exactly. In a source that first returns either a verified factor or a unit record, carry the original factor exit through immediately and apply the construction only on the unit, good-table branch. This step gives no lower bound on any further factor exit. If a separate scheduler caps good-table attempts on unrecognized tables, its truncations must still be charged as failures.

For example, put \(q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) for sufficiently large \(N\). With \(m=\exp(O(q_N))\), \(d=O(q_N)\), fixed confidence, and \(B,b,g,\log H\) polynomial in \(\log N\), one has \(h=\exp(O(q_N))\) and \(d\log h=O(q_N^2)\). A common \(F\) polynomial in \(\log N\) satisfies both cost requirements. Thus the full generation, symbol checks and retries cost \(\exp(O(q_N))\) expected bit work on the stated branch. Taking a clique of \(k=O(q_N)\) vertices yields \(\binom{k}{2}\) prescribed public signs on a collection of \(k\) distinct fresh primes. The order fixes which way each symbol is read, and quadratic reciprocity determines the reverse symbols. Prescribing the graph retains the individual input labels and supplies the specified mutual symbols. A fresh hidden label at an arbitrary supplied unit remains a separate evaluation problem.
