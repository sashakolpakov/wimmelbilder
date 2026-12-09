# Square products in bounded-density integer pools

This estimate concerns raw integer proposals whose conditional laws are dominated by a uniform integer interval of comparable scale. The analysis allows arbitrary adaptive selection from the resulting pool and arbitrary cancellation of large primes. Factoring the supplied rows and checking proposed dependencies may be free in this model. The bound still accounts for the probability of a dependency in the pool.

## The finite pool bound

Let \(X\ge B\ge2\), \(L=\log X\), \(b=\log B\), and \(u=L/b\ge2\). Assume \(b\ge4\log u\). At at most \(m\) reached positions, let \(Z_i\) be a positive integer at most \(X\). Its conditional probability of equaling any given integer, after every reached history before that draw, is at most \(\kappa/X\). The history includes all previous rows and may include their full factorizations. No independence of the draws is assumed.

Let \(\mathcal S\) be a fixed finite set of public exceptional primes above \(B\). Project the valuation parity of each row onto primes greater than \(B\) outside \(\mathcal S\). Put \(\sigma=1-(\log u)/b\). The probability that a nonempty collection of distinct row indices has zero total projected parity is at most
\[
 m\kappa\exp\!\left(-u\log u+O\bigl(u+\log(2+b)\bigr)+|\mathcal S|B^{-\sigma}\right)
 \; + \; \binom m2\frac{\kappa u}{B}.
\]
Here the constant in the \(O\) term is absolute. In particular the same bound applies to an exact square product. The projected event permits arbitrary valuations at all omitted primes.

For a positive integer \(z\), write \(P(z)\) for the primes in the projection where \(z\) has odd valuation. If each row has \(P(Z_i)\ne\varnothing\) and these sets are pairwise disjoint, every nonempty selected collection has nonzero projected parity. Hence the event in question requires a row with \(P(Z_i)=\varnothing\) or an overlap between two rows. This argument applies to the entire capped pool regardless of how a subset is selected after seeing it.

For a prime \(p\) specified by the history before row \(j\), the conditional probability that \(p\mid Z_j\) is at most \((\kappa/X)\lfloor X/p\rfloor\le\kappa/p\). An earlier row has at most \(u\) primes larger than \(B\) in its support. Given its observed value, union over those primes and then over all earlier and later positions gives the second term. Unreached positions contribute zero. The bound uses divisibility in the later row, which is sufficient to upper bound an overlap of odd valuations.

## Counting rows with empty projected support

Let \(A(X,B,\mathcal S)\) count the positive integers \(z\le X\) with \(P(z)=\varnothing\). For such a row, primes at most \(B\) and primes in \(\mathcal S\) have unrestricted valuations. Every other prime has even valuation. Rankin's inequality and unique prime factorization give
\[
A(X,B,\mathcal S)
\le X^\sigma
      \prod_{p\le B}(1-p^{-\sigma})^{-1}
      \prod_{p>B}(1-p^{-2\sigma})^{-1}
      \prod_{p\in\mathcal S}(1+p^{-\sigma}).
\]
In the last product, allowing an odd valuation changes the even-valuation series at that prime by the factor \((1-p^{-2\sigma})/(1-p^{-\sigma})=1+p^{-\sigma}\). Since \(\sigma\ge3/4\), the middle product is bounded by the constant \(\zeta(3/2)\), and the logarithm of the last product is at most \(|\mathcal S| B^{-\sigma}\).

The logarithm of the first product is \(\sum_{p\le B}p^{-\sigma}+O(1)\), with constant error uniform for \(\sigma\ge3/4\). Put \(a=1-\sigma\) and use Chebyshev's \(\pi(t)=O(t/\log t)\) with partial summation. The resulting prime sum is
\[
 O\!\left(\frac{e^{ab}}{b}+\int_{\log 2}^{b}\frac{e^{av}}v\,dv\right)
 =O\bigl(u+\log(2+b)\bigr).
\]
For the second equality, integrate the constant term separately and integrate the remaining positive exponential series term by term. The contribution of the remaining terms is at most \(\sum_{k\ge1}(ab)^k/(k\,k!)\le e^{ab}-1=u-1\). Since \(X^{\sigma-1}=\exp(-u\log u)\), this proves the asserted ambient count. The conditional point-mass bound multiplies its normalized value by at most \(\kappa\) at each reached position. Union over the \(m\) positions proves the first term.

## The quarter-budget regime

For a factoring input of bit length \(n\), write \(Q_n=n^{1/4}(\log(n+2))^{3/4}\). Suppose \(m,\kappa\), and the cardinality of a fixed public set of exceptional primes are at most \(\exp(O(Q_n))\), while \(\log X\) is polynomially bounded in \(n\) and
\[
\frac{\log X}{\sqrt{n\log n}}\longrightarrow\infty.
\]
For any desired fixed \(A>0\), choose the analysis cutoff \(B=\lceil\exp(CQ_n)\rceil\), with \(C\) sufficiently large, and project outside this cutoff and the same fixed set of exceptional primes. The event of an exact nonempty square product implies the projected event for every such choice. Here \(\sigma=1-o(1)\), and \(u\log u/Q_n\to\infty\). Thus the empty-support term is \(\exp(-\omega(Q_n))\) for each fixed sufficiently large \(C\). The overlap term is bounded by \(\exp(-A Q_n)\) for large \(n\) by taking \(C\) larger than the constants in the row and density caps plus \(A\). Since the event of an exact square product is independent of the analysis cutoff, its probability is \(\exp(-\omega(Q_n))\) in this regime. No restriction on the factor base chosen for the actual computation is needed.

A uniform draw from a supplied arithmetic progression of step \(q\) in an interval of real length \(H\ge2q\) within \([1,X]\) has at least \(H/(2q)\) possible values. Hence it obeys the envelope with \(\kappa=2Xq/H\). This remains true with history-dependent progression choices if these bounds hold at every reached draw. Conditioning on additional predicates may multiply \(\kappa\) by the reciprocal conditional acceptance probability. That probability needs its own bound to apply the theorem to the new law.

## How much concentration is necessary

The same bound quantifies a required change of law without assuming an envelope for the whole process. At each reached history before drawing row \(j\), let
\[
 \kappa_j=X\max_z\Pr(Z_j=z\mid\text{that history}).
\]
For any \(K\ge1\), stop the reference process before taking its first row with \(\kappa_j>K\). This is a stopping operation in the proof. The stopped process meets the fixed envelope, and it coincides with the original process on every history with no such stop. Consequently the original probability of an exact nonempty square product is bounded by \(\Pr(\text{reach some }\kappa_j>K)\) plus the finite bound with \(\kappa=K\).

Retain the quarter row cap, exceptional-prime cap and size assumptions, and set \(T=\sqrt{L\log L}\). Then \(T/Q_n\to\infty\). Choose \(B=\lceil e^T\rceil\) purely as an analysis cutoff and \(K=e^{T/4}\). Now \(u\log u=(1/2+o(1))T\), the other terms in its exponential are \(o(T)\), and the overlap bound is \(\exp(-(3/4+o(1))T)\). The resulting inequality is
\[
 \Pr(\text{nonempty square product})
 \le \Pr\!\left(\text{reach a history with }\kappa_j>e^{T/4}\right)+e^{-T/8}
\]
for all sufficiently large \(n\). In particular a quarter-scale success probability for this square-product event needs at least a comparable probability of reaching histories where the conditional law has a point mass greater than \(e^{T/4}/X\). A very rare history with a concentrated law cannot by itself account for that success bound.

The conclusion applies to the stated envelope and square-product model. The [retained algebraic value law](../wimmelbilder/notes/algebraic-value-acquisition-scale.md) does not provide this envelope for arbitrary histories in a fixed field. Deliberately forcing a shared prime or planting a smooth value can violate it. A factor found by a different exit does not require a square product of this pool. The result rules out rescuing broadly distributed large values solely by permitting more large-prime columns and allowing cancellation across quarter-many rows. It leaves the needed arithmetic acquisition or concentration estimate open.
