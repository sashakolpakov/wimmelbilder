# Adaptive clusters of periodic counts on one Menon trajectory

Let \(n=pq\) for unknown distinct odd primes \(p<q\), with a fixed promise \(q\le R p\). Choose one of the two proper Menon grids fairly and retain it. Its symbolic role \(v\in\{p,q\}\) gives a Bernoulli success rate \(\alpha=1/(v-1)\). Let \(C_t\) count successes in the first \(t\) trials of **one** sequence of independent Bernoulli trials at this rate. For a binary upper time \(N\ge1\), the following sampler answers adaptive queries \(C_t\bmod M\), \(0\le t\le N\), in any order satisfying the separation condition below. It includes repeated queries and queries before or between previously reported times. [Single-grid count laws and periodic mixing](periodic-zero-counts-on-a-semiprime-menon-grid.md)

Put \(\Lambda=\lceil\log_2(2n(N+1))\rceil\). Each regular cluster has a fixed master modulus \(M_i\ge2\). Its queries may request any divisor of \(M_i\). Include an initial cluster containing the fixed point \(C_0=0\); in this cluster one can report the full count. After every insertion, the queried time ranges of distinct clusters must be disjoint. In chronological order, the gap from the preceding cluster's latest queried time to regular cluster \(i\)'s earliest queried time must be at least
\[
                    H_i=64 M_i^2\lceil\sqrt{Rn}\rceil\,\Lambda .       \tag{1}
\]
There is no prescribed order of first visits. A caller may, for example, use fixed windows separated by these distances, or check the condition on the enlarged queried ranges before each call. The first query in each regular cluster fixes its master for the batch. The bound involves the incoming cluster's modulus alone.

Let \(h\) bound the number of calls and \(D\) bound the total lengths by which calls extend an already active cluster on either side, over all allowed histories. First visits to regular clusters contribute zero to \(D\). With \(R\) fixed, the expected bit work is at most
\[
      \operatorname{poly}(h,\Lambda,\text{written query lengths})\,
              \left(1+\min\{n^{1/4},D/n^{1/4}\}\right).                \tag{2}
\]
Thus intervals of length up to \(n^{1/4}\operatorname{poly}(\Lambda)\) inside a polynomial number of well-separated windows admit polynomial expected work, even at numerically large horizons. Interior queries subdividing an already exposed gap incur no extension cost. The output is a joint law on a shared path and grid.

## Records and their likelihood

Choose the smaller or larger role once at initialization, without learning its prime value. All comparisons in this proof condition on that fixed role. Keep the residue modulo \(M_i\) at the **first queried time** of each regular cluster as an internal anchor, even when the caller requests a smaller modulus. Store the full increment counts on all gaps between consecutive queried times within each cluster. These data determine the count modulo \(M_i\) at every queried time in that cluster. The initial cluster has its deterministic anchor at time zero. Retain the same augmented records whether a draw uses the ordinary or the rare branch below.

For comparison, give each regular cluster an independent uniform anchor modulo its master and use genuine Bernoulli increments inside the cluster. Equivalently give the earliest queried time a uniform residue independent of all its local gap counts. Moving that residue to the fixed first-visit anchor adds a deterministic sum once those counts are specified. Uniformity therefore gives the same record probabilities regardless of query order. The initial cluster uses the original Bernoulli process from zero.

For a record \(A\) with \(k\) regular clusters, let \(P(A)\) and \(P_0(A)\) be its native and comparison probabilities. Then
\[
               (1-\epsilon)^k P_0(A)\le P(A)\le(1+\epsilon)^k P_0(A),
                \qquad \epsilon=2^{-64\Lambda}.                       \tag{3}
\]
To see this, order the exposed times chronologically. Within a cluster, the full gap counts have their ordinary binomial masses. At its earliest time a regular cluster requires one specific residue: subtract the specified increments preceding the first-visit anchor from that anchor. Conditional on any full previous count at the end of the preceding cluster, the independent incoming increment of length \(u\ge H_i\) has variance \(u\alpha(1-\alpha)\ge u/(2q)\ge32M_i^2\Lambda\). Its residue at every site has probability in \([(1-\epsilon)/M_i,(1+\epsilon)/M_i]\) by the finite Fourier bound in the single-grid source. This estimate is uniform in the previous full count. Subsequent internal gap masses multiply unchanged. Integrating over unobserved previous counts at each incoming gap proves (3). For adaptive choices, fix the caller's random tape. For every compatible history the constraints on the path are exactly those of its queried record. No observation is inserted between adjacent recorded times when evaluating that record's likelihood.

A new query either is already determined or adds one internal datum \(y\): a new anchor, a left or right extension count, or the left subcount of a previously recorded gap. In the last case the old total determines the right subcount. Each extended record projects deterministically to the old one. Writing \(P(y\mid A)\), \(P_0(y\mid A)\) for its predictive laws, division of (3) at the two records gives
\[
  P(y\mid A)\ \ge\ (1-\epsilon)^{2k+1}P_0(y\mid A)
              \ \ge\ (1-\rho)P_0(y\mid A),\qquad \rho=2^{-32\Lambda}.  \tag{4}
\]
Here \(1/(1+\epsilon)\ge1-\epsilon\), \(k\le N\), and \((2k+1)\epsilon\le\rho\). The inequality holds at every history of positive probability, including histories with rare success counts. It permits one exact conditional correction at each call.

## The comparison transition

With probability \(1-\rho\) draw from \(P_0(\cdot\mid A)\). A new regular cluster needs one Haar residue. A point inserted between two previously exposed times of one cluster needs a hypergeometric subcount: conditional on \(t\) successes in a gap of length \(s\), the left \(u\) slots contain \(j\) successes with mass \(\binom uj\binom{s-u}{t-j}/\binom st\). A binary search using successive mass ratios finds a mode. The monotone dyadic shells and log-factorials in the [binary-size count sampler](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) sample this normalized unimodal law in polynomial expected bit work. The two counts replace their parent.

For a boundary extension of length \(d>0\), \(P_0(\cdot\mid A)\) needs a full \(\operatorname{Bin}(d,\alpha)\) increment. This is also true on the left: conditional on any earlier increments, the first-visit anchor of a regular cluster remains uniform. The extended site's residue is obtained by subtracting the new count from the old left residue. On a right extension one adds the count. Let \(s=\max(1,\lfloor\sqrt{n/R}\rfloor-1)\), so \(s\le p-1\) and \(\alpha s\le1\). When \(d<s\), open a gate of probability \(d/s\). On a closed gate use zero. On an open gate factor \(n\), draw \(W=1+\operatorname{Bin}(d-1,\alpha)\), and keep \(W\) with probability \(\alpha s/W\), otherwise using zero. For \(j>0\) the output mass is \(d\alpha\Pr(W=j)/j=\Pr(\operatorname{Bin}(d,\alpha)=j)\). This prices even a positive increment so rare that direct conditioning on it would be expensive. For \(d\ge s\) factor and draw the ordinary binomial directly. Cache verified factors; once available they permit direct comparison increments thereafter. A repeated time only needs its recorded value.

A deterministic factorial-block search through \(\sqrt n\) costs \(O(n^{1/4}\operatorname{poly}(\Lambda))\) bit operations and factors this semiprime. Each boundary extension before the first such search calls it with probability at most \(\min(1,d/s)\) given the history. Since the sum of extension lengths is at most \(D\), the chance of a search by this route is at most \(\min(1,D/s)\), by taking expectations of the conditional bounds. For fixed \(R\) this gives the additional cost in (2). [Factorial-block search over a composite ring](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## Exact correction at a specified history

With the remaining probability \(\rho\), factor \(n\) if necessary and draw using the weights
\[
                 P(y\mid A)-(1-\rho)P_0(y\mid A),
\]
whose sum is \(\rho\) and which are nonnegative by (4). To compute the native probabilities with a known grid of size \(B=v-1\), order the distinct query times up to the last one, inserting time 0. Start with weight one at count zero. On a gap of length \(u\), the transition from count \(x\) to \(x+j\) multiplies the integer weight by \(\binom uj(B-1)^{u-j}\). For a specified internal gap count retain only that increment. Test each stored anchor congruence at its own time. Sum the terminal weights. Dividing by \(B^{t_{\max}}\) gives the exact record probability. Run this computation for the old record and for every candidate extended record, taking their probability ratios with the appropriate powers of \(B\) if the last time changed. The comparison probabilities are uniform, binomial or hypergeometric as above. Sample the integer categorical table after clearing denominators.

There are at most \(N+1\) times and count states and at most \(N+1\) candidates per new datum: a regular master satisfying (1) is at most \(N\). Integer path weights have \(O(N\Lambda)\) bits. Even separate elementary dynamic programs for every candidate, with schoolbook integer arithmetic and common denominators from the one old-record probability, binomial powers and binomial coefficients, cost \(O((n(N+1))^{12})\operatorname{poly}(h,\Lambda)\) bit operations in expectation. The gate \(\rho\) pays this numerical computation uniformly over histories. It is used only on this gate, even when a cheap earlier boundary extension has already exposed the factors. In either branch, store the resulting augmented data before returning the requested projection. Induction with (4) gives the exact native path law on the queried records.

## Including the other two grids

For a uniform choice among all four divisors of \(n\), the \(m=1\) path is deterministic. At \(m=n\) the Bernoulli rate is \(1/\varphi(n)\). One may generate its complete set of success times through \(N\) at expected cost \((1+N/n)\operatorname{poly}(h,\Lambda)\). Draw a binary-size \(\operatorname{Bin}(N,8/n)\) candidate population, its positions as a uniform subset without replacement, and thin each independently with the exact \(n/(8\varphi(n))\)-coin from the [full-grid endpoint sampler](periodic-zero-counts-on-a-semiprime-menon-grid.md#the-two-endpoint-grids). A sparse partial Fisher–Yates shuffle generates the subset in time polynomial in \(\Lambda\) per position with a balanced dictionary. Prefix queries into the retained successes support any ordering of the times. In particular for \(N\le n\operatorname{poly}(\Lambda)\) the full four-grid version has bound (2).

Alternatively, for arbitrary binary \(N\), impose (1) with \(n\) in place of \(\lceil\sqrt{Rn}\rceil\). The \(m=n\) gaps then also have the required variance since \(\alpha(1-\alpha)\ge1/(2n)\). Its rate satisfies \(\alpha s\le1\), and on an open boundary gate it is known from the factors. The identical likelihood correction and cost (2) apply to this grid as well. Thus long intervals can mediate between different masters with no common multiple imposed across clusters. Unrestricted observations at all horizons on one path have a [separate factor recovery result](factor-recovery-from-periodic-menon-counts-at-varying-horizons.md#a-single-retained-count-trajectory).

The joint likelihood estimate and its use for out-of-order queries were developed in discussion.
