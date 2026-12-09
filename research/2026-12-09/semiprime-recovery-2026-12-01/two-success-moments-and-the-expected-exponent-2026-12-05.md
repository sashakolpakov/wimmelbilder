# Two same-state success moments and the expected exponent

Fix the problem input and use the complete-child renewal model of the [retained-record note](expected-work-with-retained-records-2026-12-05.md). Each fresh cycle pays a setup of mean work \(a>0\), draws a full state \(Z\), and can run children from that state. Their successive outcomes and costs, including verification, have independent fresh coins and the same law conditional on \(Z\). States are redrawn independently at outer restarts. The cost model charges at least one unit of work for every launched child. This note gives a sharp capped-retry certificate and compares the exponent of such policies to redrawing after each child.

## A cap from two same-state success moments

Let an observable, paid gate admit a setup with probability \(\pi>0\). The rest of this section conditions on admission. Write \(p=p(Z)\) for one child's success probability, \(\mu=\mathbb E p\) and \(\nu=\mathbb E p^2\). The second number is the probability that two hypothetical fresh children both succeed on the same admitted full state, with their coins independent given that state. It is computed before conditioning on any child outcome. Independent fresh setups would instead give \(\mu^2\). Write \(A=a/\pi\) for the mean setup work per admission and \(b\) for an upper bound on the admitted mean work of one child. The cost of the gate is included in \(a\).

For an integer cap \(k\ge1\), put \(n_k(p)=\sum_{j=0}^{k-1}(1-p)^j\) and \(h_k(p)=p n_k(p)=1-(1-p)^k\). These are the conditional mean launch count and success probability. Suppose \(\mu>0\), set \(r=\nu/\mu\in(0,1]\) and \(\theta=\mu^2/\nu\in(0,1]\). Then
\[
      \mathbb E h_k(p)\ge\theta h_k(r),\qquad
      \mathbb E n_k(p)\le (1-\theta)k+\theta n_k(r).             \tag{1}
\]
For the first inequality use the law with density \(p/\mu\) relative to the admitted law. Its mean of \(p\) is \(r\), and \(n_k\) is convex, so \(\mathbb E[p n_k(p)]\ge\mu n_k(r)\). For the second, use the identity
\[
             k-n_k(p)=p\sum_{j=1}^{k-1} n_j(p),
\]
and apply convexity to the sum under the same weighted law. The extremizer for both inequalities has mass \(\theta\) at \(r\) and the rest at zero. Its first two moments are \(\mu,\nu\). This is also the classical two-point extremum for these opposite third-derivative signs. If \(\mu=0\), no child succeeds almost surely and all \(k\) calls are reached. [Denuit–Lefèvre–Shaked, Theorem 5.2](https://files.ele-math.com/articles/mia-01-56.pdf#page=17)

When every admitted state has the same mean child cost \(b\), the exact worst-case expected work at the cap, over state laws with these two success moments, is
\[
      \frac{A+b[(1-\theta)k+\theta n_k(r)]}{\theta h_k(r)} .       \tag{2}
\]
The same two-point law attains it. A uniform bound \(b\) on conditional mean child costs also makes (2) a valid upper bound. With only a bound on the admitted mean across states, that formula for the numerator need not apply. The charge \(kb\) is valid in that case, even when child cost and success probability vary together across states.

Certified one-sided moments suffice to choose an explicit cap. If \(\mu\ge u>0\) and \(\nu\le v\), put \(r_0=\min(1,v/u)\). Feasibility implies \(r_0>0\). Since \(n_k\) is decreasing and \(\nu/\mu\le r_0\),
\[
   \mathbb E h_k(p)\ge u n_k(r_0),\qquad
   \mathbb ET_k\le \frac{A+kb}{u n_k(r_0)} .                     \tag{3}
\]
Here \(T_k\) is total work over fresh cycles until success. This is the renewal ratio with the actual admitted mean cost. Taking \(k=\lceil1/r_0\rceil\), we have \(k\le2/r_0\) and \(h_k(r_0)\ge1-e^{-1}\), which give
\[
        \mathbb ET_k\le \frac{A r_0+2b}{u(1-e^{-1})} .           \tag{4}
\]
If supplied bounds are rational, the cap uses only their arithmetic and computation of that cap is part of the charged work. Equations (1)–(4) can save repeated setup. They keep all calls on admitted but unsuccessful hidden states in the cost. The first two moments would need to be measured or bounded under the genuine same-state child law. [Shared-record moment accounting](same-record-counts-from-lattice-projections-2026-12-05.md)

## Redrawing after one child preserves the exponent for the same gate

Consider any retained policy in the complete-child model. The decision to make its first call is a paid gate decided before seeing any child. After a failure the policy can decide whether to make another call based on prior outcomes and observed costs, but each reached call still has the same conditional law given \(Z\). The whole cycle policy is repeated on fresh independent setups. Let \(P>0\) be its cycle success probability, \(M\) its finite cycle mean cost and \(W=M/P\) its expected cost to success. Because each success pays at least one child launch, \(W\ge1\).

The one-child policy uses the same setup and first-call gate, and redraws immediately on the first failure. Conditional on \(Z\), let \(g(Z)\) be the probability of making the first call, \(\ell(Z)\) the mean launch count, and \(h(Z)\) the retained-cycle success probability. Each reached call has success probability \(p(Z)\) conditional on preceding observations, and the cycle stops on success. Summing the success probabilities of the reached calls gives \(h(Z)=p(Z)\ell(Z)\). Since \(h(Z)\le g(Z)\), Cauchy–Schwarz yields
\[
               P^2\le \mathbb E[g(Z)p(Z)]\,\mathbb E\ell(Z)
                    \le p_1 M .                               \tag{5}
\]
Here \(p_1=\mathbb E[g(Z)p(Z)]\) is the one-child cycle's success probability. Its mean cycle work is at most \(M\), so its total expected work is at most \(M/p_1\le W^2\). It uses the existing paid first-call gate without requiring the values of \(W\) or \(P\). This comparison allows unbounded child durations provided the retained policy has finite mean. It does not cover new child laws, interventions inside a child, or reuse that changes the task solved by a later child.

The square can be necessary in order of magnitude. With constant child success \(p=1/L\), unit child cost and setup cost \(L\), keeping a state until success takes expected work \(2L\). Redrawing for each child takes expected work \(L^2+L\).

For \(Q_\alpha(N)=(\log N)^\alpha(\log\log N)^{1-\alpha}\), squaring an \(\exp(O(Q_\alpha(N)))\) expected bound preserves \(\alpha\). Within this model, retaining records can improve the rate within an exponent but does not lower the exponent attainable by the **same first-call gate and child law**. To lower the exponent in the factoring objective, a proof must acquire a gate, a more efficient child law, extra information from partial work, or a different source that already changes the one-child success or mean-cost scale. The original uniform same-draw arithmetic estimate remains open. [Existing attempt law and missing estimate](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md#6-what-would-establish-the-quarter-bound)
