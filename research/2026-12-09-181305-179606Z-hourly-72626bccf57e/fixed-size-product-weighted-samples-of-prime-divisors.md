# Product-weighted prime divisor samples with a prescribed size

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and order its distinct prime bases as \(p_1<\cdots<p_r\). Given \(0\le a\le b\) and a rational \(0<\delta\le1\), sample a set of prime divisors with law
\[
 \Pr(T)=\frac{\mathbf1_{a\le |T|\le b}\prod_{p\in T}w_p}{\sum_{j=a}^b e_j},
 \qquad e_j=\sum_{\substack{S\subseteq\{p_1,\ldots,p_r\}\\ |S|=j}}\prod_{p\in S}w_p .
\]
Here \(e_0=1\) and \(e_j=0\) for \(j>r\). One may take \(w_p=p^{-\delta}\). More generally let \(w_p=p^{-\delta}H_p/C\), where \(0<c\le H_p\le C\) with written rational bounds. Put \(\gamma=c/C\). This defines the local odds including their scale. At fixed cardinality the common factor \(1/C\) in those odds cancels. Assume \(H_p\) can be evaluated with certified absolute error \(2^{-h}\) in \(\operatorname{poly}(B+h)\) bit work when \(p\) and its exponent in \(n\) are supplied. Here \(B\ge L\) includes all written bit lengths and local evaluation parameters.

Put \(P_\circ=p_a\) if \(1\le a\le r\), and \(P_\circ=1\) if \(a=0\). Write
\[
 E(x)=\exp\!\big(C_0(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3}\big)
\]
with a sufficiently large absolute constant \(C_0\). The exact sampler has expected bit work at most
\[
 E(P_\circ)\,\exp\!\big(O(\delta^{-2}\log(2/\delta))\big)\,\gamma^{-1}\operatorname{poly}(B).
\]
In particular \(a=b=t\) gives exactly \(t\) bases, and \(a=b=1\) selects one prime with probability proportional to \(w_p\). The choice \([a,b]=[1,L]\) produces the independent marks of odds \(w_p\) conditioned on a nonempty list. The normalizer of this event, the order statistic \(P_\circ\), and the total count \(r\) are not inputs. Exponents of returned bases can be read by division. If \(a>r\) the specified law is empty. The procedure can certify infeasibility in \(E(n)\operatorname{poly}(B)\) expected work.

## Finding a sufficient scale

We use two previously proved operations. At \(2\le P\le n\), a bounded-time search finds all bases at most \(P\) with probability at least \(1/2\) in \(E(P)\operatorname{poly}(B)\) bit work. Retain only distinct primes at most \(P\) verified to divide \(n\). Taking the union of \(h\) independent lists reduces the chance of any omission to at most \(2^{-h}\). Small constant bounds can be handled directly. The second operation samples the exact list of independent marks with local probabilities \(a_p\). Given dyadic upper bounds \(R_P\) on the probabilities of any mark in \((P,2P]\), it costs \(\operatorname{poly}(B')\big(1+\sum_P R_P E(2P)\big)\) in expectation. The parameter \(B'\) includes the bit lengths of the envelopes and lower guards for \(1-a_p\). [Verified lists and the primary small-prime search](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list) · [Exact selection from band occupancy coins](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#identifying-every-occupied-site)

Return infeasible if \(a>L\), and otherwise replace \(b\) by \(\min(b,L)\). For \(a=0\) set \(P_0=1\) without searching. For \(a\ge1\) search at successive doubled bounds \(2,4,\ldots\), clipping the final bound to \(n\). At each bound take \(2L+2\) independent verified lists and accumulate their union. Stop with \(P_0=P\) once at least \(a\) bases have been found. If fewer bases have been found and their full powers exhaust \(n\), report infeasibility. At \(P=n\) repeat fresh batches until one of these tests passes. A complete list passes a test, so the expected number of final batches conditional on arrival is at most two.

On a feasible input with \(a\ge1\), \(P_0\ge p_a\) deterministically. At the first bound \(P_*\ge p_a\) (so \(P_*\le2p_a\)), the probability of failing to stop by the end of that batch is at most \(n^{-2}\). The work through \(P_*\) is bounded by \(E(2p_a)\operatorname{poly}(B)\). After a miss, the remaining search has conditional expected work at most \(E(n)\operatorname{poly}(B)\). Likewise \(\mathbb E E(2P_0)\le E(4p_a)+n^{-2}E(2n)\). The second term is bounded since \(E(2n)=n^{o(1)}\). Enlarging the absolute constant in the final \(E(p_a)\) absorbs fixed dilations. Infeasibility costs at most the search through \(n\). Subsequent operations use \(P_0\) only as a size bound. Primes omitted from the discovery list remain eligible.

## Randomizing the odds while retaining the target law

Hold \(P_0\) fixed through all attempts. Use rational scales \(z=(1+1/L)^i\), starting at \(i=0\) and going down through the first scale at most \(1/L\). If \(a\ge1\), also go up from one through the first scale at least \(L\,2^{\lceil\delta\operatorname{bitlen}(P_0)\rceil}/\gamma\). The dyadic power in this endpoint lies between \(P_0^\delta\) and \(4P_0^\delta\). The number \(K\) of scales and their rational bit heights are polynomial in \(B\), since adjacent log scales differ by at least \(1/(L+1)\). For \(a=0\) use only the scales at most one.

In each attempt choose \(z\) uniformly from the grid. Use fresh independent prime marks with odds \(z w_p\) and let \(T\) be their list. Reject if \(j=|T|\) is outside \([a,b]\). Otherwise accept with probability \(z^{a-j}\) for \(z\ge1\), or \(z^{b-j}\) for \(z<1\), and return \(T\). These are rational probabilities at most one with exponents of magnitude at most \(L\). The correction is identically one for a fixed size.

For \(D(z)=\prod_{p\mid n}(1+zw_p)=\sum_i e_i z^i\) and \(s(z)=a\) on \(z\ge1\), \(s(z)=b\) otherwise, the joint mass at a particular scale and an accepted set is
\[
       \frac1K\,\frac{z^{s(z)}}{D(z)}
                 \mathbf1_{a\le |T|\le b}\prod_{p\in T}w_p .
\]
After success the scale has probability proportional to \(z^{s(z)}/D(z)\), conditional on the discovery bound. The accepted set has exactly the stated law independently of that scale and of \(P_0\). Generating every new attempt from the original scale grid implements this normalization without evaluating any \(e_i\).

## Why a polynomial number of attempts suffices

The positive sequence \(e_0,\ldots,e_r\) is log-concave. To see this directly, start with the constant polynomial one. Multiplying by \(1+wz\) changes a coefficient \(d_i\) to \(d_i+w d_{i-1}\). The new log-concavity difference is
\[
 (d_i^2-d_{i-1}d_{i+1})+
 w(d_i d_{i-1}-d_{i-2}d_{i+1})+
 w^2(d_{i-1}^2-d_{i-2}d_i).
\]
Each term is nonnegative by the old log concavity, with zeros outside its contiguous support. The ratios \(e_i/e_{i-1}\) consequently decrease weakly.

At any scale \(z\), the size probabilities are proportional to \(e_i z^i\). A mode has probability at least \(1/(r+1)\). If some mode at \(z=1\) lies in \([a,b]\), that grid point already gives this lower bound on acceptance. If all modes are below \(a\), set \(z_*=e_{a-1}/e_a\ge1\). At \(z_*\) the size \(a\) is a mode by the decreasing ratios. Every set of \(a-1\) bases omits at least one of the first \(a\), whose weight is at least \(\gamma p_a^{-\delta}\). Summing extensions gives
\[
 a e_a=\sum_{|S|=a-1}\left(\prod_{p\in S}w_p\right)\sum_{p\notin S}w_p
              \ge \gamma p_a^{-\delta}e_{a-1},
\]
where all sets and base sums refer to divisors of \(n\). Thus \(z_*\le a p_a^\delta/\gamma\), within the upper grid. Take the first grid point at least \(z_*\). If all modes at one are above \(b\), then \(b<r\). Take \(z_*=e_b/e_{b+1}\le1\), making \(b\) a mode. Since \((b+1)e_{b+1}\le L e_b\) by the same extension sum and \(w_p\le1\), \(z_*\ge1/L\). Take the first grid point at or below it in the decreasing scan. Contiguity of the modes exhausts the cases, including ties.

In either displaced case the boundary size keeps at least \(1/e\) times its probability at \(z_*\). Indeed all factors \((z/z_*)^i\), \(0\le i\le r\), lie within a multiplicative range \((1+1/L)^r\le e\). At this boundary the additional acceptance coin is one. Thus overall success per attempt is at least \(1/[eK(r+1)]\). This bound covers narrow and wide size intervals uniformly. It applies even when the original unscaled size event is very rare.

## Cost of the tilted mark lists

For the occupancy sampler use \(a_p=zw_p/(1+zw_p)\). Uniformly in the grid, \(z\le8LP_0^\delta/\gamma\) and \(1-a_p\ge1/(1+z)\). At a supplied prime, binary logarithms and exponentiation compute \(p^{-\delta}\), and the positive denominator \(1+zw_p\) is at least one. The local evaluation and complement guard therefore require only \(\operatorname{poly}(B+h)\) work for \(h\) absolute bits. The exact-mark theorem includes the cost of its lazy comparisons and of correcting incomplete prime lists.

For a band \(P=2^j\) its occupancy probability is at most \(\min(1,LzP^{-\delta})\). An upper dyadic rounding based on \(2^{-\lfloor\delta j\rfloor}\), capped at one and allowing the slack for the occupancy coins, gives
\[
 R_P\ \le\ \min\bigl(1,C_1 L^2\gamma^{-1}(P_0/P)^\delta\bigr)
\]
for an absolute \(C_1\). The rounding and the reciprocal scale need polynomial bit lengths. For \(P\le P_0\) use \(R_P\le1\). For \(P>P_0\) write \(u=\log(P/P_0)\), and put \(f(x)=(1+x)^{2/3}(1+\log(2+x))^{1/3}\). Since \(f(x+y)\le O(f(x)+f(y))\) by comparison with twice the larger argument,
\[
 \log E(2P)\le C_2 f(\log(2P_0))+C_2 f(u).
\]
For \(u\ge A\delta^{-3}\log(2/\delta)\), sufficiently large absolute \(A\) gives \(C_2 f(u)\le\delta u\), using that \(f(u)/u\) decreases for \(u\ge2\). Below that cutoff \(C_2 f(u)=O(\delta^{-2}\log(2/\delta))\). This bounds \(E(2P)e^{-\delta u}\) uniformly. Summing at most \(L\) bands costs at most \(E(2P_0)\exp(O(\delta^{-2}\log(2/\delta)))\gamma^{-1}\operatorname{poly}(B)\) per attempt, with an absolute enlargement of the constant in \(E\). Conditional on \(P_0\), fresh attempts have expected total work equal to mean attempt work divided by acceptance probability, even when work and acceptance are correlated. The polynomial retry bound and the discovery estimate give the theorem.

For example, on a balanced semiprime \(n=pq\), \(w_u=u^{-\delta}\), the original independent list is nonempty with probability of order \(p^{-\delta}\) for fixed \(\delta\). The normalized one-prime draw always returns a proper factor and costs \(E(p)\operatorname{poly}_\delta(B)\) in expectation. The rare-event cost is addressed by the paid discovery and change of odds. For size two or larger, repeatedly selecting one base proportionally to its weight and removing it generally gives a different law. Already for size two its probability at \(\{p,q\}\) is \(w_pw_q\big((W-w_p)^{-1}+(W-w_q)^{-1}\big)/W\), with \(W=\sum w_i\). The factor multiplying \(w_pw_q\) can vary with the pair.

The order-statistic discovery, the common change of odds, and its interval-of-sizes extension were developed in discussion with ROOT.
