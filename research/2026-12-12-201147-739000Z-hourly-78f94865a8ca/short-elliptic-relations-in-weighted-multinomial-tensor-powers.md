# Short elliptic relations in weighted multinomial tensor powers

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) be a product of distinct odd primes. On a public smooth elliptic curve over \(\mathbb Z/n\) take public points \(A_1,\ldots,A_K\) and positive rational weights \(w_i\) summing to one. A tensor of degree \(d\) chooses an independent weighted index in each position and adds the corresponding points. Two independent tensors give a relation at a native prime if their point sums coincide there. This is also a principal-divisor relation under \(E\simeq\operatorname{Pic}^0(E)\). The same construction works in the additive cyclic group. Any common translation of the \(A_i\) cancels between the tensors. [Divisor relations and the asymmetric collision statistic](https://github.com/sashakolpakov/wimmelbilder/blob/703d217ea8d7727c6808adf3a55b789eb5567f44/research/2026-12-12-194951-133319Z-hourly-08c3966d83fb/divisor-relations-and-modes-of-shifted-tensor-powers.md).

Write \(N,N'\) for the multinomial count vectors and \(D=N-N'\), so \(\sum_iD_i=0\). Let \(\sigma\) be the probability that \(\sum_i [D_i]A_i\) is the identity at exactly one of \(p,q\). We prove that a lower bound \(\sigma\ge\eta>0\) implies a zero-sum integer vector of sup norm \(O(K^3/\eta)\) giving such a relation, independently of \(d\) and the weights. When the public points come instead from independent uniform points in specified doubling cosets, we bound the mean of \(\sigma\) independently of **both** \(K\) and \(d\). An example modulo 4661 exhibits a genuine short elliptic relation and yields its factor by public arithmetic. A family of public inputs with the required excess on every semiprime remains to be found.

## Sampling and verifying a relation

A binary \(d\) suffices to generate the full integer vector. With \(m\) positions and weight sum \(v\) remaining, draw the next count from \(\operatorname{Bin}(m,w_i/v)\), subtract the count and its weight, and continue. The final category gets the remaining count. The normalized binomial sampler uses dyadic shells about a mode, rigorous log-factorial estimates and a retained threshold for each acceptance coin. Each draw has expected bit cost polynomial in \(\log(2+d)\) and the total written weight length. Thus an actual weighted elliptic sum requires expected work polynomial in the input length, \(K\), and \(\log(2+d)\). For independent repetitions a promise \(\sigma\ge\eta\) gives a verified split within \(O(1/\eta)\) mean trials. [Exact sampling of a binary-sized binomial count](https://github.com/sashakolpakov/wimmelbilder/blob/703d217ea8d7727c6808adf3a55b789eb5567f44/research/2026-12-09-212831-978616Z-hourly-6c34220d4988/binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count).

To verify a proposed vector, use ordinary elliptic scalar multiplication and addition, checking every denominator and equality test by gcd with \(n\). A common zero or unit follows the same branch in both fields. Different terminal infinity tests therefore force a proper divisor, possibly in earlier group arithmetic. Earlier successful gcds can also occur when neither native sum is the identity. The statistic \(\sigma\) counts only asymmetric terminal identities.

## Short relations forced by a large collision probability

Suppose \(K\ge2\) and fix an integer \(B\ge2\). First test \([j](A_i-A_k)\) for all \(1\le j\le B\) and all pairs of steps. Unequal orders with the smaller order at most \(B\) already give a distinguishing vector. In the other cases form the graph whose edges have the same order at both sites, at most \(B\). Each recognized edge of order \(m\) permits a transfer of a multiple of \(m\) between its two integer coefficients without changing either native sum.

If there is no asymmetric vector \(e\) with \(\sum e_i=0\) and \(\max |e_i|\le 2KB\), then
\[
                      \sigma\le \frac{8}{B}{K\choose 2}.                 \tag{1}
\]
To prove this, consider a realization \(D\). If every component total has absolute value at most \(KB\), root a spanning tree in each component. Express the vector as its total concentrated at the root plus incidence vectors of tree edges with integer flow coefficients. Reduce each flow modulo its common edge order to absolute value at most \(B\). The new vertex coefficients have absolute value at most \(KB+(K-1)B\), and the global sum stays zero. Thus an asymmetric relation of this kind gives a short witness.

In the other case there must be different components with coordinates \(D_i>B\), \(D_j<-B\). Indeed, if either large sign is absent, the total positive sum equals the total negative magnitude and is at most \(KB\). If both signs occur but no such cross-component pair exists, every large coordinate lies in a single component. Its total is opposite to the combined total of the other components, all of whose coordinates have magnitude at most \(B\). This again bounds all component totals by \(KB\).

Fix such a pair of indices but do not condition on the far-coordinate event. Condition instead on the individual counts of every other category in each word. With \(t,t'\) positions left, the two \(i\)-counts are independent binomials with these trial counts and with parameter \(w=w_i/(w_i+w_j)\). Their difference \(D_i\) has conditional mean \(\mu=w(t-t')=w(D_i+D_j)\). Adding \(t'\) gives a sum of independent Bernoulli variables, including \(t'\) complemented trials. Its probabilities are unimodal, and a mode is within one of the mean. This includes the deterministic zero-trial case. On the opposite-large event,
\[
                    |D_i-\mu|=(1-w)|D_i|+w|D_j|>B.
\]
At a specified native prime, equality of the group sums requires \(D_i\) to lie in one residue class modulo the order \(m\) of \(A_i-A_j\), or is impossible. The two sites have \(m>B\) because these indices belong to different components. [Darroch, *On the Distribution of the Number of Successes in Independent Trials*, Theorem 4](https://doi.org/10.1214/aoms/1177703287).

On each side of the mode the first eligible atom outside \(|D_i-\mu|\le B\) has mass at most \(1/B\), by counting the intervening integer points with mass at least as large. Each subsequent eligible atom is bounded by \(1/m\) times the mass of its own preceding block of \(m\) points toward the mode. Thus the qualifying conditional mass on both tails is at most \(2/B+2/m\le4/B\). Either order of the two large signs is included. A union bound over both native sites and the \({K\choose2}\) pairs proves (1).

Take \(B=\max(2,1+\lceil8{K\choose2}/\eta\rceil)\). Either the short edge tests split \(n\), or enumerating the first \(K-1\) coordinates in \([-2KB,2KB]\) and fixing the last by the zero sum verifies a witness. Discard candidates whose last coordinate exceeds the same bound. The number tested is at most \((4KB+1)^{K-1}\) in addition to the edge tests. With \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), deterministic verification fits \(\exp(O(Q))\) bit work when \(K\log(2K/\eta)=O(Q)\) and the remaining input fits that scale. Direct sampling can accommodate larger \(K\) when the same success promise holds.

## An obstruction for Haar-distributed generators

At one native site \(v\), suppose the \(A_i\) are independent uniform points in prescribed cosets of \(G=2E(\mathbb F_v)\). The weights and degree may use the declared cosets. Conditional on them, the experiment chooses its counts independently of the interiors of those cosets. The two words use the same point bank. For fixed \(D\ne0\) write \(g=\gcd_i|D_i|\). The sum is uniform on a coset of \(gG\), since the image of the map \((U_i)\mapsto\sum_i[D_i]U_i\) on \(G^K\) is exactly \(gG\). Its chance of the identity is at most \(|G[g]|/|G|\).

For every positive integer \(r\),
\[
             \Pr(D\ne0,\ r\mid D_i\ \text{for every }i)\le 2/r.           \tag{2}
\]
Choose an independent uniform subset \(S\) by fair coordinate bits. For fixed \(D\ne0\), conditioning on every bit except one at a nonzero coordinate shows that \(\sum_{i\in S}D_i\ne0\) with probability at least \(1/2\). For fixed \(S\), this sum has the law of a difference of independent identically distributed binomials, with parameter \(\sum_{i\in S}w_i\). Its probabilities are symmetric and unimodal: adding \(d\) gives a Poisson-binomial law of integer mean \(d\) and mode \(d\). On the positive half-line each multiple \(jr\) is bounded in mass by the mean of the preceding block \((j-1)r+1,\ldots,jr\). The negative half has the same bound. Nonzero multiples therefore carry probability at most \(1/r\). Averaging proves (2), also for a deterministic subset count.

Expand \(|G[g]|=\sum_{u\in G}\mathbf1_{\operatorname{ord}(u)\mid g}\) on \(D\ne0\). If \(m=\exp G\), the mean single-site probability of a nonzero-coefficient relation is at most
\[
 \frac{2}{|G|}\sum_{u\in G}\frac1{\operatorname{ord}(u)}
 \ \le\ \frac2m\sum_{r\mid m}\frac{\varphi(r)}r
 \ \le\ \frac{2\tau(m)}m .                                               \tag{3}
\]
Indeed \(G\) has a cyclic direct factor of order \(m\), and projecting a point there can only reduce its order. Apply (3) at both sites and use \(D=0\) giving a simultaneous identity. When the local assumptions hold at each site, the mean asymmetric probability is at most \(2\tau(m_p)/m_p+2\tau(m_q)/m_q\). Independence between the two native point banks is unnecessary for this upper bound.

Hasse's bound and \(|E(\mathbb F_v)[2]|\le4\) give \(|G|\gg v\) for large \(v\). The elliptic group has at most two cyclic factors, so \(m\ge\sqrt{|G|}\). For balanced semiprimes the last bound is \(n^{-1/4+o(1)}\), using \(\tau(m)=m^{o(1)}\). On any semiprime the elementary bound \(\tau(m)\le2\sqrt m\) shows that an average excess at least \(\eta\) in this Haar model forces the least prime to be \(O(\eta^{-4})\), accessible by trial division. The bound concerns an average over the actual point bank; optimizing the weights after inspecting point coordinates falls outside this independence hypothesis. [Finite elliptic group structure and Hasse's theorem, Silverman, *The Arithmetic of Elliptic Curves*, Chapters III and V](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf).

## Factor-producing controls

In the additive group modulo 10403 the public steps \(0,1,52\) have pairwise unit differences. With weights \(1:2:3\), two independent words of length two yield an asymmetric relation with probability exactly \(1/18\). A blind search found no sup-norm-one witness and verified \((-1,-1,2)\) at radius two, returning 103.

On \(y^2=x^3-36x\) modulo 4661 take \(P=(12,36)\). A separate fixture uses the public points \(O,P,[13]P\), with \([13]P=(154,870)\). This choice was planted after inspecting the native orders, 30 and 40. The search received only the public data. At radius three two checked additions found factors before any genuine asymmetric terminal relation occurred. At radius four it verified \((-4,1,3)\), for which the sum is \([40]P\). The final addition returned 79. Independent native grading confirmed that the sum is the identity only at 79.

The numerical controls compared 648 instances of (2), 8,112 conditional progression tails and 240 nonzero count vectors in exact Haar-group kernels. With \(d=2^{127}+1\), a certified real-ball implementation sampled 24 complete integer count vectors using 13,701 dyadic proposals. The 276 resulting pair differences yielded three proper gcds in the additive fixture. In a separate elliptic bank \(O,P,(0,0)\) they gave nine asymmetric terminal identities and one shared identity. Gcd-checked elliptic arithmetic exposed factors on 125 pairs when intermediate operations were included. The controls demonstrate acquisition of both the binary vectors and verified divisors on these fixtures.
