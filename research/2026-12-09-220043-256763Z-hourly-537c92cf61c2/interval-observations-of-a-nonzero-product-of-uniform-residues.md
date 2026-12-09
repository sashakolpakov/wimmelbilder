# Interval observations of a nonzero product of uniform residues

Let \(X\) be the product modulo an odd \(n>1\) of \(t\ge1\) independent uniform residues, with \(t\) written in binary. Condition on \(X\ne0\bmod n\). There is an exact sampler for the cell of any written partition of the residue circle into intervals that contains \(X\). The expected bit cost is polynomial in \(\log n,\log(t+1)\) and the number of endpoints. Partitioning at all endpoints also gives joint membership bits for overlapping cyclic intervals. The conditioning event may have arbitrarily small probability as \(t\) grows.

The distribution can put most of its mass on multiples of a hidden divisor. The estimate that makes interval sampling possible involves the **largest** prime \(p\mid n\). For any interval the difference from its uniform probability is at most \(128 L^2/p\), where \(L=\lceil\log_2(2n)\rceil\). The same bound holds for a signed unbiased estimate of that difference once the factors are known. As trial division advances, an unfinished search through \(R\) certifies \(p>R\). Only a shrinking set of random tapes requires further search.

## The surviving prime powers

For \(q^e\parallel n\), say that \(q\) survives when the local product modulo \(q^e\) is nonzero. The survival events are independent and \(X\ne0\) means that at least one survives. Let \(s_q\) be its unconditioned survival probability, and let \(w_q\) be the probability that \(q\) is the largest survivor conditional on \(X\ne0\). Given this choice, sites above \(q\) are zero, sites below \(q\) have their original laws, and the component at \(q\) has its ordinary law conditional on being nonzero.

Fix all other components and the valuation \(k<e\) at \(q\). The component at \(q\) is uniform among residues of exact valuation \(k\), by unit invariance. Set \(m=n/q^e\). In an integer lift of the circle the allowed residues form one arithmetic progression modulo \(m q^k\) with a single subprogression modulo \(m q^{k+1}\) removed. There are \(\varphi(q^{e-k})\) allowable sites per period \(n\). For an interval of \(H\) consecutive residues each progression count differs from the interval length divided by its modulus by at most one. Thus the exact conditional interval probability \(A_q\) satisfies
\[
                 |A_q-H/n|\le 2/\varphi(q^{e-k})\le 3/q .
\]
It can be computed by CRT and integer floors. The estimate also holds for a wrapped interval using a single consecutive lift.

Put \(W=3\sum_{q\mid n,\ q\ {\rm prime}}w_q/q\). Each interval has discrepancy at most \(W\). For \(q\ge p/8\), the total contribution to \(W\) is at most \(24/p\). For \(q<p/8\), largest survival at \(q\) requires survival at \(q\) and extinction at \(p\). Using independence before conditioning and \(\Pr(X\ne0)\ge\max(s_q,s_p)\) gives
\[
                        w_q\le(1-s_p)\min(1,s_q/s_p).
\]
We have \(1-s_p\le t/p\), since extinction requires an input divisible by \(p\), and \(s_p\ge(1-1/p)^t\ge\exp(-2t/p)\). For survival at \(q\), the number \(B\) of inputs divisible by \(q\) must be less than \(e\). Markov's inequality applied to \(\exp(-B)\) gives
\[
 s_q\le \exp(e)\bigl(1-(1-\exp(-1))/q\bigr)^t
       \le \exp\bigl(e-(1-\exp(-1))t/q\bigr).
\]
Thus \(s_q/s_p\le\exp(L-t/(3q))\). Writing \(x=t/q\), the bound \(x\min(1,\exp(L-x/3))\le3(L+1)\) gives \(w_q/q\le3(L+1)/p\). There are at most \(L\) primes. Combining the ranges gives \(W\le128L^2/p\).

## Computation when the factors are supplied

The local valuation is the sum of \(t\) independent geometric zero-based valuations, capped at \(e\). A uniform residue has truncated tail probability \(q^{-j}\) through \(j=e\). For \(0\le k<e\) the product's valuation therefore has unconditioned mass
\[
       (1-1/q)^t {t+k-1\choose k}q^{-k}.
\]
Summing these masses gives \(s_q\). Conditional on survival the common prefactor cancels. The remaining \(e\le L\) weights are rational with polynomial bit length in \(L+\log(t+1)\). For an ordinary local draw first decide survival and then use these weights if it survives, filling the unit part uniformly. Compute \(w_q\) by normalizing \(s_q\prod_{r>q}(1-s_r)\) over the prime bases of \(n\). First choosing the largest survivor therefore gives an exact draw of the full conditional product with supplied factors.

To price computations when survival is tiny, evaluate \(\log s_q=t\log(1-1/q)+\log\sum_{k<e}{t+k-1\choose k}q^{-k}\) directly. Also \(1-s_q\ge q^{-e}\ge1/n\), since the first input alone can vanish modulo \(q^e\). Thus \(\log(1-s_q)\) can be computed to absolute precision with \(O(L)\) extra fractional bits, clipping negligible \(s_q\). Normalizing the log weights by subtracting the largest of their unit-precision approximations keeps at least one shifted exponential bounded below by an absolute constant. The rational binomial weights use only \(k\le L\) factors and absolute errors \(2^{-h}\) throughout the normalized tables cost \(\operatorname{poly}(L,\log(t+1),h)\). Products involving \(t\) use \(O(\log(t+1))\) guard bits. Lazy comparisons with fair-bit tapes have geometric ambiguity tails after \(O(\log(L+1))\) bits for a categorical draw. The work bound is independent of the reciprocal of the survival probability.

For an interval with uniform mass \(u=H/n\), draw a prime with probabilities proportional to \(w_q/q\). Given \(q\), fill the other components and its local valuation under the largest-survivor law. This supplies \(A_q\) as above. The random score
\[
                     Y=\frac{qW}{3}(A_q-u)
\]
has \(|Y|\le W\) pointwise and mean \(\Pr(X\in I\mid X\ne0)-u\). The sampling weights \(w_q/q\) use the same log normalization. The scalar \(W\) can be enclosed to any requested absolute precision in polynomial work. Tilting the choice of \(q\) is important because a small surviving prime can give a discrepancy much larger than \(L^2/p\) before averaging.

## Locating the cell on an unfactored input

Sort the partition in the usual order on \(\{0,\ldots,n-1\}\), splitting at zero if necessary and omitting empty cells. Denote the resulting number of cells by \(m_0\), their uniform masses by \(u_i\), and their target masses by \(F_i\). A one-cell partition is immediate. Each interior cumulative endpoint of the target partition of a unit probability tape is within \(W\) of its uniform counterpart, by applying the discrepancy result to the prefix interval.

Generate a uniform tape. Start with its whole unit interval undecided. Search for factors by trial division through successive bounds \(R=2,4,8,\ldots\), removing prime powers as found. At any stage that completes the factorization, use the completion below. Otherwise some prime exceeds \(R\). With \(\delta_R=\min(1,128L^2/R)\), keep as undecided the union of radius-\(\delta_R\) neighborhoods of the interior uniform cumulative endpoints, intersected with the unit interval. Outside this set assign the tape to its uniform cell and stop. Its target cell in cumulative order is the same, since no target endpoint can have crossed it. The undecided regions are nested. If trial division proceeds to its next stage, the reach probability is at most \(\min(1,2m_0\delta_R)\). Consequently the next \(O(R\,\operatorname{poly}(L))\) search has expected charge \(O(m_0\,\operatorname{poly}(L))\). There are \(O(L)\) possible stages. All the uniform endpoints and strip widths are rational with polynomial bit length, and their comparisons with the uniform tape have polynomial expected bit cost.

When factorization finishes, let \(w\) be the length of the preceding undecided region. For each bin let \(g_i\) be the uniform mass in its tape cell already assigned to that bin. Initially take \(w=1,g_i=0\). The remaining masses \(F_i-g_i\) are nonnegative and sum to \(w\). The event that this stage was reached has probability exactly \(w\), since the factor search schedule is deterministic and an undecided tape is the only reason to continue. Use fresh randomness to fill the remaining masses. If \(g_i>0\), the uniform cell lost at least the preceding radius \(\delta_R\) of tape mass: it has an adjacent interior endpoint, and if its full width were smaller than that radius then \(g_i\) would be zero. At that preceding stage \(p>R\), hence \(W\le\delta_R\) when \(\delta_R<1\); if \(\delta_R=1\) then all \(g_i=0\).

In one trial choose \(i\) uniformly from the \(m_0\) bins. Use the following coin.

- For \(g_i=0\), draw the actual conditional product with the known factors. If it is in bin \(i\), accept with probability \(1/2\).
- For \(g_i>0\), generate the signed score \(Y\) for that bin. Accept with probability \((u_i-g_i+Y)/2\). This lies in \([0,1]\) because \(W\le u_i-g_i\le1\) and \(W\le1\).

Each trial accepts bin \(i\) with probability \((F_i-g_i)/(2m_0)\). Repetition gives the exact remaining categorical law with mean \(2m_0/w\) trials on a reached stage. The reach probability \(w\) pays this cost, including when the last strip is very small. The acceptance probabilities only use absolute precision, so even a tiny bin with unknown target mass is allowed. Returning the bin label and merging any cell split at zero proves the result for cyclic intervals.

The same observation law applies after multiplication of \(X\) by a specified unit, by invariance, and after a shift by translating the intervals. The algorithm supplies a coherent list of interval bits at the given endpoints. The high-resolution output consisting of the complete residue would use \(n\) singleton cells in this construction. In particular the proof leaves open the cost of acquiring the full nonzero product at a hidden useful prime scale.

## What a full conditional residue would reveal

Suppose \(n\) has at least two prime bases, let \(m\) be its smallest base, and keep \(p\) for its largest. The probability that \(X\) is a unit is \(\prod_{q\mid n,\ q\ {\rm prime}}(1-1/q)^t\), whereas \(\Pr(X\ne0)\ge(1-1/p)^t\). Hence
\[
          \Pr(\gcd(X,n)=1\mid X\ne0)\le(1-1/m)^t\le\exp(-t/m).
\]
All other nonzero residues give a verified proper gcd. In particular \(t=\lceil3\sqrt n\rceil\) suffices for success at least \(1-\exp(-3)\). The single choice \(t=n\) also gives constant success on every such input. At \(t=n\) the **unconditioned full residue** already has a polynomial-expected-work sampler by searching the cofactor addresses of surviving prime powers. Conditioning that law on nonzero and returning the full word would give all-input factorization with polynomial overhead after primality and perfect-power preprocessing. The explicit interval partition theorem above applies even at this horizon. [Unconditioned product sampler at large replication](two-sided-sampling-of-products-of-uniform-residues.md#searching-the-cofactor-of-an-incomplete-site)
