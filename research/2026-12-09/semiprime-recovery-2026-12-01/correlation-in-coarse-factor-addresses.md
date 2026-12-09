# What two coarse readings must retain on a balanced input

Let \(N=pq\), \(p<q<2p\), and \(S=\sqrt N\). It suffices to locate a block containing any proper nonunit \(k\) in \(1,\ldots,N-1\). We can allow the block width to be as large as \(B=N^{1/4}\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The number of blocks is then about \(N^{3/4}\) up to a quarter-exponent factor. The interval search on a supplied block costs \((1+B/N^{1/4})\operatorname{poly}(\log N)\). To see this, tile the block by intervals of length \(\lfloor N^{1/4}/32\rfloor\). Apply the monic linear small-root theorem to the known left endpoint plus the unknown offset and verify every reported gcd. Both primes exceed \(\sqrt N/2\); for sufficiently large \(N\), taking \(\beta=1/2-2/\lceil\log_2 N\rceil\) gives the required offset range in the theorem. Clip the last block to \(1,\ldots,N-1\). Thus even inverse-quarter probability of proposing a marked block suffices at quarter cost per trial, with fresh trials and verified output. [Existing interval search](zero-bin-distance-and-rectangular-lag-search.md) · [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

## A single width tolerates uncertainty in the endpoint

Consider the actual conditional address law from independent dilations and the equal-label filter. It assigns weight \(1+a\) to proper nonunits and weight one to other addresses in \(1,\ldots,N-1\), with \(a=R_t-1\), \(Z=N-1+a(p+q-2)\). Here \(t=\lceil\log(4S)/\log(19/17)\rceil\), \(2S-1\le a\le(2\cdot19/17)S\) for large \(N\), and the marked probability is at least \(2/3\). [Exact filter law](repeated-labeled-fourier-scans.md)

Use the length \(L=\lfloor S/2\rfloor\) and an integer right endpoint \(y\) between \(\lfloor S/\sqrt2\rfloor\) and \(\lfloor S\rfloor\). The interval \([y-L+1,y]\) has normalized mass
\[
                \frac{L+a\,{\bf1}_{p\le y}}{Z}.
\]
Indeed \(q>S\), \(2p>S\), and the left endpoint is below \(p\). The ratio to a mark-free reference interval of the same length jumps by \(1+a/L\), asymptotically at least five. A report of the local mass with 1% relative error thus suffices as a comparison. Its required absolute resolution is of order \(N^{-1/2}\). Globally the prefix of the normalized law differs from the uniform prefix by at most \(2a/Z\), since each of \(\lfloor y/p\rfloor-y(q-1)/(N-1)\) and its \(q\)-counterpart has absolute value at most one for \(0\le y\le N-1\).

There is substantial room for endpoint error. Suppose that a reported mass is within 1% of the mean over a displaced length-\(L\) interval, with endpoint displacement at most \(B\) with probability at least 0.95. All outlier intervals must still be valid length-\(L\) intervals in the address range. For \(B=o(S)\), a reference ending at \(\lfloor3S/5\rfloor\) has no mark for an in-range displacement. More generally the queried interval has no mark in the good displacements if \(y+B<p\), and contains \(p\) throughout the good displacements if \(y-B\ge p\). The left endpoint stays below \(p\), even for \(y\) within \(O(B)\) of \(S\). An arbitrary outlier interval contains at most two marks because \(L<p,q\).

Multiply masses by \(Z\) for the proof. Both the reference and a far-low query are between \(L\) and \(L+0.10a\). A far-high query has mass at least \(L+0.95a\). The unknown \(Z\) cancels in their ratio. With the specified \(a/L\), threshold two still separates the reported ratios after both 1% errors. If each query returns a 1%-accurate mass for a *single* randomly displaced interval instead, a conditional success guarantee and fresh repetitions give reliable comparison by a median, including for the reference. 

Keep a bracket for \(p\). At a queried midpoint \(y\), a high report permits the new upper bound \(y+B\); a low report permits the new lower bound \(y-B+1\). With query endpoints on a public grid of step at most \(B\), one step leaves width at most half the old width plus \(2B+O(1)\). After \(O(\log N)\) comparisons the bracket has width \(O(B+1)\). Finish with the paid interval search above. This reduction permits both jitter and coarse endpoint spacing. The query law still needs an arithmetic implementation. In particular the known polynomial-cost sampler with deterministic doubling dilations has its own mass law. [Dyadic sampler](dyadic-labeled-window-addresses.md) · [Its factor incidence](balanced-inputs-and-dyadic-window-predicates.md)

## Independent halves of an address

Fix a dyadic \(B=o(S)\) and put \(J=\lfloor k/B\rfloor\). Write \(\pi\) for the induced law, and let \(\mathcal G\) consist of the bins intersecting the proper nonunits in \(1,\ldots,N-1\). Each bin contains at most two such sites. Hence
\[
  \pi(\mathcal G)\ge2/3,\qquad |\mathcal G|\le p+q-2=O(S),\qquad
  \max_j\pi(j)\le(B+2a)/Z=O(1/S).
\]
An alternative law on \(1\le k<N\) proportional to \(\gcd(k,N)\) has the same three bounds. The proper sites have total unnormalized weight \(p(q-1)+q(p-1)\); the unit weight is \((p-1)(q-1)\). This alternative comes directly from one complete quadratic-sum power with its zero frequency removed. [Gauss power and the least divisor](interval-gauss-readings-and-the-first-divisor.md)

Represent \(J\) by \(n=\lceil\log_2 N\rceil-\log_2 B\) bits, assigning probability zero to padding blocks. Take a public uniform invertible binary matrix \(D\). Uniform rejection from binary matrices costs expected polynomial bit work since the invertibility probability \(\prod_{i=1}^n(1-2^{-i})\) is bounded below. Split \(DJ\) into a prefix of \(n_1=\lfloor n/2\rfloor\) bits and its \(n_2=n-n_1\) remaining bits.

**One half is easy to imitate.** For either projection of \(d=n_1\) or \(n_2\) bits, a fixed nonzero difference is sent to zero with probability \((2^{n-d}-1)/(2^n-1)\le 2^{-d}\). Squaring the probabilities and summing, then using Cauchy–Schwarz, gives
\[
 \mathbb E_D\|\pi_{D,d}-{\rm Uniform}_d\|_{\rm TV}
        \le\tfrac12(2^d\textstyle\sum_j\pi(j)^2)^{1/2}
        =O(B^{-1/4}).
\]
For the coarsening \(B\asymp N^{1/4}\), independent fair bits therefore reproduce either individual reading to expected total variation \(O(N^{-1/16})\). The expectation concerns the public choice of \(D\).

**Recombination loses the marked block.** Even if one can sample each *exact* marginal for the same \(D\), independently sampled halves hit \(\mathcal G\) with probability \(O(B/S)\) averaged over \(D\). For the proof let \(U,V\) be independent samples from \(\pi\). Decoding the first half of \(DU\) with the second half of \(DV\) gives
\[
                  V+P(U-V),\qquad
 P=D^{-1}\operatorname{diag}(I_{n_1},0_{n_2})D
\]
over \(\mathbb F_2\). Equality \(U=V\) costs at most \(\sum_j\pi(j)^2\). For \(t=U-V\ne0\), the probabilities of \(Pt=0,t\) are respectively \((2^{n_2}-1)/(2^n-1)\) and \((2^{n_1}-1)/(2^n-1)\). All other outcomes of \(Pt\) have the same probability: the linear automorphisms fixing \(t\) are transitive on vectors outside \(\{0,t\}\), and conjugation preserves the projector law. For \(n\ge2\) this bounds the hit probability by
\[
   \sum_j\pi(j)^2+
   \frac{2^{n_1}+2^{n_2}-2}{2^n-1}
   +\frac{|\mathcal G|}{2^n-2}=O(B/S).
\]
Invalid padded blocks are rejected. Because \(2^n\asymp N/B\), at \(B=N^{1/4}\exp(O(Q_N))\) the independent rate is at most \(N^{-1/4}\exp(O(Q_N))\). A fresh genuine paired reading succeeds with probability at least \(2/3\) at the same resolution. This calculation concerns samples from the marginals; an oracle for arbitrary conditional distributions provides different information.

## Rank needed to approximate the joint law

For a normalized complex matrix \(A\), define \(Q_{ij}=|A_{ij}|^2\), and let \(u_i,v_j\) be its row and column marginal probabilities. For every event \(E\),
\[
                 Q(E)^2\le \operatorname{rank}(A)(u\otimes v)(E).
\]
To prove this, let \(l_i\) be the \(i\)-th diagonal entry of the orthogonal projector onto the column space of \(A\). Cauchy–Schwarz on each column gives \(Q_{ij}\le l_i v_j\). Consequently \(\sum_{u_i v_j>0}Q_{ij}^2/(u_iv_j)\le\sum_i l_i=\operatorname{rank}(A)\); another Cauchy–Schwarz over \(E\) proves the inequality. For a mixture of such matrices, concatenate their columns scaled by the square roots of their mixture weights and apply the same argument lifting \(E\) over the component label. The rank bound on the right is then at most the sum of component ranks.

This implies a robust bound in terms of the *target* \(P\), with marginals \(u_0,v_0\). In a representation \(Q\) within TV \(1/6\) of \(P\), delete rows \(u_i>8(u_0)_i\) and columns \(v_j>8(v_0)_j\). These delete at most \(1/4\) of the target mass together. Thus if \(P(E)\ge 2/3\), the surviving event has \(Q\)-mass at least \(1/4\), while its product-of-marginals mass under \(Q\) is at most \(64(u_0\otimes v_0)(E)\). Every such representation needs rank at least \(1/(1024(u_0\otimes v_0)(E))\). The bound holds for arbitrary complex phases of the representing amplitude.

For a fixed ordinary digit split, take \(H=2^{\lfloor\log_2 S\rfloor}\), \(B\mid H\), and write \(k=Hi+Bj+r\) with \(0\le r<B\), \(0\le j<H/B\). Take \(E\) to be the marked pairs \((i,j)\). For the two address laws above, the row masses are \(O(1/S)\): a row contains at most \(H\) addresses and \(O(1)\) marks. Column masses are \(O(B/S)\): each column contains \(O(BS)\) addresses, and for multiples of either prime each residue class modulo \(H\) occurs only \(O(1)\) times by coprimality and \(p,q\asymp H\). A column groups \(B\) such residues. As \(|E|=O(S)\), the product-marginal hit probability is \(O(B/S)\). The robust inequality gives rank \(\Omega(S/B)\). For the randomly mixed split above, Markov's inequality gives the same lower bound with probability at least \(9/10\) over \(D\), adjusting the absolute constant.

At \(B\asymp N^{1/4}\), even constant-TV approximation to either specified address law therefore needs rank \(\Omega(N^{1/4})\) across these two portions of the output. This prices a particular way to represent or assemble the output. An arithmetic source may concentrate on an entirely different set of marked bins and use a different representation. The operational target for such a source is joint marked-block probability at least \(\exp(-O(Q_N))\) in \(\exp(O(Q_N))\) work, so that verification and repetition are both paid.
