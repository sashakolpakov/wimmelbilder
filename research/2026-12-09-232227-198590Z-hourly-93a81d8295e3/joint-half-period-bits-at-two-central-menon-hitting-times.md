# Joint half-period bits at two central Menon hitting times

Let \(n=pq\) for distinct unknown odd primes \(p<q\). A uniform divisor selects one Menon grid. On that grid the zero indicators of successive words are independent Bernoulli variables of mean \(1/B\), where the four equiprobable sizes are \(1,p-1,q-1,(p-1)(q-1)\). Let \(T_j\) be the position of the \(j\)-th zero in this same sequence. For a binary even period \(M\ge2\), write
\[
 s=\lceil\sqrt n\rceil,\quad
 X_j=\mathbf1_{\{T_j\le js,\ (T_j\bmod M)< M/2\}} .
\]
The residue is represented in \(\{0,\ldots,M-1\}\). The grid is retained across both observations, with the same half-period and a zero bit on a miss. [Grid and timestamp conventions](periodic-residues-of-a-central-menon-hitting-time.md)

Given binary integers \(1\le\Delta\le H\), put \(L=\lceil\log_2(2n)\rceil\) and choose the common quota \(K=(16 nM(H+1))^8\). An exact sampler of \((X_K,X_{K+\Delta})\) uses expected bit work bounded by
\[
 \operatorname{poly}(L,\log(2M),\log(2H))
 \left(1+n^{1/4}\min\{1,\epsilon_0+2\Delta s/M\}\right),\qquad
 \epsilon_0=16n/K+4M/\sqrt K+2LHs/K.
\]
For any supplied \(2\le P\le p\) and integer \(1\le r\le L\), the same bound holds with \(2\Delta s/M\) replaced by \(2^{-r}\) whenever
\[
                 \Delta\ \ge\ 512 r\max\{1,(M/(P-1))^2\}.
                 \tag{1}
\]
One may always use \(P=2\). For even \(M\asymp n^{3/4}\) the first bound has a factor \(O(1+\Delta)\) outside the bit polynomial. At the same period, on \(q\le R p\) for fixed known \(R\), taking \(P=\max(2,\lfloor\sqrt{n/R}\rfloor)\) and \(r=L\) gives polynomial expected bit work for every \(\Delta\ge C_R L\sqrt n\). In both bounds \(n^{1/4}\epsilon_0=O(1)\).

## The first time and the two larger grids

Test \(s\) and \(s+1\) for proper divisibility first. A factor permits direct joint simulation. Otherwise the smaller stochastic size \(B=p-1\) satisfies \(B\le s-2\) and each larger size satisfies \(B\ge s+1\). Conditional on its size, \(T_c\) is the sum of \(c\) positive geometric waiting times. It has mean \(cB\) and variance \(cB(B-1)\). For either larger grid and \(c=K,K+\Delta\), Chebyshev gives
\[
 \Pr(T_c\le cs)\le\frac{B(B-1)}{c(B-s)^2}
                  \le\frac{(s+1)^2}{K}.
\]
Except on the union of these two hits the pair is \((0,0)\). The union has mass at most \(8n/K\). At \(B=1\) the pair is computed directly from \(K,K+\Delta\).

At \(B=p-1\), crop the mass function of \(T_K\) to the integers \([K,K(s-1)]\) by setting it to zero outside. On the crop, at an actual time \(t\) with original mass \(f(t)\), raise a flag with probability \(\min_{v\in I(t)} f_{\rm crop}(v)/f(t)\), where \(I(t)\) is the aligned integer block of length \(M\) containing \(t\). Outside the crop set the flag to zero. Each block supplies equal flagged mass to each residue, so the flagged residue is uniform. The unflagged mass inside the crop is at most \(M\) times the sum of the absolute successive differences of the cropped mass. Indeed every site differs from its block minimum by at most the variation inside its block. Unimodality makes the total variation at most twice the peak, and the peak at quota \(c\ge2\) is at most \(2/(B\sqrt c)\). This bound also holds at \(c=1\) by the geometric formula. The crop misses with probability at most \(n/K\) by Chebyshev, since \(B\le s-2\). Consequently the first flag fails with probability at most \(n/K+4M/(B\sqrt K)\). [Negative-binomial peak bound](periodic-residues-of-a-central-menon-hitting-time.md#sampling-the-hit-and-bounding-a-point-mass) · [Aligned-block flags for a cropped time](uniform-residues-from-clipped-menon-waiting-times.md#finding-a-uniform-residue-inside-one-waiting-time)

## Short and long separations

Write \(S=T_{K+\Delta}-T_K\), an independent sum of \(\Delta\) waits at the same size. For the short-separation construction, keep the event that the first flag is raised, \(S\le K\), and adding \(S\) preserves the half-period bit. On this event both times meet their horizons, since \(T_K+S\le Ks\). Conditional on the flag and \(S\), the first residue is uniform. Translation by \(M/2\) exchanges the two halves and preserves the event of no change. Hence conditioned on the kept event, the pair consists of two copies of one fair bit whenever that event has positive mass. For an integer displacement \(S\) the number of residues changing half is at most \(2S\). Markov's inequality gives \(\Pr(S>K)\le Hs/K\). Thus the exception has probability at most \(\epsilon_0+2\Delta s/M\).

For the long-separation construction, split \(\Delta\) into \(r\) successive groups of sizes \(c_i\) differing by at most one. Each size is at least \(\Delta/(2r)\) under (1). The independent group times \(S_i\) sum to \(S\). Crop each group at \(\lfloor K/r\rfloor\), retaining times from \(c_i\) through that bound, and use the same aligned-block flag with an independent tape. As \(K\ge2r\), the probability that any group exceeds its crop is at most
\[
             \sum_i \frac{\mathbb E S_i}{\lfloor K/r\rfloor}
                      \le 2rHs/K .
\]
Each group has unflagged mass inside its crop at most \(4M/(B\sqrt{c_i})\le1/4\) by (1). Its crop-failure probability is at most \(2rHs/K\le1/8\), so its flag succeeds with probability at least \(1/2\). Independence bounds the probability of no group flag by \(2^{-r}\).

Keep the event that the first time is flagged, all groups are within their crops, and some group is flagged. Then \(S\le K\). Conditional on all crop and flag indicators, the groups remain independent. A flagged group supplies a uniform residue independent of the other group residues, so \(S\bmod M\) is uniform. Independently, the flagged first time supplies a uniform residue \(Z\). Consequently \(Z\) and \(Z+S\bmod M\) are independent uniform residues and the two bits are independent and fair. The conditional law persists after averaging over the admissible indicators. The exception probability is at most \(\epsilon_0+2^{-r}\).

## Paying for the correction

First choose one of the four ordered grid roles. On each stochastic role the preceding argument supplies an ordinary pair law \(\nu\), an exceptional event of unknown mass \(e\), and a public rational bound \(e\le b\). On the larger roles take \(b=8n/K\). On the smaller role use the applicable displayed bound, choosing the smaller one if both constructions are available. The exact law is \((1-e)\nu\) plus the law on the exception with its original mass. The ordinary simulation needs only the role. It gives the zero pair, a duplicated fair bit, or two independent fair bits as appropriate.

If \(b\ge1/4\), factor directly and draw the actual pair. Otherwise open a public gate of probability \(\eta=2b\). Return an ordinary pair on closure. On opening, fully factor \(n\) by a deterministic factorial-block search through \(\sqrt n\) in \(n^{1/4}\operatorname{poly}(L)\) bit work. Using fresh exact exception trials, a fixed-gap linear Bernoulli factory gives a coin of mean \(e/\eta\le1/2\) in \(O(1/\eta)\) expected trials and the same bit-work factor times a polynomial in the written lengths. On a factory failure draw an ordinary pair. On success draw fresh physical records with flags until an exception and return its physical pair. This last loop is reached with probability exactly \(e\), paying its \(1/e\) mean trials for \(e>0\). For \(e=0\) it is never reached. These branches supply the stated law and the search cost is charged with probability \(O(\min(1,b))\). [Fixed-gap factory and bit costs](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin) · [Deterministic factor search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

With the factors known, sample the first time and each required increment time independently through the common upper horizon \((K+\Delta)s\). Draw the terminal binomial count and, when it meets the quota for that group, locate the required success by hypergeometric bisection. A single symbol above the horizon suffices for any individually censored time, since the waits are nonnegative. The finite times and these symbols determine the two physical bits even on an exception. A flag ratio is zero for a block touching the outside of its crop. On a block wholly inside, unimodality reduces the minimum to the two endpoint masses. Logarithms of their ratios to the site mass use differences of log-factorials and multiples of \(\log(1-1/B)\); clipped exponentials and an independent uniform tape give exact coins in polynomial expected bit work. There are at most \(L+1\) times and flags on a trial. The common quota and all the written horizons have polynomial bit length in the parameters of the theorem. [Binary-sized count generation](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) · [Locating successes from a retained count](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)
