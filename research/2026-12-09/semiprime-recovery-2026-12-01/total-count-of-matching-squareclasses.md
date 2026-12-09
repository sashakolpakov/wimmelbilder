# Recovering a conductor from one count of matching candidates

Let \(N\) be odd with at least two distinct prime divisors. On a good spatial table the prime-address source returns known primes \(W_i\) and exact labels \(y_i=(W_i/s)\) for a nonempty squarefree conductor \(s\mid N\). **One approximate count suffices to recover \(s\) by rounding, for every size of \(s\).** The count is over the odd integers through \(N^4\) that match all the labels. An additive error of \(\sqrt N/64\) in that unnormalized integer count suffices. The prime rows and individual candidate tests have polynomial expected bit cost. Computing the count to this precision is an additional operation.

The earlier integer-address and prime-address results separate candidate classes with logarithmically many rows. Earlier interval and period reductions derive factor information from specified window measurements. Here the measured quantity is the total number of integer representatives of a single squareclass inside a public range. [Integer-address separation](same-record-folded-masks-and-local-character-signs.md#what-the-complete-addresses-actually-distinguish) · [Prime-address source and uniform disagreement](known-prime-addresses-that-separate-factor-conductors.md) · [Interval measurements](rational-width-parity-and-factor-residues.md) · [Balanced-period reduction](balanced-period-fourier-reduction.md)

## Rows that separate every candidate pair

Write \(H=N^4\), \(n=\lceil\log_2(2N)\rceil\), \(K=n^6\) and \(Y=N2^K\). Use the prime-address worker with one extra rejection, retaining only \(W>H\). On a good table the spatial address \(x\) is uniform on the units. The worker chooses a uniform \(k\in\{0,\ldots,K-1\}\), then a uniform integer \(j\in[2^k,2^{k+1})\), and forms \(W=[x]_N+Nj\). It requires primality and accepts with the additional rational-coin probability \(N2^k/W\). Consequently each prime \(H<W<Y\) is accepted with probability \(N/(K\varphi(N)W)\) per proposal. The conditional address weights are proportional to \(1/W\). Their normalizing sum is
\[
  \mathcal H_H=\sum_{H<W<Y,\ W\ {\rm prime}}\frac1W=5\log n+O(1).
\]
Indeed \(\log\log H=\log\log N+\log4\), and \(\log\log Y=6\log n+O(1)\). Requiring \(W>H\) preserves polynomial expected work and ensures every Jacobi value tested below is a sign.

For distinct squareclasses of positive odd \(h,h'\le H\), the character \(\chi=(\cdot/(hh'))\) is nonprincipal of modulus at most \(N^8\). The one-sided Dirichlet-series estimate in the prime-address proof gives
\[
 \sum_{W\le Y,\ W\ {\rm prime}}\chi(W)/W
 \le \log\log(2hh')+O(1)\le\log n+O(1).
\]
Removing primes through \(H\) costs at most \(\log n+O(1)\). Thus, on one accepted address, \((W/h)\) and \((W/h')\) disagree with probability at least \(3/10-o(1)\), uniformly over the pairs. In particular the probability is at least \(1/4\) for all sufficiently large \(N\). With
\[
   m=\lceil64\log(2H^2/\delta)\rceil
\]
independent accepted rows, Hoeffding's inequality and a union bound over at most \(H^2\) pairs give probability at least \(1-\delta\) that **every** pair of distinct squareclasses differs on more than \(m/8\) rows. Each fixed pair has lower-tail probability at most \(\exp(-m/32)\). The effective bounded initial range of \(N\) can be handled by trial division. The simultaneous event depends only on the prime addresses, so it applies to both tags on the same good table.

## Counting the square multiples and rounding

Throughout that event the odd candidates matching all the true labels are exactly \(h=sz^2\), with \(z\) positive and odd. Squarefreeness of \(s\) gives this description of the class, and \(W_i>H\) ensures every one of its members matches. With the inclusive endpoint \(h\le H\), the count is
\[
 A_s=\left\lfloor\frac{\lfloor\sqrt{H/s}\rfloor+1}{2}\right\rfloor,
 \qquad \left|2A_s-\sqrt{H/s}\right|\le 1 .
\]
This also holds when \(H/s\) is an exact square.

Suppose \(|\widehat A-A_s|\le\sqrt N/64\). For \(N\ge1024\), put \(u=N^2/\sqrt s\). Then
\[
 |2\widehat A-u|\le1+\sqrt N/32\le\sqrt N/16,\qquad
 u\ge N^{3/2}.
\]
For \(|z|\le1/8\), \(|(1+z)^{-2}-1|\le3|z|\). Applying this inequality with \(z=(2\widehat A-u)/u\) yields
\[
 \left|\frac{N^4}{4\widehat A^2}-s\right|
 \le\frac{3s^{3/2}}{N^2}\frac{\sqrt N}{16}\le\frac{3}{16}.
\]
Nearest-integer rounding therefore gives \(s\). A rational estimate can be used directly with integer arithmetic; an additional absolute error \(1/8\) in the final quotient also suffices. There is no factor-size guess. With two distinct nonzero tags on the same good table the conductors are distinct and at least one is proper. Verify the rounded divisors of \(N\) and retry on failure. The good-table probability and failed-attempt caps from the prime-address note apply if a count procedure with a stated success probability and cost is supplied. This proof uses the **exact label** branch. The signed mixture loss in the semiprime variant is an expectation and does not give the same match set.

If one instead has a reliable relative-error count with error strictly below one on every requested prefix, one can locate the least perfect match \(s\) by binary searching for the first nonzero count. The single-total statement above uses only one query per tag and specifies the required absolute error. Dividing the count by the number of candidates changes its accuracy requirement to order \(N^{-7/2}\).

## Two direct ways to estimate the count

Fix a separating transcript. Uniform candidate sampling from the \(M=(H+1)/2\) positive odd integers gives an unbiased one-trial estimator \(M\,1_{\rm match}\) with variance \(MA_s-A_s^2\). At \(H=N^4\) this is of order \(N^6/\sqrt s\). Each trial uses at most \(m\) publicly computable Jacobi tests.

Alternatively, draw a uniform subset \(S\) of the \(m\) rows and consider the exact signed sum
\[
 Z_S=\left(\prod_{i\in S}y_i\right)
       \sum_{\substack{1\le h\le H\\h\ {\rm odd}}}
       \prod_{i\in S}(W_i/h).
\]
The empty product is one. Averaging each inclusion bit proves \(\mathbb E_S Z_S=A_s\). In the second moment a pair \(h,h'\) survives precisely when its full sign vectors agree. Consequently
\[
 \operatorname{Var}_S Z_S
   =\sum_{\substack{d\le H\\d\ {\rm odd,\ squarefree}}} A_d^2-A_s^2
   =\Theta(H\log H),
\]
where \(A_d\) has the formula above with \(s=d\). For the upper bound, \(A_d^2\le H/d\). For the lower bound, \(A_d\ge\sqrt{H/d}/4\) for \(d\le H/4\), and the sum of \(1/d\) over these odd squarefree integers is \(\gg\log H\). Indeed at least \(X/2-X\sum_{j\ge3}j^{-2}\ge X/18\) positive integers up to an integer \(X\) are odd and squarefree. Partial summation gives the logarithm. Subtracting \(A_s^2\le H\) preserves the lower bound for large \(H\).

Thus even if an exact \(Z_S\) were supplied for free, the sample mean of independent subsets requires order \(N^3\log N\) samples for root-mean-square error \(\sqrt N/64\). Computing \(Z_S\) by ordinary candidate enumeration costs \(O(H)\) Jacobi evaluations after forming \(D_S=\prod_{i\in S}W_i\). Reciprocity expresses the summand on odd \(h\) as a Dirichlet character modulo a divisor of \(4D_S\). A compact description of that character gives its point values. The variance calculation prices this particular sample mean; it leaves open other algorithms for aggregate evaluation.

The inverse problem also differs from standard CRT decoding with supplied residue symbols: one Legendre sign permits \((W_i-1)/2\) nonzero residue classes at each known prime. Hanson, Vaughan and Zhang's Lemma 1 realizes a prescribed vector using a product of at most \(m\) elements of a spanning set, with height bound \(y^m\) for generators through \(y\). That bound does not impose the search range here. [Guruswami, Sahai and Sudan, *Soft-decision Decoding of Chinese Remainder Codes*](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf) · [Hanson, Vaughan and Zhang, *The Least Number with Prescribed Legendre Symbols*, Lemma 1](https://arxiv.org/pdf/1605.05584#page=4)
