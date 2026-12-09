# Factoring integers with bounded total prime multiplicity from noisy midpoint decisions

For \(n>1\), put \(\Omega(n)=\sum_{p^a\parallel n}a\) and \(B_n(u)=[n\mid\binom{2u}{u}]\). For each fixed \(r\) there is an \(\varepsilon_r>0\) such that the following holds. Suppose \(\Omega(n)\le r\) and a repeatable function \(g:\{0,\ldots,n-1\}\to[0,1]\) satisfies
\[
 \frac1n\sum_{u<n}|g(u)-B_n(u)|\le\varepsilon_r .
\]
A single randomized algorithm, independent of \(r\) and \(\varepsilon_r\), finds a verified proper divisor of every composite \(n\) in expected polynomial time and queries in \(\log n\), with constants depending on \(r\). Every index sum starts at zero. Queries during each split use the original modulus and range. Boolean answers suffice. For real readings, assume access at requested binary precision and charge its cost. Complete factorization follows when the guarantee holds at recursive inputs. Midpoint divisibility and ordinary inclusive midpoint equality are equivalent for odd moduli. [Fixed-modulus midpoint decisions](fixed-modulus-midpoint-divisibility.md)

For two distinct primes the lower-half positive mask has a large coefficient at the exact nonunit frequency \(n/p\), where \(p\) is the larger prime. Here the frequency can move. Its distance from \(1/p\) in cycles per index is small enough to recover \(p\) by taking a reciprocal. [Two-prime Fourier reduction and sample bank](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

## A frequency test uniform in the input

Write \(e(x)=\exp(2\pi i x)\). Handle even inputs, primes and perfect powers by division, primality testing and integer-root tests, recursing on a composite root as needed. In the remaining proof \(n\) has at least two distinct odd prime factors. Put \(P=p^a=\max_{p_i^{a_i}\parallel n}p_i^{a_i}\). Only the analysis uses this choice.

**Frequency lemma.** For fixed \(r\) there is an integer \(S\ge2\) such that either \(n\) has a prime factor at most \(S\), or some \(c=2^{-b}\) with \(1\le b\le S\) and some real frequency
\[
 \xi=\frac{\sigma}{p}+\sum_{a<j\le r^2}\frac{\ell_j}{p^j},
 \qquad \sigma\in\{-1,1\},\qquad \ell_j\in\mathbb Z,\quad |\ell_j|\le S ,
\]
satisfy
\[
 \left|\frac1n\sum_{u<cn} B_n(u)e(\xi u)\right|\ge 1/S. \tag{1}
\]
When \(p>\sqrt n\) all the \(\ell_j\) may be taken zero.

Suppose the lemma fails for a fixed \(r\). For each increasing integer \(S\) choose a failing \(n\). Its least prime tends to infinity. Take a subsequence with a fixed number of prime factors, fixed exponents \(a_i\) after ordering the primes, and a fixed slot for \(P\). Also fix which side of \(\sqrt n\) contains \(p\). Since \(n\le P^{\#\{p_i\}}\le p^{r^2}\), only \(j\le r^2\) can contribute a carry in base \(p\) on the lower half. After a further subsequence, each \(n/p^j\), \(a<j\le r^2\), either has a finite limit or tends to \(+\infty\). Call the divergent set \(J\). Choose one fixed dyadic \(0<c\le1/2\) small enough that \(cn/p^j<1/2\) for every bounded ratio eventually.

Let \(G(x)=\max(0,\sin(2\pi x))\) on the circle and put \(Q(u)=\prod_{j\in J}G(u/p^j)\), with the empty product one. For odd \(p_i\), the \(j\)-th term in the factorial valuation of \(\binom{2u}{u}\) is the carry indicator \([\{u/p_i^j\}>1/2]\). If \(Q(u)>0\) and \(u<cn\), every base-\(p\) carry beyond position \(a\) vanishes. Hence \(B_n(u)=1\) there forces all the first \(a\) carries, including \(\{u/p\}>1/2\). Conversely, if all the fractions \(\{u/p_i^j\}\), \(1\le j\le a_i\), exceed \(1/2\), every required prime power divides the binomial. Thus throughout the window
\[
 B_n(u)(-\sin(2\pi u/p))Q(u)
 \ \ge\ G(-u/p)\prod_i\prod_{j=1}^{a_i}G(-u/p_i^j)\,Q(u)\ \ge0 . \tag{2}
\]

## Positive mass for simultaneous carry conditions

Form the vector \(v_n\) with coordinates \(-n/p_i^j\) for every \(i\) and \(1\le j\le a_i\), followed by \(+n/p^j\) for \(j\in J\). Its dimension \(d\) is fixed on the subsequence. Every fixed \(k\in\mathbb Z^d\) satisfies \(k\cdot v_n=o(n)\). By a diagonal subsequence, each \(k\cdot v_n\) either converges finitely or diverges in absolute value. The subgroup \(\Lambda\) of integer vectors with finite limit is saturated, meaning \(mk\in\Lambda\) for a nonzero integer \(m\) implies \(k\in\Lambda\). The limits are additive on \(\Lambda\), so there is \(w\in\mathbb R^d\) with \(k\cdot w=\lim k\cdot v_n\) on \(\Lambda\), by solving on a lattice basis.

The real span \(V\) of \(\Lambda\) contains no nonzero vector with every coordinate nonnegative. First take an integer vector \(k\ge0\). Any positive coefficient on a negative coordinate of \(v_n\) contributes at most \(-n/P\), whereas all the positive contributions are \(O_k(n/(pP))\). Here \(p\to\infty\) and \(n/P\to\infty\) because a second distinct prime divides \(n/P\). A nonzero nonnegative combination involving only positive coordinates diverges by definition of \(J\). Finally, if the rational subspace \(V\) met the nonnegative coordinate simplex \(\{z_i\ge0,\ \sum z_i=1\}\), their intersection would be a nonempty rational polytope and would have a rational point. Clearing denominators would give a nonzero nonnegative integer point of \(V\), which belongs to \(\Lambda\) by saturation.

There is consequently a \(y\in V^\perp\) with every coordinate strictly positive. Indeed, take a point \(z\) of the simplex minimizing distance to \(V\), and put \(y=z-\operatorname{proj}_V z\). Minimality along the segment from \(z\) to any coordinate unit vector gives \(y_i\ge y\cdot z=\|y\|^2>0\).

Let \(H=\{\theta\in(\mathbb R/\mathbb Z)^d:k\cdot\theta=0\bmod1\ \text{for all }k\in\Lambda\}\). Its uniform probability measure has Fourier transform \(1_\Lambda\). A basis of the saturated lattice extends to an integer unimodular basis, in whose torus coordinates the constraints set the first \(\operatorname{rank}\Lambda\) angles to zero. For each continuous function \(h\) on the torus,
\[
 \lim\frac1n\sum_{u<cn} h(u v_n/n)
   =\int_0^c\int_H h(\theta+t w)\,d\theta\,dt . \tag{3}
\]
For \(h(\theta)=e(k\cdot\theta)\) with \(k\in\Lambda\), this is a Riemann sum with \(k\cdot v_n\to k\cdot w\). Otherwise the absolute value of the left sum is at most \(1/(n|\sin(\pi k\cdot v_n/n)|)\to0\), using both divergence of \(|k\cdot v_n|\) and \(k\cdot v_n=o(n)\). Uniform trigonometric polynomial approximation gives (3) for continuous \(h\).

The right-hand function of (2), in these signed coordinates, is the product of \(G\) over all coordinates, with the \(-n/p\) coordinate counted twice. This fixed continuous function is positive on \((0,1/2)^d\). For sufficiently small \(s>0\), \(sy\bmod1\) belongs to both that box and \(H\). A relatively open neighborhood in \(H\) has positive uniform measure, and small translates by \(tw\) keep a smaller neighborhood inside the box. Thus (3) gives a strictly positive limit for the right side of (2) averaged with \(1/n\) on \(u<cn\).

The left average therefore has a fixed positive lower bound along the subsequence. Approximate each gate \(G\) uniformly by a trigonometric polynomial to a sufficiently small fixed error. Since \(|J|\) is fixed and the other multipliers are bounded by one, the resulting average retains a positive lower bound in magnitude. Expanding those polynomials and the single sine gives a fixed finite linear combination of the averages in (1), with bounded integer harmonic orders and a fixed finite sum of absolute coefficient sizes. Some average has magnitude bounded below by a positive constant independent of position along the subsequence. If \(p>\sqrt n\), then \(a=1\) and \(J\) is empty, so the only frequencies in the expansion are \(\pm1/p\). The dyadic window exponent, harmonic orders and reciprocal magnitude are eventually all within the increasing \(S\), contradicting the defining failure. This proves the frequency lemma.

## A search with uniform expected cost

Run integer stages \(t=2,3,\ldots\). At stage \(t\), try trial division through \(8t\) and set \(W=tn\). For each \(c=2^{-b}\), \(1\le b\le t\), use the repeatable signal on \(\mathbb Z/W\)
\[
 h_c(u)=1_{\{0\le u<cn\}}g(u),\qquad 0\le u<W,
\]
with zero outside the window. The significant-frequency algorithm lists every frequency of normalized magnitude at least \(t^{-2}\) with probability at least \(3/4\), in work polynomial in \(t,\log n\) including a cap on the number of visited frequency intervals. Use fresh sample banks. For each listed nonzero frequency, take its centered representative \(k\) and test all integers within \(8t\) of \(W/|k|\) for a proper gcd with \(n\). Only a verified divisor terminates a search. [Frequency listing, sampling law and precision](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

To check this schedule, fix \(S\) from the lemma and take \(\varepsilon_r=1/(4S)\). For all sufficiently large \(t\) compared with \(S\), trial division succeeds if \(p\le8t\) or if \(n\) has any prime factor at most \(S\). Otherwise use \(c,\xi\) from (1) and round \(W\xi\) to the nearest integer \(k\). On the native \(1/n\) scale, replacing \(B_n\) by \(g\) costs at most \(\varepsilon_r\), and frequency rounding costs at most \(\pi/t\) since \(u<n\). The normalized magnitude on the padded grid is at least \((1/S-\varepsilon_r-\pi/t)/t>t^{-2}\). Changing the Fourier sign negates the centered frequency. Approximating bounded answers to the precision prescribed by the listing algorithm is included in its error budget.

When \(p>\sqrt n\), \(W\xi=\pm W/p\) is an integer and the reciprocal is \(p\). Otherwise \(p^2\le n\), and the nearest integer satisfies
\[
 \left|\frac{|k|}{W}-\frac1p\right|
 \le\frac{2S}{p^2}+\frac1{2W}\le\frac{2S+1}{p^2},
\]
using \(\sum_{j>a}p^{-j}\le 2/p^2\). For sufficiently large \(t\) relative to \(S\) and \(p>8t\), the rounded frequency lies strictly between zero and one half in magnitude after division by \(W\), and \(|W/|k|-p|\le 2(2S+1)<8t\). The list therefore supplies a proper factor.

Each stage costs \(\operatorname{poly}(t,\log n)\). In every stage beyond a fixed \(t_0(r)\), conditional on reaching it, the bank for the useful cutoff gives a divisor with probability at least \(3/4\). The probability of reaching stage \(t_0+j\) is at most \(4^{-j}\), which makes the expected sum of the stage costs polynomial in \(\log n\). No advance stopping bound from the compactness argument is needed. The constants and permissible error depend on \(r\). The two families with unbounded multiplicity in the cited two-prime note exhibit arbitrarily accurate constant answers on their original uniform index domains.
