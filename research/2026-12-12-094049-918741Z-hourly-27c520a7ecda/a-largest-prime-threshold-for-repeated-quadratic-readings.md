# The largest prime factor as a threshold for repeated quadratic readings

Two groups of quadratic observations on one hidden parent give an all-input threshold for the largest prime factor. The input to the threshold test consists of two integer multiplicities. Its output is one bit, averaged over a newly generated unit for each draw. Constant absolute accuracy on its mean suffices. We also give an unconditional algorithm for ratios of the means at nearby multiplicities. At sufficiently large binary multiplicity, every adjacent ratio can be sampled as an exact coin in polynomial expected bit work. Determining the absolute height across a long interval is a separate step.

## A single bit with two multiplicities

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). For factor search, trial-divide through 11, test primality and handle perfect powers. The formulas below hold at all odd bases, including those with multiplicity. Fix integers \(h,t\ge1\). Draw a uniform unit \(b\bmod n\). For this particular \(b\), use the following conditional experiment:

* A common hidden parent \(U\) is uniform on the units before observation. Draw \(h+t\) independent monic quadratics, each with two uniform lower coefficients.
* For each quadratic, observe unit readings at \(U,U^2\). Locally at \(p^e\parallel n\), a unit evaluation is multiplied by an independent uniform unit square, and an evaluation divisible by \(p\) is replaced by an independent uniform unit. Prescribe \((1,1)\) for each of the first \(h\) quadratics and \((1,b)\) for each of the other \(t\).
* For the first quadratic let \(D=f(U)-f(U^2)\). Return the bit \({\bf1}_{D^L=0\bmod n}\). It is one exactly when **every** native prime divides \(D\).

Call the probability \(M_n(h,t)\). The external law of \(b\) is uniform, with the posterior normalized separately at each \(b\). The caller only needs the bit. This construction uses the local two-reading law in [Zero-displacement masses for two polynomial observations](https://github.com/sashakolpakov/wimmelbilder/blob/1635df9221c94991d07f2a2d579ec6f0151db87e/research/2026-12-12-091304-684017Z-hourly-2623dc796ab4/zero-displacement-masses-for-two-polynomial-observations.md). The two-group construction arose in discussion of conditioning several independent polynomials on a shared parent.

At \(p\mid n\) put \(u_p=2-1/p\), \(\delta_p=(2p-1)/p^2\), \(w_+=u_p^{h+t}\), \(w_-=u_p^h p^{-t}\), and
\[
 c_{p,\pm}=\delta_p+(1-\delta_p)\frac{w_\pm}{p-2+w_\pm},
 \qquad m_p(h,t)=\frac{c_{p,+}+c_{p,-}}2 .
\]
Then
\[
                         M_n(h,t)=\prod_{p\mid n}m_p(h,t).             \tag{1}
\]
Indeed, the parent \(U=1\bmod p\) puts the two sites together. Relative to independent uniform readings its one-pair weight is \(u_p\) for matching target signs and \(1/p\) for opposite signs. Every other field parent has distinct sites with weight one; there are \(p-2\) such units. Independence of the quadratics multiplies the weights. On the common-site branch the test pair collides surely. On a distinct-site branch both test targets equal one. Its independent field evaluations have probability \(1/p\) at zero and otherwise lie uniformly among the \((p-1)/2\) nonzero squares. Their coincidence probability is \(\delta_p\). Higher digits do not alter these field weights: an odd-prime principal unit has a unique principal-unit square root, and the zero branch uses a fresh fill. Finally, the posterior factors over the native prime powers conditional on \(b\); the Legendre signs of the external uniform \(b\) are independent and fair at all those primes. This proves (1) for repeated prime powers as well.

## Reading a largest-prime window

All logarithms in the following functions are natural. For \(x\ge5\) set
\[
 u(x)=2-1/x,\qquad
 H_t(x)=\frac{t\log x+\log(x-2)}{\log u(x)} .
\]
At \(p\), the negative-sign odds against the \(p-2\) other parents are \(u_p^{\,h-H_t(p)}\). The positive-sign odds are larger. The function \(H_t(x)\) increases strictly, with
\[
                  c(t+1)/x\le H_t'(x)\le C(t+1)/x                  \tag{2}
\]
for absolute \(c,C>0\). For the lower bound, \(t/x+1/(x-2)\ge(t+1)/x\), the logarithmic derivative of \(u\) is \(1/[x(2x-1)]\), and \(\log x/[(2x-1)\log u(x)]<1/2\) throughout \(x\ge5\). The last bound follows since \(\log x/(2x-1)\) decreases there and \(\log u\) increases. The upper bound follows by dropping the negative term in the derivative.

Write \(P\) for the largest prime factor of the trial-stripped input. The product (1) increases with \(h\). For example,
\[
 \begin{split}
 h\le H_t(P)-10 &\quad\Longrightarrow\quad M_n(h,t)<0.60,\\
 h\ge H_t(P)+8\log(20L) &\quad\Longrightarrow\quad M_n(h,t)>0.95 .
 \end{split}                                                       \tag{3}
\]
In the first line, the negative tag at \(P\) has probability \(1/2\) and gives \(c_{P,-}\le2/P+u_P^{-10}\); the positive-tag value is at most one. The other local factors are at most one. In the second line \(H_t(p)\le H_t(P)\) at every native base, so \(1-c_{p,\pm}\le(9/5)^{-8\log(20L)}<1/(20L)\). There are at most \(L\) factors. This argument does not require isolating a prime's sign, estimating the number of prime factors, keeping the tag between draws or assuming balanced factors.

Suppose a procedure supplies the mean with additive error at most \(1/20\), or independent bits whose mean has that accuracy. Search over integer \(h\) between a virtual lower endpoint zero and \(\lceil 10(t+1)(L+1)\rceil\) with the fixed comparison threshold \(0.76\). For bits, average \(O(\log(2+\log(t+1)+L))\) fresh readings per query, with a sufficiently large constant, so all the \(O(\log(t+1)+\log(2L))\) sample means have error at most another \(1/20\) with probability at least \(0.99\). Answers within the transition interval may differ arbitrarily. A low answer still implies \(h<H_t(P)+8\log(20L)\) and a high answer implies \(h>H_t(P)-10\). Binary search to adjacent endpoints thus encloses \(H_t(P)\) in a known interval of length \(O(\log(2L))\). The virtual lower endpoint satisfies its required inequality regardless of the accuracy of a hypothetical reading there.

For any estimated interval \([v,w]\) for \(H_t(P)\), (2) bounds the width of its inverse intersection with \([2^j,2^{j+1})\) by \(C 2^j(w-v)/(t+1)\). Certified endpoints can be rounded outward with an additional constant number of integer sites in each band. One implementation bisects the integer band using log enclosures accurate enough for an error of at most \(1/4\) in \(H_t(x)\), enlarging the requested value interval by two. An ambiguous comparison to a boundary can be treated as lying in this fixed enlargement; equivalently bisect using the approximated monotone function with a running lower and upper bracket. Since \(x\le n\), \(t\) has binary encoding and \(\log u(x)\) is bounded away from zero, only \(O(L+\log(t+1))\) working bits beyond constant guard factors are required. There is no equality test on logarithms.

In band \(j\), every block of \(2^{\lfloor j^2/L\rfloor}\) consecutive candidates can be searched for **all divisors** of \(n\) in deterministic \(\operatorname{poly}(L)\) time, using the linear small-root lattice and integer-root extraction. Since \(j-j^2/L\le L/4\), the outside work for a verified split is
\[
       \left(1+\frac{n^{1/4}\log(2L)}{t+1}\right)
                         \operatorname{poly}(L,\log(t+1)).          \tag{4}
\]
Failed trials return only verified factors or restart after scanning the same width budget. Primality tests and recurrence on the factors give full factorization under the same supplier on smaller inputs. [Deterministic divisor verification on a band](https://github.com/sashakolpakov/wimmelbilder/blob/1635df9221c94991d07f2a2d579ec6f0151db87e/research/2026-12-12-064212-858488Z-hourly-c2b6904448b9/finding-a-divisor-from-noisy-jacobi-window-thresholds.md#deterministic-divisor-verification-on-a-band)

At \(t=\lceil n^{1/4}\rceil\) the outside work is polynomial. Hence a uniformly quarter-priced **binary-multiplicity** supplier for the averaged bit gives an all-input \(L_n[1/4,O(1)]\) algorithm. An implementation that takes time linear in the number of explicitly written polynomials has a different consequence: if each bit cost \((h+t)\operatorname{poly}(L)\), choosing \(t=\lceil n^{1/8}\rceil\) would give \(n^{1/8}\operatorname{poly}(L)\) total work. Neither implementation follows from the ability to sample a single quadratic at two readings. Conversely a given full factorization suffices to evaluate (1) to \(b_0\) additive bits or to draw its bit in expected \(\operatorname{poly}(L,b_0,\log(h+t+1))\) or \(\operatorname{poly}(L,\log(h+t+1))\) work respectively. Evaluate logistic functions of the log odds, saturating past the requested absolute precision, and compare to a lazy uniform random number for the exact coin.

## What can be evaluated on the unfactored input

Given binary \(h,t\ge1,\ s\ge0\), and an accuracy parameter \(b_0\ge1\), the positive ratio
\[
                       R=\frac{M_n(h,t)}{M_n(h+s,t)}\le1
\]
has an unconditional deterministic relative approximation with error at most \(2^{-b_0}\) in
\[
 \left(1+n^{1/4}\min\!\left\{1,\frac{s+b_0+L}{t+1}\right\}\right)
       \operatorname{poly}(L,b_0,\log(h+s+t+1))                   \tag{5}
\]
bit work. This also gives an exact coin of this mean with the same form of expected cost, replacing \(b_0\) in the work bound by a constant. The kernel and all its active divisors enter this calculation on the actual input.

First remove primes through 11 and use their known factors directly in the ratio. If \(t\le100(b_0+L+1)\) or \(s\ge t\), all native primes can be found by scanning the divisor bands in \(O(n^{1/4}\operatorname{poly}(L))\) work, within an absolute constant of the first factor in (5). The same fallback handles bounded sizes. Otherwise put \(g=8(b_0+\log(20L)+4)\). List all primes dividing the remaining modulus satisfying the enlarged band test
\[
                    H_t(p)\in[h-g-2,h+s+g+2].                    \tag{6}
\]
Use outward tolerances as in (4); including extra primes in a fixed further enlargement is harmless. The total block count is at most the quantity in (5) times \(\operatorname{poly}(L)\), by (2). Filter each divisibility hit by primality and deduplicate. Thus multiplicities and composite divisors in the same band do not duplicate any Euler factor.

On every omitted prime the logarithmic change of \(m_p\) is \(O(2^{-b_0}/L)\) with a sufficiently small absolute coefficient. Indeed the positive-sign parent odds are at least \(u_p^t/n\), so the positive-sign collision rate is within \(n(9/5)^{-t}\) of one even at the first endpoint. For the negative-sign rate, (6) either leaves both endpoints below the transition by \(g\), or leaves both above by \(g\). In the former case each rate lies within \((9/5)^{-g}\) of the *same* \(\delta_p\), in the latter within that tolerance of one. In both cases \(m_p\ge (1-n(9/5)^{-t})/2\). These bounds and the given constants make the total omitted log change less than \(2^{-b_0-3}\). This cancellation is why no count of the unfound primes is needed. Evaluate the ratios at the listed primes and the stripped primes using log odds, summing their logs with another \(2^{-b_0-3}\) error allowance. Guard precision polynomial in \(L,b_0,\log(h+s+t+1)\) controls multiplication of logarithms by the binary counts. In the fallback, \(m_p\ge\delta_p\ge1/p\), so the needed log guard for a factor is at most \(O(L)\) additional bits. Exponentiation gives the claimed relative precision.

For the exact Bernoulli draw, compare the ratio enclosures at successively finer precision to one independent uniform binary fraction. The chance of still needing level \(j+1\) after level \(j\) is \(O(2^{-j})\) because relative error also bounds absolute error here. Summing (5) with these tail weights pays its displayed expected bound. At \(s=1,\ t\ge n^{1/4}\) this supplies **each adjacent ratio** at polynomial expected cost on every input. Multiplying a numerical number of such ratios to span an interval of length comparable to \(tL\) is outside that invoice.

## An exact unconditional draw and its rare conditional version

Take \(t\ge\max(\lceil n^{1/4}\rceil,1000L)\), \(K=\lceil10(t+1)(L+1)\rceil\), and \(1\le h\le K\). Put \(d_h=1-M_n(h,t)/M_n(h+1,t)\). One can draw a uniform binary-encoded \(h\) and a Bernoulli bit with conditional mean \(d_h\) in expected polynomial work in \(L,\log t\), by (5). If a procedure instead draws \(h\) conditional on this bit being one, a factor can be recovered with constant probability in polynomial outside work. This remains true at sufficiently small constant total variation error in that conditional draw.

For the proof use the trial-stripped modulus of the factor search. Write \(Z=\sum_{h=1}^K d_h\) and \(\omega=\omega(n)\). Since \(\prod_{h=1}^K(1-d_h)=M_n(1,t)/M_n(K+1,t)\), (3) gives \(Z\ge 1-0.60/0.95>1/3\). Also \(Z\le\log [M_n(K+1,t)/M_n(1,t)]\le C\omega\), since the positive sign gives each \(m_p(1,t)\ge 0.49\). Thus the unconditional positive-bit probability lies between \(1/(3K)\) and \(C\omega/K\).

With \(G=C_0(L+\log(t+2))\) for a sufficiently large absolute constant, the contribution to \(Z\) from heights satisfying \(|h-H_t(p)|>G\) for every \(p\mid n\) is less than \(1/12\). In detail a local successive difference of the negative-sign logistic fraction is at most \(2u_p^{-|h-H_t(p)|}\): writing its odds as \(x\), the change is \((u_p-1)x/[(1+x)(1+u_px)]\). The positive-sign change is at most \(n u_p^{-t-h}\). All \(m_p\ge0.49\); hence \(d_h\) is bounded by a constant times the sum of these two bounds over native primes. The negative-sign error over all excluded sites is \(O(K\omega(9/5)^{-G})\); the positive-sign error over the entire interval is \(O(\omega n(9/5)^{-t})\) by geometric summation. The displayed restrictions on \(t\) and \(G\) suffice. The conditional \(h\) therefore lands within \(G\) of a native centre with probability at least \(3/4\). List all divisors in the inverse \(H_t\)-window as in (4). Its block cost is \(O((1+n^{1/4}G/t)\operatorname{poly}(L,\log t))\), polynomial here. Every prime divisor of a composite input is a verified split, including when several centres overlap.

Conversely, full factors give an expected-polynomial-cost conditional draw even at these binary multiplicities. For each native prime find an integer \(v_p\) within two of \(H_t(p)\) by guarded logarithms. An envelope for \(d_h\) on \(1\le h\le K\) is a sufficiently large constant times
\[
 \sum_{p\mid n}\left(2^{-\lfloor |h-v_p|/2\rfloor}
                          +2^{-\lfloor |h|/2\rfloor}\right).
\]
It follows from the preceding local difference bounds, \(\log(9/5)>(\log2)/2\), and \(nu_p^{-t}\le1\). Extend the envelope to all integer heights. Each term has the same absolute constant mass. Choose a term uniformly and draw a signed offset from its two-sided geometric weights. Reject heights outside the range, and otherwise accept with probability \(d_h\) divided by the full envelope. Since \(Z>1/3\), this uses \(O(1+\omega)\) proposals on average. To evaluate that last coin, the selected term bounds the denominator from below; \(O(1+|\text{offset}|)\) extra guard bits suffice beyond the accuracy for a lazy comparison and the ordinary input guards. Distant envelope terms are evaluated with truncation at the working precision. The selected geometric offset has all fixed moments bounded. This proves the stated cost without a scan over \(K\).

The normalization responsible for the remaining problem is now explicit. An unconditional positive bit has probability \(O(\omega/K)\). Individual near-height ratios and the unconditional height/bit pair are attained. Efficiently selecting a height from their normalized positive part, or pricing the absolute reading in (3), remains open.

## Finite checks

An independent enumeration on \(n=9,15,25,35\) covered 44,186 pairs of a monic quadratic and a unit parent. It recovered (1) in all 64 tests with \(1\le h,t\le4\). The order of normalization matters in these tests. For \(n=15,h=t=1\), sampling the target uniformly and normalizing its posterior gives \(285/637\). Weighting the targets by their forward probabilities gives \(1/2\). A separate rational sweep verified 50 instances of the lower threshold, 967 instances of the upper threshold and 960 ratio identities.

A large-count check used \(1009\cdot1013\), \(17^2\cdot31\cdot53\) and \(13\cdot65537\cdot1000003\) at \(t=2^{12},2^{64}\). All 56 comparisons of ratios at shifts 1 and 9 met the requested 30-bit relative accuracy. At \(2^{64}\), bisection took 71, 72 and 73 comparisons, respectively. In each case the resulting two-integer search interval contained the largest prime. The test supplied the input factors to evaluate the absolute curve. It used direct divisibility checks to verify the short search intervals on these examples. The asymptotic divisor-search cost and the distinction between the absolute curve and the attained adjacent readings come from the proofs above.
