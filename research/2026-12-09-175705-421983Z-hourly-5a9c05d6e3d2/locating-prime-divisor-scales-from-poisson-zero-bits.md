# Locating prime divisor scales from Poisson zero bits

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and let \(0<\varepsilon,\eta\le1/2\) be written rationals. At threshold \(1\le k\le n\), a uniform constrained quadruple \((x,y_1,y_2,y_3)\bmod n\) satisfies \((y_i\prod_{a=1}^k(x-a))^L=0\bmod n\). It records the words \(w_i=x+y_i\bmod n\). Condition \(b\) independent records on equality of their entire ordered triples. Weight the resulting triple by one centered Poisson kernel \(P_r(d/n)\), where \(d=w_3-w_1\bmod n\) and \(0\le r<1\) is rational. The observation is **only the bit** \(\mathbf1_{d=0}\) in a fresh normalized draw. [The local experiment and its difference marginal](factoring-from-poisson-marked-differences-of-three-projections.md#one-centered-mark-and-a-gcd-of-the-other-difference)

Using these bits on the original modulus, one can return integer intervals \([a,b']\subseteq[2,n]\) of width \(b'-a\le\varepsilon a\) such that, simultaneously with probability at least \(1-\eta\),

* every distinct prime divisor of \(n\) belongs to a returned interval, and
* every returned interval contains a prime divisor of \(n\).

The call count and additional bit work are polynomial in \(L,1/\varepsilon,\log(1/\eta)\) and the input bit lengths. The binary replication counts satisfy \((1+1/k)^b-1\le k+2\). The intervals give relative brackets for the least and largest prime even when several prime bases have close scales. An interval can contain multiple primes. The result is a reduction from supplied observations.

## Measuring the contribution from larger primes

Set \(\lambda=(1+1/k)^b-1\) and \(v_p=\lambda(p-k)/p^2\) for \(p\mid n,\ p>k\). The marginal weight before marking is \(G(d)=\prod_{p>k,\,p\mid(n,d)}(1+v_p)\). Indeed the local common-word weight gains \(\lambda\) when all words agree outside the \(k\) menu residues. At \(p\mid d\), averaging over the remaining difference and the first word gives extra weight \(\lambda(p-k)/p^2\). Higher digits are uniform. All products below are over distinct prime bases. Put \(Z_1=G(0)\) and let \(Z_*(r)\) be the mean of \(G\) under the punctured base Poisson distribution. The true zero probability \(P\) satisfies
\[
  \log\frac{P}{1-P}-\log\frac{P_r(0)}{Q_n(r)}
       =\log Z_1-\log Z_*(r),\qquad Q_n(r)=\sum_{d=1}^{n-1}P_r(d/n).
\]
For every divisor \(S\mid n\), the punctured mass on multiples of \(S\) is at most \(1/S\). On either signed half each positive distance divisible by \(S\) ends a block of \(S\) distances of at least its mass. Expanding \(G\) over squarefree \(S\) now gives
\[
             1\le Z_*(r)\le\prod_{p>k,\,p\mid n}(1+v_p/p).
\]

For \(k\ge2\), take \(b\) to be the nearest integer to a rational approximation within \(1/4\) of \(\log(1+k)/\log(1+1/k)\). This costs polynomial bit work since \(\log(1+1/k)\ge1/(k+1)\). Its distance to the exact quotient is less than one. Hence \(k-1\le\lambda\le k+2\) and \(v_p\le(1+2/k)/4\le1/2\). Define the real function
\[
 F(x)=\sum_{p\mid n}g(x/p),\qquad
 g(t)=\begin{cases}\log(1+t-t^2)&0\le t\le1,\\0&t>1.\end{cases}
\]
At integer \(k\) replacing \(\lambda\) by \(k\) in \(\log Z_1\) gives exactly \(F(k)\). The change is at most \(2\sum_{p>k,\,p\mid n}1/p\le2L/k\), while \(\log Z_*(r)\le L/k\). Thus subtracting the known base log odds estimates \(F(k)\) to deterministic error at most \(3L/k\), uniformly over widths. At \(k\ge n\), use \(F(k)=0\) directly.

## Choosing a width with measurable zero probability

Factor \(n<16\) directly. For \(n\ge16,\ 2\le k<n\), use the rational widths \(r_i=1-2^{-i}\) for \(0\le i\le\lceil\log_2 n\rceil\). At \(r_0=0\), \(P\le Z_1/n\le n^{\log_2(3/2)-1}<1/3\), using \(\omega(n)\le\log_2 n\). At the last width the base zero mass is at least \(2/3\), and \(G(d)\le G(0)\) gives the same lower bound on \(P\). In fact, at distance \(1\le h\le n/2\) the kernel satisfies
\[
 R_h(r)=\frac{P_r(h/n)}{P_r(0)}
   =\left(1+\frac{4r\sin^2(\pi h/n)}{(1-r)^2}\right)^{-1}.
\]
At the last width, \(R_h\le1/(8h^2)\) by \(r\ge1/2,\ n(1-r)\le1\) and \(\sin(\pi h/n)\ge2h/n\). Sum both halves using \(\sum_{h\ge1}h^{-2}\le2\).

The reciprocal true odds are a positive sum of the ratios \(R_h\) times \(G(d)/G(0)\) over \(d\ne0\). Each ratio decreases, with absolute log derivative at most \(4/(1-r^2)\le4/(1-r)\), by differentiating and maximizing over the squared sine. The odds therefore increase by at most a factor \(16\) per grid step. At the first crossing of odds one, the true probability lies between \(1/2\) and \(16/17\).

Estimate the probability at each width to additive \(0.01\) and take any width with empirical value in \([0.48,0.96]\). On the joint accuracy event at least one qualifies, and its true \(P\) belongs to \([0.47,0.97]\). If none qualifies return a failure indication. At the selected width use fresh samples to estimate \(P\) to \(v/128\), for a desired log-odds error \(0<v\le0.01\). Clip the estimate to \([0.45,0.98]\), on which the derivative of the log odds is at most \(52\). This leaves at least half the \(v\) budget for numerical evaluation. The base sum satisfies
\[
 Q_n=n(1+r^n)/(1-r^n)-(1+r)/(1-r),\qquad
 Q_n\ge(n-1)(1-r)/(1+r),
\]
by the Fourier series of the Poisson kernel and its pointwise minimum. Since \(1-r\ge1/(2n)\), binary powering and elementary logarithms require \(O(L+\log(1/v))\) working bits up to absolute constant factors, including cancellation in \(Q_n\). Consequently \(F(k)\) is estimated to \(v+3L/k\). To estimate one probability to absolute error \(a\) with failure allowance \(\rho\) takes \(O(a^{-2}\log(2/\rho))\) independent observations by Hoeffding's inequality. [Base grid sums and precision](centered-poisson-marks-of-shared-coordinate-projections.md#one-dimensional-sampling-and-precision)

## Detecting the change of slope

On \(0<t<1\), \(g''=-2/(1+t-t^2)-(1-2t)^2/(1+t-t^2)^2\) lies in \([-3,0]\). At \(t=1\) the derivative jumps from \(-1\) to zero. Thus \(F''\), as a distribution on the positive axis, is the sum of point masses of coefficients \(1/p\) at \(p\mid n\) and an ordinary nonpositive function. On \([N-H,2N+2H]\) with \(0<H\le N/2\), each contributing smooth term comes from \(p\ge N/2\) and is at most \(12/N^2\) in magnitude. For \(k\in[N,2N+H]\) integration against the triangular kernel gives
\[
 F(k+H)-2F(k)+F(k-H)=
 \sum_{p\mid n}\frac{(H-|k-p|)_+}{p}-E,\qquad 0\le E\le12LH^2/N^2 .
\]
This follows also by integrating the first derivative on the two adjacent intervals, accounting for each jump. The triangle has area \(H^2\); a prime at either endpoint contributes zero.

Use the dyadic bands \([N,2N]\), \(N=2^i\le n\), and put \(\alpha=\min(\varepsilon/8,1/(1000L))\), \(H=\lfloor\alpha N\rfloor\). If \(H<2000L\), scan the integers in the band up to \(n\) directly, testing primality and divisibility and emitting the singleton of each prime divisor found. All such bands lie below \(2(2000L+1)/\alpha\). Otherwise take centers \(k=N+jH\) for \(0\le j\le\lceil N/H\rceil\). Every point of the band lies within \(H/2\) of a center, including at its boundaries. Evaluate \(F\) at \(k-H,k,k+H\), using \(v=H/(400N)\) above. Their arguments are at least \(N/2\), and \(3L/(N/2)\le0.003H/N\). Each estimate thus has error below \(0.01H/N\) on the accuracy event. Virtual arguments at or above \(n\) require only the known value zero.

Retain the center if its estimated second difference exceeds \(0.1H/N\). A window with no prime divisor in its interior has true difference at most zero. The estimation error is at most \(0.04H/N\), so such a window cannot pass. Conversely, if \(p\in[N,2N]\) is a prime divisor, a center within \(H/2\) has true difference at least \(H/(4N)-12LH^2/N^2\ge0.238H/N\). Report \([k-H,k+H]\cap[2,n]\) for each passing center, removing duplicate intervals if desired. Clipping retains each witnessed prime and leaves width at most \(2H\le\varepsilon(N-H)\). For the least prime bracket one may use the smallest left endpoint and smallest right endpoint among all returned intervals. The maxima of the two endpoints likewise bracket the largest prime.

There are \(O(L/\alpha)\) centers on the sampled bands since \(H\ge\alpha N/2\) there. Each needs at most three width scans and three selected-width estimates. Their total number of individual empirical estimates has a deterministic polynomial upper bound \(J\), for instance \(100(1+L)^2/\alpha\) rounded up. Give each estimate failure allowance \(\eta/J\), including each selected width conditional on the scan. Fresh samples and a union bound give the simultaneous conclusion. The reciprocal requested precision is \(O(1/\alpha)\). The rational widths have \(O(L)\) bits, all loop lengths are capped, and numerical clipping and failure returns keep the work polynomial even on inaccurate sample paths.

## Resolution of one near-threshold comparison

Suppose \(n=pq\), \(p<q\), and \(p\le k=q-a<q\) with \(\lambda\le Ck\). Only \(q\) contributes, with \(v_q\le Ca/q\). Compare the zero bit at this fixed threshold to a hypothetical baseline bit obtained by setting \(G=1\) at the same width. For every width the true odds are the baseline odds multiplied by \(R=Z_1/Z_*\in[1,1+v_q]\). If the baseline probability is \(\theta\), the true probability differs by \(\theta(1-\theta)(R-1)/(1+\theta(R-1))\). The Bernoulli chi-square divergence is at most \(v_q^2\theta(1-\theta)\le v_q^2/4\). This also bounds relative entropy. By the entropy chain rule, even \(T\) adaptive width choices at this fixed threshold give joint relative entropy at most \(T(Ca/q)^2/4\). Pinsker's inequality shows that distinguishing the two responses with fixed positive advantage costs \(\Omega_C((q/a)^2)\) bits in this comparison model. The conclusion concerns this one near-threshold contrast. The interval algorithm uses several thresholds and gives relative scale information.

The scalar observation and the question of isolating several prime scales arose in discussion with ROOT.
