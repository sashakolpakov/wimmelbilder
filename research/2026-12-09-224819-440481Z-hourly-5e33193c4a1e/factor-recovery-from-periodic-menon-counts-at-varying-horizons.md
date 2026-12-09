# Factor recovery from periodic Menon counts at varying horizons

Let \(n>1\) be odd. Choose a uniform divisor \(m\mid n\). Conditional on this choice the number \(C_j\) of zeros among \(j\) independent words on its Menon grid is binomial with parameters \(j,1/B_m\), where
\[
 B_m=m\prod_{p\mid m,\ p\nmid n/m}(1-1/p).
\]
For a written power of two \(M\ge 2\), take an independent uniform integer \(D\in[0,M/2)\). Observe just the bit
\[
 Y_j={\bf1}\{(C_j+D)\bmod M<M/2\}.
\]
The dither \(D\) can be discarded. A full count residue supplies this bit, as does a half-period interval test with its offset chosen before the draw. Each call uses fresh count and dither randomness. The bounds below count the bit calls and arithmetic separately from the cost of supplying those calls. [Menon grid sizes and the count receiver](factoring-from-a-binary-zero-count-on-one-menon-grid.md)

* For \(n=pq\) with distinct odd primes, a fresh uniform divisor on every call suffices. Use horizons \(0\le j<n\) and a public menu of \(O(\log n)\) periods. The expected number of calls and other bit work are polynomial in \(\log n\). One informative period is between \(64\sqrt q\) and \(128\sqrt q\), where \(q\) is the larger prime.
* For any odd input with at least two distinct prime factors, one uniform divisor retained throughout a batch suffices, with horizons below \(2^{22}n^3\). The calls within its batch are independent conditional on that divisor. The same polynomial bounds hold, with a fresh divisor for each new batch.
* At the longer horizon, fresh independent divisors on every call also suffice with a supplied upper bound \(H\ge\tau(n)\). This version costs \(\operatorname{poly}(H,\log n)\) calls and bit work.

Only the first harmonic of the periodic observation is needed for the informative frequency. The other harmonics and other grids contribute nonnegative masses in the search below. The labels of the chosen grids are never required.

## A positive frequency distribution from one bit

Write \(e(t)=\exp(2\pi i t)\). For fixed \(C_j=c\) the mean of the bit is the circular autocorrelation of the indicator of the first half-period, divided by its mean. Counting the overlap of the two halves gives
\[
 F(c)=1-2\|c\|_M/M
     =\sum_{\ell=0}^{M-1} a_\ell e(\ell c/M),\qquad
 a_\ell=2\left|\frac1M\sum_{d=0}^{M/2-1} e(-\ell d/M)\right|^2.
\]
Here \(\|c\|_M\) is the least absolute residue. The coefficients sum to one, are nonnegative, and \(a_1=2/(M^2\sin^2(\pi/M))\ge2/\pi^2\). These identities are for analysis. The algorithm uses a single returned bit per observation, without a loop over \(M\).

For a grid of size \(B\), put \(z_{B,\ell}=1+(e(\ell/M)-1)/B\). Its mean observation at horizon \(j\) is \(\sum_\ell a_\ell z_{B,\ell}^j\), which is real by conjugate symmetry. Let \(f(j)\) denote this mean, averaged over the grid for the fresh-divisor model and conditional on the retained grid for the batch model. Fix a horizon bound \(N\), and set \(g(0)=f(0)=1\) and
\[
 g(j)=(1-j/N)f(j)+(j/N)f(N-j),\qquad 0<j<N .
\]
A random choice with these probabilities followed by the appropriate bit supplies a bounded real score of mean \(g(j)\). At uniform input address \(j\), its cost is bounded by twice the bit supplier's cost averaged over uniform horizons, plus polynomial overhead. Both arguments \(j,N-j\) permute the nonzero addresses.

With \(\widehat g(k)=N^{-1}\sum_{j=0}^{N-1}g(j)e(-kj/N)\), folding the two terms gives
\[
 \widehat g(k)=\frac1N\sum_{|t|<N}(1-|t|/N) f(|t|)e(-kt/N).
\]
This is a probability distribution in \(k\). Indeed a component \(z=s e(\theta)\) with \(0\le s\le1\) contributes the Fourier coefficients \(s^{|t|}e(t\theta)\) in the folded sum, using conjugation at negative \(t\) and the conjugate symmetry of the mixture. These are the moments of a probability measure on the circle. For \(s<1\) its density is \((1-s^2)/|1-s e(x-\theta)|^2\), by the two geometric series, and for \(s=1\) it is a point mass. Its contribution at \(k\) therefore averages the nonnegative kernel
\[
 \frac1{N^2}\left|\sum_{u=0}^{N-1} e(u(x-k/N))\right|^2.
\]
These kernels sum to one over \(k\). When \(s=1\), a closest bin to \(N\theta\bmod N\) has mass at least \(4/\pi^2\) by the sine formula. Using \(s<1\) changes any bin by at most \(N(1-s)\), since \(1-s^{|t|}\le N(1-s)\) and the triangular weights divided by \(N\) sum to one. [Nearest-bin bound](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank)

For clarity, the heavy-bin search used here accepts scores at *written* addresses. Given a real score in \([-1,1]\) with mean \(g\), the [uniform-address energy search](mixed-fourier-frequencies-from-uniform-address-scores.md#an-interval-estimate-with-two-uniform-queries) lists every bin with \(|\widehat g(k)|\ge\gamma\) at constant success probability in \(\operatorname{poly}(\log N,1/\gamma)\) calls and other work. The proof estimates \(\sum_{k\in I}|\widehat g(k)|^2\) for an interval \(I\) by two independent scores at \(A,A+S\bmod N\). The mask \(A\) is uniform and the lag \(S\) has an explicit dyadic importance law for the interval Dirichlet kernel. The resulting scores have size \(O(1+\log N)\). Interval bisection retains all heavy bins with simultaneous error below \(\gamma^2/8\), and Parseval bounds the retained list by \(O(\gamma^{-2})\) per level. The same proof applies to even \(N\) by assigning the antipodal lag to one dyadic block. Each address is uniform conditional on the chosen interval and lag. Thus a bound on the bit supplier's mean runtime at uniform horizons suffices at every requested period. In the batch model use fresh scores conditional on the one grid, including when the addresses coincide. Its grid can be hidden and the proof conditions on it throughout each search.

## Reading a grid rate at the transition period

For a grid of size \(B\) put \(\alpha=1/B\), \(z=1+\alpha(e(1/M)-1)=s e(\theta)\), with \(0\le\theta\le 1/M\) at \(M\ge 8\). Let \(k_*\) be a nearest bin to \(N\theta\), in signed representatives. At the periods used below \(N\theta\) lies in the first quarter of the circle, so rounding gives the ordinary error at most \(1/2\). We use
\[
 N(1-s)\le 2\pi^2 N\alpha/M^2,\qquad
 |2\pi\theta-\alpha t|\le 6\alpha t^3,\quad t=2\pi/M\le1/2 .
\]
The first inequality follows by taking the real part of \(z\). For the second write \(\arg z=\arctan(\alpha\sin t/[1-\alpha(1-\cos t)])\). The denominator is at least \(1/2\), \(|\sin t-t|\le t^3/6\) and \(|x-\arctan x|\le |x|^3/3\) for \(x\ge0\). Consequently
\[
 \left|\frac{M k_*}{N}-\alpha\right|
 \le \frac{M}{2N}+\frac{24\pi^2\alpha}{M^2}.                 \tag{1}
\]
All candidates are read as signed integers. Negative or implausible rates can be discarded. The trigonometric expressions locate the useful bin in the proof and need no evaluation by the receiver.

For \(n=pq,\ p<q\), set \(N=n\). Try all dyadic periods from 2 through the first power of two at least \(128\sqrt n\), using integer comparisons. One satisfies \(64\sqrt q\le M<128\sqrt q\). Take the component for the smaller prime's grid \(B=p-1\), of probability \(1/4\). Then \(N\alpha\le 3q/2\), and \(N(1-s)<1/100\). The mass at the informative bin is at least
\[
 \tfrac14 a_1(4/\pi^2-1/100)>1/64 .
\]
Apply the search with \(\gamma=1/64\). For this bin \(y=M k_*\) obeys \(|y-n/(p-1)|\le M/2+1\) by (1). The function \(y\mapsto ny/(n+y)\) sends \(n/(p-1)\) to \(q\) and has derivative at most one for \(y\ge0\). The resulting estimate, rounded to an integer, is within \(66\sqrt q\) of the larger factor.

Use the [approximate-divisor completion lemma](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor) at every positive estimate and verify by division. For large \(q\) the useful estimate lies in \([q/2,2q]\). Searching a fixed multiple of its square-root radius takes a constant number of lattice calls of width at most \(\sqrt q/16\) at a useful center. Finitely small inputs allow direct trial division. Bad estimates use the same polynomial cap. The useful menu entry succeeds with constant probability even if the others are uninformative. Repeating the menu until verification proves the first result. It uses fresh grid choices and can accept costs averaged over uniform horizons for each period. Correctness at all menu entries suffices. Even if only the informative period is accurate, the argument still works given the same uniform expected-work bound at the other periods and independent fresh scores at the informative entry.

## Recovering a grid size on arbitrary odd inputs

Set \(N=2^{22}n^3\), still of \(O(\log n)\) bits. Try the dyadic periods through the first at least \(128\sqrt N\). For any \(1\le B\le n\) one entry satisfies \(64\sqrt{N/B}\le M<128\sqrt{N/B}\). Now \(N(1-s)<1/100\) and (1) gives
\[
 |M k_*/N-1/B|\le 64/\sqrt{NB}+24\pi^2/(4096N)<1/(4B^2).
\]
Thus rounding the reciprocal of the positive rate gives \(B\) exactly. Keep every candidate integer in \([1,n]\). If a single grid is retained, its informative bin has mass at least \(a_1(4/\pi^2-1/100)>1/16\). For fresh grids its mass is at least this quantity times the probability of the designated grid. In particular every single divisor has mass at least \(1/H\) under the stated upper bound. Use \(\gamma=1/32\) for the retained grid and \(\gamma=1/(32H)\) for fresh grids. Each individual useful grid size appears in the list with constant probability. No simultaneous guarantee across all divisors is needed.

For a candidate \(B\), try \(\gcd(B,n)\), then the successive gcds of \(n\) with \(u^{2^i h}-1\) for \(B=2^e h\), \(h\) odd, \(0\le i\le e\), and a fresh uniform unit \(u\). In a retained batch the [grid-size splitting proof](factoring-from-a-binary-zero-count-on-one-menon-grid.md#recovering-a-factor-from-the-count) gives a proper divisor with constant probability over the uniform choice of \(m\) and this unit when the correct \(B_m\) is in the list. The search has constant success conditional on every grid, and the unit for verification is independent of the search. In the fresh-grid case pick, just for the proof, \(m=p\) for any prime \(p\mid n\). If \(p^2\mid n\) the grid size is \(p\). Otherwise it is \(p-1\), and any second prime either fails the terminal exponent test with probability at least one half or separates on the two-adic ladder with at least that probability. Thus one useful component alone suffices. All returned divisors are verified. Primality and perfect powers are treated directly and proper factors can be processed recursively at their own moduli under the corresponding source contract.

With supplied factors the bits themselves are accessible in polynomial expected bit work, using independent uniform local divisor exponents and the [binary-size binomial sampler](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count). The semiprime conclusion needs access at varying horizons at the indicated periods. Exact equality tests at each proposed count, or periodic observations available only at one prescribed horizon, have different acquisition costs.

## A single retained count trajectory

There is another joint observation with the same all-input receiver. Retain one uniform divisor and one infinite sequence of independent Bernoulli trials of rate \(1/B_m\). Answer a query at horizon \(j\) using the number of successes in its first \(j\) trials, with a fresh independent dither for each query. The caller may request the horizons in any order. Conditional on the full trajectory, the scores used in the energy search are independent evaluations of one deterministic mean function, even for repeated horizons.

Fix \(B=B_m\) and use the same \(N=2^{22}n^3\) and dyadic period menu. By the maximal inequality for partial sums of independent centered variables, with probability at least \(5/9\),
\[
 \max_{j\le N}|C_j-j/B|\le \tfrac32\sqrt{N/B}.
\]
Indeed, at the first crossing of this bound the squared deviation is at least \(9N/(4B)\), and conditional on that stopped prefix the remaining centered sum has mean zero. The terminal variance is at most \(N/B\), so the crossing probability is at most \(4/9\). For \(B=1\) the deviations vanish identically.

Use the continuous triangle \(F(x)=1-2\|x\|_M/M\), which agrees with the mean bit at integer counts. The folded trace for the retained path differs in sup norm from the folding of \(F(j/B)\) by at most \(3/64\) on this event and at the useful period. The continuous triangle has absolutely convergent Fourier series in \(e(\ell x/M)\) with constant term \(1/2\) and coefficients \((1-(-1)^\ell)/(\pi^2\ell^2)\) for \(\ell\ne0\), by integrating on its two linear pieces. The folded deterministic comparison trace therefore has a nonnegative Fejér distribution and mass at least \(8/\pi^4\) at a closest bin to \(N/(MB)\). The actual trace keeps a coefficient greater than \(8/\pi^4-3/64>1/32\) there. Its other coefficients may have either sign. The squared-energy search applies as before. The rate read at this bin has error at most \(M/(2N)<1/(4B^2)\). Repeating with a fresh grid and trajectory gives a verified factor in constant expected batches.

With the factors known this trajectory interface also has polynomial expected work in the number and written lengths of the queries. Store successes over intervals between exposed horizons. A new largest horizon needs one fresh binomial increment. To split an interval of length \(s\) with \(t\) successes at an interior offset \(u\), draw the left count \(k\) with masses \(\binom{u}{k}\binom{s-u}{t-k}/\binom{s}{t}\) on the feasible integer interval. The ratio of successive masses there is \((u-k)(t-k)/[(k+1)(s-u-t+k+1)]\) and decreases. Binary search therefore finds a mode. The [dyadic rejection sampler and log-factorial evaluation](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) apply directly to this normalized unimodal mass function, including deterministic endpoints. Retain both counts. The latent positions of the successes remain uniform within each interval given its count, so the procedure supports adaptive query order.
