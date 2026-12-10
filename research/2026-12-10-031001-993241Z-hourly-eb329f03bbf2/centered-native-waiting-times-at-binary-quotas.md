# Centered native waiting times at binary quotas

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Independent uniform units modulo \(n\) equal one with probability \(1/B\). Write \(W_K\) for the time of the \(K\)-th such success. For every written binary \(K\ge1\), **the whole signed integer \(W_K-KB\) has an exact sampler of expected bit cost polynomial in \(L+\log(2K)\)**. The same construction supplies the centered process at adaptively increasing quotas on one path. A previous construction for the large native quota used a truncated normal and a relative local estimate. Here we use the exact waiting-time mass on its central range and treat small quotas by convolution. [Sampler at the native quota](sampling-the-centered-native-waiting-time.md)

At dyadic cutoffs \(X\) capped at \(n\), trial division gives \(x_X=n\prod_{p\mid n,\ p\le X}(1-1/p)\). Both \(x_X\) and \(B\) lie in \([n/(L+1),n]\), and \(0\le x_X-B\le nL/X\). The first bound follows by ordering the distinct prime bases, the second by summing \(1/p\) over missing bases. A cutoff costs \(O(X\operatorname{poly}(L))\) bit work. To compare a smooth probability at \(B\) to a uniform threshold, keep the same threshold throughout. A comparison error bound \(D/X\) including numerical rounding gives probability at most \(O(\min(1,D/X))\) of reaching the next cutoff, before inspecting the threshold. With complete factors, further precision has a geometric unconditional tail. [Held-threshold comparison](sampling-a-mixed-clock-residue-from-low-totient-bits.md#deterministic-partial-totients-and-a-single-random-comparison)

With a known success parameter, a waiting time at a binary quota can be sampled in expected polynomial work in the written lengths. Draw binomial counts on independent doubling time blocks, then use hypergeometric bisection to locate the target success in its block. Past horizon \(u\), Markov's inequality bounds the survival probability by \(KB/u\), paying for the bit length of very late hits. We use this also when a bounded initial range of \(n\) is dealt with by direct factorization. In the remaining proof take \(n\) sufficiently large that \(n/(L+1)\ge4\). [Exact count and waiting-time arithmetic](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

## One geometric wait, including its moving endpoint

Interpolate the centered mass at each integer \(z\) by setting \(p_x(z)=0\) for \(z<1-x\). On the allowed side use
\[
           p_x(z)=x^{-1}(1-1/x)^{x+z-1}.
\]
At \(x=B\) this gives the exact discrete law. Propose \(z\) from the public centered geometric of mean parameter \(n\), with mass \(g(z)=p_n(z)\) on \(z\ge1-n\). This known-parameter draw costs polynomial expected bit work and \(\mathbb E_g |z|\le2n\). For any allowed \(x,z\),
\[
  \frac{p_x(z)}{g(z)}
   =\frac nx\left(\frac{1-1/x}{1-1/n}\right)^{x+z-1}
             (1-1/n)^{-(n-x)}
   \le e^2 n/x .
\]
Take an integer \(H\ge e^2(L+1)\) of order \(L+1\). Accept the proposal with probability \(p_B(z)/(Hg(z))\), using zero on the excluded side. This has mean acceptance \(1/H\).

At cutoff \(X\) consider the possible interval for \(B\) from \(\max(n/(L+1),x_X-nL/X)\) to \(x_X\). If \(z<1-x_X\), reject. If the interval straddles the support test \(x\ge1-z\), refine without guessing the side. Until the final cutoff this unresolved test confines \(z\) to at most \(nL/X+2\) consecutive integers, independently of the proposed site before it is drawn. Each site has \(g(z)\le1/n\), so this reason for refinement has probability \(O((L+1)/X)\). At the final cutoff use the known integer \(B\), including equality at \(z=1-B\).

When all possible values allow the site, the logarithmic derivative of \(p_x(z)\) is \(\log(1-1/x)+z/[x(x-1)]\). Together with the envelope this bounds the derivative of the acceptance probability by \(\operatorname{poly}(L)(1+|z|/n)/n\). Compute it at \(x_X\) to absolute precision \(1/X\) and include the derivative error when comparing to the held threshold. On the smooth comparisons, the chance of refinement, averaged over the proposal and threshold, is at most \(\operatorname{poly}(L)/X\) since \(\mathbb E_g |z|\le2n\). This and the support-slab bound pay the trial divisions through the next doubled cutoff. Logarithms of the displayed ratio can be evaluated with \(O(L+\log(2+|z|))\) guard bits beyond the requested precision, clipping a sufficiently negative log before exponentiation. All fixed moments of \(\log(2+|z|)\) are polynomial in \(L\), by Markov's inequality at dyadic heights. The ordinary numerical evaluations at the \(O(L)\) cutoffs and the final comparison are therefore paid as well. Repeating until acceptance samples the centered geometric law exactly.

Put \(D=L+\lceil\log_2(2K)\rceil\). If \(K<(C_0D)^4\), with \(C_0\) the fixed sufficiently large constant used below, sum \(K\) independent draws from the preceding construction. The sum of the absolute values has mean at most \(2Kn\), so the running integer lengths have polynomial moments in \(D\). This also pays for the additions in polynomial expected work.

## Large quotas and the derivative of the centered mass

Now suppose \(K\ge(C_0D)^4\). Fix a sufficiently large absolute \(A_0\), set \(T=\lceil A_0Ln\sqrt K\rceil\), and take \(C_0\) large enough that \(T\le Kx/4\) throughout \(n/(L+1)\le x\le n\). On integer sites \(|z|\le T\), let \(w=Kx+z\). The true mass at \(x=B\) has the positive real interpolation
\[
    P_x(z)=\frac{\prod_{i=1}^{K-1}(w-i)}{(K-1)!}
               x^{-K}(1-1/x)^{w-K}.
\]
The product describes the function. Evaluation at integer test parameters will use log-factorials. Since \(w-K\gg Kx\), logarithmic differentiation gives
\[
 \partial_x\log P_x(z)=
   K\left[\sum_{i=1}^{K-1}\frac1{w-i}+\log(1-1/x)\right]
                          +\frac{z}{x(x-1)}.                              \tag{1}
\]
Monotone quadrature shows that the sum differs from \(\int_0^K(w-u)^{-1}du=\log(w/(w-K))\) by at most \(1/(w-K)\). For \(f(x)=\log(x/(x-1))\), the integral equals \(f(x+z/K)\). Since \(f'(x)=-1/[x(x-1)]\), the linear Taylor term cancels the last term of (1). On this segment \(|f''|=O(x^{-3})\). Hence, uniformly on the central sites,
\[
    |\partial_x\log P_x(z)|
       \le \frac{C_1}{x}\left(1+\frac{z^2}{Kx^2}\right)
       \le C_2(L+1)^4/x .                                                 \tag{2}
\]

For integer \(x\) in the trial range the mass is at most \(C_3/(x\sqrt K)\). Indeed its Fourier inversion is bounded by the integral of \([1+4x(x-1)\sin^2(u/2)]^{-K/2}\) on \([-\pi,\pi]\), divided by \(2\pi\). For \(|u|\le1/x\) this is bounded by \(\exp(-cKx^2u^2)\), and on the rest of the fundamental interval it is bounded by \(\exp(-cK)\). The latter term is absorbed since the large-quota condition gives \(K\gg L+\log(2K)\). For real \(x\) integrate (2) over the distance at most one to \(\lceil x\rceil\le n\). This loses at most \(\exp(C_2(L+1)^5/n)\), bounded on the range under consideration. Thus the same peak estimate, with a larger constant, holds on the entire trial interval. In particular
\[
 \sup_{|z|\le T}(2T+1)P_x(z)\le C_4(L+1)^2,\qquad
 \sup_{|z|\le T}(2T+1)|\partial_x P_x(z)|\le\operatorname{poly}(L)/n .
\]

Propose \(z\) uniformly among these \(2T+1\) sites and accept with probability \((2T+1)P_B(z)/H_0\), for a public integer \(H_0=O((L+1)^2)\) dominating the scaled mass. Partial totients give a comparison guard \(\operatorname{poly}(L)/X\) including numerical rounding, uniformly in the proposed site. The held-threshold construction pays all refinements exactly as before. At each integer \(x_X\), \(w=Kx_X+z\) is integral, so three log-factorials and the two log powers suffice to evaluate the mass. The log-factorial Stirling algorithm uses polynomial bit work in the precision and \(\log(2+w)\). Multiplications by the large integer exponents and scaling by \(2T+1\) cost \(O(D+\log(2+s))\) extra bits for \(s\) requested bits. This never iterates over the \(K-1\) terms in (1). [Certified log-factorial arithmetic](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

Let \(d=\Pr(|W_K-KB|>T)\). The centered geometric log moment generating function is bounded by \(CB^2\lambda^2\) for \(|\lambda|\le c/B\), which yields \(d\le 2\exp[-c'\min(T^2/(KB^2),T/B)]\). Thus \(d\le 2e^{-c''L^2}\) and the central proposal's mean acceptance is \((1-d)/H_0\). It samples the exact conditional law given \(|W_K-KB|\le T\) in polynomial expected work. [Geometric tail bound](sharp-intervals-of-a-cancelled-mixed-clock-phase.md#a-continuous-comparison-for-sharp-intervals)

## Restoring the tails and retaining the path

Put \(\eta=2^{-\lfloor L/2\rfloor}\). For sufficiently large \(n\), \(d\le\eta/2\). Open a gate with probability \(\eta\). On closure use the central conditional sampler. On opening, factor \(n\) by trial division and draw a coin of probability \(d/\eta\). Its source coin of probability \(d\) is obtained by drawing one known-parameter native wait and testing whether it lies outside the central range. Linear Bernoulli amplification with multiplier \(1/\eta\) and upper gap \(1/2\) uses \(O(1/\eta)\) expected source draws and \(O(\operatorname{poly}(L)/\eta)\) auxiliary bit work. The source draws have uniformly polynomial expected cost in \(D\) when reached. [Linear factory and binary multiplier costs](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

On a zero of the amplified coin, return a central conditional draw. On a one, draw fresh known-parameter waits until one is outside and return its centered value. The unconditional probability of this last branch is \(d\), paying its conditional mean of \(1/d\) trials. If the outside probability is zero it is never reached. The gate pays both the amplification and the \(O(\sqrt n\operatorname{poly}(L))\) factor search. The resulting law is the central conditional with its true mass \(1-d\) and the outside conditional with mass \(d\). This proves exactness for all binary quotas with no tail probability evaluation.

For nondecreasing quota queries \(0=K_0\le K_1\le\cdots\), keep the accumulated centered value, initially zero. At a strict increase, independently sample the centered wait at quota \(K_i-K_{i-1}\) and add it. At a repeated current quota return the saved value. The successive inter-success waits are iid. Conditional on any visible history, a next quota chosen from that history and fresh external randomness uses exactly the corresponding number of new waits. The outputs thus have the joint law of one centered physical path. Each reached increment has the stated conditional expected generation cost for its written quota, plus addition and reporting in the actual integer bit lengths. In particular a bounded number of queries at a fixed bound on the written quota lengths has polynomial expected total work in those bounds and \(L\).
