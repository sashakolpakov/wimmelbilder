# Factor recovery from prime-padded Fejér readings

Let \(k\ge2\) be fixed. At a power of three \(H\), put \(P=H^k\). Suppose a source reads the unnormalized Fejér sum
\[
 R_H(d/P)=\sum_{|j|<H}(1-|j|/H)f(jd/P),\qquad
 f(t)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
             \frac{\cos(2\pi xyt)}{x^{10}y^2}.
 \tag{1}
\]
Assume that for each sufficiently large such \(H\), at most \(C_0P^{1-\gamma}\) of the **unit strides** \(1\le d<P,\ 3\nmid d\) are exceptional. On every other stride the raw absolute error is at most one, deterministically or with probability at least \(3/4\) per fresh call. For fixed effective parameters with \(k\gamma>1/2\), complete factorization reduces to this source at polynomial binary input length. In particular the **square aperture \(P=H^2\)** suffices for \(\gamma>1/4\). The aperture and period can be fixed throughout a whole stage of the reduction, before sampling any stride.

The arithmetic target is the integer \(K_m=m^{10}A(m)\), with \(m\) prime to six, \(B(s)=\sum_{h=0}^{s-1}f(h/s)\), \(C=(1-3^{-10})(1-3^{-2})\zeta(10)\zeta(2)\), and \(A(s)=sB(s)/(4C)\) for \(3\nmid s\). The Euler product gives \(1<C<2\), \(1\le A(s)<2\), multiplicativity of \(A\), and \(A(r)=1+(1-r^{-2})r^{-8}\) at a prime \(r\ne3\). Recovering \(K_n,K_{n^2}\) in each cube layer of the fixed-order reduction suffices, with expected polynomial additional bit work. [Grid normalization, cyclotomic splitting and cube layers](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

## An error bound near a reduced fraction

Write \(c_v=4{\bf1}_{3\nmid v}v^{-2}\sum_{x\mid v}x^{-8}\). Then \(0\le c_v\le5/v^2\), \(\sum c_v=4C<8\), and
\[
 R_H(\alpha)=\sum_{v\ge1}c_v{\cal F}_H(v\alpha),\qquad
 {\cal F}_H(t)=\frac1H\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2.
 \tag{2}
\]
In particular \(0\le R_H\le8H\). Orthogonality gives \(B(s)=s\sum_{s\mid v}c_v\). For coprime \(a,s\), suppose \(H\ge\max(2,s^2)\), \(\alpha=a/s+\beta\), and \(Hs|\beta|\le1\). Then
\[
 \left|R_H(\alpha)-\frac Hs B(s)\right|
           \le\frac{8s^2}{H}+\frac{80H^2|\beta|}{s}.             \tag{3}
\]
Indeed \({\cal F}_H(t)\le\min(H,1/(4H\|t\|^2))\), with the second bound used only away from integers. Also
\[
 0\le H-{\cal F}_H(t)\le4H\min(1,H^2t^2).
\]
For this estimate use \(1-\cos u\le u^2/2\) and \(\sum_{|j|<H}(1-|j|/H)j^2=H(H^2-1)/6\). The frequencies divisible by \(s\) would give precisely \(HB(s)/s\) at \(\beta=0\). At \(\beta\ne0\) their loss is bounded by \(60H^2|\beta|/s\), using \(\sum_{j\ge1}j^{-2}\min(1,j^2z^2)\le3z\) for \(0<z=Hs|\beta|\le1\). Split that sum at \(\lfloor1/z\rfloor\).

For \(s\nmid v\) with \(v|\beta|\le1/(2s)\), the angle \(v\alpha\) stays at least \(1/(2s)\) from the integers. These terms contribute at most \(8s^2/H\). At \(\beta\ne0\) the remaining tail is at most \(20Hs|\beta|\), by \(\sum_{v>T}v^{-2}\le2/T\) at \(T=1/(2s|\beta|)\ge1\). Since \(H\ge s^2\), this accounts for the last \(20H^2|\beta|/s\) in (3). At \(\beta=0\) the tail and the loss on multiples vanish.

## Sampling strides and rounding one integer

Choose an integer \(b>\max(16,16/(k\gamma-1/2))\). For one target \(m\) let \(H\) be the least power of three at least \((2m)^b\). To use a common \(H\) at a stage with pair \(m=n,n^2\), replace \(m\) by \(n^2\) only in this choice of \(H\). In either case \(\log H=O_{b}(\log(2m))\) and \(H\ge(2m)^b\). Define
\[
  R=\left\lfloor\frac{\sqrt H}{64m^6}\right\rfloor,\qquad
  w=\frac1{4096 H m^{11}R}.
\]
For sufficiently large \(m\), \(R>m\), \(R\ge\sqrt H/(128m^6)\), and \(R\ge256\). Integer square root gives the floor exactly. Draw a uniform prime \(r\in[R,2R)\), set \(s=mr\), and draw a uniform unit \(a\bmod s\). Then draw a uniform unit \(d\bmod P\) from the integer interval \(|d/P-a/s|\le w\). All draws can use exact rejection on bounded integer intervals. The first uses primality tests and expected \(O(\log R)\) trials, since there are at least \(R/(4\log R)\) eligible primes. For the second, \(s/\varphi(s)\le1+\log_2 s\) follows by ordering the prime divisors \(p_i\ge i+1\) in the Euler product. The last interval has exact rational endpoints, lies inside \((0,P)\), and contains at least \(Pw/2\) units for \(Pw\ge6\). Indeed two out of every three consecutive integers are units. Here \(Pw\ge H^{k-3/2}/(64m^5)\) tends to infinity. [Rosser and Schoenfeld, dyadic prime counts from (3.5)–(3.6)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=6)

For each selected stride and source value \(\widehat R\), use the scale
\[
           \lambda=\frac{m^{10}s^2}{4CH A(r)} .
\]
Because \(r>m\), \(\lambda HB(s)/s=K_m\) exactly. Also \(s^2/H\le1/(1024m^{10})\), \(Hs w<1\), and \(\lambda\le1/4096\). The theoretical error after scaling (3) is at most
\[
    2m^{10}(s^2/H)^2+20m^{10}Hsw
       \le \frac{2}{1024^2 m^{10}}+\frac{40}{4096}.
\]
A raw source error of one adds at most \(1/4096\). Compute \(\lambda\) and the multiplication with an additional absolute error at most \(1/16\) on the scaled result. This costs \(O(\log H+\log m)\) accuracy bits since \(A(r)\) is an explicit rational, \(C\) is a known fixed multiple of \(\pi^{12}\), and a correct raw response has modulus at most \(8H+1\). Thus rounding the scaled result gives \(K_m\) on every accurate call.

## How many good samples are needed

Different pairs \((r,a)\) give distinct reduced fractions. Their separation is at least \(1/(4mR^2)\), by clearing the common denominator factor \(m\). The intervals of radius \(w\) are therefore disjoint. Since \(\varphi(mr)=(r-1)\varphi(m)\ge R\varphi(m)/2\), any one attainable stride has sampling probability at most
\[
 \left[\frac{R}{4\log R}\cdot\frac{R\varphi(m)}2
                       \cdot\frac{Pw}2\right]^{-1}.
\]
This argument uses the largest atom of the actual sampling law; the stride need not be uniform over the union. Its probability of falling in the exceptional set is at most
\[
 \frac{16 C_0P^{-\gamma}\log R}{R^2\varphi(m)w}
 \ \ll\ C_0 H^{1/2-k\gamma}\,m^{16}(1+\log_2 m)\log R .
 \tag{4}
\]
The choice of \(b\) makes (4) tend to zero. With effective fixed source parameters one may choose an effective cutoff beyond which it is at most \(1/12\). Deal with smaller \(m\) directly. Combining (4) with the \(3/4\) accuracy condition gives one-draw success at least \(11/16\). Sampling primes creates many different denominators with known \(A(r)\). Uniformly sampling one reduced numerator at a single denominator would omit the factor from this family of denominators.

The same argument permits a supplied polynomial-work sampler of integers \(r\in[R,2R)\) coprime to \(3m\), together with their factorizations. If each \(r\) has probability at most \(J^{-1}\), replace the first two factors of the preceding atom denominator by \(J\varphi(m)\min_r\varphi(r)\). This states the actual probability requirement. For example, products of two independently sampled primes in \([\sqrt R,\sqrt{2R})\) give \(J\gg R/\log^2 R\) after rejecting factors of \(3m\). By the prime number theorem the interval has \(\gg\sqrt R/\log R\) primes, and at most \(\log_2(3m)\) are removed. Each product has at most two ordered preimages and \(\varphi(r)\gg R\), including squares. This alternative changes logarithmic factors in (4). [Prime number theorem](https://dlmf.nist.gov/27.12.E4)

For adaptive factoring, use fresh independent samplings and source coins at each request. Require the stated per-aperture guarantees conditionally on the previous transcript, as holds for fixed exceptional sets and a source with independent calls. With \(L\) the input bit length there are at most \(s_0=2(1+\lceil\log_3 L\rceil)\) integer requests on a correct run. Taking the median of \(O(\log(2s_0))\) independent rounded candidates bounds the per-request probability of a wrong integer by \(1/(10s_0)\). Impose a stated uniform call budget even on exceptional strides, or a cutoff that retains the stated good-call probability, and bound the fixed-point response size by \(O(\log H)\) bits. An average work bound for a uniform stride gives no such cap on the sampling law in (4). Treat malformed outputs and timeouts as failed candidates. Cap a whole attempt at ten times an effective upper bound for the expected work of the ideal run with correct integers and the same reading budgets, including rejection draws. Couple the two runs up to their first wrong integer. The union bound on that event is \(1/10\), and Markov's inequality bounds the ideal timeout probability by \(1/10\). Verify primality and the full product before accepting, and restart an unsuccessful attempt. The resulting Las Vegas reduction has success probability at least \(4/5\) per attempt. [Verified padding and restart argument](power-saving-accuracy-and-prime-padding-for-complete-grids.md#verified-work-and-restarts)

All actual query indices have \(O_{k,b}(\log(2m))\) bits. Thus a uniform source priced by the quarter-exponent bound in its input bit length gives expected total work \(\exp(O(L^{1/4}(\log(2L))^{3/4}))\). The companion zero-estimator calculation concerns the fraction of individual unit strides whose reading is already within one of zero. Its density estimate \(\Theta(H^{-1/2}\log(2H))\) for the complement qualifies the zero estimator when \(\gamma<1/(2k)\). At equality the zero estimator exceeds the allowed exception count by a logarithmic factor, while the recovery bound (4) requires strict inequality in the other direction. [Exceptional strides and the zero estimator](exceptional-strides-for-the-positive-fejer-grid-sum.md)
