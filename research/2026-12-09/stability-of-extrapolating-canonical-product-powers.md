# Stability of extrapolating canonical product powers

Consider the proper integer sites \(2\le x,y<N,\ xy\ge N\) for an odd composite \(N\). Write \(s=xy-N\). The equal-power measurements have weights \(k_E(s)=(1+s/N)^{-E}\). A sufficiently large positive \(E\) separates \(s=0\) from every other integer product. For smaller \(E\), row integration gives a deterministic estimate of the aggregate on the canonical curved domain. [Two affine powers on one convex hyperbola cap](two-affine-powers-on-one-convex-hyperbola-cap.md) · [Canonical power tails by row integration](canonical-power-tails-by-row-integration.md)

Suppose a finite complex measure \(\mu\) on \([0,H]\), with \(H\ge0\), defines
\[
 K(s)=\int k_E(s)\,d\mu(E),\qquad K(0)=1.
\]
For a discrete list \((c_j,E_j)\) its total variation is at most \(\sum_j|c_j|\). Suppose the squared amplitudes at **actual false pairs** obey
\[
 \sum_{\substack{2\le x,y<N\\xy>N}} |K(xy-N)|^2\le1/16.
\]
Then, for
\[
 r=\left\lfloor\min\left\{\frac{\sqrt N}{8},\,\frac{N}{16(H+1)}\right\}\right\rfloor\ge1,
 \qquad \|\mu\|_{\rm TV}\ \ge\ 2^{r-1}.
\]
The same conclusion holds when the squared-amplitude budget is imposed only on the single physical row \(x=2\). An approximation to a nonnegative weight can also use this test when its actual false-row mass bounds the required squared-amplitude sum.

## Interpolating from one false row

For \(1\le i\le r\) take \(s_i=(2i-1)^2\). The point \((2,(N+s_i)/2)\) is an integer site since \(N\) and \(s_i\) are odd. Its second coordinate is strictly below \(N\), since \(s_i<4r^2\le N/16\). Each of these \(r\) distinct points has product strictly above \(N\).

Let \(\ell_i=\prod_{j\ne i} s_j/(s_j-s_i)\) be the extrapolation weights for evaluating a polynomial of degree less than \(r\) at zero from these sites. Factoring differences of odd squares gives
\[
 |\ell_i|=
 \frac{\prod_{j=1}^r (2j-1)^2}
 {(2i-1)\,4^{r-1}(r-i)!(r+i-1)!}
 \le \frac{|\ell_1|}{2i-1}.
\]
Indeed each step from \(i\) to \(i+1\) increases the product of the two factorials. Moreover,
\[
 \log|\ell_1|\le \sum_{j=2}^r\frac1{(2j-1)^2-1}
 =\frac14(1-1/r)\le\frac14.
\]
The decreasing-series integral bound gives \(\sum_{i\ge1}(2i-1)^{-2}\le 3/2\), so \(\|\ell\|_2\le e^{1/4}\sqrt{3/2}<2\). Cauchy–Schwarz and the false-row budget imply \(|\sum_i\ell_i K(s_i)|\le1/2\). The extrapolation error at zero is at least \(1/2\).

## The variation required by the error

Each \(k_E\) is smooth on the entire real interval \([0,s_r]\). There its order-\(r\) derivative has absolute value at most \((H+r)^r/N^r\), by differentiating the real power directly. The real Lagrange remainder at zero for this single kernel is at most
\[
 \frac{\prod_i s_i}{r!}\frac{(H+r)^r}{N^r}
 \le\left(\frac{4r(H+r)}{N}\right)^r.
\]
Here \(\prod_i(2i-1)^2\le4^r(r!)^2\). Integration of this individual real-kernel error against the complex measure costs its total variation. By the two bounds on \(r\), \(4r(H+r)/N\le 1/4+1/16<1/2\). The lower bound of \(1/2\) therefore gives the claim.

For example, with \(H=N^{2/3}\) the base-two logarithm of the required variation grows at least as a constant times \(N^{1/3}\). This quantifies a limitation of constructing a pointwise filter from these measurements and charging independent absolute errors by total variation. Large coefficients themselves can have compact descriptions. Correlated errors, direct signed scalar formulas, and restrictions omitting the false row require their own analysis.
