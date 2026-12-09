# How often the positive Fejér grid sum exceeds one

Let \(P=3^m\), \(m\ge1\), and let \(1\le H\le\sqrt P\) be an integer. This includes \(H=3^t\). At a stride \(a\bmod P\), take the unnormalized triangularly weighted sum
\[
 R_H(a/P)=\sum_{|j|<H}(1-|j|/H)\,f(ja/P),\qquad
 f(t)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
                 x^{-10}y^{-2}\cos(2\pi xy t).
\]
The predictor which always returns zero has absolute error greater than one on
\[
 \Theta\!\left(\frac{P\log(2H)}{\sqrt H}\right)
\]
strides. The same estimate holds when only units \(3\nmid a\) are counted. Explicitly, the unit count is at least \(10^{-5}P\log(2H)/\sqrt H\), and the count over all strides is at most \(40P\log(2H)/\sqrt H\). Logs are natural. These are population bounds for the exact physical sum. The triangular weights sum to \(H\), so threshold one for the sum corresponds to threshold \(1/H\) for its weighted mean. [Fixed-order physical grid and its normalization](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

## Upper bound from single harmonics

For \(3\nmid n\) put \(c_n=4n^{-2}\sigma_{-8}(n)\), with \(\sigma_{-8}(n)=\sum_{d\mid n}d^{-8}\). Put \(c_n=0\) for \(3\mid n\). Grouping the absolutely convergent series by \(n=xy\) gives \(4/n^2\le c_n<8/n^2\) on its support. The finite geometric sum gives
\[
 R_H(\alpha)=\sum_{n\ge1}c_n K_H(n\alpha),\qquad
 K_H(t)=\frac1H\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2
       =\frac{\sin^2(\pi Ht)}{H\sin^2(\pi t)}.
\]
At integers \(K_H=H\). In particular \(R_H\ge0\). On the uniform \(P\)-grid each \(n\) in the support permutes the strides, and the average of \(K_H\) is one by orthogonality since \(H\le P\).

For nonnegative \(X_n=c_nK_H(n\alpha)\), one has \(\mathbf 1_{\sum X_n>1}\le\sum_n\min(1,X_n)\). If \(n\le\sqrt H\), the mean of the latter summand over all strides is at most
\[
 \frac1P+4\rho_n,\qquad \rho_n=\frac{\sqrt2}{n\sqrt H}.
\]
Indeed \(K_H(t)\le1/(4H\|t\|^2)\) off integers. Count the grid point at zero separately and bound the two decreasing tails by twice the integral of \(\min(1,\rho_n^2/u^2)\) on \(u>0\). For \(n>\sqrt H\) use the mean of \(X_n\) itself, at most \(8/n^2\). With \(K=\lfloor\sqrt H\rfloor\ge\sqrt H/2\), the sum of these bounds is at most
\[
 \frac{K}{P}+\frac{4\sqrt2(1+\log K)}{\sqrt H}+\frac8K
 \ \le\ \frac{40\log(2H)}{\sqrt H}.
\]
This proves the upper bound for both counts.

## Disjoint arcs containing unit strides

Assume first \(H\ge2^{20}\), and take all \(3\nmid k\le K_0=\lfloor\sqrt H/32\rfloor\). At each reduced center \(a_0/k\bmod1\), use the arc immediately to its right of length \(1/(8k^2\sqrt H)\). For \(k=1\) take center zero. Two distinct reduced centers of denominators \(k,l\) have circular distance at least \(1/(kl)\). The sum of their arc lengths multiplied by \(kl\) is \((l/k+k/l)/(8\sqrt H)\le2K_0/(8\sqrt H)<1\). This also treats two centers of equal denominator and the periodic seam.

Write \(t=Hk(\alpha-a_0/k)\) using the rightward displacement on the circle. Its range in the arc has length \(T_k=\sqrt H/(8k)\ge4\). For \(j=0,\ldots,\lfloor T_k\rfloor-1\) retain \(j+1/4\le t\le j+3/4\). There \(|\sin(\pi Hk\alpha)|\ge1/2\) and \(|\sin(\pi k\alpha)|\le\pi/(8k\sqrt H)\). The \(k\)-th harmonic alone contributes at least \(64/\pi^2>1\).

Each retained interval has length \(D=P/(2Hk)\) in grid-index units. Every interval of that length has at least \(2D/3-2\) integers prime to three, by counting consecutive integers and subtracting multiples of three. Here \(D\ge16\sqrt H>6\), so it contributes at least \(P/(6Hk)\) unit strides. There are at least \(T_k/2\) such intervals. Across the disjoint arcs the unit count is consequently at least
\[
 \frac{P}{96\sqrt H}\sum_{\substack{k\le K_0\\3\nmid k}}
                                      \frac{\varphi(k)}{k^2}.
\]

For every positive integer \(K\), \(\sum_{k\le K,\,3\nmid k}\varphi(k)/k\ge K/6\). At least \(2K/3\) integers are admissible, and \(\varphi(k)/k=\prod_{p\mid k}(1-1/p)\ge1-\sum_{p\mid k}1/p\). Their total deduction is at most \(K\sum_{p\ne3}p^{-2}\le K/2\), using \(1/4+\sum_{n\ge5}n^{-2}\le1/2\). Partial summation therefore lower bounds the displayed sum by \(\frac16\sum_{j=1}^{K_0}1/j\). For \(H\ge2^{20}\), the harmonic sum is at least \(\log(K_0+1)\ge\frac15\log(2H)\). The resulting lower constant \(1/2880\) suffices.

If \(2\le H<2^{20}\), use the interval \(0<\alpha\le1/(2H)\). There \(K_H(\alpha)\ge4H/\pi^2\) by the elementary sine bounds, so \(c_1K_H(\alpha)>1\). At least \(2\lfloor P/(2H)\rfloor/3\ge P/(6H)\) unit strides lie there. Since \(6\sqrt H\log(2H)<10^5\) in this range, the stated universal lower constant follows. Finally \(H=1\) gives \(R_1=f(0)\ge4\) at every stride.

The proof uses exact inequalities and requires no numerical kernel readings. On the large-\(H\) witness intervals the values exceed six, leaving a fixed margin even if the tested sum is perturbed by one. A chosen input-dependent stride can have a different error profile from the population under a uniform stride. [Factor recovery from a selected truncated progression](factorization-from-a-truncated-progression-of-ternary-key-frequencies.md)
