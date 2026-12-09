# Relative sums on a product tail by integrating the long rows

Let \(N\ge4\), and let \(A,B\) be nonnegative integers, all written in binary. Consider the two-coordinate sum

\[
 Z=\sum_{\substack{2\le x,y<N\\xy\ge N}}x^{-A}y^{-B}.
\]

Replacing the long coordinate of each row along the hyperbola by an integral gives an approximation with a computable relative error certificate. Write \(a=\min(A,B)\), \(q=|A-B|\). For equal exponents the certificate is \(O((a+1)/(\sqrt N\log N))\). For \(q=1\) it is \(O((a+1)\log N/N)\), and for \(q\ge2\) it is \(O((a+1)/N)\), uniformly in the larger exponent. These are global bounds on the proper box. The proof keeps the square above the hyperbola as a positive discrete contribution. A related receiver uses large binary powers on this same domain. [Two affine powers on one convex hyperbola cap](two-affine-powers-on-one-convex-hyperbola-cap.md)

## A finite certificate

Set \(s=\lfloor\sqrt{N-1}\rfloor\). Points with both coordinates in \([s+1,N-1]\) all qualify, including equality at the corner when \(N\) is a square. Their contribution is the product of the two one-dimensional power sums on that interval. Every other qualifying point has exactly one coordinate \(k\in[2,s]\). Its opposite coordinate ranges from \(\lceil N/k\rceil\) through \(N-1\). If \(s<2\), only the discrete square is needed.

For \(s\ge2\), replace the opposite-coordinate sum with exponent \(u\) by

\[
 J_u(k)=\int_{N/k}^N t^{-u}\,dt .
\]

Keep the discrete square and call the resulting positive sum \(S\). To bound one row, put \(l=N/k\), \(c=\lceil l\rceil\), \(f(t)=t^{-u}\). The difference between \(\sum_{j=c}^{N-1}f(j)\) and \(\int_c^N f(t)\,dt\) lies in \([0,f(c)-f(N)]\) by monotonicity and telescoping. The missing interval \(\int_l^c f(t)\,dt\) lies in \([0,f(l)]\) and enters the discrepancy with the opposite sign. The absolute error is at most \(f(l)\), including integral and nonintegral \(l\).

By symmetry suppose \(A=a,\ B=a+q\). When \(y=k\) is small, its weighted boundary error is at most \(N^{-a}k^{-q}\). For small \(x=k\) it is at most \(N^{-a-q}k^q\le N^{-a}k^{-q}\), since \(k^2<N\). On the small-\(y\) strip alone, integration from \(l\) to \(l(1+1/(a+1))\le N\) gives \(J_a(k)\ge l^{1-a}/(e(a+1))\), using \((1+1/(a+1))^a\le e\). Consequently

\[
 |Z-S|\le 2N^{-a}\sum_{k=2}^{s}k^{-q},\qquad
 S\ge\frac{N^{1-a}}{e(a+1)}\sum_{k=2}^{s}k^{-q-1}.
\]

In particular, with \(R_q=(\sum_{k=2}^{s} k^{-q})/(\sum_{k=2}^{s} k^{-q-1})\),

\[
 \frac{|Z-S|}{S}\le \frac{2e(a+1)}{N}R_q . \tag{1}
\]

The denominator here is the computable smoothed sum. If the right side has a certified upper bound \(\Delta<1\), then \(|Z-S|/Z\le\Delta/(1-\Delta)\).

The ratio \(R_q\) is the mean of \(k\) under masses proportional to \(k^{-q-1}\). Increasing \(q\) decreases this mean because tilting by a decreasing function of \(k\) gives nonpositive covariance with \(k\) (expand the covariance using two independent draws). For \(q=0\) it equals \((s-1)/(\sum_{k=2}^{s}1/k)=O(s/\log(s+1))\). For \(q=1\), the numerator is at most \(\log s\) and the denominator at least \(1/4\). For \(q\ge2\), \(R_q\le R_2\le8\) by the integral test for the numerator and the \(k=2\) term in the denominator. These give the three bounds above. For equal powers the integrated mass from the long rows includes a harmonic sum, while the endpoint error bound sums a constant over the small coordinates.

## Computing the sums and the error test

On an interval of \(n\) consecutive indices, order a nonnegative monotone sequence from its largest end. Starting at rank \(l=1\), assign the first value of each block to all \(1+\lfloor\eta l\rfloor\) ranks of the block, truncating the last block at \(n\). Here \(0<\eta\le1/2\). For the indicator of the first \(j\) ranks this weighted sum is between \(j\) and \(j+\eta j\). Only the block containing its last rank can overcount. Integrating this statement over the level sets gives a one-sided factor \(1+\eta\) approximation for the whole sequence. There are \(O((1+\log n)/\eta)\) blocks since the successive starts grow by at least a factor \(1+\eta\). This is the scalar monotone quadrature needed below. [Related simultaneous polynomial quadrature](shared-polynomial-measurements-with-binary-affine-powers.md)

To form a numerical upper bound on \(R_q\), use the rule with \(\eta=1/16\) on the sums of \((2/k)^q\) and \((2/k)^{q+1}\). Both sums start with one. Their ratio times two is \(R_q\). With directed rounding one may enclose each true sum within positive bounds of ratio at most \(5/4\), by dividing the quadrature lower estimate by \(1+\eta\) and retaining its upper estimate. The ratio of the corresponding upper numerator and lower denominator, times two, gives \(R_q\le\widehat R_q\le2R_q\). Thus

\[
 \widehat\Delta=6(a+1)\widehat R_q/N
\]

is a finite certified upper bound in (1). All decisions can use dyadic enclosing values and rational comparisons. For a requested \(0<\varepsilon\le1/2\), if \(\widehat\Delta\le\varepsilon/4\), approximate \(S\) to relative error at most \(\varepsilon/4\). The result has relative error at most \((\varepsilon/4+\widehat\Delta)/(1-\widehat\Delta)<\varepsilon\) for \(Z\). The square-only case takes \(\widehat\Delta=0\).

For either strip let \(v\) be the small-coordinate exponent. The smoothed terms have elementary forms

\[
 k^{-v}J_u(k)=
 \begin{cases}
 N(k^{-v}-k^{-v-1}) & u=0,\\
 k^{-v}\log k & u=1,\\
 \dfrac{N^{1-u}}{u-1}(k^{u-1-v}-k^{-v}) & u\ge2 .
 \end{cases}
\]

In each difference the subtracted term is at most half the leading term at \(k\ge2\). Each power sum is monotone from a known endpoint even if its exponent is positive. Relative errors at most \(\beta\) in the two sums give relative error at most \(3\beta\) in the difference. For \(u=1,v=0\), \(\log k\) increases. For \(u=1,v\ge1\), take \(k=2\) separately and use the decreasing order for \(k\ge3\), since the derivative has the sign of \(1-v\log k\). The two sums on the discrete square use the same quadrature. Taking, for example, \(\eta=\varepsilon/128\), and enclosing each positive numerical quadrature result and scale to relative error at most \(\varepsilon/128\), leaves the stated \(\varepsilon/4\) tolerance for \(S\) after differences, the square product and positive addition.

Use binary mantissas with signed binary exponents. At an index \(k\), compute a power \(k^w\) from \(w\log_2 k\), with guard bits for \(\log_2(|w|+1)\) and the desired relative precision. The integer part of this logarithm takes \(O(\log(|w|+2)+\log\log(N+2))\) bits. Directed fixed-precision addition of positive terms can discard a smaller summand only within the rounding budget. For example, bound each relative rounding error by \(\beta/(10t)\) for \(t\) terms and target error \(\beta\), using \(O(\log(t/\beta))\) mantissa bits besides evaluation guards. Wide binary exponents avoid writing an integer with \(O(|w|\log N)\) digits or shifting a mantissa by that distance. The difference conditioning above permits ordinary guarded subtraction. These operations, the error test, and the certified smoothed answer have bit cost polynomial in \(\log N,\log(A+B+2),1/\varepsilon\) and the written tolerance length.

## When this gives an FPTAS for all requested accuracies

For any fixed \(C_0>0,\ \gamma>0\), the method gives a deterministic FPTAS over all tolerances on each of the following input subranges.

\[
\begin{array}{ll}
 q=0 &: a+1\le C_0 N^{1/2-\gamma}\log(2N),\\
 q=1 &: a+1\le C_0 N^{1-\gamma}/\log(2N),\\
 q\ge2 &: a+1\le C_0 N^{1-\gamma}.
\end{array}
\]

In each subrange \(\widehat\Delta\le C_1 N^{-\gamma}\) for a constant \(C_1\) depending only on the stated constants. Run the certified test first. If it fails then \(N^\gamma<4C_1/\varepsilon\). Enumerate all integer sites of the proper box, test \(xy\ge N\) exactly, and add the positive weights with guarded scientific arithmetic. The \(O(N^2)\) sites therefore cost polynomial work in \(1/\varepsilon\) on this branch, including the \(\log N\) bits per coordinate and the exponent and rounding costs. The exponent in this polynomial may depend on the fixed \(\gamma\). This fallback makes the all-tolerance guarantee stronger than a sufficient condition for one requested accuracy. On arbitrary binary exponents the certificate and the smoothed sum are still cheaply computable. A failed test outside the displayed promises gives no polynomial bound on the enumeration cost.
