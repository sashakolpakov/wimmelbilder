# Factor recovery from positive product-resolvent readings at one height

For an integer \(N\ge2\), put \(L=\operatorname{bitlen}N\) and consider the positive scalar
\[
 H_N(s)=\sum_{1\le x,y\le N}\frac{x}{1+(xy-N-s)^2},\qquad s\in\mathbb R.
\]
A list of \(O(L)\) readings at rational \(s\in[-1/64,1/64]\), each with \(O(L)\) absolute precision bits, suffices for randomized polynomial-time complete factorization apart from the cost of the readings. The constant 1 in every denominator is fixed. All queries and interpolation weights have polynomial bit length. This also gives a deterministic proper-divisor readout from the corresponding unmarked sums on prefix rectangles.

## A coefficient that singles out the exact product

For an integer residual \(r\) the Taylor series at \(s=0\) of \(K_r(s)=1/[1+(r-s)^2]\) converges for \(|s|<\sqrt{1+r^2}\). The coefficient of \(s^{2m}\) at \(r=0\) is \((-1)^m\). At \(|r|\ge1\), partial fractions at \(r\pm i\) give
\[
 \big|[s^{2m}]K_r(s)\big|\le (1+r^2)^{-(2m+1)/2}\le 2^{-m}.
\]
The sum of the marks \(x\) over exact products is \(\sigma_1(N)=\sum_{d\mid N}d\), with repeated prime powers included. Therefore
\[
 \big|(-1)^m[s^{2m}]H_N(s)-\sigma_1(N)\big|\le N^3 2^{-m}.
\]
Take \(m=4L+8\), so this error is below \(1/256\).

## Reading the coefficient with positive real queries

Use \(a=1/64\), \(M=10(m+L)\), and \(u_j=-1+2j/M\) for \(0\le j\le M\). Query \(H_N(a u_j)\). Write \(l_j(u)=\prod_{i\ne j}(u-u_i)/(u_j-u_i)\). The rational reconstruction weights for the desired coefficient are \(a^{-2m}[u^{2m}]l_j(u)\). Their total absolute value is at most \(a^{-2m}(2e)^M\). In fact each numerator polynomial has coefficient absolute sum at most \(2^M\), and its denominator has modulus \((2/M)^M j!(M-j)!\). The factorial bound follows by summing over \(j\) and using \(M!\ge(M/e)^M\). All weights can be constructed exactly by ordinary polynomial arithmetic at polynomial bit cost.

For \(|s|=1/2\), both factors \(r-s\pm i\) have modulus at least \(1/2\), giving \(|H_N(s)|\le4N^3\) on this circle. The Taylor polynomial of \(H_N(au)\) through degree \(M\) differs from it at the query nodes by at most \(8N^3(2a)^{M+1}\), by Cauchy's coefficient bound. Interpolation is exact for that Taylor polynomial. After applying the reconstruction weights the truncation error is bounded by
\[
       a^{-2m}(2e)^M 8N^3(2a)^{M+1}
           \le 8N^3 2^{12m}(4ea)^M < 1/64 .
\]
Here \(4ea<1/4\) and \(2m\le M\). If each reading has absolute error at most \(2^{-(12m+3M+8)}\), the sum of the propagated reading errors is below \(1/256\) since \(2e<8\). Rounding \((-1)^m\) times the reconstructed coefficient now gives the exact integer \(\sigma_1(N)\). A relative-precision source also suffices with another \(3L\) guard bits because every real query is positive and at most \(N^3\). The divisor-sum recovery theorem then supplies complete factorization. [Bach–Miller–Shallit and the single-value recovery contract](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md#recovery-and-its-invoice)

On a rectangle contained in \([2,N-1]^2\), replace the mark \(x\) by one. The same analysis returns the exact number of proper factor pairs in the rectangle, with the displayed bounds still valid. On a composite input the full proper rectangle contains a pair. Binary search on the upper \(x\) endpoint finds the least proper divisor in \(O(L)\) batches, each of \(O(L)\) readings at the same offsets, followed by exact division. This version uses only unmarked prefix sums. In the full weighted version every sum is over the same full rectangle.

The absolute accuracy is essential to the interpolation invoice. At offset zero the two adjacent product integers each receive half the central value. The coefficient operation above suppresses all of those contributions while charging its signed weights. Each pointwise summand and its poles are explicit. The needed source would sum it jointly over both operands near the real product threshold. The [two monotone rational-function construction](two-quasiconvex-rational-functions-detect-the-product-boundary.md) imposes a different shape condition on the individual readings.
