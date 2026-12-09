# Fine relative sums of signed binary powers on an integer interval

Given binary integer endpoints \(a\le b_0\), rational real affine functions \(P_i\), signed binary integer exponents \(m_i\), and precision \(b\ge1\), one can approximate
\[
 S=\sum_{x=a}^{b_0} W(x),\qquad W(x)=\prod_{i=1}^k |P_i(x)|^{m_i}
\]
with relative error at most \(2^{-b}\) in deterministic time polynomial in \(b\) and the input bit length. The output is a dyadic mantissa with a signed binary exponent. Zero factors of positive exponent are allowed, and an everywhere-zero sum is detected exactly. Discard factors of exponent zero first. An admitted integer zero of a negative-exponent reading is an input pole and can be detected explicitly.

The same proof works for written rational-coefficient univariate polynomials \(P_i\) at polynomial cost in their **numerical degrees** and coefficient lengths. The exponents still cost only their bit lengths. On each interval where the magnitudes stay in prescribed dyadic ranges, we construct a rational polynomial approximating \(\log W\). Its discrete maximum and its near-maximum level set can both be found in polynomial time. Only on the latter set do we approximate the exponential. This avoids determining which of two exponentially large power products is exactly larger.

## Sign intervals on the integer grid

For a rational polynomial \(p\) of degree \(d\) one can partition any written integer interval into maximal consecutive runs on which its sign is constant, with zero a separate sign. Here is an elementary implementation. If the interval is empty, is a singleton, or \(p\) is constant, return directly. Otherwise partition the one-shorter interval by the signs of \(p(x+1)-p(x)\), a polynomial of degree at most \(d-1\). Each run of differences gives a monotone stretch of values of \(p\), including its last successor. Binary search for the transitions between negative, zero and positive values. Remove duplicate endpoints and merge adjacent equal-sign runs.

At every recursive degree there are \(O(d+1)\) merged runs. Apart from integer zeros, a strict sign change between consecutive values requires a real root in their open interval. An identically zero polynomial is handled immediately. Thus the single chain of differences and its monotone searches take polynomially many evaluations and integer comparisons, including the logarithm of the interval length. The \(j\)-th forward difference is the signed binomial sum of translates \(p(x+h)\), \(0\le h\le j\), which bounds all coefficient heights polynomially in \(d\) and the written data. The same procedure finds an exact grid maximum of \(p\) by taking the endpoints of its monotone stretches. Constants and ties need no finer numerical precision.

## Approximate the log weight before choosing a cutoff

Let \(n=b_0-a+1\). From the endpoint and coefficient heights choose an integer \(H\ge1\) of polynomial **numerical** size with \(2^{-H}\le |P_i(x)|<2^H\) at each nonzero integer reading. A common denominator for a reading gives the lower bound, since its cleared numerator is integral. For the upper bound use the sum of the absolute coefficients times \(\max(1,|a|,|b_0|)^{\deg P_i}\).

Merge the run boundaries for \(P_i(x)\) and \(P_i(x)\pm2^e\), for all \(i\) and \(-H\le e\le H\). Check for poles on every resulting interval before discarding positive-exponent zeros. The remaining disjoint panels have a fixed sign for each reading and a unique bin \(2^{e_i}\le |P_i(x)|<2^{e_i+1}\). Ties at a dyadic endpoint go in the upper bin. The common refinement has \(O(1+(H+1)\sum_i(1+\deg P_i))\) intervals, because their endpoints form a union on a single ordered axis. Endpoints and checks concern actual integer sites. A zero or a large extremum strictly between two consecutive sites introduces no difficulty.

Put \(\eta=2^{-b-10}\), \(M=\sum_i |m_i|\), and choose a positive dyadic \(\delta\le\eta/[4(1+M)(H+2)]\) within a factor of two of that upper bound. On a panel set \(u_i=|P_i(x)|/(3\cdot2^{e_i-1})-1\), using the panel sign to write it as a polynomial. Then \(|u_i|\le1/3\) at the sites and
\[
 \log|P_i(x)|= e_i\log 2+\log(3/2)+\log(1+u_i).
\]
Approximate each of the first two logarithmic constants to absolute error \(\delta\), and use the degree-\(O(1+\log(1/\delta))\) Taylor polynomial of \(\log(1+u)\) at zero with uniform error \(\le\delta\) for \(|u|\le1/3\). The constants themselves can be computed from the geometric convergence of the series for \(2\operatorname{arctanh}(v)\) at \(v=1/3,1/5\). Sum the rational polynomial approximants with coefficients \(m_i\), obtaining one \(R(x)\) per panel with
\[
                         |R(x)-\log W(x)|\le\eta .
\]
All degrees and coefficient heights are polynomial in the stated resources. In particular scaling the log accuracy for \(M\) takes \(O(\log(2+M))\) extra bits. Expanding each composed Taylor polynomial needs only the input denominators to the Taylor degree, and clearing its reciprocal-integer coefficients costs at most the corresponding factorial in the denominator.

## Sum the clipped exponential exactly as a polynomial

If no positive site remains, return zero. Otherwise compute the greatest \(R(x)\) attained on any panel by the discrete maximum procedure. Call this exact rational number \(R_*\). It has polynomial bit length because it is obtained by evaluating a polynomial of bounded degree and coefficient height at an actual grid site. With
\[
                  T=b+\lceil\log_2(n+1)\rceil+12 ,
\]
partition each panel by the sign of \(R(x)-R_*+T\) and retain the nonnegative runs. The discarded part of \(\sum\exp(R(x)-R_*)\) is at most \(ne^{-T}\le2^{-b-12}\); the entire normalized sum is at least one by attainment of \(R_*\).

On each retained integer use the Taylor polynomial of \(\exp(u)\) at zero, through degree \(q=\lceil8(T+1)\rceil\), at \(u=R(x)-R_*\). For \(-T\le u\le0\) its absolute error is at most \(T^{q+1}/(q+1)!\le(eT/(q+1))^{q+1}\le2^{-(q+1)}\). The accumulated error over all sites is less than \(2^{-b-12}\). Compose the two polynomials and sum the result exactly on each retained integer interval. For example, shifting to a nonnegative index and expanding in the basis \(\binom{x}{h}\) gives the interval sum by the binomial summation identity. The degree is at most \(q\deg R\). Coefficients, interval sums and their common denominators have polynomial bit length: clear the denominator of \(R-R_*\) to power \(q\), include \(q!\), and charge substitution of the written endpoints and addition across the polynomial number of panels. This calculation permits cancellation within a polynomial while summing the underlying positive weight to relative accuracy.

Finally multiply the normalized answer by \(\exp(R_*)\) in scientific notation. Approximate \(R_*/\log 2\) within \(1/4\), choose a nearest integer \(h\) to that approximation, and exponentiate \(R_*-h\log 2\) with guard bits for the written length of \(h\). The residual logarithm is bounded. Budget \(2^{-b-8}\) relative error for scale and final rounding. Since \(\exp(R(x))/W(x)\in[e^{-\eta},e^\eta]\) at every positive site, the log approximation, clipped tail, Taylor truncation and final rounding together give the claimed \(2^{-b}\) relative error.

## Relation to other sums

Earlier notes approximate logarithmic levels for signed binary powers under a planar convexity condition, sum real affine reciprocal powers at fine precision on lattice polygons, and use a monotone one-dimensional rank grid with polynomial dependence on inverse tolerance. The clipped Taylor exponential was also used for polynomial energies with convex sublevel sets. Here the discrete sign-interval computation handles arbitrary upper levels on one integer axis, with polynomial dependence on the *bits* of precision. [Convex-level logarithmic approximation](convex-levels-of-products-with-binary-powers.md) · [Fine-relative Gram theorem](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md) · [Monotone rank grids](shared-polynomial-measurements-with-binary-affine-powers.md) · [Clipped exponential for polynomial energies](fine-moments-of-quasiconvex-polynomial-energies.md)

For instance, after fixing an operand sum \(s\), or a single operand \(x\), the real symmetric derivative's summand is a product of powers of explicit polynomials of degree at most two in one remaining variable. Its row sum is covered for binary \(j,E\), including a zero of the mark when \(j>0\), on each legal interval where the denominator is positive. Enumerating many such rows costs their total invoice. The complex strip uses an additional quadratic-phase calculation for cancellation. [Real symmetric derivatives](summing-low-symmetric-product-jets-by-operand-sum.md) · [Complex strip](complex-symmetric-product-jets-by-operand-sum.md)
