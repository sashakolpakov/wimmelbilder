# Frequency counts for nonnegative filters on product residuals

Let \(D_C\) count the integer pairs \(xy=N\) in a finite operand set \(C\), and write \(r=xy-N\). For odd \(N>1\), the squared affine-product weight in the Gaussian construction has total mass in \([D_C,D_C+1/16)\) on every subset of its box. Its logarithm differs uniformly from \(-192(L+1)r^2\) by an explicitly bounded error, where \(L\) is the bit length of \(N\). On a supplied integer rectangle, a single phase sum with weight \(\exp(2\pi i t r)\) at rational \(t\) costs polynomial bit work in the binary inputs and requested absolute precision bits. The following bound concerns the number of such terms in a nonnegative replacement weight, even allowing arbitrary real frequencies. [Gaussian construction, equations (5)–(7)](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md) · [Bounded bilinear rectangle calculation](wimmelbilder/notes/bounded-bilinear-character-acquisition.md)

## A bound from one true row

Suppose \(K(r)=\sum_{j=1}^m a_j e^{i\theta_j r}\), with arbitrary real frequencies and complex coefficients. Assume \(K(0)=1\) and \(K(xy-N)\) is real and nonnegative on \(C\). Let \(E=\sum_{(x,y)\in C,\,xy\ne N} K(xy-N)\). The total mass is \(D_C+E\). For \(D_C>0\), true-mass fraction at least \(\eta>0\) gives \(E\le D_C(1-\eta)/\eta\).

Fix a true pair \((x,y_0)\), \(x>0\). Suppose its row in \(C\) includes \(y_0,y_0+1,\ldots,y_0+T\). If \(K(-r)=\overline{K(r)}\) for integer \(r\), then
\[
 m\ \ge\ \frac{T+1}{1+2E}.
\]
For \(E<1/2\) one has \(m\ge T+1\). Indeed the Toeplitz matrix \(A_{ij}=K(x(i-j))\), \(0\le i,j\le T\), has rank at most \(m\) by expanding the exponentials as outer products. Its diagonal is one. Since \(\sum_{n=1}^T |K(xn)|\le E\), Hermitian symmetry bounds both the absolute row and column sums by \(1+2E\). Now \(T+1=|\operatorname{tr} A|\le\operatorname{rank}(A)\|A\|_2\), and \(\|A\|_2\le\sqrt{\|A\|_1\|A\|_\infty}\). When \(2E<1\) strict diagonal dominance gives full rank. Real Fourier coefficients, including signed coefficients at arbitrary nodes, satisfy the symmetry assumption.

Without symmetry, take a row containing every \(y_0+n\) for \(-T\le n\le T\). Both signs of every nonzero difference then occur on actual false words and \(\sum_{0<|n|\le T}|K(xn)|\le E\). The same argument gives \(m\ge (T+1)/(1+E)\) and full rank for \(E<1\).

There is a related bound for a signed or complex **amplitude** \(K\) with \(K(0)=1\). When the observable is \(|K|^2\), set \(E_2=\sum_{xy\ne N}|K(xy-N)|^2\) on the admitted domain. On the one-sided row assume \(K(-r)=\overline{K(r)}\). Then
\[
 \|A\|_F^2=(T+1)+2\sum_{j=1}^T(T+1-j)|K(xj)|^2
              \le (T+1)(1+2E_2).
\]
The trace bound \(|\operatorname{tr}A|\le\sqrt{\operatorname{rank}A}\,\|A\|_F\) gives \(m\ge (T+1)/(1+2E_2)\) for the number of frequencies of the amplitude itself. On the two-sided row both signs are observed, yielding \(m\ge(T+1)/(1+E_2)\) without symmetry. True-energy fraction at least \(\eta\) implies \(E_2\le D_C(1-\eta)/\eta\). Thus this version permits cancellation inside the amplitude and charges only the squared mass of its final values.

On the proper box \(2\le x,y<N\), every composite \(N\) has a true pair with \(\sqrt N\le y_0\le N/2\). Its one-sided row has \(T+1=N-y_0\ge N/2\), and its two-sided row permits \(T=y_0-2\). For a product of two distinct primes, \(D_C=2\) on this box. Thus every fixed positive \(\eta\) requires \(\Omega(N)\) frequencies under Hermitian symmetry, and \(\Omega(\sqrt N)\) without it. For smaller rectangles the bound uses the actual row segment. A filter written as a squared modulus of an \(s\)-frequency sum has at most \(s^2\) difference frequencies, to which the applicable bound applies.

## Variance of independent frequency readings

Let \(n_j=\#\{(x,y)\in C:xy-N=j\}\) and \(S(\theta)=\sum_j n_j\cos(2\pi j\theta)\). On the unit circle sample with density
\[
 w_\lambda(\theta)=1+2\sum_{j\ge1}e^{-\lambda j^2}\cos(2\pi j\theta),\qquad \lambda\ge2.
\]
It integrates to one and is bounded below by \(c_\lambda=1-2e^{-\lambda}/(1-e^{-\lambda})>0\). Orthogonality gives \(\mathbb E_w S=\sum_j n_j e^{-\lambda j^2}\). For any real trigonometric control \(P\) supported on a set \(J\) of positive absolute harmonics and possibly the constant, Parseval gives
\[
 \operatorname{Var}_w(S-P)
 =\inf_a\mathbb E_w (S-P-a)^2
 \ \ge\ \frac{c_\lambda}{2}\sum_{j>0,\,j\notin J}(n_j+n_{-j})^2.
\]
This allows even exact knowledge of the control's expectation. With no control the sum of squares is at least \(|C|-D_C\), by integrality. The mean of \(m'\) independent exact readings divides the variance by \(m'\). For nonempty \(C\), passing to the uniform operand mean divides variance by \(|C|^2\) and divides the additive count accuracy required by \(|C|\). This is a mean-square estimate for that sampling rule.

The rank proof uses positivity of the weight on physical pairs. A signed estimate of a total can cancel across those pairs. The frequency count also allows a separate implementation to evaluate a structured collection of terms jointly. For balanced semiprimes a local construction prices entire affine frequency cosets on a specified smooth window, for starts in stated rational neighborhoods. It proves a mean-square error estimate for its central triangular combination. Those hypotheses and cost belong to that window and those cosets. [Affine cosets of product-phase readings](semiprime-recovery-2026-12-01/affine-cosets-of-product-phase-readings.md)
