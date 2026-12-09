# Reading factor pairs from two gamma coefficients

For the binary-power factor weight, the two linear coefficients of a sampled posterior quadratic recover **both** operand coordinates after a fixed rational change of scale and rounding. One unnormalized first moment of their sum has a second consequence. On every odd composite \(N\), its value to absolute error \(1/4\) gives the exact divisor sum \(\sigma(N)\), including for repeated prime factors. Both results are receivers for specified observations. The single-value divisor-sum reduction was already available for a linear *operand* mark. Here the mark is a public linear function of two *latent quadratic coefficients*. [Gamma integral and its observation laws](gamma-mixtures-for-the-binary-power-factor-weight.md) · [Existing operand-mark receiver](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md)

## The two coefficients and their public scale

Let \(L=\operatorname{bitlen}(N)\), \(U=2^L\), \(a=L+1\), \(\delta=2^{-(3L+10)}=1/(1024U^3)\), and \(\mathcal D=\{2,\dots,N-1\}^2\). For \(z=(x,y)^\top\) write \(W(z)=\Phi_N(z)^2=\prod_i Q_i(z)^{-e_i}\), where \(Q_i=|L_i|^2\) for the explicit affine factors and binary integer powers in the source. Conditional on \(z\), let the \(t_i\) be independent gamma variables of shape \(e_i\) and rate \(Q_i(z)\). Write \(f_z\) for that law. The **unnormalized** measure \(\bar\pi=\sum_{z\in\mathcal D}W(z)f_z\) has mass \(Z=\sum W\). The normalized law is \(\pi=\bar\pi/Z\). The word law is \(W/Z\). The bounds below use the source's quartic factorization and uniform estimate for \(\log W\). [Binary-power construction, equations (1)–(7)](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md)

Let \(\beta_i=\nabla Q_i(0)\) and \(H_i=\nabla^2 Q_i\succeq0\). The observation \(b(t)=\sum_i t_i\beta_i=(\theta_x,\theta_y)^\top\) is the linear coefficient vector of the posterior cost \(\sum_i t_iQ_i\), before completing the square. Define

\[
 H_0=\sum_i e_iH_i,\qquad H(z)=\sum_i e_iH_i/Q_i(z),\qquad
 H_0\,s_\pm=\lambda_\pm s_\pm,\quad s_\pm=(1,\pm1)^\top.
\]

To compute the eigenvalues, a source term \(q\ell^4\), \(\ell=b_0+u^\top z\), supplies four factors \(1+i^r h\delta\ell\), \(r=0,1,2,3\), of equal exponent \(E\). Here \(h=1+i,\ E=a\delta^{-4}q\) for \(q>0\), and \(h=1,\ E=4a\delta^{-4}|q|\) for \(q<0\). Each quartet contributes \(8E|h|^2\delta^2 uu^\top\) to \(H_0\). The nine source terms give the following entries, listing the two offsets together when their contributions coincide.

| Source form \(\ell\) | Number of terms | \(q\) per term | \(E\lvert h\rvert^2/(a\delta^{-4})\) per term |
|---|---:|---:|---:|
| \(x+y\) | 1 | \(2(N+1)\) | \(4(N+1)\) |
| \(x-y\) | 1 | \(2(1-N)\) | \(8(N-1)\) |
| \(x,\ y\) | 2 | \(-4\) | \(16\) |
| \(x+y+1,\ x+y-1\) | 2 | \(-N\) | \(4N\) |
| \(x-y+1,\ x-y-1\) | 2 | \(N\) | \(2N\) |
| \(1\) | 1 | \(24N^2\) | \(48N^2\) (zero slope) |

Consequently \(H_0/(8a\delta^{-2})=(12N+4)s_+s_+^\top+(12N-8)s_-s_-^\top+16I\), which gives

\[
             \lambda_+=192a(N+1)\delta^{-2},\qquad
             \lambda_-=192aN\delta^{-2}.
\]

Use the two linear statistics

\[
       \widehat z=-H_0^{-1}b(t),\qquad
       Y=s_+^\top\widehat z=-(\theta_x+\theta_y)/\lambda_+ .
\]

## Uniform conditional bias and variance

Since \(\mathbb E[t_i\mid z]=e_i/Q_i(z)\), differentiation of the exact product gives

\[
              \mathbb E[b(t)\mid z]+H(z)z=\nabla[-\log W](z).
\]

On the box \(|\ell|\le2U\) and \(|h|\le\sqrt2\). Thus every \(Q_i\) lies in \([1/2,2]\) and \(|1/Q_i-1|\le10\delta U\), by expanding \(|1+i^rh\delta\ell|^2\). Because \(H_i\succeq0\), \(\|H(z)-H_0\|_2\le10\delta U\lambda_+\).

For the gradient estimate write \(\log W=-192a(xy-N)^2+2d(z)\), where \(0\le d\le\epsilon_L=a2^{-2L-22}\). The **derivative** bound follows from the explicit defect. For \(q>0\) its summand in \(d\) is \(a\delta^{-4}q[v-\log(1+v)]\), \(v=4\delta^4\ell^4\). For \(q<0\) it is \(4a\delta^{-4}|q|[-v-\log(1-v)]\), \(v=\delta^4\ell^4\). Both bracket derivatives have magnitude at most \(2v\) on \([0,1/2]\). Each coordinate derivative of \(\ell\) has magnitude at most one. The source bound \(\sum |q|<40U^2\) therefore gives

\[
 |\partial_j d|\le128a\delta^4(2U)^7\sum|q|<a,\qquad
 |\partial_j\log W|\le384a U^3+2a .
\]

Subtracting \(x+y\) from the conditional mean of \(Y\), the Hessian error costs at most \(20\delta U^2\), using \(\|s_+\|_2=\sqrt2\) and \(\|z\|_2\le\sqrt2 U\). The gradient contributes at most \((768aU^3+4a)/\lambda_+\). Since \(N\ge U/2\), for \(L\ge4\) this proves

\[
 |\mathbb E[Y\mid z]-(x+y)|
    \le20\delta U^2+9\delta^2 U^2<1/(40U).                 \tag{1}
\]

The vector estimate follows from the same identity. Its Euclidean bias is bounded by
\(10\sqrt2\,\delta U^2(\lambda_+/\lambda_-)+\sqrt2(384aU^3+2a)/\lambda_-<1/(40U)\), since \(N\ge9\) and \(\lambda_+/\lambda_-\le10/9\).

For variance, complex Cauchy–Schwarz gives \(\beta_i\beta_i^\top\preceq2Q_i(0)H_i\). Indeed for any real direction \(v\), the directional linear coefficient is \(2\operatorname{Re}(\overline{L_i(0)}\,\partial_vL_i)\), and \(v^\top H_iv=2|\partial_vL_i|^2\). Conditional independence and the gamma variances \(e_i/Q_i(z)^2\) give

\[
 \operatorname{Cov}(b(t)\mid z)\preceq16H_0,\qquad
 \operatorname{Cov}(\widehat z\mid z)\preceq16H_0^{-1}.
\]

If the supplied coefficient reading gives each transformed coordinate to absolute error \(1/8\), round it to the nearest integer. Conditional on *any* word, the probability either centered random coordinate differs from its mean by at least \(1/4\) is at most \(512/\lambda_-\) by Chebyshev and a union bound. Otherwise (1) and the vector bias bound guarantee exact recovery of the word. On a draw from \(\pi\), checking the proper product thus succeeds with probability at least \(16/17-512/\lambda_-\). The coefficients of the transform have polynomial binary height. Reading the two unscaled coefficients to absolute error one suffices for the \(1/8\) output precision. Charge coefficient magnitudes, sampling and rounding at their actual costs. The extra rational operations and product verification are polynomial in the lengths of the supplied readings and \(L\).

## One unnormalized first moment gives all prime factors

The requested scalar is \(I=\int Y\,d\bar\pi\). It is finite by the conditional gamma means on the finite word domain. Neither \(Z\) nor the factorization is part of its specification. For \(\mathcal T=\{(x,y)\in\mathcal D:xy=N\}\), the sum of \(x+y\) over \(\mathcal T\) is exactly \(2(\sigma(N)-N-1)\). Each proper divisor appears once as a first coordinate and once as a second coordinate. The error in replacing \(I\) by this integer is bounded by

\[
 \frac{|\mathcal T|e^{2\epsilon_L}}{40U}
 +(e^{2\epsilon_L}-1)\,2N(1+\log N)
 +(2U+1)U^2 e^{-192a+2\epsilon_L}.                       \tag{2}
\]

The first term uses (1) on true sites. The second uses \(1\le W\le e^{2\epsilon_L}\) there and \(\sigma(N)/N=\sum_{d\mid N}1/d\le1+\log N\). On a false site \(W\le e^{-192a+2\epsilon_L}\), and (1) bounds its absolute conditional mean by \(2U+1\). There are fewer than \(U^2\) sites. For \(L\ge4\), the first term is below \(1/32\) since \(|\mathcal T|<U\). The second is below \(1/256\), using \(e^{2\epsilon_L}-1\le3\epsilon_L\) and \((L+1)^2/2^L\le2\). The third is below \(1/256\). Thus (2) is less than \(1/16\).

A supplied estimate of \(I\) within \(1/4\) can therefore be rounded to the exact integer, halved, and increased by \(N+1\) to recover \(\sigma(N)\). Equivalently, the first coordinate of \(\widehat z\) alone, integrated against \(\bar\pi\) to the same accuracy, rounds to \(\sigma(N)-N-1\) by the vector bound. Bach, Miller and Shallit's Theorem 2 and §4 give complete factorization in randomized polynomial time from \(N\) and this **single** divisor sum, including nonsquarefree inputs. Verifying the output and repeating the randomized algorithm when necessary costs expected polynomial bit work. The scalar needs only \(O(L+\log(L+1))\) integer-part bits and constant absolute precision. Computing its unnormalized moment remains a separate operation with no cost bound supplied here. [Bach, Miller and Shallit, *Sums of Divisors, Perfect Numbers and Factoring*, Theorem 2 and §4](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf)

On a distinct-prime semiprime the normalized mean \(\mathbb E_\pi Y\) alone gives \(p+q\) at absolute accuracy \(1/4\). All true words have that sum, while the false-word probability is at most \(U^2e^{-192a+2\epsilon_L}/2\). Equation (1) bounds the remaining mean bias, and the difference of any two operand sums has magnitude at most \(2U\). After rounding, the quadratic with this sum and product \(N\) gives the two factors. For more general inputs it is the unnormalized first moment above that supplies the divisor sum.

A **single sample** of \(Y\) from the normalized law also gives a proper-pair test for any odd composite. Its conditional variance is at most \(32/\lambda_+\). With additional absolute reading error at most \(1/8\), rounding the sample gives the actual \(x+y\) except with conditional probability at most \(512/\lambda_+\), using (1) and Chebyshev at deviation \(1/4\). For a rounded sum \(s\), test whether \(s^2-4N\) is a nonnegative square and whether \((s\pm\sqrt{s^2-4N})/2\) are proper integer factors. A true sampled word passes whenever its sum was recovered, giving success probability at least \(16/17-512/\lambda_+\).

## Finite reduction to sums with one shifted exponent

Define \(S_i=\sum_{z\in\mathcal D} W(z)/Q_i(z)\) and \(c_i=-e_i s_+^\top\beta_i/\lambda_+\). Taking conditional gamma means gives the exact finite identities

\[
       \int t_i\,d\bar\pi=e_i S_i,\qquad I=\sum_i c_i S_i .
\]

Each \(S_i\) is a positive sum on the original domain with exactly one exponent \(e_i\) increased by one in \(\prod_j Q_j^{-e_j}\). Thus at most 36 unmarked scalar sums suffice, with no numerical gamma integration. Drop zero coefficients. All remaining \(c_i\) are explicit rationals of \(O(L)\) bits. In fact \(|s_+^\top\beta_i|\le8\delta\) by differentiating \(|L_i|^2\) at zero, and \(e_i\le8a(N+1)\delta^{-4}\) for all nonconstant factors in the table. Hence \(C_1=\sum_i |c_i|\le12\delta^{-1}\). The constant quartets have zero linear coefficient.

For an additional precision parameter \(b\ge0\), request each \(S_i\) to absolute error \(2^{-b}/(2\max(1,C_1))\) or smaller. Exact rational multiplication and addition of the dyadic answers then gives \(I\) with absolute error at most \(2^{-b-1}\). It suffices to request \(b+1+\lceil\log_2\max(1,C_1)\rceil=O(b+L)\) absolute precision bits per sum. Also \(S_i\le2Z<2(U+1)\), so arithmetic on these answers and the written coefficients has polynomial bit cost in \(b+L\). This pays for the signed combination even when large terms cancel. Taking \(b=1\) gives the \(1/4\) precision used above. The reduction charges each requested aggregate with the incremented exponent and its full precision.
