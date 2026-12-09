# Binary heat derivatives and their Laguerre dual

For \(N\ge2\) and \(K\ge1\) integers, set \(t=K/N\), \(L=\lceil\log_2(2N)\rceil\), and \(A(y)=\sum_{n\ge1}\sigma_1(n)e^{-ny}\). Consider the single normalized derivative
\[
 B_K(N)=\frac{e^K}{N^K}(-1)^K A^{(K)}(t).
\]
At \(K\ge C N^2(b+L)\), \(B_K(N)\) differs from \(\sigma_1(N)\) by less than \(2^{-b-2}\), for \(b\ge0\) and a sufficiently large absolute \(C\). Each weight of its transformed divisor series can be computed to fine absolute precision in time polynomial in the *bit length* of \(K\). At \(K\asymp N^2L\), however, the first \(M\) dual terms together with the elementary terms require \(M=\Omega(N^{3/5}L^{2/5})\) even for absolute error \(N/4\). The index \(M\) counts retained divisor coefficients. The order \(K\) counts differentiations.

## Localization on every input

Termwise differentiation gives
\[
 B_K(N)=\sum_{n\ge1}\sigma_1(n)e^{-K g(n/N)},\qquad
 g(z)=z-1-\log z .
\]
The central weight is exactly one. On \(0<z\le2\), \(g''(z)\ge1/4\) and \(g(1)=g'(1)=0\), so \(g(z)\ge(z-1)^2/8\). Since \(\sigma_1(n)\le n^2\), all other \(n\le2N\) contribute at most \(8N^3e^{-K/(8N^2)}\). On \(z\ge2\), \(g(z)/z\) increases and \(g(2)/2>1/8\). For \(n>2N\) and \(K\ge16N\) this gives \(e^{-K g(n/N)}\le e^{-K/8}e^{-n}\). The entire remaining tail is at most \(e^{-K/8}\sum_{n\ge1}n^2e^{-n}\). These estimates prove the claim, including inputs with many divisors. In particular, an absolute-error \(1/4\) reading at the stated order for \(b=0\) yields the exact divisor sum by rounding.

## The exact dual and its elementary contribution

The weight-two Eisenstein transformation gives
\[
 A(y)=\frac{\zeta(2)}{y^2}-\frac1{2y}+\frac1{24}
       -\frac{4\pi^2}{y^2}\sum_{n\ge1}\sigma_1(n)e^{-4\pi^2n/y}.
\]
Expanding \((t-z)^{-2}e^{-a/(t-z)}\) at \(z=0\) by the Laguerre generating function yields
\[
 (-\partial_t)^K(t^{-2}e^{-a/t})
 =K!t^{-K-2}e^{-a/t}L_K^{(1)}(a/t).
\]
The series may be differentiated at each positive \(t\) because it converges normally on a complex neighborhood there. Write \(x_n=4\pi^2 n/t\), \(C_K=e^K K!/K^K\). Then
\[
 \boxed{\displaystyle
 B_K(N)=C_K\left[
 \frac{\zeta(2)(K+1)}{t^2}-\frac1{2t}
 -\frac{4\pi^2}{t^2}\sum_{n\ge1}\sigma_1(n)e^{-x_n}L_K^{(1)}(x_n)
 \right].}
\]
The constant \(1/24\) disappears for \(K\ge1\). By Stirling's bounds \(C_K\asymp\sqrt K\), so the elementary contribution is \(O(N^2/\sqrt K)\). It is at most \(N/4\) at the stated isolation order after enlarging \(C\), while \(B_K(N)\ge\sigma_1(N)\ge N\). The signed dual contribution therefore supplies at least \(3N/4\). [Eisenstein transformation and normalization](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Laguerre generating function](https://dlmf.nist.gov/18.12.E13)

## Evaluating a single weight with binary order

For \(x\ge0\) put \(W_K(x)=e^{-x}L_K^{(1)}(x)\). A coefficient bound valid for all \(x\) is
\[
 |W_K(x)|\le C_1(K+1)e^{-x/2}.
\]
Indeed, its generating function is \((1-z)^{-2}\exp[-x/(1-z)]\). On \(|z|=\rho=K/(K+1)\), \(\Re(1/(1-z))\ge1/(1+\rho)\). The circle average of \(|1-z|^{-2}\) is \(1/(1-\rho^2)\), and \(\rho^{-K}\le e\).

A second identity uses \(\mathcal J(z)=2J_1(z)/z\), with \(\mathcal J(0)=1\), and a unit-rate Gamma variable \(G\) of shape \(K+2\). They satisfy
\[
 \mathcal J(z)=\frac2\pi\int_{-1}^1 e^{izw}\sqrt{1-w^2}\,dw,\qquad
 W_K(x)=(K+1)\mathbb E\,\mathcal J(2\sqrt{xG}).
\]
For example the series for \(\mathcal J(2\sqrt{xu})\) has terms \((-xu)^j/[j!(j+1)!]\). Its Laplace integral against \(u e^{-cu}\,du\), for real \(c>0\), is \(c^{-2}e^{-x/c}\) by absolute summability after termwise integration. Set \(c=1-z\) and compare coefficients at \(z=0\) to obtain the Gamma identity. The Fourier integral gives \(|\mathcal J(z)|\le e^{|\Im z|}\). [Poisson integral for \(J_\nu\)](https://dlmf.nist.gov/10.9.E4)

For rational \(x\ge0\) and absolute precision \(2^{-p}\), take \(P=p+\lceil\log_2(K+2)\rceil+10\). When \(x>C_2P\) return zero by the coefficient bound. For \(x\le C_2P\) and \(K=O(P)\), the finite Laguerre polynomial with coefficients \((-1)^j\binom{K+1}{j+1}/j!\) costs polynomial bit work, including cancellation guards. For larger \(m=K+1\), write \(G=m+\sqrt m\,u\) and use the unnormalized density
\[
 D_m(u)=\exp\{m[\log(1+u/\sqrt m)-u/\sqrt m]\}.
\]
Retain \(|u|\le T=C_3\lceil\sqrt P\rceil\), using the finite polynomial branch whenever \(m<16(T+1)^2\). The Gamma moment generating function \((1-z)^{-(m+1)}\) and the exponential Markov bound give discarded probability at most \(2e^{-cT^2}\). Indeed the centered log moment generating function is \(O(mz^2)\) for real \(|z|\le1/2\), and the mode \(m\) differs from the mean by one. The absolute value of the real Bessel reading is at most one. Thus the ratio of the integrals of \(D_m\mathcal J\) and \(D_m\) over the retained interval gives the expectation to \(O(e^{-cT^2})\) before numerical rounding. Its denominator is bounded below by an absolute constant by integrating on \([-1,1]\).

On \(|\Re u|\le T+1,\ |\Im u|\le1\), the density is holomorphic and bounded by an absolute constant. For \(u=a+ib\), factor \(1+a/\sqrt m\) from \(1+u/\sqrt m\) and use \(\log(1+w)\le w\) for real \(w>-1\) to bound \(|D_m(a+ib)|\le \exp(2b^2)\). Also \(\Re G\ge m/2\) and \(|\Im\sqrt G|\le C_4\), so \(|\mathcal J(2\sqrt{xG})|\le e^{C_5\sqrt P}\). Split the real interval into panels of length at most \(1/4\). Fixed enlarged Bernstein ellipses lie in the strip, so Chebyshev interpolation at real nodes and integration through degree \(O(P)\) per panel give absolute errors \(2^{-P}\) for both integrals, with suitable constants. This follows by the geometric decay of the Chebyshev coefficients on each ellipse. The lower bound on the denominator and the \(K+1\) guard in \(P\) pay for division and scaling. Evaluating the real log density uses extra \(O(\log(2m))\) precision bits for its multiplication by \(m\).

At a real Bessel node, the Fourier integral above gives a direct bit algorithm even for a large frequency \(z\). For \(|z|\le1\) use the convergent power series. Otherwise discard intervals of length \(2^{-C_6P}\) at the two endpoints. Subdivide the remaining range dyadically by distance to the nearer endpoint. On a fixed subdivision of each such panel, \(\sqrt{1-w^2}\) has bounded holomorphic continuation to a disk twice its real half-width, giving a degree \(O(P)\) approximation. Multiply that polynomial by the unchanged \(e^{izw}\) and integrate by parts at most its degree plus one times. Only endpoint exponentials and inverse powers of \(iz\) occur. Polynomial coefficients in the original coordinate and the endpoint evaluations have logarithmic magnitude polynomial in \(P+\log(2+|z|)\), including the rescaling of the smallest panels. These bounds pay for phase reduction, rounding and cancellation. On the real line \(|\mathcal J'|\le1\) by the same integral, so algebraic Bessel arguments may be rounded with absolute precision. Altogether the work per radial weight is polynomial in \(p,\log(K+2),\operatorname{bits}(x)\). For the actual \(x_n\) the required precision for \(\pi^2\) follows from a uniform continuity bound. The series for \(\mathcal J(2\sqrt{xu})\) is entire in \(x\), and the Gamma integral on the real line gives a uniform modulus of continuity \(|W_K(x)-W_K(x')|\le 2(K+1)\sqrt{(K+2)|x-x'|}\) by the derivative bound and Cauchy–Schwarz.

## What a prefix of the dual series supplies

Using \(\sigma_1(n)\le n^2\), the exponential coefficient bound above gives normalized absolute truncation error at most
\[
 C_7 C_K(K+1)t^{-2}(1+t)^3 e^{-\pi^2 M/t}
\]
after \(n\le M\). This follows by retaining half the damping and summing \(n^2e^{-\pi^2n/t}\). Hence \(M=\lceil C_8(1+t)(b+\log(2NK)+1)\rceil\) suffices for error \(2^{-b-2}\). One sieve supplies the divisor coefficients, and per-weight precision \(p=b+O(\log(2NKM))\) suffices for accumulation. For the scalar \(C_K\), the ratio \(C_K/\sqrt K\) equals the full integral of \(D_K\) in the scaled coordinate. Stirling bounds this integral by an absolute constant, and the same Gamma tail and quadrature bound apply with the extra output-scale precision. Small \(K\) can use the factorial directly.

There is also a lower bound for this particular prefix operation. On the positive real axis \(|\mathcal J(z)|\le C_9 z^{-3/2}\) by the fixed-order Bessel bound for \(z\ge1\) and its integral bound for \(0<z<1\). Since \(\mathbb E G^{-1}=1/(K+1)\), concavity gives \(\mathbb E G^{-3/4}\le(K+1)^{-3/4}\). The Gamma formula at \(x_n K=4\pi^2 nN\) then implies
\[
 |W_K(x_n)|\le C_{10}(K+1)(nN)^{-3/4}.
\]
Partial summation using \(\sum_{n\le M}\sigma_1(n)=\sum_{y\le M}\sum_{x\le M/y}x\le C_{11}M^2\) gives \(\sum_{n\le M}\sigma_1(n)n^{-3/4}\le C_{12} M^{5/4}\). Consequently the first \(M\) signed terms, including their external factor \(4\pi^2 C_K/t^2\), have total absolute magnitude at most
\[
  C_{13}\,N^{5/4}K^{-1/2} M^{5/4}.
\]
In the isolation regime the full normalized dual contribution is at least \(3N/4\). An approximation within \(N/4\) by the elementary terms plus the exact prefix must therefore have \(M\ge c'K^{2/5}N^{-1/5}\). This conclusion concerns literal prefix truncation. Tail corrections, grouped oscillatory sums and other arithmetic representations need separate cost analyses. [Fixed-order Bessel asymptotic](https://dlmf.nist.gov/10.17.E3)
