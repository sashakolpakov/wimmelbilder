# Ramanujan rows and Eisenstein coefficient extraction

Complete primitive denominator rows give the same Ramanujan expansion after Fourier projection, including for weight two with the row summation order specified below. A cutoff below the least prime factor misses the entire proper-divisor correction after removing the two public endpoint series. The standard single-denominator importance estimator and single-circle equispaced Cauchy rule also have quantitative precision costs. Point evaluation after modular reduction is affordable. No coefficient evaluator at the quarter-exponential scale follows from these extraction methods. [Fixed coefficient receiver](weighted-divisor-coefficients-and-singleton-primes.md) · [Complete numerator cancellation for the labeled divisor series](major-arc-cancellation-for-a-labeled-divisor-series.md)

## Complete denominator rows

Use \(e(z)=\exp(2\pi i z)\), \(q=e(\tau)\) for \(\Im\tau>0\), and \(k\in\{2,4\}\), \(s=k-1\). Write \(c_c(n)=\sum_{a\bmod c}^{*} e(an/c)\) for the Ramanujan sum and \(\sigma_s(n)=\sum_{d\mid n}d^s\). Möbius inversion of the complete root-of-unity sum gives
\[
  c_c(n)=\sum_{d\mid\gcd(c,n)}d\,\mu(c/d),
  \qquad
  \sigma_s(n)=\zeta(k)n^s\sum_{c\ge1}\frac{c_c(n)}{c^k}.
                       \tag{1}
\]
For the second identity, the series is absolutely convergent at fixed \(n\) since \(|c_c(n)|\le\sigma_1(n)\). Write \(c=dm\) after substitution of the first identity, sum \(\sum_m\mu(m)m^{-k}=1/\zeta(k)\), and use \(n^s\sum_{d\mid n}d^{-s}=\sigma_s(n)\). [Ramanujan, equations (2.7)–(2.8) and the divisor expansion](https://ramanujan.sirinudi.org/Volumes/published/ram21.pdf#page=3)

For a fixed positive integer \(c\) define the holomorphic period-one row
\[
  P_{k,c}(\tau)=\sum_{\substack{d\in\mathbb Z\\(c,d)=1}}(c\tau+d)^{-k}.
\]
Group \(d\) by reduced residue modulo \(c\), and apply the one-dimensional Lipschitz formula in each class. The result is
\[
  P_{k,c}(\tau)
    =\frac{(-2\pi i)^k}{(k-1)!\,c^k}
       \sum_{n\ge1} n^s c_c(n)q^n .                     \tag{2}
\]
For every \(y_0>0\) the Fourier series on \(\Im\tau\ge y_0\) is bounded in absolute sum by a constant times \(c^{-k}\), since \(|c_c(n)|\le\sigma_1(n)\le n^2\). The sum of the rows converges uniformly there even at \(k=2\). Thus (2) and then (1) give
\[
  F_s(q):=\sum_{n\ge1}\sigma_s(n)q^n
     =\frac{(k-1)!\,\zeta(k)}{(-2\pi i)^k}\sum_{c\ge1}P_{k,c}(\tau).
                       \tag{3}
\]
At weight two this uses the stated complete-row order and uniform convergence of the row functions. It does not interchange an absolutely convergent double lattice sum. The normalized series satisfy \(F_1=(1-E_2)/24\) and \(F_3=(E_4-1)/240\). For odd \(n\), the four-square coefficient is \(8\sigma_1(n)\). [Zagier, Lipschitz formula](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=16) · [Eisenstein normalization and the \(E_2\) transformation](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

The \(N\)-th Fourier projection of a complete row is independent of the periodic contour in the upper half-plane. This follows by Cauchy's theorem for \(P_{k,c}(\tau)e(-N\tau)\), which is period one. A cutoff, contour deformation, or reparametrization that evaluates only those same complete rows therefore gives exactly their denominator sums in (1).

## The uncomputed tail

Put \(A_C(N)=\zeta(k)N^s\sum_{c\le C}c_c(N)c^{-k}\) and \(M_k(u)=\sum_{m>u}\mu(m)m^{-k}\). The exact omitted term is
\[
 \sigma_s(N)-A_C(N)
       =\zeta(k)\sum_{d\mid N}(N/d)^s M_k(C/d).           \tag{4}
\]
If \(u<1\), then \(M_k(u)=1/\zeta(k)\). Therefore every divisor \(d>C\) contributes its entire term \((N/d)^s\) to (4). Improving an analytic estimate for \(M_k(u)\) at large \(u\) leaves these terms intact. The absolute bound \(|M_k(u)|\le C_k\max(1,u)^{-s}\), from the integral test, gives the sufficient rounding estimate \(O_k(\tau(N)(N/C)^s)\) on the whole tail. It has no quarter-exponential cutoff guarantee. A literal evaluation through \(C\) can sieve the denominator factorizations and evaluate each Ramanujan sum using gcd arithmetic. It pays \(C\) denominator visits. With a certified tail below \(1/4\), \(O_k(\log N+\log(C+2))\) guard bits per summand suffice before scaling for exact integer rounding. The factor \(\zeta(k)\) at these fixed even arguments is a fixed rational multiple of \(\pi^k\).

For \(N>1\), subtract the two terms at \(d=1,N\) in (1) using
\[
  \Delta_c(N)=c_c(N)-\mu(c)-N\mathbf1_{N\mid c}\mu(c/N).
\]
The last summand is taken only at integer \(c/N\). The two subtracted series sum exactly to \(N^s+1\) after multiplication by \(\zeta(k)N^s\). If \(C\) is below the least prime divisor of \(N\), then \(\Delta_c(N)=0\) for every \(c\le C\), while the full residual is \(\sum_{1<d<N,\ d\mid N}(N/d)^s\). In particular when \(N=pq\) with distinct primes of comparable size, this residual is \(p^s+q^s\asymp N^{s/2}\). Endpoint subtraction with that cutoff therefore misses the entire correction needed for rounding.

## Variance of an individual-denominator draw

Let \(N=pq\) with distinct odd primes \(p<q\), write \(g_c=\zeta(k)N^s\Delta_c(N)c^{-k}\), and set \(B=\sum_c g_c=p^s+q^s\). At \(c=2p\), the only proper divisor of \(N\) contributing to \(\Delta_c\) is \(p\), with \(\mu(2)=-1\). Thus
\[
              g_{2p}=-\frac{\zeta(k)}{2^k}q^s .
\]
It follows that \(\sum_c |g_c|\ge B+2\zeta(k)q^s/2^k\). For an ordinary single-denominator importance draw with law \(\pi_c\) covering the nonzero terms, the unbiased reading \(g_c/\pi_c\) has
\[
 \operatorname{Var}(g_c/\pi_c)
    \ \ge\ \left(\sum_c|g_c|\right)^2-B^2
    \ \ge\ \frac{4\zeta(k)^2}{2^{2k}}q^{2s}.
\]
The inequality is Cauchy–Schwarz applied to the second moment, and holds even if the sampler and each exact term evaluation are supplied. The mean of independent copies needs \(\Omega_k(q^{2s})\) copies for bounded root-mean-square absolute error. Regrouping several denominators with exact cancellation changes the estimator. Equation (4) exhibits one regrouping and leaves the divisor-dependent blocks to be supplied.

## Paid point evaluation and the equispaced rule

For rational \(x,y\), \(y>0\), the point \(F_s(e(x+iy))\) can be evaluated to absolute error \(2^{-b}\) in polynomial bit work in \(b\) and the written input length. Reduce \(\tau=x+iy\) by integer translations to \(|\Re\tau|\le1/2\), inverting by \(\tau\mapsto-1/\tau\) whenever \(|\tau|<1\). With \(\Im\tau\le1/2\), each inversion at least doubles the height. Once the height exceeds \(1/2\), a remaining inversion is followed by at most a unit translation. With no translation its result has modulus at least one. With a translation by \(t=\pm1\), the new squared modulus is \(1+(1-2t\Re\tau)/|\tau|^2\ge1\). There are \(O(1+\log^+(1/y))\) steps. Exact rational operations can use the original \(\tau\) and the cumulative \(2\times2\) integer matrix. Each translation after the first has magnitude \(O(1+1/y)\), so matrix entries and rational arguments have polynomial bit lengths.

At the reduced point \(\tau'=\gamma\tau\), the height is at least \(\sqrt3/2\). Truncate its series using \(\sigma_s(n)\le n^{s+1}\) and this uniform exponential decay. In recovering the original value, the factor \(|c\tau+d|^{-k}\) is at most \(\max(1,y^{-k})\) for the bottom row \((c,d)\) of \(\gamma\). The \(E_2\) correction follows from
\[
 E_2(\gamma\tau)=(c\tau+d)^2 E_2(\tau)
                 -\frac{6i}{\pi}c(c\tau+d).
\]
It can be computed with polynomially many guard bits as well. Thus a number of initial Fourier terms linear in the requested precision plus the input bit length, with a sufficiently large fixed constant, suffices. Compute their divisor sums by sieving and evaluate the exponentials with certified elementary arithmetic. Jacobi's identity also gives \(\vartheta(q)^4=(4E_2(4\tau)-E_2(\tau))/3\), hence the same paid point evaluation for that series. [Zagier, equation (4.3) and the weight-two transformation](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20) · [Four-square identity](composite-theta-coefficient-source-interface.md)

Let \(r=e^{-2\pi y}\) with \(y>0\), and use \(M\) equally spaced points on the circle of radius \(r\). Even with exact values the normalized Cauchy trapezoid is
\[
 \frac{r^{-N}}{M}\sum_{j=0}^{M-1} F_s(r e(j/M))\,e(-Nj/M)
    =\sum_{\substack{m\ge1\\m\equiv N\bmod M}} \sigma_s(m)r^{m-N}.
                                                               \tag{5}
\]
For \(M<N\), the lower alias \(m=N-M\) is positive and contributes at least one at every radius. Even granting exact removal of all lower aliases, the upper alias \(m=N+M\) contributes at least \(N^s e^{-2\pi M y}\). An upper-alias error below \(1/2\) therefore requires \(2\pi M y>s\log N+\log2\).

Suppose point values in (5) have separate absolute complex error disks of the same radius \(\varepsilon\). Their errors can align after multiplication by \(e(-Nj/M)\), so the worst-case error bound from these disks is exactly \(r^{-N}\varepsilon\). To certify an error at most \(1/4\) from these evaluations requires \(b\ge 2\pi Ny/\log2+2\) fractional bits when \(\varepsilon=2^{-b}\). Together with the upper-alias condition this uses a total of \(\Omega_s(N\log N)\) fractional bits across the \(M\) explicit point values. This precision invoice is for the single-circle equispaced rule with separate point-error certificates. A joint treatment of the point errors or the aliases, or a different coefficient extraction, is outside it.

A common random phase shift makes the grid unbiased. Draw \(\theta\) uniformly on \([0,1]\), use the angles \(\theta+j/M\), and demodulate by each full point angle:
\[
 T(\theta)=\frac{r^{-N}}{M}\sum_{j=0}^{M-1}
      F_s(r e(\theta+j/M))\,e(-N(\theta+j/M))
   =\sum_{\substack{m\ge1\\m\equiv N\bmod M}}
      \sigma_s(m)r^{m-N}e((m-N)\theta).
\]
Fourier orthogonality gives \(\mathbb E T=\sigma_s(N)\) and the complex variance
\[
 \mathbb E|T-\sigma_s(N)|^2
   =\sum_{\substack{m\ge1,\ m\ne N\\m\equiv N\bmod M}}
      \sigma_s(m)^2 r^{2(m-N)} .
\]
If \(M\le N/2\), the single term \(m=N-M\) gives at least \((N/2)^{2s}\) because \(0<r<1\). With exact point values, the sample mean of independent shifted raw grids therefore needs \(\Omega_s(N^{2s})\) shifts for bounded root-mean-square absolute error. Correlated quadrature and other error guarantees fall outside this calculation.
