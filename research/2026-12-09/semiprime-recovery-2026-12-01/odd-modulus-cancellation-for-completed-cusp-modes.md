# An exact all-odd-modulus contraction of completed cusp modes

For positive integers \(M,n\), write \(\mathrm{Kl}_k(M,n)=\sum_{x\bmod k}^{*}\exp(2\pi i(Mx+n\bar x)/k)\), with \(\mathrm{Kl}_1(M,n)=1\). There is an exact aggregate identity
\[
 \boxed{\ \sum_{k\ge1\ {\rm odd}}
 \frac{\mathrm{Kl}_k(M,n)}{k}
 J_1\!\left(\frac{4\pi\sqrt{Mn}}k\right)=0.\ }               \tag{1}
\]
The series is absolutely convergent. Thus this **complete** all-odd-modulus operation is acquired exactly by returning zero, in time polynomial in the written input length, with no numerical modulus inventory. This does not evaluate its arbitrary truncations or weighted variants.

## The level-two identity and its convergence

Le Fourn's restricted Petersson formula, Proposition 1.3, applies to every pair of positive Fourier indices and an exact divisor \(Q>1\) of the level. Set the level and \(Q\) equal to two, and use indices \((M,2n)\). The space \(S_2(\Gamma_0(2))\) is zero. For each Atkin--Lehner sign \(\epsilon=\pm1\), the formula consequently gives
\[
 0=D_{M,n}-\frac{2\pi\epsilon}{\sqrt2}
 \sum_{k\ge1\ {\rm odd}}\frac{\mathrm{Kl}_k(M,n)}k
                    J_1(4\pi\sqrt{Mn}/k),                  \tag{2}
\]
where \(D_{M,n}\) is the common diagonal and even-modulus part. Indeed \((2n)2^{-1}\equiv n\pmod k\), and the \(\sqrt2\) in the Bessel argument cancels. Subtracting the two signs proves (1), with no coprimality condition on \(M,n\). [Le Fourn, Proposition 1.3 and the zero-dimensional levels, printed p.330](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/466FB90976F1F9FCB4ECB1BB92CDE4D2/S000843950002292Xa.pdf/nonvanishing-of-central-values-of-l-functions-of-newforms-in-s2g0dp2-twisted-by-quadratic-characters.pdf#page=2)

The same paper records the Weil bound
\(|\mathrm{Kl}_k(M,n)|\le\tau(k)\sqrt{k\gcd(M,n,k)}\) in (5.1), printed p.338. Since \(|J_1(x)|\le x/2\) for real \(x\ge0\), the absolute sum in (1) is at most
\[
 2\pi\sqrt{Mn\gcd(M,n)}\sum_{k\ge1}\frac{\tau(k)}{k^{3/2}}
 =2\pi\sqrt{Mn\gcd(M,n)}\,\zeta(3/2)^2<\infty.              \tag{3}
\]
The Bessel inequality also follows directly from the disk-character representation of \(J_1(x)/(x/2)\). [Weil bound (5.1)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/466FB90976F1F9FCB4ECB1BB92CDE4D2/S000843950002292Xa.pdf/nonvanishing-of-central-values-of-l-functions-of-newforms-in-s2g0dp2-twisted-by-quadratic-characters.pdf#page=10) · [Disk-character bound](beta-prime-bump-kernels-and-the-remaining-product-phase.md)

## Application to actual completed Fourier-mode rows

Use \(q=2^m\), \(m\ge3\), odd \(0<N<q/2\), rational \(0<\rho\le1\), and put \(t=2\pi/(q\rho)\), \(M_j=N+jq/2\). The companion completed-row theorem proves, for each odd \(k>1\) and \(n\ge1\),
\[
 \mathcal R_{k,n}=\frac{2\pi^2q}{\rho^2k^2}
 \sum_{j\ge0}(-1)^jM_j e^{-tM_j}\mathrm{Kl}_k(M_j,n)
                    \psi(4\pi^2nM_j/k^2),                  \tag{4}
\]
where \(\psi(x)=J_1(2\sqrt x)/\sqrt x\). Its left side is the actual analytic transformed \(n\)-mode, completed over all odd primitive cusp denominators. The row proof supplies its precise Fourier, parity and modular provenance, and separately prices a supplied prime-square subcase. Here extend the definition to \(k=1\) with the trivial character: the same Poisson proof and formula (4) hold. [Completed cusp-mode row theorem](completed-cusp-mode-rows-at-prime-square-moduli.md)

For fixed \(n\), the sum of the absolute values of all \((k,j)\) terms in (4) is at most
\[
 \frac{2\pi^2q\sqrt n}{\rho^2}\zeta(3/2)^2
             \sum_{j\ge0}M_j e^{-tM_j}<\infty.              \tag{5}
\]
Here use \(|\psi|\le1\), \(\gcd(M_j,n,k)\le n\), and the same divisor Dirichlet series. This bound is polynomial in \(q,\rho^{-1},\sqrt n,N\), times the explicit convergent geometric sum; in particular it justifies the alias interchange without any unpriced cancellation estimate.

Now \(\psi(4\pi^2nM/k^2)=kJ_1(4\pi\sqrt{nM}/k)/(2\pi\sqrt{nM})\). Summing (4) first in odd \(k\) and applying (1) separately at each \(M_j\) gives
\[
 \boxed{\ \sum_{k\ge1\ {\rm odd}}\mathcal R_{k,n}=0
                      \quad(n\ge1).\ }                     \tag{6}
\]
The \(k=1\) row is essential: the sum over odd \(k>1\) is \(-\mathcal R_{1,n}\), not zero. Any supplied finite linear combination of these complete mode families is likewise zero, with the written inventory charged. Equation (5) is for each fixed mode; it does not authorize an arbitrary infinite sum over \(n\).

The absolute convergence in (5) is **after each infinite cusp-denominator row has been evaluated**. It is not absolute convergence of the original two-variable cusp-word series. For example its elementary raw row bound is only \(O(q^2/(\rho k))\), which supplies no summable all-\(k\) majorant. No reversal of that original completion order is used.

One optional all-mode statement is legitimate with a written Abel factor \(0<r<1\): the iterated sum \(\sum_{k\ {\rm odd}}\sum_{n\ge1}\sigma_1(n)r^n\mathcal R_{k,n}\) is zero. Bound (5) and \(\sigma_1(n)\le n^2\) dominate it by a fixed factor times \(\sum_{n\ge1}n^{5/2}r^n<\infty\). This prices that completed, Abel-smoothed aggregate exactly; it does not remove the smoothing from the actual owned cusp decomposition.

## The zero mode retains the arithmetic calibration

Independently define the pole-only completed rows by setting \(n=0\) in the right side of (4), with \(\psi(0)=1\) and \(\mathrm{Kl}_k(M,0)=c_k(M)\). Every \(M_j\) is odd. The elementary Ramanujan identity gives
\[
 \sum_{k\ge1\ {\rm odd}}\frac{c_k(M)}{k^2}
       =\frac{4\sigma_1(M)}{3\zeta(2)M}
       =\frac{8\sigma_1(M)}{\pi^2M}\qquad(M\ {\rm odd}).       \tag{7}
\]
For completeness, insert \(c_k(M)=\sum_{d\mid(k,M)}d\mu(k/d)\), and sum the odd quotient to get \(\sum_{\ell\ {\rm odd}}\mu(\ell)/\ell^2=4/(3\zeta(2))\). The absolute majorant is at most \((3\zeta(2)/4)\sum_{d\mid M}1/d\). Thus this rearrangement is valid, and the exponentially damped alias sum also converges absolutely. It follows that
\[
 \sum_{k\ge1\ {\rm odd}}\mathcal R_{k,0}
   =\frac{16q}{\rho^2}\sum_{j\ge0}(-1)^j\sigma_1(M_j)e^{-tM_j}. \tag{8}
\]
The primitive odd-denominator pole coefficient is \(-1/24\); the surviving denominator-valuation-one branch contributes its negative with a factor \(1/4\). Combining them before completion gives \(-(1-1/4)/24=-1/32\). Therefore the independently defined completed pole expression is
\[
 -\frac1{32}\sum_{k\ge1\ {\rm odd}}\mathcal R_{k,0}
 =-\frac{q}{2\rho^2}\sum_{j\ge0}(-1)^j\sigma_1(M_j)e^{-tM_j}
 =S_\rho(N),                                                \tag{9}
\]
where \(S_\rho(N)=\sum_{n\ge1}\sigma_1(n)\mathrm{Kl}_q(N,n)e^{-2\pi\rho n/q}\) is the complete original inverse-table coefficient. The last equality is the exact modular projection, including all aliases. This comparison defines only the absolutely convergent pole expression; it does not separately complete divergent constant or anomaly sums. [Primitive parity and native normalization](high-cusps-of-the-original-inverse-heat-table.md)

Equation (9) is an identity, not an acquisition of its unknown divisor sums. In particular, the zero positive-mode contraction in (6) does not make the native coefficient zero or compute its arithmetic calibration.

## What remains after this aggregate saving

This result removes the numerical odd-modulus inventory for each **unrestricted completed positive mode**, and for the specified Abel-smoothed completion. Its evaluation is exact, so no coefficient-norm precision loss appears in this particular zero operation. A finite written mode list is handled with its description cost; it does not require the individual modulus factorizations used by the companion's point operation.

Actual high- and moderate-cusp pieces have hard ellipse or Farey-ownership boundaries. Replacing each such piece by a complete row creates endpoint corrections, and exchanging the original infinite cusp-word summations is an additional operation. Neither is supplied by Petersson's identity. A useful extension must acquire those actual corrections with their numerical inventories and signed accuracy, or prove a valid cancellation among them. The surviving pole calibration in (9) shows precisely why completion alone has not acquired the all-input factoring scalar.
