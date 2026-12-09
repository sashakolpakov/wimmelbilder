# Sampling the sum of full Gaussian cusp rows

On an input band \(U<N\le2U\), let \(q\) be even, \(m=\lceil\log_2 q\rceil\ge12\), \(64mN\le q\le C_0mU\) for a fixed \(C_0\), and \(X=\sqrt{q/m}\). Set \(8m\le V\le16m,\ W=8\sqrt m,\ t=2\pi V/q,\ \xi=N/q\). Supply \(V\) as a rational or use \(2\pi m/\log 2\). With \(e(z)=\exp(2\pi iz)\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\), use the complete row
\[
 Z_c=\sum_{h\bmod c}^{*}\ \sum_{a\in\mathbb Z\ {\rm odd}}
 e(-Na/q)\exp[-(a-qh/c)^2/(2W^2)]\,A((a+iV)/q).
\]
One representative is used per unit, including the trivial class at \(c=1\). Translation by \(q\) preserves the grid. Define \(d(c)=\prod_{p\parallel c}p\) and take \(1\le c\le X,\ (c,N)=1,\ d(c)\le Y\), with positive integer \(Y\). Additional conditions such as \(c\) odd or \((c,q)=1\) can be imposed. Supply a row weight \(w_c\), \(|w_c|\le1\), evaluable given \(N,q,c\) and its factorization. Ineligible rows have weight zero. All input-dependent selections use these same evaluation costs.

**For every fixed input**, the complex sum
\[
        \frac{2e^{tN}}{q\sqrt U}\sum_c w_c Z_c                         \tag{1}
\]
has an additive-\(\rho\) estimator with failure probability at most \(2^{-b}\), for \(0<\rho\le1/2\) and integer \(b\ge1\). Its expected bit work is polynomial in \(Y,1/\rho,b,m\), the input lengths, and the cost of evaluating the weights at the precision given below. The same result holds with the central Ramanujan term subtracted. Equation (1) counts overlaps with their specified row weights. An error \(\rho\) here allows an error \(\rho\sqrt U\) in the native normalized reading. No distribution on the factors of \(N\) is required.

The importance proposal and divisor-moment argument come from the earlier squarefull-denominator factor-cosine construction. The Gaussian damping here permits one initial interval for the square variable across all denominator sizes. The estimates below account for the full Fourier aliases and give the squarefree polar contribution separately. [Squarefull-denominator sampling for the factor cosines](semiprime-recovery-2026-12-01/squarefull-denominators-for-the-factor-cosine-reading.md) · [Gaussian cusp row and Poisson formula](gaussian-cusp-rows-with-prime-square-denominators.md)

## A bound on a single sample's row

Put \(G(s)=\exp(-s^2/(2W^2))\), and write \(\widehat f(v)=\int f(s)e(-vs)\,ds\). Use
\[
 f_0(s)=\frac{G(s)}{24}\left(1-\frac{q^2}{c^2(s+iV)^2}-
                         \frac{6iq}{\pi(s+iV)}\right),\qquad
 f_\ell(s)=G(s)\frac{q^2}{c^2(s+iV)^2}\,
                        e\left(-\frac{\ell q}{c^2(s+iV)}\right).
\]
At alias \(j\) the Poisson formula has prefactor \((-1)^j/2\), arguments \(n_j=N+jq/2,\ v_j=\xi+j/2\), elementary term \(c_c(n_j)\widehat f_0(v_j)\), and positive modes \(\sigma_1(\ell){\rm Kl}_c(n_j,\ell)\widehat f_\ell(v_j)\). Here \(c_c\) is the Ramanujan sum and \({\rm Kl}_c(u,v)=\sum^*_{h\bmod c} e((uh+v\bar h)/c)\). Define \(P_c=\tfrac12 c_c(N)\widehat f_0(\xi)\). Since \((N,c)=1\), this is zero unless \(c=d(c)\), when \(c_c(N)=\mu(c)\). These formulas follow by the modular transformation and Poisson summation on \(1-qh/c+2\mathbb Z\), using only evenness of \(q\). [Even-modulus Poisson identity and analytic truncations](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md)

Every \(c\) has a unique representation \(c=d\,u^2v^3\), where \(d=d(c)\), \(v\) is squarefree and \((d,uv)=1\). The factor \(v\) contains the primes with odd exponent at least three. A prime may divide both \(u\) and \(v\). In the central positive modes the first argument \(N\) is a unit at every local factor. The stationary prime-power calculation gives
\[
       |{\rm Kl}_c(N,\ell)|\ \le C\,\sqrt{cd}\,2^{\omega(uv)}.
\]
The exponent-one part uses its trivial bound \(d\). At a repeated odd prime, the two stationary roots each contribute at most the square root of the prime power. For odd exponent the last digit is a complete quadratic Gauss sum with unit quadratic coefficient. A nonunit second argument gives zero. The one dyadic factor, when present, uses at most four roots and a final two-term sum and costs an absolute constant. [Prime-power phases in the factor-cosine source](semiprime-recovery-2026-12-01/squarefull-denominators-for-the-factor-cosine-reading.md#the-cost-of-a-complete-sum-at-one-denominator)

For constants depending at most on the band bounds, there are \(C,\kappa>0\) such that
\[
 \frac{2e^{tN}}{q\sqrt U}|Z_c-P_c|
 \le C\,\frac X{\sqrt m}\frac{\sqrt d\,2^{\omega(uv)}}{c^{3/2}}\,
                 \exp(-\kappa X^2/c^2)+Cq^{-8}.                    \tag{2}
\]
Indeed on \(|s|\le128m\), the transformed height \(qV/[c^2(s^2+V^2)]\) is at least \(\kappa_0 X^2/c^2\). Since \(X^2/c^2\ge1\), the sum over \(\ell\ge1\) of \(\ell^2\) times the exponential damping is \(O(e^{-\kappa X^2/c^2})\). Integration of \(G\) gives \(O(\sqrt m)\). Substituting the complete-sum bound, \(q=mX^2,\ X\asymp\sqrt U,\ e^{tN}=O(1)\) proves the first term. Outside the core, half the Gaussian contributes \(e^{-64m}\), and the remaining real integrals admit the polynomial majorant \(O((1+s^2/m^2)^3)\) on the mode sum before rational prefactors. At \(j\ne0\) the contour shift by \(-\operatorname{sign}(v_j)iV/2\) in the cited proof pays \(\exp(V^2/(8W^2)-\pi V|v_j|)\). The trivial bound \(c\) on every finite character sum suffices on both tails. Their combined normalized absolute contribution is \(O(q^{-8})\) even after summing all \(c\le X\). Thus (2) includes every alias of the row after subtracting \(P_c\).

## Factored draws and variance

Replace \(Y\) with \(\min(Y,\lfloor X\rfloor)\). Draw \(d\) uniformly from \(1,\ldots,Y\), factoring it by trial division. Draw \(t_0\ge0\) with probabilities \(2^{-\lfloor t_0/2\rfloor-2}\), then draw \(v\) uniformly with its factors from \([2^{t_0},2^{t_0+1})\). Its unconditional proposal probability is \(p_v=2^{-t_0-\lfloor t_0/2\rfloor-2}\asymp v^{-3/2}\). The draw of \(t_0\) uses a geometric random variable and a fair bit. Return zero as soon as its lower bound forces \(2^{3t_0}>X\). Put \(H=\lfloor\sqrt{X/(dv^3)}\rfloor\), returning zero when \(H=0\). Otherwise draw \(u\) uniformly with its factors from \(1,\ldots,H\). All endpoints are found by integer comparisons, for example \(m d^2v^6u^4\le q\). Kalai's algorithm gives exact uniform factored initial intervals in expected polynomial bit work with exact primality tests. Rejecting the lower half of a factored initial interval gives the required dyadic interval for \(v\) at constant overhead. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Return zero for nonsquarefree \(d\) or \(v\), \((d,uv)>1\), \((c,N)>1\), or any other failed eligibility test. Do not resample the rejected tuple. At a surviving tuple return
\[
      D=\frac{YH}{p_v}\,w_c\frac{2e^{tN}}{q\sqrt U}(Z_c-P_c).       \tag{3}
\]
Uniqueness of the representation makes the exact mean the required corrected sum. The reciprocal proposal mass is at most \(C Y\sqrt{X/d}\). On each dyadic shell \(2^{-i-1}X<c\le2^{-i}X\), the factor \((X/c)^{3/2}e^{-\kappa(X/c)^2}\) is \(O(2^{3i/2}e^{-\kappa4^i})=O(1)\). Applying (2) in (3) thus bounds \(|D|\) by \(C Y(1+2^{\omega(uv)}/\sqrt m)\), including the small tail times the reciprocal proposal mass.

For \(z\ge1\), \(\sum_{n\le z}4^{\omega(n)}\le\sum_{n\le z}\tau_4(n)\le z(1+\log z)^3\), by the four-factor count. Conditional on \(d,v\) this bounds the mean of \(4^{\omega(u)}\) by \(O((1+m)^3)\). On the \(t_0\)-th dyad the mean of \(4^{\omega(v)}\) is \(O((1+t_0)^3)\), summable against the law of \(t_0\). Since \(\omega(uv)\le\omega(u)+\omega(v)\), taking the expectations in that order gives \(\mathbb E|D|^2\le C Y^2(1+m)^2\). This bound applies to arbitrary weights satisfying the stated pointwise bound. Independent group means of \(O(Y^2(1+m)^2/\rho^2)\) draws, followed by componentwise medians over \(O(b+1)\) groups, give complex error at most \(\rho/2\) except with probability \(2^{-b}\), upon choosing sufficiently large constants.

## Numerical acquisition and the polar contribution

For a sampled factored \(c\) use the finite row calculation to absolute raw precision \(2^{-B}\). It requires \(|j|\le C(1+B/m)\), \(|s|\le C W\sqrt{B+m+1}\), and \(\ell\le E=\lceil C(B+m+1)^2/m\rceil\), with real-panel interpolation and phase precisions polynomial in \(m,B\). For aliases with nonunit first argument, remove the common valuation at each prime power \(p^e\). The all-zero reduced case gives the totient directly. If the remaining exponent is one, either \(e=1\), hence \(p\le Y\), or a positive mode has \(p\mid\ell\), hence \(p\le E\). Thus these prime-modulus sums can be evaluated by direct enumeration. For remaining exponent at least two the mixed-unit case gives zero, and the unit case uses the stationary-root formula above, with randomized square-root extraction at odd primes and explicit binary lifts at two. Multiplying local factors separately costs expected polynomial work in \(Y,m,B\). The zero mode uses exact Ramanujan values at every alias. These details also allow denominators sharing a factor with \(q\). [Finite alias and precision invoice](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md#actual-gaussian-modes-and-their-truncation)

For (3), take \(B=C(1+m+\log_2(Y+1)+\log_2(1/\rho)+b)\) with a sufficiently large constant, evaluating the weight and elementary factors to this absolute precision as well. In fact \(|A((a+iV)/q)|=O(q^3)\) by its defining series, the Gaussian sum in \(a\) is \(O(1+W)\) per numerator, and both \(|Z_c|\) and \(|P_c|\) are \(O(q^6)\). The inverse probability in (3) is \(O(Y\sqrt X)\). These bounds allow each computed draw to differ by at most \(\rho/16\) from its ideal complex value using \(B+O(1)\) guard precision in the final products. Group means and medians may be computed on dyadic outputs. The tiny tails in (2) were used for the second moment only; the finite precision in (3) follows the requested \(\rho\).

To return (1), enumerate the squarefree \(c=d\le Y\) under the original eligibility tests, including \(c=1\) if selected. Compute and add their \(w_c 2e^{tN}P_c/(q\sqrt U)\) at the same working precision, using the elementary integral at \(j=0\). The summed deterministic error is at most \(\rho/8\) for the displayed choice of \(B\). This restores the complete signed sum with its stated probability and work bound. Its variance analysis applies only to the specified denominator family. A comparison of these estimated rows with a full native coefficient still requires the complementary signed contribution.
