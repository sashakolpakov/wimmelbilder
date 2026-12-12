# Pairwise-coprime Jacobi probes and common-center windows

This note constructs a modification of the public least-prime Jacobi probe in which the factored components of all rows are pairwise coprime. The source costs expected polynomial work in `log N`, preserves the held native signs, and rejects every external-core candidate with a uniform constant probability even after conditioning on all previous rows. For these probes a sharp interval sum can be computed jointly on a Cartesian set of Fourier frequencies with up to \(2F+1\) consecutive choices in each of \(3t\) coordinates. The bit cost is polynomial in \(F\), the input length and the desired precision. At \(F=L_N[1/4,O(1)]\), even \(L_N[1/4,O(1)]\) such packets with bounded weights contribute \(o(1)\) on a window where the full divisor signal is at least one. Obtaining that remaining signal at the same cost remains open.

Throughout, `N` is odd, composite and coprime to six. A fixed number of small inputs can be handled directly. The number of requested rows is at most `C log N`, for a fixed constant `C`. All statements below are uniform in the held unit and in every possible successful history of this length.

## 1. The actual source

Put `T=floor(sqrt(N)/8)`. Let `B` be the primes in `(T,2T]` congruent to five modulo 24 and coprime to `N`. Hold one uniform unit `u mod N`. Maintain the factored product `A` of all previously accepted rows, initially one.

For each new trial:

1. Generate an exact uniform factored integer `R` in `[T,2T]` and an independent uniform native unit `v`.
2. Reject unless `R=1 mod 8` and `gcd(R,NA)=1`.
3. Apply the saved rational-reconstruction procedure to `uv^2/R mod N`. Continue only if it gives a reduced fraction `c/b`, with distinct `b,c` in `B`.
4. Reject if `gcd(bc,A)>1` or `gcd(R,bc)>1`. Otherwise return the factored row `H=Rbc` and replace `A` by `AH`.

The cross-product and convergent bounds are unchanged: distinct pool fractions have distinct residues, and `2bc<N`. The public sampler already prices uniform factored-integer generation, unit generation, reconstruction and primality checks. The new tests are ordinary gcds on written integers. [Saved source and its rational-reconstruction reference](https://github.com/sashakolpakov/wimmelbilder/blob/29644aeb5a35716f75c2ee02941664cf4bd61400/research/2026-12-12-062503-771777Z-hourly-8b5b08ed4ac1/independent-review-of-the-least-prime-jacobi-probe.md).

Every accepted row has `H=1 mod 8`. Its three components `R,b,c` are pairwise coprime; all components from different rows are also coprime. The rejection involving the current `b,c` is included explicitly. In particular both current primes occur to exponent one and the row character is nonprincipal. The equation `u(bv)^2=Rbc mod N` gives

\[
 (H/p)=(u/p)\qquad(p\mid N).
\tag{1}
\]

Each new trial uses fresh independent randomness. Its acceptance rule depends on the previous rows through their factored product.

## 2. A uniform sieved-cell estimate

Let `w=omega(N)`. Fix any native sign vector `tau`, and let `C_tau` be the integers `R` in `[T,2T]`, congruent to one modulo eight, coprime to `N`, and satisfying `(R/p)=tau_p` for every prime `p|N`. Let `E` be any set of `m=O((log N)^2)` odd primes not dividing `N`; in the source it consists of the prime divisors of the history and the two current pool primes. Write

\[
 X=T+1,\qquad
 \alpha={X\over8\,2^w}{\varphi(N)\over N},\qquad
 V_E=\prod_{\ell\in E}(1-1/\ell).
\tag{2}
\]

For every fixed `A_0>0`, uniformly in these data,

\[
 \#\{R\in C_\tau:(R,\prod_{\ell\in E}\ell)=1\}
 =\alpha V_E(1+O(\eta_N)),\qquad
 \eta_N=(\log N)^{-A_0}+N^{-1/128+o(1)}.
\tag{3}
\]

If `d<=sqrt(N)` is odd and squarefree and contains a prime not dividing `N`, then also

\[
 \left|\sum_{\substack{R\in C_\tau\\(R,\prod_{\ell\in E}\ell)=1}}
                 (R/d)\right|
 \le O(\eta_N)\alpha V_E.
\tag{4}
\]

Here and below the implicit constants may depend on the fixed row budget and `A_0`.

**Proof.** For a squarefree product `Q` of primes in `E`, expansion of the native sign indicator gives

\[
 \#\{R\in C_\tau:Q\mid R\}=\alpha/Q+O(E_N),
 \quad
 \sum_{\substack{R\in C_\tau\\Q\mid R}}(R/d)=O(E_N),
 \quad E_N=N^{63/128+o(1)}.
\tag{5}
\]

The second sum is zero if `Q` shares a prime with `d`. Otherwise each native mask times `(R/d)` has a nonprincipal primitive odd squarefree conductor at most `rad(N)d<=N^(3/2)`. The extra Euler factors are removed with `N^{o(1)}` inclusion-exclusion terms. After writing `R=Qj` and imposing `R=1 mod 8`, each term is an ordinary character sum on a shifted interval, with invertible slope and length at most `X`. Burgess with parameter four gives `X^(3/4)q^(5/64+o(1))<=N^(63/128+o(1))`. The native count uses the same bound for its nonconstant masks and has the constant term displayed in (5). This argument permits arbitrarily large `Q`; short or empty progressions cause no difficulty. [Burgess bound for cubefree moduli, introduction and Theorems 1.1–1.2](https://arxiv.org/pdf/2511.17778).

It remains important to control the sieve truncation **inside the native cell**. Choose an odd `q_0=O_{A_0}(log log N)` sufficiently large. For an integer `R`, let `z(R)` be the number of primes of `E` dividing it. Bonferroni bounds the unit indicator between the truncations of orders `q_0` and `q_0-1`; their difference is `binom(z(R),q_0)`. Thus the total gap inside `C_tau` is

\[
 \alpha e_{q_0}(\{1/\ell:\ell\in E\})
       +O(M_NE_N),\qquad
 M_N\le\sum_{j\le q_0}\binom mj
       =\exp(O((\log\log N)^2))=N^{o(1)}.
\tag{6}
\]

Ordering the primes gives `sum 1/ell<=log(m+1)+O(1)` and `V_E>=1/(m+1)`. The elementary-symmetric sum is at most `(e sum(1/ell)/q_0)^{q_0}`, or zero if `q_0>m`. Taking the constant in `q_0` large makes its ratio to `V_E` at most `(log N)^(-A_0)`. Since `alpha V_E=N^(1/2-o(1))`, the normalized error `M_NE_N/(alpha V_E)` is `N^(-1/128+o(1))`. This proves (3). For (4), first use one truncated sieve in the signed sum; every term is bounded by (5). The difference from the exact sieve is at most the same unsigned native-cell gap (6), because the character has magnitude at most one. A signed Bonferroni inequality is neither assumed nor needed. The truncated sieve is an analytic proof device, not an operation performed by the source. ∎

## 3. Acquisition and candidate rejection after every history

Each accepted `H` has `O(log N)` bits. Hence the history has `O((log N)^2)` bits and at most that many distinct prime divisors. Deleting its prime divisors from the pool still leaves `(1-o(1))|B|` primes; `|B|` is of order `sqrt(N)/log N` by the prime number theorem in the fixed progression.

Fix any remaining ordered pair `b,c`. Its eligible native sign vector is prescribed by (1). Every eligible `R` has exactly `2^w` successful unit seeds `v`, including for native prime powers. Formula (3) therefore gives trial probability

\[
 (1+O(\eta_N))\,{V_E\over8N}
\tag{7}
\]

for this pair. Pool fractions are disjoint outcomes. Summing (7), and using `V_E>=1/(m+1)`, gives total acceptance at least an inverse fixed power of `log N`. The entire sequential source consequently costs expected polynomial bit work. The only factorizations required are the ones returned by the uniform factored-integer generator; no factorization of `N` is used.

Now fix any odd candidate `3<=r<=sqrt(N)`, and let `d=sf(r)`. If `d` contains an external prime and the current `bc` shares a prime with `d`, the candidate cannot pass. Otherwise `(bc/d)` merely selects one of the two signs in (4). Zeros of `(R/d)` can only decrease the probability of a negative symbol. Uniformly over the held `u`, the entire prior history, the pair and the candidate,

\[
 \Pr((H/r)=-1\mid\hbox{history and accepted current row})
       \le\tfrac12+O(\eta_N).
\tag{8}
\]

This includes candidates whose external primes occurred in previous rows: excluding divisibility by those primes does not fix their Legendre signs. Averaging over the current pair preserves (8). Although the rows are history-dependent, iterating the conditional bound suffices. With `C_A log N` rows, a union bound eliminates every external-core candidate in `[3,sqrt(N)]` with probability at least `1-N^(-A)`, for any fixed `A` and sufficiently large `C_A`.

Native prime signs remain exactly (1). Thus on this event the least passing candidate in the range is the least native prime in the range with negative held sign, or no candidate passes if no such prime exists. For a native-core composite or square multiple, a negative symbol requires a negative native prime no larger than the candidate. This conclusion prices the modified source and named tests, not locating the least passing integer.

For the soft all-negative factor \((1-(H/r))/2\), the same conditional bound gives mean at most \(3/4+O(\eta_N)\) at every external-core candidate. Iterating conditional expectations makes the expected total external-core soft weight up to \(X=\lfloor\sqrt N\rfloor\) at most \(X(3/4+O(\eta_N))^t\), uniformly in the held unit. Positive native cores, including squares, have soft weight at most \(2^{-t}\) each. With sufficiently large fixed \(C\) and \(t=\lceil C\log N\rceil\), Markov's inequality gives total false weight below the least prime \(p\) less than \(1/4\) with high probability. On the event \((u/p)=-1\), which has probability \(1/2\), the soft weight at \(p\) is exactly one. The signed Fourier packet bounds below thus apply to an actual public ensemble with a unit-sized short-interval signal. [Interval detection with the soft signs](https://github.com/sashakolpakov/wimmelbilder/blob/ee7d1dfe25dff64fe766986ab41af5a628ffebd1/research/2026-12-12-071530-757910Z-hourly-588e0cf3114e/fourier-sampling-for-the-soft-jacobi-factor-panel.md)

## 4. Exact component and Fourier products

Fix a realized panel. Write its components as `R_i,b_i,c_i`. Since `R_i=1 mod 8` and `b_i,c_i=5 mod 24`, quadratic reciprocity gives, for every odd physical integer `x`,

\[
 (H_i/x)=(x/R_i)(x/b_i)(x/c_i).
\tag{9}
\]

This identity also includes the zeros at nonunits. All `3t` component moduli are pairwise coprime. Therefore a full-period sum of a product of component-local gates is an actual Cartesian CRT contraction.

For a soft row factor `1+eta_i(H_i/x)`, its contraction is the product of the three ordinary gate sums plus `eta_i` times the product of their three Jacobi-weighted sums. For the hard sign predicate, the correct identity on all odd integers is

\[
 1\{(H_i/x)=\sigma_i\}
   ={(H_i/x)^2+\sigma_i(H_i/x)\over2}.
\tag{10}
\]

Its contraction is consequently one half of the product of the three **unit-restricted** gate sums plus `sigma_i/2` times the product of the three Jacobi-weighted sums. Replacing the squared term by one would be incorrect at nonunits. On a supplied unit domain the usual `(1+sigma_i chi_i)/2` formula is valid.

The local Fourier coefficients are paid from the written component factorizations. For a prime power `p^e` in a component, the Jacobi character is the unit indicator when `e` is even, so its additive sum is the Ramanujan sum. When `e` is odd, its additive sum at frequency `k` is zero unless `p^(e-1)|k`; in the latter case its unnormalized sum with positive additive exponent is

\[
 p^{e-1}\,(k/p^{e-1}\,/p)\,\tau_p,
 \qquad \tau_p=\sqrt p\ (p=1\bmod4),\quad
                 i\sqrt p\ (p=3\bmod4),
\tag{11}
\]

For the normalized negative-exponent transform in the next section, replace the frequency by its negative and divide by the component modulus. The Legendre value is zero if its argument is divisible by `p`. CRT supplies the usual inverse-cofactor frequency adjustments. Ordinary and unit-restricted Fourier sums are equally explicit. Thus any specified joint Fourier mode in all `3t` coordinates, or any explicitly written sum of such product modes, can be contracted in work polynomial in its written size, `log N`, and the requested absolute-precision bits. No enumeration of a component's numerical modulus is needed.

The same formulas apply when each component gate is centered at one supplied physical value. Obtaining a short-interval count by contracting or summing these centered readings requires its own approximation, summation and precision argument. A short interval is not a Cartesian subset of CRT coordinates, and the formulas above alone do not supply its sharp indicator.


## Sharp interval sums over Cartesian packets of frequencies

Write \(M=\prod_i R_i b_i c_i\). Regard the \(3t\) pairwise coprime integers \(m\in\{R_i,b_i,c_i\}\) as separate CRT components, including each factored \(R_i\) as a *single* component. They all lie in \([T,2T]\). Since \(H_i=R_i b_i c_i\equiv1\bmod4\), the symbol on a positive odd \(x\) equals \((x/H_i)\). Extend the latter to every \(x\bmod M\), then take only the odd integers in the physical interval \(I\subseteq[1,X]\), \(X=\lfloor\sqrt N\rfloor\). In the following formulas \(e(z)=\exp(2\pi i z)\), and local Fourier transforms are normalized with a negative exponent. Fix signs \(\eta_i\in\{-1,1\}\). The soft weight is
\[
                      w(x)=2^{-t}\prod_i(1+\eta_i(x/H_i)).
\]

In each component supply a center \(c_m\bmod m\), a single packet of frequencies \(c_m+j\bmod m\) with \(|j|\le F\), and a complex dyadic multiplier \(\lambda_{m,j}\) at each specified frequency. Missing offsets have zero multiplier; each local residue is specified at most once. Assume \(|\lambda_{m,j}|\le1\). All centers may depend on the input and the realized panel. The joint packet consists of every Cartesian choice of these local frequencies, with multiplier the product of the local multipliers. It can contain \((2F+1)^{3t}\) terms. Its sharp interval contribution, to absolute error \(2^{-b}\), takes bit work polynomial in the written data, \(F,b\), and \(\log N\).

For \(\delta=0,1\), put \(\psi_{m,0}=1,\ \psi_{m,1}(x)=(x/m)\). Compute their local coefficients at the supplied frequencies. For a factor \(p^a\parallel m\) the Jacobi factor is the lift of a function modulo \(p\), so its normalized transform vanishes unless the local frequency is divisible by \(p^{a-1}\). At such a frequency divide by \(p^{a-1}\) and use the prime Gauss formula when \(a\) is odd or the transform of the unit indicator when \(a\) is even. The CRT inverse multipliers for \(m/p^a\) are included in the local frequency. The constant factor has transform supported at zero. This computes every needed coefficient to arbitrary absolute bits in polynomial bit work, distinguishing the unit indicator at positive even prime exponents from the constant function when \(\delta=0\). [Local transform formulas and the soft sign expansion](https://github.com/sashakolpakov/wimmelbilder/blob/ee7d1dfe25dff64fe766986ab41af5a628ffebd1/research/2026-12-12-071530-757910Z-hourly-588e0cf3114e/fourier-sampling-for-the-soft-jacobi-factor-panel.md)

For \(m\) in the triple of row \(i\) set
\[
 A_{m,\delta}(x)=\sum_j \lambda_{m,j}\widehat\psi_{m,\delta}(c_m+j)e(jx/m),
 \qquad \gamma=\sum_m c_m/m .
\]
The entire packet contributes
\[
 2^{-t}\sum_{\substack{x\in I\\x\ {\rm odd}}} e(\gamma x)
    \prod_{i=1}^t\left(\prod_{m\in i}A_{m,0}(x)
                  +\eta_i\prod_{m\in i}A_{m,1}(x)\right).                 \tag{12}
\]
Indeed the sign expansion gives a choice of absent or present for each row. Coprimality lets those choices be summed exactly by the displayed product. The high carrier \(e(\gamma x)\) is common to both choices even when a packet wraps through zero.

Here is an explicit precision and runtime argument. Put \(y=x/X\). The small exponentials in (12) have the form \(e(jXy/m)\) with \(0\le y\le1\) and \(|j|X/m=O(F)\). For an absolute guard
\[
 h=C\big(1+b+\log(2X)+t\log(2+F)+\log(2+t)\big)
\]
with a sufficiently large fixed \(C\), Taylor expansion through degree \(D=C'(1+F+h)\) gives uniform error \(2^{-h}\). This follows from the exponential-series tail bound and \(d!\ge(d/e)^d\). The \(O(F)\) summands in each factor have modulus at most one. Telescoping the \(3t\) factors, or expanding the outer row choices just for the error bound, costs at most \(O(Xt(2+2F)^{3t+1})\) times the local error. Thus the uniform approximation suffices after summing over all physical labels.

Ordinary polynomial multiplication in \(y\) gives degree at most \(3tD\) without expanding the Cartesian product of frequencies. Sum each polynomial times the single written phase \(e(\gamma x)\) on the odd progression by doubling geometric moments. In a concatenation of two blocks, translate the polynomial argument by the first block length and multiply the second block by the phase of that shift. Binomial translation and binary doubling take polynomially many operations in the degree and \(\log X\), also when the phase is one or very close to one. One conservative bit guard follows by working with the unscaled integer monomials \(x^j\) for these moments. Their absolute sums are at most \(X^{3tD+1}\), and all binomial translation coefficients and straight-line intermediate sums in the positive absolute-value majorant have bit length \(O((3tD+1)\log(2X)+tF+t\log(2+F))\), up to polynomial overhead. Equivalently the moment with a given degree is a sum of at most \(X\) unit phases times that integer power, whose formal phase-polynomial has positive coefficient sum at most this bound. Evaluating phases with enough additional bits for the largest exponent \(O(X)\), and rounding polynomial coefficients and arithmetic to the resulting guarded precision, yields absolute error \(2^{-b}\) in polynomial bit time. For \(F=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) and polynomial \(b\) this is a target-cost sharp *partial* inversion.

### What the joint packet can contribute

Let \(W=|I|\). The absent-row term at each component has magnitude at most one because only its DC coefficient can occur. At either private prime the present-row local transform is bounded by \(1/\sqrt T\); hence each of the two corresponding \(A_{m,1}\)'s has magnitude at most \((2F+1)/\sqrt T\). The remaining component has magnitude at most \(2F+1\). The absolute contribution of any such packet to the physical sum is therefore at most
\[
                W\,2^{-t}\big(1+(2F+1)^3/T\big)^t .                      \tag{13}
\]
In particular take \(t=C_0\log N\) with a sufficiently large fixed \(C_0\), as allowed by the short-window signal proof. Any \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) such packets of that same maximum local width, with outer weights of modulus at most one, have total absolute contribution \(o(1)\), even when selected from the observed panel. On a favorable window containing \(p\), the full sum is at least one. This bounds literal weighted packet contributions; it does not bound a nonlinear reconstruction from finely evaluated packets or a different joint decomposition.

### A common physical center for smooth residue windows

There is also a positive interpretation of the packets centered at zero. For each component choose a positive rational \(\sigma_m\), draw independent integers \(z_m\) with probability proportional to \(\exp(-\pi z_m^2/\sigma_m^2)\), and use the residue \(x+z_m\bmod m\). Define
\[
 F_{\boldsymbol\sigma}(x)=2^{-t}\prod_i
       \left(1+\eta_i\prod_{m\in i}
            \frac{\sum_{z\in\mathbb Z}e^{-\pi z^2/\sigma_m^2}((x+z)/m)}
                 {\sum_{z\in\mathbb Z}e^{-\pi z^2/\sigma_m^2}}\right).
\]
This is the true expectation of the soft sign weight of the CRT word formed by those coordinates. All windows share the same physical integer \(x\). Their joint sum over odd \(x\in I\) has a fine-precision evaluator polynomial in the written sizes, \(b\), and \(1+\max_m m/\sigma_m\). Indeed the Fourier multiplier of the discrete Gaussian at local frequency \(\nu/m\) is
\[
 \frac{\sum_{n\equiv \nu\bmod m}\exp[-\pi(\sigma_m n/m)^2]}
      {\sum_{j\in\mathbb Z}\exp(-\pi\sigma_m^2 j^2)}
\]
by Poisson summation. Truncate the numerator over all \(n\) to
\(\lvert n\rvert \le C(1+m/\sigma_m)\sqrt{h+\log(2+m/\sigma_m)}\), increasing the guard \(h\) when needed to absorb the sum of the absolute discarded tails across the \(3t\) components and \(X\) sites. A direct Gaussian tail bound allows \(h\) polynomial in \(b,\log(2X),t,\log(2+\max m/\sigma_m)\). Each truncated residue multiplier has magnitude at most one; combine duplicates if the truncation wraps around. For the denominator use its displayed series at \(\sigma_m\ge1\) and its reciprocal Poisson series at smaller \(\sigma_m\). Equation (12) applies to the remaining packet. The dependence on a very large written \(\sigma_m\) is logarithmic, as exponentially small terms can be discarded at the stated absolute precision.

If \(\sigma_{\min}=\min_m\sigma_m\ge1\), the absolute local signed mean at either private prime \(\ell\) is \(O(\sqrt{\ell}/\sigma_m)\). To see this, its zero Fourier coefficient vanishes and each other coefficient has magnitude \(1/\sqrt\ell\); the sum of \(\exp(-\pi(\sigma_m n/\ell)^2)\) over nonzero integers is \(O(\ell/\sigma_m)\). The denominator is at least one. Since the third signed mean has magnitude at most one,
\[
 |2^t F_{\boldsymbol\sigma}(x)-1|
       \le \exp(CtT/\sigma_{\min}^2)-1 .
\]
At target-cost widths \(\sigma_{\min}\ge T/\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) this is \(N^{-1/2+o(1)}\), uniformly in the center and the signs. At the other extreme, with all \(\sigma_m=\sigma\le1\), the probability any \(z_m\ne0\) is \(O(t e^{-\pi/\sigma^2})\). The sharp diagonal is then approximated to total absolute error \(O(Wt e^{-\pi/\sigma^2})\), but the displayed evaluator charges the numerical factor \(T/\sigma\). Fine signed arithmetic beyond the stated packet model remains a possible way to reach the original physical sum.


## Finite verification of the packet formula

Two synthetic pairs of coprime triples, \((33,5,29)\) and \((49,53,101)\), test both a squarefree composite component and an imprimitive prime-square component. Exhaustive transforms of the two individual physical row functions supplied an independent reference without forming the whole product period. The check compared 270 local Gauss coefficients, 534,164 row-transform coefficients and 256 joint sharp interval readings. It included both signs per row, wrapped frequency packets, complex weights, zero frequencies and a window containing no odd label. The maximum absolute differences were \(4.51\cdot10^{-16}\) for Cartesian expansion versus the separated product and \(1.05\cdot10^{-14}\) for Cartesian expansion versus polynomial and geometric-moment summation. The cost bound for general panels follows from (12); these floating-point fixtures check the identities at the stated sizes. The fixtures were chosen before these comparisons and do not estimate a factoring success rate. The accompanying protocol, program and result retain the complete settings.
