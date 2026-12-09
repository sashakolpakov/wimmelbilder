# Compact vectors of operand-prefix masses

A low-frequency Poisson expansion on the modular product graph can be acquired for every prefix of one operand at once. The vector is a uniform background on unit prefixes plus an explicit sparse correction. The approximation below controls the sum of the absolute errors over all prefixes. This is a source for a supplied compact weight; it does not choose a window biased toward a proper divisor.

## Contract and the shared Fourier source

Let \(M=3^m\), \(m\ge1\), let \((N,M)=1\), and let \(J=3^j\) with \(0\le j\le\lceil m/2\rceil\). Supply a compact weight \(F:\mathbb R^2\to\mathbb C\) under the hypotheses of [the balanced-window source](../fine-balanced-windows-on-the-modular-product-graph.md): a written rational rectangular grid, piecewise polynomials with matching normal jets and a supplied supremum bound, or the fixed smooth gate and analytically compiled product weights expressly covered there. Numerical polynomial degrees, seam orders, grid length, coefficient heights, and modulus-to-transition-width ratios are charged as in that source. Put
\[
 S_a=\sum_{\substack{x,y\in\mathbb Z\\xy\equiv N\pmod M\\x\equiv a\pmod J}}F(x,y),
 \qquad a\in\mathbb Z/J\mathbb Z.                                      \tag{1}
\]
No large additive-frequency shift is included in this statement.

Use the Fourier convention
\[
 \widehat F(\xi,\eta)=\int_{\mathbb R^2}F(x,y)e(-\xi x-\eta y)\,dx\,dy,
 \qquad e(z)=e^{2\pi iz}.
\]
At requested error \(\varepsilon=2^{-b}\), the shared source acquires an integer cutoff \(F_0\ge1\), retained integrals for \(|u|,|v|\le F_0\), and a certified tail
\[
 \sum_{\max(|u|,|v|)>F_0}|\widehat F(u/M,v/M)|\le\varepsilon/16.          \tag{2}
\]
The cutoff is charged numerically. For the piecewise-polynomial input, if \(A\) is the bounding-rectangle area, \(B\ge1\) bounds \(|F|\), \(n\) is the degree in either coordinate, and \(\ell_i\) are the shortest grid widths, one can take
\[
 T_i=1+C(n+1)^2M/\ell_i,\qquad
 F_0=\left\lceil2\max(T_x,T_y)\right\rceil,
\]
with seam order \(p\ge b+\log_2(2+AB)+\log_2(2+T_xT_y)+C_0\). Integration by parts and the Markov bound in the cited source give (2), after increasing the absolute constant \(C_0\). For its fixed gate, replace \(n+1\) by \(n_0+p+1\). The integral compiler uses the same polynomial oscillatory moments and coefficient guards as that source. It does not resolve oscillations by numerical spatial sampling.

For nonpolynomial weights that source first compiles with a uniform approximation, give this step a further \(\varepsilon/16\) lattice-error budget. The number of integer sites in the bounding rectangle is at most \((2+\text{width})(2+\text{height})\). Every site belongs to exactly one prefix, so this uniform approximation also controls the joint vector error, without an extra factor \(J\). One may equivalently work with the Fourier tail of the actual fixed gate and approximate only its retained integrals, as in the cited proof.

For \(J\ge3\), the output is a number \(B_0\), a list \(E\) of unit residues modulo \(J\), and corrections \(D_a\), interpreted as
\[
 \widetilde S_a=\begin{cases}
 B_0+D_a,&a\in E,\\
 B_0,&3\nmid a,\ a\notin E,\\
 0,&3\mid a.
 \end{cases}
 \qquad \sum_{a\bmod J}|S_a-\widetilde S_a|\le2^{-b}.                  \tag{3}
\]
In the branch \(F_0<M/J\), at most \(72F_0^2\) mode-prefix incidences are generated before merging equal prefixes. The remaining branch has \(J\le3F_0\) and admits a direct polynomial-size vector. All work is polynomial in \(F_0\), the shared-source invoice, \(b\), and the written input lengths. In particular there is no additional numerical \(J\) charge when \(F_0<M/J\).

## Restricted complete sums

Define
\[
 C_a(u,v)=\sum_{\substack{x\bmod M\\3\nmid x\\x\equiv a\pmod J}}
             e_M(ux+Nv x^{-1}),\qquad e_M(t)=e(t/M).                  \tag{4}
\]
Poisson summation on the residue cosets gives
\[
 S_a=M^{-2}\sum_{u,v\in\mathbb Z}C_a(u,v)\widehat F(u/M,v/M).          \tag{5}
\]
Absolute Fourier convergence supplied by (2) and the original derivative envelope justifies this equality. For \(J\ge3\), a nonunit prefix is empty, while every unit prefix contains exactly \(M/J\) unit residues modulo \(M\). Consequently
\[
 C_a(0,0)=M/J,\qquad
 B_0^{\rm exact}=\widehat F(0,0)/(MJ)                               \tag{6}
\]
for every unit prefix. The case \(J=1\) is handled separately by the shared unmasked scalar source; its zero coefficient is \(\varphi(M)\), not \(M\).

Consider a nonzero retained mode in the branch \(F_0<M/J\), with \(J\ge3\). Let
\[
 t=\min(v_3(u),v_3(v)),\quad v_3(0)=+\infty,\quad
 q=M/3^t=3^n,\quad u'=u/3^t,\quad b'=Nv/3^t.
\]
Then \(3^t\le F_0<M/J\), so \(q>J\), and lifting from modulus \(q\) gives the exact factor
\[
 C_a(u,v)=3^t\sum_{\substack{x\bmod q\\3\nmid x\\x\equiv a\pmod J}}
                           e_q(u'x+b'x^{-1}).                       \tag{7}
\]
At least one of \(u',b'\) is a unit modulo three.

If \(2j\le n\), put \(r=\lfloor n/2\rfloor\) and \(s=\lceil n/2\rceil\). Write \(x=z+3^s w\), with \(z\bmod3^s\) and \(w\bmod3^r\). Expanding the inverse modulo \(q\) makes the inner sum zero unless
\[
                         u'z^2=b'\pmod{3^r}.                       \tag{8}
\]
If it survives, the inner sum is \(3^r\). Since \(j\le r\) and \(J\ge3\), mixed unit/nonunit coefficients have no surviving labels. When both are units, (8) has either zero or two roots modulo \(3^r\), acquired by elementary Hensel lifting. Each has at most three lifts to \(3^s\). For these at most six labels, add
\[
                      3^{t+r}e_q(u'z+b'z^{-1})                      \tag{9}
\]
to the prefix \(a=z\bmod J\). In particular at most two prefixes occur, namely the roots of \(u'a^2=b'\pmod J\). The phase in (9) is independent of any further lift of the chosen label to a representative modulo \(q\).

If \(2j\ge n\), writing \(x=a+Jw\) instead gives
\[
 C_a(u,v)=\begin{cases}
 (M/J)e_q(u'a+b'a^{-1}),&u'a^2=b'\pmod{q/J},\\
 0,&\text{otherwise}.
 \end{cases}                                                        \tag{10}
\]
Here \(q/J\ge3\), so mixed valuations again give zero. For unit coefficients the congruence has at most two roots modulo \(q/J\). List their lifts modulo \(J\). There are at most
\[
                  2J^2/q\le6\cdot3^t                              \tag{11}
\]
such residues, since \(2j\le m+1\). The two formulas agree when \(2j=n\). All inverses, roots, lifts and phase numerators are computed with polynomial bit work in \(m\) and the written mode and input lengths. Complex phases are evaluated only to the explicitly budgeted absolute precision.

This qualification about small moduli matters: at modulus three, a complete sum with one unit coefficient and the other zero need not vanish. Our non-enumeration proof uses \(J\ge3\) and \(q>J\), so it never invokes that false assertion. The one-prefix case was already removed.

## The joint inventory and error bound

For each \(t\ge0\) with \(3^t\le F_0\), the number of nonzero pairs in the retained square divisible by \(3^t\) in both coordinates is at most \(8F_0^2/9^t\). This also bounds the number whose minimum valuation is exactly \(t\). Equations (8)–(11) emit at most \(6\cdot3^t\) prefixes per mode. Hence the total number of incidences is at most
\[
 48F_0^2\sum_{t\ge0}3^{-t}=72F_0^2.                                \tag{12}
\]
Sort and merge them, and accumulate \(M^{-2}C_a(u,v)\widehat F(u/M,v/M)\) into the corrections in (3). The retained square has \(O(F_0^2)\) modes, and each integral is acquired only once.

The error is not estimated separately at all \(J\) prefixes. For every mode, the triangle inequality directly in (4) gives
\[
                         \sum_{a\bmod J}|C_a(u,v)|\le\varphi(M)\le M.
                                                                         \tag{13}
\]
Thus the discarded modes contribute at most \(M^{-1}\) times the left side of (2) to the joint \(\ell^1\) error. The same inequality controls errors in the shared Fourier integrals: if there are \(Q_0\) retained modes, error at most \(\varepsilon/(64Q_0)\) in each integral suffices. Since \(|\widehat F|\le AB\), compute the normalized coefficients \(C_a/M\) at the sparse incidences to error at most \(\varepsilon/[64(1+AB)(1+72F_0^2)]\). Their further contribution is less than \(\varepsilon/32\), with harmless fixed guard increases. Computing (9) involves at most six phases and normalized prefactors at most one. Computing (10) involves one phase. For the uniform background, multiply its error by the known number \(\varphi(J)\); an integral error already budgeted as above suffices because \(\varphi(J)/(MJ)\le1/M\). Summation roundoff and any shared analytic compilation receive the remaining fixed fractions of \(\varepsilon\). All extra precision is polynomial in \(b\), \(\log(2+AB)\), \(\log(2+F_0)\), and the written lengths.

If \(F_0\ge M/J\), then \(J^2\le3M\) implies \(J\le3F_0\), and also \(M\le3F_0^2\). Enumerating all unit residues modulo \(M\) now has polynomial cost in the already charged cutoff. Each contributes its phase in (4) to its prefix for each retained mode; the shared integrals and the joint bound (13) still apply. Budgeting phase and summation errors over the at most \(M Q_0\) contributions requires only an additional \(O(\log M+\log Q_0)\) guard bits. One may output every unit prefix as an exception, with the background (6), or set the background to zero and output the whole vector. This elementary fallback suffices; no large-prime sum or unpriced filtered oracle is needed. The case \(J=1\) remains the single scalar call described above.

## Positive normalization, with its hypothesis stated

Suppose \(F\ge0\), and a positive rational lower bound \(Z_*\le Z:=\sum_aS_a\) is supplied. For requested total variation error \(2^{-c}\), run (3) with joint error at most \(2^{-c-3}\min(1,Z_*)\). Take real parts and clip every represented mass to zero if negative, including the common background on nonexceptional unit prefixes. Clipping cannot increase the joint error to the true nonnegative vector. Its total \(\widetilde Z\) is acquired from the explicit exceptional masses plus their complement's known multiplicity. Normalizing gives total variation error at most \(2^{-c}\), by the elementary bound \(\|S/Z-\widetilde S/\widetilde Z\|_1\le2\|S-\widetilde S\|_1/Z\).

This approximate law can be sampled without listing the complement. Use the exactly represented nonnegative dyadic masses to choose between the exceptional prefixes and their common-background complement. To sample uniformly from the latter, sort the exceptional unit ranks and use the resulting gaps. The unit residues modulo \(3^j\), \(j\ge1\), are enumerated by \(r\mapsto3\lfloor r/2\rfloor+(r\bmod2)+1\), \(0\le r<2J/3\). Rank selection among these gaps requires polynomial bit work in the exception count and \(\log J\); ordinary exact integer draws and dyadic mixture coins have polynomial expected bit cost. The additional source precision is charged through \(c+\log^+(1/Z_*)\). This is an approximate sampler of the prefix law, not an exact sample of a physical word or an unconditionally normalized source.

## Conditional completion of exceptional prefixes

Choose \(M=3^m\) between \(\sqrt N\) and \(3\sqrt N\), and \(J=3^{\lceil m/2\rceil}\). A proper gcd with three is handled first. Then \(J\ge N^{1/4}\), and every supplied residue \(a\bmod J\) can be tested for a proper divisor of \(N\) in polynomial bit work: use the affine lattice \(x=a+Jz,\ y=w\). The [unfactored-period receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md) has cost \((1+N^{1/4}/J)\operatorname{poly}(\log N)\) here. It checks all proper divisor-size bands and verifies candidates by division. A reported failure therefore excludes every proper divisor in that residue, rather than only a balanced factor. No factorization of \(N\) is supplied to this operation.

Assume \(F\ge0\), \(Z\ge Z_*>0\), and obtain the clipped nonnegative vector above with joint error \(\delta\). Test every exceptional prefix in \(E\). Let \(\mathcal T\) be the set of residues of all proper divisors of \(N\), and let \(\eta=Z^{-1}\sum_{a\in\mathcal T}S_a\) be its true label probability. Any mass on actual proper words \(xy=N\) contributes to this label probability. If all exceptional tests fail, then \(\mathcal T\cap E=\varnothing\). Put \(K_0=\varphi(J)-|E|\). For \(K_0>0\), the common nonexceptional background \(B_+\ge0\) satisfies \(K_0B_+\le\widetilde Z\le Z+\delta\). Since \(|\mathcal T|\le\tau(N)\), failure implies
\[
 \eta\le\frac{\tau(N)}{K_0}\left(1+\frac{\delta}{Z}\right)
                    +\frac{\delta}{Z}.                            \tag{14}
\]
If \(K_0=0\), all unit prefixes were tested, so a composite \(N\) coprime to three already yields a proper divisor. The theorem does not require computing \(\tau(N)\); it appears only in this guarantee. For example, a promised label mass at least \(\eta_0>0\), together with \(\tau(N)/K_0\le\eta_0/4\), forces success when \(\delta\le\eta_0Z_*/16\).

When the full source invoice, \(F_0\), \(\log^+(1/Z_*)\), and \(\log(1/\eta_0)\) are at most \(\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the additional completion work remains at that scale. In this regime eventually \(F_0<M/J\), so \(|E|\le72F_0^2=N^{o(1)}\), whereas \(J=N^{1/4+o(1)}\). The standard uniform divisor bound \(\tau(N)=N^{o(1)}\) therefore makes \(\tau(N)/K_0=N^{-1/4+o(1)}\), below any promised \(\eta_0\ge\exp(-O(Q_N))\) for sufficiently large \(N\). For completeness, \(\tau(N)\le C_\epsilon N^\epsilon\) follows for each fixed \(\epsilon>0\) by bounding \(e+1\le2^e\le p^{\epsilon e}\) at primes \(p\ge2^{1/\epsilon}\), and absorbing the finitely many remaining primes into \(C_\epsilon\). No per-input visible family of compact weights is supplied by this corollary.

The theorem excludes large additive shifts because their retained integer frequencies can have large three-adic valuation despite a short translated cutoff; the estimate \(3^t\le F_0\) used in (12) would no longer follow. It also does not silently extend smooth compact gates to sharp prefixes in the physical coordinates. For a hard bulk residual obtained by collar subtraction, the small-axis progression terms must be retained as an explicitly evaluated, generally nonconstant background; the sparse claim here is only for the compact weight (1). No proper-factor visibility or choice of a successful window follows from this source.
