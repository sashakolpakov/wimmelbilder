# The smaller prime's size from unshifted critical Menon parity

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\) with a fixed known balance bound \(R\). Put \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil,\ R_0=\lceil R\rceil\). Take an even \(M\asymp G^3\) with fixed known scale bounds, and set
\[
 H=\lceil 8R_0M^2/n\rceil,\qquad K=5^{16}(16nM(4H+1))^8.
\]
Choose one grid size uniformly from \(1,p-1,q-1,(p-1)(q-1)\). At size \(B\), let \(T_i\) be the time of the \(i\)-th success in a sequence of independent Bernoulli trials of rate \(1/B\). Choose \(D\) independently and uniformly from \(1,\ldots,H\). The four physical observations are
\[
 X_j=\mathbf1\{T_{K+jD}\le (K+jD)s,\ [T_{K+jD}]_M<M/2\},\qquad j=0,1,2,3,
\]
where the brackets give the least nonnegative residue.

**Theorem.** Each of the following three sources simulates each of the other two exactly with polynomial expected bit work in \(\log(2n)\) and a bounded expected number of source draws. Each draw starts an independent experiment on the same input.

1. A coin of probability \(x=p^2/(2n)\).
2. The four observations \((X_0,X_1,X_2,X_3)\).
3. The bit that their sum is even.

The period, gap range, deadlines and half-period tests stay fixed throughout the reduction. A probability coin supplies single random bits. The proof constructs exact changes of coin bias, including the inverse of the parity statistic, using those bits. [Gaussian comparison for the physical experiment](critical-shared-menon-lags-and-a-gaussian-comparison.md)

## A change of coin bias with bounded mean cost

Suppose a coin has unknown probability \(z\) in a known compact interval. On a fixed neighborhood of that interval let \(f\) have bounded first two derivatives and Lipschitz second derivative, with known bounds. Assume \(f\) takes values in a known compact subinterval of \((0,1)\), and \(f,f',f''\) at rational arguments can be evaluated to \(b\) bits of absolute precision in polynomial bit work. The bounds, margins and neighborhood widths below can depend on \(R\) and the period scale bounds. Under these hypotheses one can generate an \(f(z)\)-coin with bounded mean input flips and polynomial mean bit work.

First take rational endpoints in the neighborhood that contain all promised inputs with a guard. Continue \(f\) to \([0,1]\) across short fixed end intervals, keeping a fixed margin from zero and one. For instance, at the right endpoint \(b_0\), continue the derivative to \(b_0+y\) by \((f'(b_0)+y f''(b_0))\psi(y/w)\) for \(0\le y\le w\), where \(\psi(v)=1-3v^2+2v^3\), and thereafter set the derivative to zero. Integrate starting from \(f(b_0)\). At the left endpoint use the reflected construction. The extended function is twice continuously differentiable with Lipschitz second derivative. Choose \(w\) small enough using the derivative and margin bounds. All arithmetic in the extension has the stated precision cost.

Write \(g(z)=z(1-z)f''(z)\) and
\[
 c_m(j)=f(j/m)-g(j/m)/(2m),\qquad 0\le j\le m .
\]
Given \(\ell\) heads among \(2m\) coins, let \(J\) be the heads among a uniform \(m\)-subset, and write \(z_\ell=\ell/(2m)\). Then \(E[J/m]=z_\ell\) and \(\operatorname{Var}(J/m)=z_\ell(1-z_\ell)/(2m-1)\). Its third absolute central moment is \(O(m^{-3/2})\). Indeed, pair the \(2m\) items by a uniform matching and take one member of each pair independently. Conditional on the pairs the centered count is a sum of independent centered variables of absolute value at most \(1/2\), with fourth moment \(O(m^2)\). Taylor expansion of \(f\) and the Lipschitz bound on \(g\) now give a known uniform bound
\[
 \left|c_{2m}(\ell)-E[c_m(J)\mid\ell]\right|\le C_1m^{-3/2}.
\]
The variance correction from the Taylor term is \(g(z_\ell)/(2(2m-1))\), which cancels the order \(1/m\) difference of the two coefficient corrections.

Take \(m_j=m_0 2^j,\ d_j=d_0(3/8)^j,\ S=\sum_{j\ge0}d_j\). Choose \(d_0>0\) rational small compared with the output margin and then \(m_0\) large enough that \(C_1m_j^{-3/2}\le d_j\) and all \(c_{m_j}\in[2S,1-2S]\). On a branch of probability \(1-2S\), flip \(m_0\) input coins and, given \(k\) heads, return a coin of bias \((c_{m_0}(k)-S)/(1-2S)\). On branch \(j\) of probability \(2d_j\), flip \(2m_j\) input coins and given \(\ell\) heads return a coin of bias
\[
 \tfrac12+\{c_{2m_j}(\ell)-E[c_{m_j}(J)\mid\ell]\}/(2d_j).
\]
These branch probabilities use a single geometric index after the first branch choice. Averaging telescopes the corrected binomial polynomials to \(f(z)\), since the count fraction converges to \(z\) in mean square and the corrections vanish uniformly. The expected input count is finite because \(\sum_j d_jm_j<\infty\).

For the conditional expectation at level \(m\), the hypergeometric weights are proportional to \(\binom m k\binom m{\ell-k}\) on their feasible integer interval. Start at a mode nearest \(\ell/2\) with weight one and use consecutive rational ratios outward on either side. Each multiplier is at most one. Rounding each operation to error \(2^{-a}\) incurs \(O(m^2 2^{-a})\) total summed-weight error, and the true denominator is at least one. Evaluate each \(c_m(k)\) to the same guarded precision. Thus a comparison at output precision \(b\) costs \(O(m\,\mathrm{poly}(\log(2m),b,\log(2n)))\) bit operations, allowing \(O(\log m+\log(1/d_j))\) guard bits. Lazy comparison with an independent uniform tape has a geometric precision tail. The geometric choice of level pays this cost including its polynomial factors in \(j\).

## Moving between the physical and Gaussian experiments

Write \(B_*=p-1\) and define
\[
 t=HB_*(B_*-1)/M^2,\qquad C=32(R_0+1),\qquad v=t/C.
\]
For all sufficiently large inputs \(2\le t\le 8R_0+1\). This follows from \(p^2\ge n/R\), \((p-1)(p-2)\ge p^2/4\) for \(p\ge4\), and \(M\asymp n^{3/4}\). Handle a fixed initial range directly. The transformations
\[
 v=\frac{H}{CM^2}\big(2nx-3\sqrt{2nx}+2\big),\qquad
 x=\frac{\big(3+\sqrt{1+4CvM^2/H}\big)^2}{8n}
\]
therefore convert \(x\)-coins and \(v\)-coins in either direction by the preceding construction. Here \(1/(2R)\le x\le1/2\). All square-root arguments after pulling out their powers of \(n\) stay bounded away from zero on fixed enlarged intervals, the derivatives through order three are uniformly bounded, and the outputs there retain a fixed margin from zero and one. For the inverse one may use the entire slightly enlarged interval \(2\le Cv\le 8R_0+1\), extending the endpoints a small fixed amount. The constants are uniform in \(n\) since \(nH/M^2=8R_0+O(n/M^2)\).

At the smaller role the Gaussian word has half-circle bits of the positions
\[
 U+jA+\sqrt{tV}\sum_{i=1}^j Z_i\pmod 1,\qquad 0\le j\le3 .
\]
Here \(U,A,V\) are independent uniforms on \([0,1)\) and the \(Z_i\) are independent standard normals, independent of all the uniforms. From \(v\)-coins one can draw each \(\sqrt{t}Z_i\) exactly as a lazy real. Propose \(Y\sim N(0,C)\), and accept with probability \(\exp[-Y^2(1-v)/(2Cv)]\). Choose fixed rational \(d\) less than a quarter of the lower bound on \(v\). The smooth coin construction gives a \(d(1-v)/v\)-coin on the promised interval. Generate a Poisson count with mean \(Y^2/(2Cd)\) and require all its independent coins to fail. This gives exactly the desired exponential and a mean acceptance of \(\sqrt v\). Unit-rate exponential interarrival times generate the count, using polynomial mean work. In detail, the expected number of arrivals before the threshold is constant after averaging \(Y^2\). The expected number within \(\epsilon\) of the threshold is at most \(2\epsilon\), conditional on \(Y\), by the unit intensity and independence. The tails of the threshold and the number of arrivals are exponential after averaging, giving polynomial mean precision cost, including leading zero bits of the exponential and Box–Muller uniform tapes. Multiplication by \(\sqrt V\) and the circle tests can likewise be done lazily since \(U\) is independent uniform.

Form a reference mixture with probabilities \(1/4,1/4,1/2\) on the all-one word, the smaller-role Gaussian word, and the all-zero word. For \(3H<M/2\) the deterministic grid always gives the all-one word since \(M\mid K\). The two largest grids give only zeros outside probability \(O(s^2/K)\) after checking \(s,s+1\) for a divisor. A hit in either check permits direct simulation with the factors. The finitely many small cases where the displayed inequality fails also use direct simulation. With the factors, the physical and Gaussian smaller-role words have an exact coupled trial with mismatch \(O_R(n^{-1/10})\) at the true \(\sqrt t\). The local construction evaluates this square root lazily from the factors. It first couples each jittered waiting time to a normal, then extracts the common angle and common noise parameter from the random gap. Choosing the same grid role couples the two mixtures with the same error bound. Each Gaussian word has a known fixed positive mass lower bound by the wrapped normal density on \(V\ge1/2\). Therefore all 16 mixture masses, and both parity masses in both mixtures, have known lower bounds for sufficiently large \(n\). [Coupling and precision bounds](critical-shared-menon-lags-and-a-gaussian-comparison.md#independent-uniform-angle-and-noise-parameter)

For clarity, this coupling can transfer a sampler in either direction even if only its output coins are available. Let \(\nu\) be the available marginal, \(P\) the desired marginal, on the words or on the two parity bits. Let \(\rho>0\) be a common constant lower bound on the baseline atom masses. Take \(\gamma=2^{-\lfloor\lfloor\log_2 G\rfloor/8\rfloor}\). For large \(n\) the coupling error is at most \(\gamma\rho/16\). On closure of a \(\gamma\)-gate return the available sample. On opening, factor \(n\) and use the coupled trial. For atom \(y\) let \(a_y,d_y\) be the probabilities of a mismatch into and out of \(y\). Then \(P_y-\nu_y=a_y-d_y\). Propose \(y\) from \(\nu\), using the known factors on this branch. Accept with probability
\[
                 \tfrac12[1+a_y/(\gamma\nu_y)-d_y/(\gamma\nu_y)] .
\]
To implement either ratio, scale a mismatch coin by \(1/\gamma\) using the fixed-gap linear factory, then race it against a \(\nu_y\)-coin on equiprobable sides until a success. The winning side has odds at most \(1/16\), which the fixed-gap odds factory converts to the ratio coin. An equiprobable choice of the first ratio coin and the complement of the second implements acceptance. The mean acceptance is \(1/2\), so the open output law is \(\nu+(P-\nu)/\gamma\). The gate pays for \(O(1/\gamma)\) expected coupled trials on opening. Verified complete factoring costs \(n^{o(1)}\) in expectation, paid by \(\gamma\). This proves polynomial expected work for an exact transfer. In particular \(v\)-coins give the physical word, the word gives its even-parity bit, and a physical parity source gives the parity of the reference mixture. [Scaled-coin construction](searching-resonance-windows-for-exact-periodic-lag-labels.md#restoring-both-hit-conditions) · [Coupled-trial cost and factorization bound](critical-shared-menon-lags-and-a-gaussian-comparison.md#restoring-the-exact-experiment-at-the-supplied-scale)

## Inverting the unshifted parity

Let \(f=2\mathbf1_{[0,1/2)}-1\) on the circle. Its Fourier coefficients are \(2/(\pi i h)\) for odd \(h\), zero otherwise. Let \(\mathcal L(t)\) be the expectation of the product of its four signs in the smaller-role Gaussian word. Integrating \(U,A\) imposes \(\sum h_j=\sum jh_j=0\). Write the three cumulative frequencies of the independent increments as \(a,-a-b,b\). The four site frequencies are then \((-a,2a+b,-a-2b,b)\) with \(a,b\) odd. Integration of the normals and the single common uniform \(V\) gives
\[
 \mathcal L(t)=\sum_{a,b\ {\rm odd}} c_{ab}
 \frac{1-e^{-2\pi^2t\lambda_{ab}}}{2\pi^2t\lambda_{ab}},\qquad
 c_{ab}=\frac{16}{\pi^4 ab(2a+b)(a+2b)},\qquad
 \lambda_{ab}=a^2+(a+b)^2+b^2 .
\]
Indeed \(\sum |c_{ab}|\le1\) by Cauchy–Schwarz applied to the coefficient pairs \((a,b)\) and \((2a+b,a+2b)\). The second index map is injective and the squared Fourier coefficients of \(f\) sum to one. One can first use finite Fejér means of \(f\), bounded by one and converging at almost every position, and then use this summable majorant.

The two terms \(a=-b=\pm1\) have total positive coefficient \(W=32/\pi^4\) and \(\lambda=2\). Every other term has \(\lambda\ge6\). Consequently, for \(t\ge1\),
\[
 -2\pi^2t^2\mathcal L'(t)
 \ \ge\ \tfrac W2 [1-(1+4\pi^2t)e^{-4\pi^2t}]-(1-W)/6\ >\ 1/25 .
\]
The upper bounds on all derivatives through order three on a fixed compact interval follow by differentiation, since the differentiated exponential factors decay in \(\lambda\). The reference mixture has probability of even parity
\[
                         r(t)=7/8+\mathcal L(t)/8 .
\]
The two constant words both have even parity. On \(1\le t\le8R_0+2\), the derivative bound gives the inverse a fixed conditioning constant, and \(|\mathcal L(t)|\le 1/(4\pi^2t)\) keeps \(r\) inside the unit interval.

It remains to price evaluation to \(b_0\) bits of absolute accuracy. In \(2\pi^2t\,\mathcal L(t)\) the exponentially weighted series and its first three derivatives need only \(|a|,|b|=O_R(\sqrt{b_0+1})\), using \(\lambda\ge a^2+b^2\) and a constant enlargement of the cutoff to absorb polynomial factors. The other quantity is the fixed constant \(C_0=\sum c_{ab}/\lambda_{ab}\). A direct square truncation of this constant would give only algebraic convergence. Write
\[
 \frac{c_{ab}}{\lambda_{ab}}=\frac8{\pi^4a^6}\,R_1(b/a),\qquad
 R_1(z)=\frac{1}{z(z+2)(1+2z)(z^2+z+1)} .
\]
Its five simple poles are \(0,-2,-1/2,\omega,\bar\omega\) with \(\omega=(-1+i\sqrt3)/2\). Decompose \(R_1(z)=\sum_\rho A_\rho/(z-\rho)\) by ordinary rational arithmetic in \(\mathbb Q(i\sqrt3)\). For fixed \(a\), sum symmetrically over odd \(b\). The sum of \(1/(b-a\rho)\) is \((\pi/2)\tan(\pi a\rho/2)\) by the cotangent partial fractions on the shifted lattice. The original double series is absolutely convergent, and symmetry under \((a,b)\mapsto(-a,-b)\) doubles the positive odd \(a\) contribution. This leaves a constant multiple of \(\sum_{a>0,\ {\rm odd}} a^{-5}\sum_\rho A_\rho\tan(\pi a\rho/2)\). [Cotangent partial fractions, DLMF 4.22.3](https://dlmf.nist.gov/4.22.E3)

The first two tangents vanish. The third equals \(-(-1)^{(a-1)/2}\). For the upper complex pole use \(i(1-w)/(1+w)\) with \(w=e^{i\pi a\omega}\) and \(|w|=e^{-\pi a\sqrt3/2}\), and conjugate for the lower one. After subtracting the limiting constants, \(O(b_0+1)\) values of \(a\) suffice. The two real sums needed for those constants and the third pole are \((1-2^{-5})\zeta(5)\) and \(\sum_{j\ge0}(-1)^j/(2j+1)^5\). For \(\zeta(5)\) use the alternating fifth-power sum divided by \(1-2^{-4}\). Both alternating sums admit the Euler transform
\[
 \sum_{j\ge0}(-1)^ju_j=\sum_{m\ge0}2^{-m-1}
                 \sum_{j=0}^m(-1)^j\binom mj u_j .
\]
The inner differences are between zero and one by the Laplace integral of \((a_0+b_1 j)^{-5}\) for positive \(a_0,b_1\). The same integral verifies the identity by summing the geometric series. Hence \(O(b_0+1)\) exact rational rows suffice, all with polynomial bit lengths. This gives certified polynomial bit cost for \(C_0\).

Finally, invert \(r(t)\) by bisection with guarded value intervals. An undecided comparison at precision \(b\) confines the inverse to \(O_R(2^{-b})\) by the strict slope bound. The derivatives of the inverse through order two use the computed derivatives of \(r\), and its third derivative is bounded. The true \(t\)-interval has a fixed gap at each end of \([1,8R_0+2]\), so one can choose rational endpoints for the bias-factory extension with a fixed guard in \(r\). Applying it to \(r\mapsto t/C\) gives a \(v\)-coin from the reference even-parity bit. The earlier algebraic change of bias returns an \(x\)-coin. This completes the reduction for the original, independently uniform common gap. A different same-grid clock that counts paired successes has an unconditional sampler at critical scale. [Pair-count clock](a-pair-count-clock-for-critical-shared-menon-gaps.md)
