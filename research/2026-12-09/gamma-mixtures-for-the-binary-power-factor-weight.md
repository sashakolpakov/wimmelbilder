# Gamma mixtures for the binary-power factor weight

For the explicit binary-power weight on a composite odd integer, one coordinate of its gamma integral determines a proper divisor with constant probability under the normalized integral law. Five quadratic coefficients give a second readout. These statements price the decoding of a supplied observation and specify what an importance proposal would have to achieve. They also explain the behavior of a proposal centered at a known operand pair. [The 36-factor weight, equations (1)–(7)](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md) · [Factor witnesses from concentrated Gaussian mixtures](factor-witnesses-from-concentrated-gaussian-mixtures.md)

## Exact integral and one-coordinate readout

Fix an odd composite \(N\), put \(L=\operatorname{bitlen}(N)\), \(a=L+1\), \(U=2^L\), \(\delta=2^{-(3L+10)}\), and use the full proper box \(\mathcal D=\{2,\ldots,N-1\}^2\). The source gives affine forms \(L_i\) with complex dyadic coefficients and positive binary integers \(e_i\). Write \(Q_i=|L_i|^2\), which is a positive real quadratic on the box, allowing constant or lower degree. Then

\[
 W(z)=\Phi_N(z)^2=\prod_i Q_i(z)^{-e_i},\qquad
 \log W(x,y)=-192a(xy-N)^2+2d(x,y),\quad
 0\le d\le\epsilon_L=a2^{-2L-22}.
\]

Let \(Z=\sum_{\mathcal D} W\), \(\mathcal T=\{(x,y)\in\mathcal D:xy=N\}\), and \(\eta=Z^{-1}\sum_{\mathcal T}W>16/17\). Indeed \(W\ge1\) on \(\mathcal T\) and \(Z<|\mathcal T|+1/16\). For \(t_i>0\) put \(h(t)=\prod_i t_i^{e_i-1}/\Gamma(e_i)\). The joint density relative to counting measure on words and Lebesgue measure on \(t\) is

\[
              Z^{-1}h(t)\exp[-t\cdot Q(z)] .
\]

Integrating each coordinate gives the word marginal \(W/Z\). Conditional on \(z\), the coordinates have independent gamma laws of shape \(e_i\) and **rate** \(Q_i(z)\). Denote their product density by \(f_z\) and the marginal law of \(t\) by \(\pi\).

The term \(-4X^4\) in the source identity supplies \(L_i=1+\delta X\) with \(e_i=e=16a\delta^{-4}\). This is already the gamma shape for the squared weight. The term \(-4Y^4\) gives a separate coordinate with the same exponent. For the first coordinate let \(S=t_i/e\). Given \(X=x\), its mean is \(\mu_x=(1+\delta x)^{-2}\) and its variance is \(\mu_x^2/e\le1/e\). Neighboring means differ by at least \(\delta\), since \(2\delta/(1+\delta U)^3>\delta\). Chebyshev therefore gives

\[
        \Pr(|S-\mu_x|>\delta/8\mid x)\le 64/(e\delta^2)
                                  =4\delta^2/a .
\]

The miss probability is also \(\exp[-\Omega(e\delta^2)]\). For example the gamma moment generating function gives \(\Pr(|S/\mu_x-1|>u)\le2\exp(-eu^2/4)\) for \(0<u\le1/2\), using \(u-\log(1+u)\ge u^2/4\) and \(-u-\log(1-u)\ge u^2/2\).

Given \(S\) to absolute error \(\delta/8\), choose the nearest \(\mu_j\) for \(2\le j<N\) and test \(j\mid N\). On the core \(|S-\mu_x|\le\delta/8\), this recovers \(x\). The ordered rational centers have \(O(L)\)-bit descriptions and binary search uses \(O(L)\) comparisons. An interface may clip \(S\) to \([1/2,2]\) before rounding, since all cores lie strictly inside that interval. Reading the supplied sample and its precision is charged. Returning a verified divisor uses polynomial further bit work on this representation.

Let \(A\) be the union of these cores over proper divisor values of \(x\). Then \(\pi(A)\ge\eta(1-4\delta^2/a)\). Suppose a supplied proposal \(\nu\) dominates \(\pi\), with normalized second moment

\[
                 R=\int (d\pi/d\nu)^2\,d\nu=1+\chi^2(\pi\Vert\nu).
\]

Cauchy–Schwarz gives \(\nu(A)\ge\pi(A)^2/R\). The same proof works for their one-coordinate marginals. Total variation distance \(\tau\) from the target instead gives success at least \(\pi(A)-\tau\). An implementation at distance \(\gamma\) from the ideal proposal on rounded observations incurs an additional \(\gamma\) loss in its event probability. Compare continuous laws before a common rounding rule or compare their rounded laws. The slack in the core proof also permits a coupling with absolute error \(\delta/8\), charging any failure of that coupling. Independent repeated trials with success probability \(p>0\) use \(1/p\) trials in expectation. A sampler of finite mean work \(C\) per fresh trial, including decoding and verification, costs \(C/p\) in expectation by conditioning on reaching each trial. All proposal construction, sampling, and sample precision costs belong to the algorithm that supplies \(\nu\).

## What a single rate can cover

For a distinct-prime semiprime \(N=pq\), the two true words have individual mixture weights at least \(16/33\). For gamma densities of common shape \(e\) and rates \(r,\lambda>0\), direct integration gives

\[
 \int \frac{f_r^2}{f_\lambda}
 =\left(\frac{r^2}{\lambda(2r-\lambda)}\right)^e
 =\left[1-\left(\frac{\lambda-r}{r}\right)^2\right]^{-e}
 \quad (\lambda<2r).
\]

The integral is infinite for \(\lambda\ge2r\). Take \(r_1=(1+\delta p)^2,\ r_2=(1+\delta q)^2\). The target density in this coordinate dominates \(16f_{r_j}/33\) for both \(j\). For every \(\lambda\), at least one relative rate difference is at least \(|r_1-r_2|/(r_1+r_2)\), as follows by intersecting the two relative-error intervals. Both rates are in \([1,2]\) and \(|r_1-r_2|\ge2\delta|p-q|\). Thus any proposal with this single gamma marginal of shape \(e\), even with an input-dependent rate, has

\[
 R\ \ge (16/33)^2\exp\!\left(e\delta^2(p-q)^2/4\right).
\]

Taking a marginal can only decrease the second moment, by conditional Jensen. This bound uses the single-rate hypothesis.

## Five quadratic coefficients

Write \(Q(z)=c+B\varphi(z)\), \(\varphi=(x,y,x^2,xy,y^2)^\top\), with one row per rate and \(c\) the vector of constant terms. Conditional on \(t\), the posterior word probabilities are proportional to \(\exp[-\theta\cdot\varphi(z)]\), where \(\theta=B^\top t\). The word-independent term \(c\cdot t\) cancels. In physical coordinates the polynomial \(\theta\cdot\varphi(z)\) is convex, since its quadratic part is a positive combination of squared moduli of affine forms.

A proposal using the independent gamma law \(f_{z_0}\) at a public word \(z_0\) has rate vector \(c+B\varphi(z_0)\). More generally choose a finite mixture with positive probabilities \(\beta_j\), common coordinate shapes \(e_i\), and positive rate vectors \(r_j=c+Bv_j\). Allow real \(v_j\) when the needed rate description and sampling operations are supplied. Its density is

\[
 h(t)e^{-c\cdot t}\sum_j\beta_j\Big(\prod_i r_{ji}^{e_i}\Big)
                      e^{-v_j\cdot\theta}.
\]

The target marginal density is \(Z^{-1}h(t)e^{-c\cdot t}\sum_{z\in\mathcal D}e^{-\varphi(z)\cdot\theta}\). Their ratio depends only on \(\theta\), so it equals the ratio of the induced measures on \(\theta\), almost surely. Their normalized second moments are exactly equal, including when infinite. This argument uses measures on the image and permits deficient rank of \(B\). For finite positive mixtures of the given shapes the span condition is also necessary for the displayed factorization by \(h(t)e^{-c\cdot t}\): on a short line in any direction \(u\in\ker B^\top\) the remaining sum must be constant. Its second derivative is a sum of positive terms times \(((r_j-c)\cdot u)^2\), so every one of those scalar products vanishes. Rounding the projection can decrease its second moment. The exact equality concerns the exact projection.

For a supplied mixture of this form a small projected \(R\) even yields a decoder from the component rate alone. Choose the component and use its mean \(1/r_{ji}\) for \(S\). If this mean is farther than \(\delta/4\) from every proper-divisor center, hitting \(A\) requires a deviation of at least \(\delta/8\). For means in \([1/2,2]\) this is a relative deviation of at least \(\delta/16\). Outside that interval hitting a core near one requires a constant relative deviation. The gamma tail bound gives a uniform hit probability of at most \(2\exp(-c_1 e\delta^2)\) on such components, for an absolute \(c_1>0\). Thus the mixture mass on directly decodable rates is at least \(\pi(A)^2/R-2\exp(-c_1 e\delta^2)\). Rounding the mean to \(\delta/8\) still decodes these rates correctly. This conclusion charges the component draw and the precision used to obtain the rate.

## Mode readout from a supplied coefficient sample

For a fixed \(t\), let \(z_*\) have maximum posterior weight among true pairs. Each other true pair \(z\) has odd coordinates, so its midpoint with \(z_*\) is an integer word in \(\mathcal D\). Its ordinate lies strictly above \(N/x\) by strict convexity, and different \(z\)'s give different midpoints. Convexity of the posterior cost makes each midpoint's weight at least the weight of \(z\). Thus false mass pays for all true pairs except \(z_*\). If a selected site has weight at least the maximum word weight divided by \(C_0\ge1\), and that site is false, its weight also shows that the weight of \(z_*\) is at most \(C_0\) times the false mass. On such a decision the conditional false probability is at least \(1/(C_0+2)\). Averaging over the target marginal, the selected word is true with probability at least \(1-(C_0+2)(1-\eta)\). An exact mode gives \(3\eta-2\).

For a finite-precision implementation round each of the five coefficients with absolute error at most \(\xi=1/(256U^2)\). In the symmetric quadratic matrix the off-diagonal entry is half the \(xy\) coefficient. The rounding error has operator norm at most \(2\xi\). Add \(2\xi I\) to the rounded matrix, keeping the rounded linear coefficients, to obtain an exactly convex dyadic objective on target observations. Test positive semidefiniteness by rational arithmetic and reject any proposal record that fails this test. Its uniform error on target observations from the true nonconstant cost on the box is at most \(9\xi U^2\), including both linear terms. An integer minimizer therefore loses at most \(18\xi U^2<\log 2\) in true log weight. The dyadic minimization is polynomial in the written coefficient and box lengths by fixed-dimensional convex integer polynomial optimization after clearing denominators. This handles singular convex quadratics as well. Verify \(xy=N\) at the output. The resulting decision on rounded projections succeeds under the target with probability at least \(1-4(1-\eta)\). Under a supplied proposal on projections with normalized second moment \(R'\) relative to the target in the direction above, the squared target success probability divided by \(R'\) is a lower bound on proposal success. The same event argument applies directly to rounded laws. The sample interface pays for the integer parts of the coefficient readings, the \(O(L)\) fractional precision bits, and the sampler's work. [Heinz, fixed-dimensional quasiconvex integer minimization](https://www.sciencedirect.com/science/article/pii/S0885064X05000348)

## The mode at a written anchor

For this bank a conditional gamma sample almost always retains its own anchor as its unique factor-two approximate posterior mode, whether the anchor is true or false. To see this, take any distinct \(z,z_0\in\mathcal D\). The Hellinger affinity of their product gamma laws is a product of terms \([2\sqrt{rr'}/(r+r')]^{e_i}\), obtained by integrating the square root of the two densities. One of their \(X,Y\) coordinates differs. Its pure affine factor has the common shape \(e\) and rates in \([1,2]\) differing by at least \(2\delta\). That factor alone bounds the affinity above by \(\exp(-e\delta^2/8)\), using \(2\sqrt{rr'}/(r+r')=\sqrt{1-((r-r')/(r+r'))^2}\).

The posterior odds for \(z\) against \(z_0\) are \(O_z(t)=W(z)f_z(t)/(W(z_0)f_{z_0}(t))\). Under \(f_{z_0}\) the expectation of \(\sqrt{O_z}\) equals the affinity times \(\sqrt{W(z)/W(z_0)}\). The logarithm of this last factor is at most \(96aU^4+\epsilon_L\). Since \(e\delta^2/8=2a\delta^{-2}\) and \(\delta^{-2}=2^{20}U^6\), the combined bound is at most \(\exp[-3a\delta^{-2}/2]\). Markov's inequality and the union bound over fewer than \(U^2\) competitors give

\[
 \Pr_{f_{z_0}}\{\exists z\ne z_0:\ O_z(t)\ge1/2\}
       \le \sqrt2\,U^2 e^{-3a\delta^{-2}/2}\le e^{-a\delta^{-2}}.
\]

The log odds are affine in \(t\). Jensen therefore bounds \(\sqrt{O_z(\mathbb E_{f_{z_0}}t)}\) by the same expectation, for each competitor. The exact mean \(t_i=e_i/Q_i(z_0)\) has polynomial rational bit length, and its quadratic has the original anchor as its unique factor-two approximate mode. In a mixture of actual word anchors, a verified return from the rounded mode decoder occurs with probability at most the probability of choosing a true anchor plus \(e^{-a\delta^{-2}}\). Generating good anchors or another proposal with the requisite second moment remains a separate acquisition problem. The integral identity and the five-coefficient compression give no sampler of that cost by themselves.
