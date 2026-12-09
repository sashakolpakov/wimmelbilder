# The order of the two registered addresses

The third benchmark score compares the **integer representatives**
\(S=[R+2]_N\) and \(W=[2-T]_N\). For any one prescribed grid cell and certified sign pattern, its mean is \(O(\delta_B)\) both for the retained pole and for its public Jacobi-matched control, where
\[
 m=\min(p,q),\qquad
 \delta_B=\frac{\sqrt B\,(2+\log N)}{m^{1/4}} .
\]
Here \(N=pq\) has distinct primes exceeding 128, \((B,N)=1\), and \(\delta_B\) is sufficiently small. The bound concerns an individual first-hit entry. A stronger description gives the distribution of the real ratio \(S/W\). [Benchmark and score definitions](score_registered_address_contrasts.py)

## The pole and control laws

Write \([x]_N\in\{0,\ldots,N-1\}\). At a regular pole \(T=2(R+1)/(R+2)\bmod N\), one has \(SW=2\bmod N\). Both coordinates are positive. At each prime \(\ell\mid N\), the allowed \(S\) exclude \(0,1,2\). The two local labels at that prime are
\[
 \chi_\ell(T/2)=\chi_\ell((S-1)/S),\qquad
 \chi_\ell(T-1)=\chi_\ell((S-2)/S).
\]
Regularity gives \(T\ge3\), so the exact integer identity \(W=N+2-T\) turns \(T\equiv v\bmod B\) into the single progression \(W\equiv N+2-v\bmod B\).

Fix a four-sign vector \(\sigma\). Let \(\mu_\sigma\) assign mass \(1/N\) to the point \((S/N,W/N)\) for each regular \(S\) with these signs. Define \(\gamma_\sigma=\mu_\sigma([0,1]^2)\). When both named \(p\)-signs are positive, the native sampler on either setup gives the exact raw mass \(\varphi(N)\mu_\sigma/(3N)\) for this pattern in the continuing experiment. Each compatible regular pole has raw probability \(\varphi(N)/(3N^2)\). A proper factor may end the actual experiment earlier. A public control proposes \(T\) uniformly and tests regularity, the same grid cell and the two public Jacobi products. Its raw measure is the sum of the four \(\mu_\sigma\) compatible with those products. Conditioning cancels each source's raw normalization. [Registration and the certified-pole count](registering-a-third-anchor-on-a-small-grid.md#four-patterns-whose-pole-labels-are-correct-on-every-setup)

## Rectangle estimate from the modular hyperbola

For intervals \(I,J\subset[0,1]\) and the prescribed progression \(D_v\) on the integer \(W\),
\[
 \mu_\sigma\{S/N\in I,\ W/N\in J,\ W\in D_v\}
 = \frac{\gamma_\sigma}{B}|I|\,|J|+O(\varepsilon),\qquad
 \varepsilon=\frac{(2+\log N)^2}{\sqrt m}.
 \tag{1}
\]
All implied constants are absolute. To see this, expand the local sign-pattern indicator as one quarter times the product of the two sign projectors \(1+\sigma_i\chi_\ell((S-i)/S)\), for \(i=1,2\), on the regular set. Its four character factors reduce to the constant 1 or the character of one of \(x(x-1),x(x-2),(x-1)(x-2)\). Each quadratic has two distinct roots and complete character sum \(-1\). Deleting \(0,1,2\) changes each sum by at most three. Thus the mean local indicator is \(1/4+O(1/\ell)\), bounded below by an absolute positive constant, and \(\gamma_\sigma\) is the product of the two local means.

The two-dimensional Fourier coefficient of \(\mu_\sigma\) factors by CRT into normalized local sums. At a prime where the mode is nonzero the additive phase has the form \(a x+2b/x\) with \((a,b)\ne(0,0)\) in that field. It has a simple pole at zero or infinity, including when only one coordinate of the mode is nonzero. The mixed rational-function Weil bound gives \(O(\sqrt\ell)\) for each unnormalized sum. The additive poles have orders prime to \(\ell\), and every nonconstant quadratic twist above has a simple zero. Removing regularity exceptions costs \(O(1)\). These are precisely the bounded-degree hypotheses of the mixed bound, which also covers the constant twist. [Cochrane and Pinner, Theorem 1.1](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

A nonzero mode modulo \(N\) may be zero at one prime. The trivial local bound there is 1 after normalization. The other prime still gives \(O(m^{-1/2})\). At the global zero mode the coefficient is exactly \(\gamma_\sigma\). The normalized one-dimensional Fourier coefficients of an interval have absolute sum at most \(2+\log N\), by the geometric series. The same bound applies to the intersection of an interval with \(D_v\), an arithmetic progression with common difference \(B\). Since \((B,N)=1\), multiplication by \(B\) permutes the frequency indices. Multiplying the two bounds and retaining the zero mode gives (1). Replacing the two discrete interval densities by \(|I|\) and \(|J|/B\) costs \(O(1/N)\), including intervals touching the axes.

## Wedges, the signed comparison and continued fractions

For \(0\le a\le b\le1\), the real wedge \(a\le S/W\le b\) has area \((b-a)/2\) in the unit square. Slice the \(W/N\)-axis into \(K\) equal intervals. On each slice the extrema of \(aW/N\) and \(bW/N\) give nested lower and upper rectangles, allowing an empty lower rectangle. Across all slices the upper and lower areas differ by \(O(1/K)\). Open or closed sloping edges give the same brackets up to this error. Summing (1) and dividing by the cell mass \(\gamma_\sigma/B+O(\varepsilon)\) gives
\[
 \Pr(a\le S/W\le b\mid v,\sigma)
 =\frac{b-a}{2}+O(1/K+BK\varepsilon).
 \tag{2}
\]
The same argument sums over the four compatible sign patterns for the public control. Taking \(K=\lceil1/\sqrt{B\varepsilon}\rceil\) gives the claimed \(O(\delta_B)\) error. In particular \(S<W\) has probability \(1/2+O(\delta_B)\). A tie solves \(S^2=2\bmod N\), giving at most four addresses and conditional mass \(O(B/N)\). The expected score \(\operatorname{sign}(S-W)\), and the **difference** of its pole and control expectations, are both \(O(\delta_B)\).

A finite ordinary continued-fraction prefix on \(0<S/W<1\), with final and preceding convergent denominators \(d,d'\), specifies an interval of length \(1/[d(d+d')]\). Each prefix with \(d\le Y\) therefore has conditional mass at least a constant times \(Y^{-2}\) when \(Y^2\delta_B=o(1)\). Its endpoints have denominators at most \(2Y\). The Farey intervals of order \(\lfloor2Y\rfloor\) partition all such tests into \(O(Y^2)\) cells. For \(2Y<m\), an exact reduced endpoint \(S/W=a/b\) requires \(bS^2=2a\bmod N\), with at most four solutions. The total conditional endpoint mass is \(O(BY^2/N)\). Consequently the expectation of any score of absolute value at most one that depends only on these prefix tests, with a single default outcome outside \((0,1)\), differs from its unit-square area prediction by \(O(Y^2\delta_B)\). This also bounds its pole-versus-control difference.

For \(M\) requested cell, certified-pattern and prefix entries with \(B\le B_{\max}\), the raw hit probability for each is \(\gg1/(B_{\max}Y^2)\) under the same size condition. A shared pool of \(O(B_{\max}Y^2\log(M/\eta))\) fresh proposals fills them all with probability at least \(1-\eta\) in the continuing law. Grid and prefix registration have polynomial cost in \(B_{\max},Y,\log N,\log(1/\eta)\). For balanced primes these costs fit \(\exp(O(Q_N))\) when \(B_{\max},Y=\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Shared poles induce dependencies between entries. Conditioning on complete coverage can also change a single-entry expectation by \(O(\eta)\) for bounded scores, by coupling to the uncapped first hits.
