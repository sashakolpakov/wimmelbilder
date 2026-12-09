# Log-concave proposals for five projected factor coefficients

Let \(N\) be odd and composite, \(L=\operatorname{bitlen}(N)\), \(U=2^L\), \(a=L+1\), and \(\delta=2^{-(3L+10)}\). Let \(M\ge2\) be the number of ordered pairs \(z=(x,y)\) with \(xy=N\) in the full proper box \(2\le x,y<N\). Consider the target law \(\pi\) of the five quadratic coefficients in the gamma integral for the binary-power weight. A mixture of \(k<M\) log-concave proposal laws on these coefficients has normalized importance second moment at least
\[
     \frac{(M-k)\sqrt{\Delta_{\min}}}{120 M^2},
     \qquad \sqrt{\Delta_{\min}}\ \ge\ 4\sqrt a\,\delta^{-1}.
\]
Here \(\Delta_{\min}\) is a minimum over pairs of distinct true words, defined below. The bound holds also after common coordinate rounding to the precision of the coefficient decoder. The proposal components and their mixing probabilities may depend on \(N\). [Gamma integral and projected-coefficient model](gamma-mixtures-for-the-binary-power-factor-weight.md)

## Conditional means and ellipsoids

The word \(z\) has target mass \(W(z)/Z\), with \(W(z)\ge1\) at each true word and \(Z<M+1/16\). Set \(\varphi(z)=(x,y,x^2,xy,y^2)^\top\). The vector of gamma rates is \(r(z)=c+B\varphi(z)\). Conditional on \(z\), the \(t_\nu\) are independent gamma variables with shapes \(e_\nu\) and rates \(r_\nu(z)=|L_\nu(z)|^2\). The projected observation is \(\theta=B^\top t\). All rates lie in \([1/2,2]\), since each written affine factor differs from one by at most \(2\sqrt2\,\delta U<1/4\). One rate is \((1+\delta x)^2\) with shape \(e=16a\delta^{-4}\).

Index the true words by \(i=1,\ldots,M\). Write \(r_i=r(z_i)\) and let \(\mu_i,\Sigma_i\) be the conditional mean and covariance of \(\theta\). For distinct \(i,j\), put \(v=\varphi(z_j)-\varphi(z_i)\) and
\[
 \Delta_{ij}=v^\top(\mu_i-\mu_j)
       =\sum_\nu\frac{e_\nu(r_{j\nu}-r_{i\nu})^2}{r_{i\nu}r_{j\nu}}.
\]
Indeed \(\mu_i=B^\top(e_\nu/r_{i\nu})_\nu\), \(\Sigma_i=B^\top\operatorname{diag}(e_\nu/r_{i\nu}^2)B\), and \(Bv=r_j-r_i\). The rate ratios give \(v^\top\Sigma_i v\le4\Delta_{ij}\) and the same inequality at \(j\). The first coordinates \(x_i,x_j\) differ since a positive divisor determines its partner. The pure \(x\) rates differ by at least \(2\delta|x_i-x_j|\). Consequently \(\Delta_{ij}\ge e\delta^2|x_i-x_j|^2\). Put \(\Delta_{\min}=\min_{i\ne j}\Delta_{ij}\).

Let \(E_i\) be the ellipsoid in \(\mu_i+\operatorname{im}\Sigma_i\) given by
\[
        (\theta-\mu_i)^\top\Sigma_i^+(\theta-\mu_i)\le20
\]
with the Moore–Penrose inverse. The conditional observation lies in that affine subspace almost surely. The expected quadratic form equals \(\operatorname{rank}\Sigma_i\le5\), so Markov's inequality gives conditional mass at least \(3/4\). Hence \(\pi(E_i)\ge(3/4)/(M+1/16)>1/(2M)\). On \(E_i\), Cauchy–Schwarz bounds \(|v^\top(\theta-\mu_i)|\) by \(\sqrt{20v^\top\Sigma_i v}\le\sqrt{80\Delta_{ij}}\). One ellipsoid thus controls every comparison involving \(i\).

## Interval masses and the component count

We use log-concavity in the measure sense. For compact sets \(A,B\) and \(0<s<1\), the mass of \((1-s)A+sB\) is at least \(\nu(A)^{1-s}\nu(B)^s\). The same inequality for intervals holds after linear projection, by taking compact subsets of the preimages and using inner regularity. Log-concave densities have this measure property by the Prékopa–Leindler inequality. This covers singular linear images and, in particular, projections of independent gamma variables of arbitrary positive rates and shapes at least one. [Saumard and Wellner, Definition 2.4 and §3.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/)

For one comparison \(v\), write \(\Delta=\Delta_{ij}\). Use two closed intervals centered at \(v^\top\mu_i,v^\top\mu_j\) of common radius \(10\sqrt{\Delta}\). Each contains the projection of its corresponding ellipsoid. Their centers differ by \(\Delta\), so the intervals are disjoint since \(\sqrt{\Delta}\ge4\sqrt a\,\delta^{-1}>60\). Set \(J=\lfloor\sqrt{\Delta}/30\rfloor\). The \(J+1\) equally spaced interpolated intervals, including the endpoints, have center spacing at least \(30\sqrt{\Delta}\), so even their boundaries are disjoint. Under the projection of a log-concave probability law \(\nu\), each has mass at least the smaller endpoint mass. It follows that
\[
        \min\{\nu(E_i),\nu(E_j)\}\le\frac{1}{J+1}
                    \le\frac{30}{\sqrt{\Delta_{ij}}}.
\]
In particular the \(E_i\) are pairwise disjoint, and a single component can give mass greater than \(30/\sqrt{\Delta_{\min}}\) to at most one of them. For a probability mixture \(\nu\) of \(k<M\) such components, at least \(M-k\) ellipsoids each have mixture mass at most that threshold.

Use the second moment \(R=\int(d\pi/d\nu)^2\,d\nu=1+\chi^2(\pi\Vert\nu)\), taking \(R=\infty\) when domination fails. Cauchy–Schwarz on the disjoint ellipsoids gives \(R\ge\sum_i \pi(E_i)^2/\nu(E_i)\). Keeping the \(M-k\) small-mass terms proves the stated bound. For a distinct-prime semiprime and a single component this gives \(R\ge\sqrt{\Delta_{12}}/480\).

## Common rounding and size of the bound

Let \(D\) be a common deterministic coordinate rounding to a dyadic grid with \(\|D(\theta)-\theta\|_\infty\le\xi=1/(256U^2)\). Use \(D(E_i)\) as events under the rounded laws. A point in \(D^{-1}(D(E_i))\) differs coordinatewise from some point of \(E_i\) by at most \(2\xi\). Since \(\|v\|_1\le5U^2\), its scalar projection lies within \(\sqrt{80\Delta_{ij}}+10\xi U^2<10\sqrt{\Delta_{ij}}\) of \(v^\top\mu_i\). The same disjoint intervals therefore bound the original component masses of these preimages. The rounded events are disjoint and retain at least the original target masses. This proves the same second-moment inequality for the rounded laws directly.

For \(k<M\), even \(M\le U\) gives \(R\ge 4\sqrt a\,2^{L+10}/120\). For the product of the first \(n\) odd primes, \(M=2^n-2\) and \(L=O(n\log(n+2))\). On this family a second moment bounded by \(\exp(O(L^{1/4}(\log(L+2))^{3/4}))\) requires at least \(M=\exp(\Omega(L/\log L))\) components for all sufficiently large \(n\). An explicit list must pay for those entries. The ellipsoids use true words only to prove the mass bounds. The result concerns this proposal class and this second-moment criterion. It leaves implicit mixture sampling, other proposal laws, and other methods of factorization open.
