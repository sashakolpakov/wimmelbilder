# Proper-factor harmonics of a fixed-order dyadic threshold

Let \(N=pq\) with distinct odd primes \(p<q<2p\), a positive integer \(B\asymp\sqrt N\) with fixed comparison constants, and \(D=d^2=2^{2k}\) the largest power of four at most \(N/B\). Put \(S=4\lceil\sqrt N\rceil\). Let \(W\) be the sum of \(r\ge2\) independent uniform draws from \(\{0,\ldots,S-1\}\), where **\(r\) is fixed**. Use the odd numerator \(v=1+2W\). The sites are \(a v^2/d^2\bmod N\), with either a single fixed \(a\in\{1,-1\}\) or the equal positive mixture of both signs. Let \(F(x)\) be \(N\) times the probability of the circular half-open window \([x,x+B)\) for this law.

For any fixed real threshold (allowed to depend on \(N\)), let \(g(x)\) be the strict or weak threshold indicator of \(F(x)\), or its threshold sign with zero at a tie. Write \(\widehat g(h)=N^{-1}\sum_x g(x)e(-hx/N)\), \(e(t)=\exp(2\pi i t)\), and center the integer label so \(|h|\le N/2\). Then
\[
 \max_{1<\gcd(h,N)<N}|\widehat g(h)|
       \ll_{r,B/\sqrt N} (1+\log D)D^{-\rho/J}.                       \tag{1}
\]
One explicit choice is \(H=2+2r(S-1)\), \(b_*=\lceil(16r+2)^2\rceil+3\), \(J=2b_*+1\), \(M=J2^{J-1}\), and
\[
          \rho=\min\{1/(4M),\,1/(16\cdot2^J)\}.
\]
Here \(v<H\le(16r+2)\sqrt N\). The constant in (1) can depend on both comparison constants for \(B/\sqrt N\). This gives asymptotic power decay for the fixed four-draw threshold in the numerical study. It gives no estimate uniform in a growing order such as \(r=\lceil\log N\rceil\). [Weighted window law](weighted-square-windows-and-hidden-factor-harmonics.md) · [Four-draw study](weighted-threshold-harmonics.md)

## Cells, signs and ordinary intervals

For a real start \(X\) the window contains the same integer sites as the window at \(\lceil X\rceil\bmod N\), except possibly at endpoints of measure zero. Thus its integral Fourier coefficient, with measure \(dX/N\), is the discrete one times \(\int_0^1e(ht/N)\,dt\), of modulus at least \(2/\pi\) for centered \(h\). Write \(DX/N=l+u\), \(0\le l<D,\ 0\le u<1\), and \(\delta=DB/N\le1\). The measure becomes \(D^{-1}\sum_l du\). The phase outside the sum has the unit factor \(e(-hu/D)\).

A hit in arm \(a\) is equivalent to an integer \(j\) satisfying
\[
 u\le av^2/N+j<u+\delta,\qquad v^2\equiv -aN(l+j)\pmod D.          \tag{2}
\]
Indeed \((av^2+N(l+j))/D\) is then an integer in \([X,X+B)\) representing the required site, including at circular wrap. Conversely that representative determines \(j\). Only \(-b_*\le j\le b_*\) occur. For each \(a,j,u\), the first constraint cuts out one ordinary interval of positive \(v<H\).

Fix \(l\bmod8\). An odd square is \(1\bmod8\), so at each \(j\) at most one allowed sign \(a\) can occur. List the eligible distinct indices \(j_1,\ldots,j_s\), \(s\le J\), and put \(A_i=-a_iN\). For every \(l\) in the fixed class, each equation \(z_i^2=A_i(l+j_i)\bmod D\) has **four** odd solutions, for \(k\ge2\). In fact two odd squares agree mod \(D\) precisely when their roots agree up to sign mod \(D/2\), by factoring their difference. The image of the odd square map therefore has \(D/8\) elements, all \(1\bmod8\), which proves existence as well. The roots are \(\pm t_i\bmod D/2\) for one canonical odd \(1\le t_i<D/4\).

For each \(i\), the physical candidates are \(v=\pm t_i+nD/2\) in the interval specified by (2). Summing their weights gives a function \(f_i(t_i)\) constant in its candidate list between \(O(1+H/D)\) interval endpoints. A single candidate weight, including its arm probability, is piecewise polynomial in \(t_i\) on the odd integers. To see this, the multiplicity at \(W=w\) is
\[
 \sum_{a=0}^{\lfloor w/S\rfloor}(-1)^a{r\choose a}
       {w-aS+r-1\choose r-1},\qquad w=(v-1)/2 .
\]
Division by \(S^r\) normalizes it. There are \(O(r)\) pieces per candidate, each of degree at most \(r-1\). Jointly cutting at their endpoints and at derivative zeros of each resulting sum makes \(f_i\) monotone on \(O_r(1+H/D)\) canonical intervals. A constant polynomial needs no derivative cut. Extend the polynomial to the intervening even integers within each piece. Passing to arbitrary representatives \(z_i\bmod D\) uses at most four ordinary intervals per canonical piece, on each of which the canonical coordinate is affine with slope \(1\) or \(-1\). The modular root measure itself already restricts to odd coordinates. In particular the interval masks in the Fourier estimates below have **no extra parity factor**.

The total weight at \(l,u\) is \(\sum_i f_i(t_i)\), with the overall factor \(N\) included or absorbed into the threshold. An empty physical interval contributes zero, but its modular representatives still have multiplicity four. Averaging an ordinary function of this total over all the modular representatives costs the exact weight \(4^{-s}\). Fixing \(l\bmod8\) avoids any assumption about two different signs at the same index.

## A uniform stationary estimate on rectangles

For this fixed class \(l_0\bmod8\), use the measure on \(s\) coordinates
\[
 \int f\,d\mu_h={1\over D}
   \sum_{\substack{l\bmod D\\l=l_0\bmod8}} e(-hl/D)
   \sum_{z_i^2=A_i(l+j_i)\bmod D} f(z_1,\ldots,z_s).
\]
It satisfies \(|\mu_h|\le\mu_0\) and \(\mu_0(1)=4^s/8\). Suppose first \(s\ge1\). For integer frequencies \(b_i\) on the coordinate group, consider \(f=e(\sum b_i z_i/D)\). With \(v\bmod2^{k-1}\), the following change permutes all tuples:
\[
    l\longmapsto l+2^{k+2}v,\qquad
    z_i\longmapsto z_i+2^{k+1}v A_i/z_i\pmod D .
\]
The roots are units, squaring gives the new equations, and the change for \(-v\) is inverse since terms quadratic in the displacement vanish mod \(D\). Averaging over \(v\) cancels the phase unless
\[
             -2h+\sum_i b_i A_i/z_i=0\pmod {2^{k-1}}.              \tag{3}
\]

Clear the odd denominators in (3) and form the product over all independent sign choices on the formal \(z_i\). Each factor before sign substitution is
\[
      -2h\prod_i z_i+\sum_i b_i A_i\prod_{t\ne i}z_t.
\]
The product is invariant under each sign flip and hence has integer coefficients in \(z_i^2\). Substitution of \(z_i^2=A_i(l+j_i)\) gives a polynomial \(P(l)\) of degree at most \(s2^{s-1}\le M\). Any surviving tuple in (3) forces \(2^{k-1}\mid P(l)\). Two bounds on the minimum coefficient valuation of \(P\) will be needed.

- For \(h\ne0\), the top term uses the first monomial in every factor; every other term has smaller total degree. After substitution its leading coefficient has valuation \(2^s(1+v_2(h))\), since all \(A_i\) are odd.
- For \(h=0\) and \(b_a\ne0\), specialize at \(l=-j_a\). Only the term omitting \(z_a\) survives in every factor. Consequently
  \[
     v_2(P(-j_a))=2^s v_2(b_a)+2^{s-1}\sum_{i\ne a}v_2(j_i-j_a).
  \]
  This finite valuation bounds the minimum coefficient valuation from above. Distinct **integer** shifts matter here; their differences need not be odd.

For completeness, if a nonzero integer polynomial of degree at most \(M\) has minimum coefficient valuation \(c\), and \(t>c\), the fraction of \(l\bmod D\) satisfying \(2^t\mid P(l)\) is at most \(M2^{-(t-c)/M}\) for \(t\le\log_2 D\). Factor over \(\overline{\mathbb Q}_2\). The maximum coefficient norm is multiplicative: after scaling each factor to have maximum coefficient norm one, their reductions are nonzero polynomials over a field and so have nonzero product. Thus \(c\) equals the leading valuation plus the sum of the negative root valuations with multiplicity. At integral \(l\) the nonintegral roots contribute precisely those same valuations. At least one remaining root must therefore be within valuation \((t-c)/M\) of \(l\) if \(2^t\mid P(l)\). Integers that close to the same root form at most one residue class mod \(2^{\lceil(t-c)/M\rceil}\). A constant nonzero polynomial with \(t>c\) has no such \(l\).

Take \(T=\lfloor k/(8\cdot2^J)\rfloor\) and \(k\ge8[2^J(1+J\log_2(J+1))+1]\). For \(h\ne0,\ v_2(h)<T\), or for \(h=0\) with some \(v_2(b_a)<T\), the displayed bounds give \(k-1-c\ge k/2\). Here \(v_2(0)=+\infty\). At most \(4^s\) tuples occur at each \(l\); the complete coefficient under either condition has magnitude at most
\[
                      4^s M D^{-1/(4M)} .                          \tag{4}
\]

Use ordinary discrete intervals \(I\subset\mathbb Z/D\), with normalized coefficients. Their Fourier norm is at most \(2+\log D\) by the geometric-series bound. Moreover \(\sum_{b\ne0,\ 2^T\mid b}|\widehat{\mathbf1_I}(b)|\le 2^{-T}(1+\log D)\): sum \(1/(2D\|b/D\|)\) just over those multiples, taking both signs. Thus for any box \(Q=\prod_i I_i\),
\[
 \begin{aligned}
 |\mu_h(Q)|&\le E &&(h\ne0,\ v_2(h)<T),\\
 \left|\mu_0(Q)-\mu_0(1)\frac{\prod_i |I_i|}{D^s}\right|&\le E,\\[-3pt]
 E&=O_J\big((1+\log D)^J D^{-\rho}\big).
 \end{aligned}                                                       \tag{5}
\]
In the second line the volume fraction denotes the number of grid points in the box divided by \(D^s\). For the first line apply (4) to every term in the interval expansions. For the second, retain their joint zero term; use (4) whenever some frequency has valuation below \(T\). In the remaining nonconstant terms at least one coordinate is a nonzero multiple of \(2^T\), so its interval pays the last Fourier-norm bound, and the complete coefficient is at most \(4^s/8\). The factor from flooring \(T\) is at most two. If \(s=0\) the contribution is independent of \(l\) on its residue class and vanishes for \(v_2(h)<T\).

## From boxes to a threshold

Fix one of the product boxes on which the \(f_i\)'s are monotone. There are \(O_{r,B/\sqrt N}(1)\) such boxes, uniformly in \(u,N\), since \(H/D=O_{r,B/\sqrt N}(1)\). Reverse any decreasing coordinate. The superlevel set of the sum is now increasing in every coordinate. Cut each side into at most \(R\) integer intervals of length at most \(\lceil D/R\rceil\), \(1\le R\le D\). At most \(s R^{s-1}\) cells are mixed, meaning they contain both answers: each diagonal chain in direction \((1,\ldots,1)\) meets at most one, since the entire next cell dominates the entire current cell. Every chain starts on a lower face. The completely positive cells along the last axis combine into a single interval for each fixed tuple of the other bins. This covers them by at most \(R^{s-1}\) boxes. The same statements hold for a weak inequality.

The contribution from those complete boxes is at most \(R^{s-1}E\). Bound the absolute contribution from mixed cells by \(\mu_0\) using (5). Their total mass is \(O_s(R^{-1}+R^{s-1}E)\), since \(\mu_0(1)\le4^s\) and each cell occupies at most \((2/R)^s\) of the discrete cube. Choosing \(R\) of order \(E^{-1/s}\) for sufficiently large \(D\) gives \(O_s(E^{1/s})\), at most \(O_J(E^{1/J})\) once \(E\le1\). Strict and weak indicators together also give the stated tie-zero sign. Restore the exact representative weights \(4^{-s}\), sum the eight possible classes and integrate \(u\). The discrete conversion costs at most \(\pi/2\). This proves (1) for \(v_2(h)<T\).

Finally, the weight at each site is fixed independently of the start. It enters and leaves the interval once per cycle. There are at most \(2H\) candidate sites even for the two-arm law. The total variation of the discrete bounded threshold response is at most \(8H\), including ties and coincident sites. Summation by parts gives
\[
 |\widehat g(h)|\le\frac{8H}{N|1-e(h/N)|}\le\frac{2H}{|h|}
 \quad (0<|h|\le N/2).
\]
At a proper-factor frequency \(h=\ell j\) with \(\ell=p\) or \(q\), \(H/\ell=O_r(1)\) and \(2^{v_2(h)}\le|j|\). For \(v_2(h)\ge T\), variation gives \(O_r(2^{-T})\), which also satisfies (1). Small \(D\) can be included by adjusting the fixed-parameter constant. The degree bound, the stationary cutoff, and the number of monotone pieces all depend on the fixed order. The result concerns this scalar threshold and does not price a different joint reading.
