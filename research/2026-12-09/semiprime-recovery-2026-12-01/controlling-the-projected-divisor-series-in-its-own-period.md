# A stationary-term control for the projected divisor series

Let \(N=pq\) with distinct primes \(p<q<2p\), and let \(3\le\ell\le L=\lceil D\log(2N)\rceil\) be prime, with fixed \(D\ge1\). All estimates are for sufficiently large \(N\). Fix a nonzero frequency \(g\bmod\ell\). Write \(e(t)=\exp(2\pi i t)\), \(\tau=\alpha+i/N\), and take the normalized discrete Fourier transform in the labels \(v\bmod\ell\), with multiplier \(e(-gv/\ell)\). Use
\[
 L^+(v,\tau)=\sum_{m,j\ge1}j\cos(2\pi jv/\ell)e(mj\tau),
 \qquad L^\circ(v,\tau)=\sum_{m,j\ge2}j\cos(2\pi jv/\ell)e(mj\tau).
\]
For a reduced center \(a/c\), its height at \(\alpha\) is \(Y_{a/c}=1/(N|c\tau-a|^2)\). Let \(\mathcal C\) be the set where every such height is at most \(Y_*=1024 L\log(2N)\), using integer translates of the centers. Equivalently, a center with \(c<\sqrt{N/Y_*}\) removes the interval \(\alpha=a/c+h/N\) with \(|h|<\sqrt{N/(c^2Y_*)-1}\). Boundaries have measure zero. This height cutoff has variable interval widths. [Earlier fixed-width arc estimate](where-the-factor-cosines-survive-on-small-grids.md)

The target here is the real integral over \(\mathcal C\) of \(e^{2\pi}e(-N\alpha)\widehat L^\circ_g(\tau)/\sqrt N\). The following control can be evaluated at each phase, and its integral estimated to additive error \(\rho\) in expected work polynomial in \(\log N,\rho^{-1}\) at fixed confidence. After subtraction, a uniform phase on the whole circle, with weight zero outside \(\mathcal C\), has second moment \(O_D(N)\). For the threshold two used below its real variance is also \(\Omega(N)\). This prices one numerical integration method. The cost of obtaining the integral to constant accuracy at quarter scale remains open.

## Projection and change of period

Put \(s=\ell\tau\), \(B_2(x)=x^2-x+1/6\) on \(0\le x<1\), extended periodically, and define
\[
 E_g(s)=\sum_{(m,n)\ne(0,0)}\frac{\cos(2\pi gn/\ell)}{(ms-n)^2}.
\]
Initially sum over \(n\in\mathbb Z\) inside each row \(m\). Summing the positive \(j\)-series at fixed \(m\ge1\) gives half the two terms \(P(e(m\tau\pm v/\ell))\), where \(P(x)=x/(1-x)^2\). Since \(P(e(w))=-(4\pi^2)^{-1}\sum_{u\in\mathbb Z}(w-u)^{-2}\), projection replaces each pair by \(-\ell/(4\pi^2)\sum_n\cos(2\pi gn/\ell)/(ms-n)^2\). The rows with opposite \(m\) are equal. The row \(m=0\) in \(E_g\) is \(2\pi^2 B_2(\{g/\ell\})\), by the Fourier series of \(B_2\). Thus
\[
 \widehat L^+_g(\tau)=-\frac{\ell}{8\pi^2}
 \big[E_g(s)-2\pi^2 B_2(\{g/\ell\})\big].                         \tag{1}
\]
The added constant in (1) accounts for the missing row.

For modular changes of variables it suffices to treat the two exponential twists in the cosine separately. Each is a nontrivial character on \(\mathbb Z^2/\ell\mathbb Z^2\), also after any unimodular change. Group into \(\ell\times\ell\) blocks. The numerator sums to zero in each block. At distance \(R\gg_{s,\ell}1\) from the origin, subtracting the denominator function's value at the block corner bounds the block sum by \(O_{s,\ell}(R^{-3})\). The grouped series converges absolutely. To see agreement with the row ordering, take whole blocks of rows, complete the horizontal blocks, then let the number of rows tend to infinity. An incomplete group of at most \(\ell\) remote rows costs \(O_{s,\ell}(1/R)\) by the absolute sum along those rows. Squares and their unimodular images also give this limit, since their incomplete boundary blocks cost \(O_{s,\ell}(1/R)\). This justifies the change of period for a weight-two series without assuming absolute convergence of the individual summands.

Take a reduced chart \(s'=(As+B)/J\), \(J=c's-a'\), \(-Aa'-Bc'=1\). Its height is \(Y'=\ell/(N|J|^2)\ge\sqrt3/2\). The change \((u s'-v)J=(uA-vc')s+(uB+va')\) transforms \(E_g(s)\) into \(J^{-2}\) times a series with denominator \((us'-v)^2\) and numerator \(\cos(2\pi(\xi u+\beta v))\), where \(\xi=gB/\ell\), \(\beta=ga'/\ell\). The \(u=0\) row is \(2\pi^2 B_2(\{\beta\})\). For the remaining rows the absolute value **after summing along each row** is bounded in total by
\[
 4\pi^2\sum_{k\in\mathbb Z,\ k+\beta\ne0}
        \frac{|k+\beta|}{\exp(2\pi Y'|k+\beta|)-1}\ \ll\ 1/Y'.           \tag{2}
\]
Indeed, Poisson summation in \(v\) at a nonzero row evaluates the Fourier transform of \((us'-v)^{-2}\). At a frequency \(t\ne0\) its magnitude is \(4\pi^2 |t|e^{-2\pi |u|Y'|t|}\) on the half-line selected by the pole and zero on the opposite half-line. Thus only one sign of \(u\) contributes for each frequency of either exponential twist. The frequency zero has integral zero by the antiderivative, including when \(\beta\) is integral. Summing the geometric series gives (2). The term nearest zero is at most \(1/(2\pi Y')\), and the terms of distance at least \(1/2\) give \(O(1/Y')\) uniformly for \(Y'\ge\sqrt3/2\).

Subtract the \(u=0\) term in (1)'s transformed series whenever \(Y'\ge2\), with its full multiplier \(-\ell J^{-2}/4\) times \(B_2(\{ga'/\ell\})\). There is at most one such center because heights of distinct primitive centers in the same variable have product at most the reciprocal square of their nonzero integer determinant. A chart this high therefore has maximal height. When the reduced height is below two the stationary row is bounded. Since \(\ell |J|^{-2}/\sqrt N=\sqrt N Y'\), (2) bounds the normalized positive-index residual pointwise by \(O(\sqrt N)\), including the original constant from (1).

## Paying for the subtracted integral

In the physical variable a native center has one of two forms. If \(\ell\mid c\), then \(c'=c/\ell, a'=a, Y'=\ell Y_{a/c}\). Otherwise \(c'=c, a'=\ell a, Y'=Y_{a/c}/\ell\). Increasing the physical numerator by \(c\) increases the native numerator by \(\ell c'\), as required for a unit translation of \(\alpha\). At native height at least two the physical height is at least \(2/\ell\), so every other physical cusp has height at most \(\ell/2<Y_*\). Membership in \(\mathcal C\) on this interval reduces to \(Y_{a/c}\le Y_*\).

Write \(y_c=2/\ell\) for \(\ell\mid c\) and \(y_c=2\ell\) otherwise, and \(H_y(c)=\sqrt{\max(N/(c^2 y)-1,0)}\). On putting \(h=N(\alpha-a/c)\), the stationary integral to add back is the real part of
\[
 -\frac{e^{2\pi}\sqrt N}{4}\sum_{c\le\sqrt{N\ell/2}}\frac{W_c}{c^2}
  \int_{H_{Y_*}(c)\le |h|\le H_{y_c}(c)}\frac{e(-h)}{(h+i)^2}\,dh.     \tag{3}
\]
A zero-length interval contributes zero. When its interval has positive length and \(\ell\nmid c\), one has \(c\le\sqrt{N/(2\ell)}<p\), and \(W_c=\mu(c)/(6\ell)\). For \(c=\ell d\), \(d\le\sqrt{N/(2\ell)}<p\), so \(N\) is a unit modulo \(c\). The numerator sum is zero if \(\ell\mid d\), by translating \(a\) by \(c/\ell\). Otherwise CRT gives
\[
 W_{\ell d}=\ell\mu(d)\sum_{x\bmod\ell}^{*}e(-N\bar d x/\ell)
                         B_2(\{gx/\ell\}),                                  \tag{4}
\]
where \(d\bar d\equiv1\pmod\ell\). For a physical denominator divisible by \(\ell\), the stationary weight at \(a/c\) is \(\ell B_2(\{ga/\ell\})\). For the other denominators it is \(1/(6\ell)\). Both numerator sums include the multiplier \(e(-Na/c)\). In particular \(|W_c|\ll\ell^2\).

The integral in (3) is \(O((1+H_{Y_*}(c))^{-2})\). To obtain the decay, integrate the unit-frequency exponential by parts once on each nonempty component when the lower endpoint exceeds one. The upper bound on the absolute value of each complete summand, with its prefactor, is consequently \(O(\ell^2Y_*/\sqrt N)\), including small \(c\). Draw \(c\) uniformly with its factorization up to \(\lfloor\sqrt{N\ell/2}\rfloor\) and multiply by this range length. The draw is bounded by \(O(\ell^{5/2}Y_*)\), and (4) uses only \(O(\ell)\) terms. Group means and a median give the stated estimation cost, with an extra factor logarithmic in inverse failure probability. [Kalai's uniform factored-integer generator](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

To evaluate the long \(h\)-interval in (3) to absolute error \(2^{-b}\) split at \(|h|=10(b+2)\). Outside the split, integrate by parts \(b+2\) times and evaluate the endpoint terms. The integral of the absolute derivative of order \(r\) on a tail beginning at \(H\ge1\) is at most \(r!H^{-r-1}\), before multiplying by \((2\pi)^{-r}\). On the bounded part, use Taylor integration on panels of length at most \(1/4\) with \(O(b+\log(2+b))\) terms. The nearest pole is at distance at least one from a real center. Approximate endpoints and elementary functions with guard bits. Taking \(b=O(\log N+\log(2/\rho))\) with a sufficiently large constant absorbs all polynomial multipliers and biases. Deterministic Gauss reduction evaluates the pointwise control. The underlying series values also have polynomial bit cost at this accuracy. [Series evaluation](elliptic-addresses-for-the-two-factor-cosines.md)

## Returning to the trimmed series

For the removed \(m=1\) terms put \(d(\alpha)=\operatorname{dist}(\alpha,\ell^{-1}\mathbb Z)\). On \(\mathcal C\), \(d(\alpha)\gg1/(\ell\sqrt{NY_*})\) for large \(N\), by the height bound at the nearest grid center (whose reduced denominator is at most \(\ell\)). Summing squared reciprocal distances on the grid bounds the magnitude of the normalized projected \(m=1\) terms by \(O((d(\alpha)^{-2}+\ell^2)/(\ell\sqrt N))\). Their integrated square on \(\mathcal C\) is
\[
 O(\sqrt N\,\ell^2 Y_*^{3/2}+\ell^2/N)=o_D(N),
\]
by integrating \(d^{-4}\) in the \(\ell\) cells beyond the stated minimum distance. For the \(j=1\) row the whole-circle normalized square integral is \(O(1)\) by its damped geometric series and Parseval. The overlap \(m=j=1\) is bounded before normalization. This proves the \(O_D(N)\) residual second moment for \(L^\circ\). Uniform phase sampling takes \(O_D(N/\rho^2)\) draws for constant confidence at absolute error \(\rho\), in addition to (3). For a finite version use uniform dyadic midpoints. The height boundaries have \(O(N\ell)\) endpoints, and the summands, their phase derivatives between boundaries, and the corresponding squared integrands have polynomial bounds in \(N\) from radial damping and the displayed rational formulas. A mesh of \(O(\log N+\log(2/\rho))\) bits with sufficiently large constant therefore controls both quadrature biases. Plane lattice reduction tests the two height conditions. If rounding the logarithmic height cutoff leaves a comparison ambiguous, either decision suffices within the bias bound because the square-root endpoint formula moves the boundaries by at most a polynomial in \(N\) times the square root of the cutoff error.

One can sum several stationary rays at a phase. For example lower the native threshold from two to \(3/4\) and subtract **every** primitive center above that threshold. Replace 2 by \(3/4\) in the two definitions of \(y_c\) and the denominator cutoff. The intervals can overlap, and linearity counts their contributions with multiplicity in (3). Every extra ray has height between \(3/4\) and two and costs \(O(\sqrt N)\) pointwise after normalization. To bound the count, observe that their lattice vectors \(c's-a'\) lie in a disk of radius \(R=\sqrt{\Im(s)/(3/4)}\). If two independent vectors lie in it, the shortest vector has length at least \(\Im(s)/R\) by the determinant bound, so packing bounds the count by an absolute constant. Otherwise only a primitive pair of opposite signs occurs. A reduced plane basis lists these vectors in polynomial bit time (in the collinear case only the shortest primitive pair needs testing). The physical coprimality used in (3) still holds since \(\sqrt{N/((3/4)\ell)}<p\) for \(\ell\ge3\). The second-moment upper bound persists.

## A lower bound for threshold two

Take \(d_0=\sqrt{N/(1.90\ell(1+100.5^2))}\), and integers \(0.997d_0\le d\le1.003d_0\) coprime to \(\ell\). Use reduced centers \(a/(\ell d)\) and \(100\le h\le101\). Here \(1.85<Y'=N/(\ell d^2(1+h^2))<1.96\). This native chart is the unique chart above one, so no stationary ray is subtracted. The physical height is \(Y'/\ell\), and competitors have height at most \(\ell/Y'<Y_*\), so the entire interval is in \(\mathcal C\). The intervals are disjoint by native uniqueness (or by the spacing of the native rational centers).

Restrict \(\{ga/\ell\}\in[1/3,2/3]\) and \(\{a/d\}\in[1/10,9/10]\). A fixed positive fraction of the units modulo \(\ell\) meets the first restriction. For the second, inclusion–exclusion counts \(0.8\varphi(d)+O(2^{\omega(d)})\gg\varphi(d)\) units for large \(d\). CRT combines them independently. There are \(\gg N\) centers. Indeed, uniformly in prime \(\ell\), summing \(\varphi(j)=j\sum_{k\mid j}\mu(k)/k\) gives \(\sum_{j\le x,(j,\ell)=1}\varphi(j)=(3/\pi^2)(\ell/(\ell+1))x^2+O(x\log(2x))\). Take the difference at the endpoints of the fixed relative band and multiply by \(\gg\ell\).

In this chart the stationary term of the transformed \(E_g\) has magnitude at least \(\pi^2/9\). Its nonstationary error in (2) is less than \(0.4\). Indeed, the two nearest frequency distances are at least \(1/3,1/2\). Bound the rest by two copies at every positive integer distance using monotonicity of \(x/(e^{2\pi Y'x}-1)\). The resulting sum before multiplication by \(4\pi^2\) is less than \(1/100\) at \(Y'=1.85\). The original constant in (1) costs \(O(\ell/\sqrt N)\). The second residue restriction keeps the distance to every physical grid pole at least \(1/(10\ell)-101/N\), so the normalized axis errors are \(O(\ell^2/\sqrt N)\) on these intervals.

The phase of the stationary contribution, apart from a constant rotation and sign, is that of \(e(-h)/(h+i)^2\). Its argument has derivative \(-2\pi+2/(1+h^2)\). Throughout the unit interval there are subintervals of uniformly positive total lengths on which the real projection is respectively at least \(0.8\) and at most \(-0.8\) of its magnitude. Since \(0.8\pi^2/9>0.4\) and the common normalized weight is proportional to \(\sqrt N Y'\), the real residual exceeds \(c_1\sqrt N\) on one such set and is below \(-c_1\sqrt N\) on the other, for an absolute \(c_1>0\) and large \(N\). Summing the lengths \(dh/N\) over the centers gives positive measure for each sign. This proves the matching variance lower bound. It also gives variance \(\gg N\) for an ordinary pointwise importance estimator \(G/\pi\) of this same real residual \(G\), since its variance is at least \(4(\int G_+)(\int G_-)\). These conclusions concern the specified threshold and sampling rule. The multi-ray variant above has only the stated upper bound.
