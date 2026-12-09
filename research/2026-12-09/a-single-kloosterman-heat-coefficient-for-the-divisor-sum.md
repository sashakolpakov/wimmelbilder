# A single Kloosterman heat coefficient for the divisor sum

Let \(N\ge2\) be an integer, \(L=\lceil\log_2(2N)\rceil\), and set
\[
 m=L+\lceil\log_2(L+1)\rceil+9,\quad q=2^m,\quad H=qm,
 \qquad u=\log(2)/H,\qquad t=4\pi^2/(q^2u).
\]
Here and below \(\log\) denotes the natural logarithm. Write \(e_q(z)=\exp(2\pi i z/q)\),
\(\sigma(n)=\sum_{x\mid n}x\), and
\(\mathrm{Kl}_q(v,n)=\sum_{a\bmod q}^{*}e_q(va+n\bar a)\), where the star selects units and the bar denotes inversion. The real number
\[
 S_q(N)=\sum_{n\ge1}\sigma(n)\mathrm{Kl}_q(N,n)2^{-n/H}
\]
determines \(\sigma(N)\) from a single approximation of absolute error at most \(H m=qm^2\). For fixed \(L\), all inputs use the same table. Its entries at odd \(a\) are \(\sum_{n\ge1}\sigma(n)e_q(n\bar a)2^{-n/H}\), with zero entries at even \(a\). With the positive Fourier sign and no normalization, \(S_q(N)\) is its coefficient at \(N\). Below we give a deterministic \(O(\sqrt q)\operatorname{poly}(L,b+1)\) bit baseline for absolute error \(2^{-b}\), \(b\ge0\).

## Exact identity and rounding

For an odd \(a\bmod q\), the weight-two Eisenstein transformation at inverse temperature \(t\) reads
\[
 \sum_{n\ge1}\sigma(n)e_q(an)e^{-tn}
 =\frac1{24}+\frac{\zeta(2)}{q^2t^2}-\frac1{2t}
 -\frac{4\pi^2}{q^2t^2}\sum_{n\ge1}\sigma(n)e_q(-\bar a n)e^{-un}.
\]
Multiply by \(e_q(-Na)\) and sum over units. Each elementary term disappears since the Ramanujan sum \(c_q(N)=0\) for \(0<N<q/2\). Simultaneous negation of the two arguments preserves the Kloosterman sum. On the left, \(c_q(n-N)\) is zero unless \(n=N+jq/2\), in which case it is \((q/2)(-1)^j\). Positive \(n\) require \(j\ge0\). Consequently
\[
 -\frac{(\log 2)^2e^{tN}}{2\pi^2qm^2} S_q(N)
 =\sum_{j\ge0}(-1)^j\sigma(N+jq/2)e^{-tjq/2}.                 \tag{1}
\]
The same cancellation applies for even \(N\) in this range. Both series before and after the finite projection converge absolutely. [Reduced-cusp transformation](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Dyadic conductor projection](one-dyadic-residue-of-broad-divisor-resolvents.md#projecting-before-the-bessel-sum)

Indeed \(q/N\ge1024(L+1)\ge64m\), including \(L=2\), so \(tN\le4\pi^2/(64\log2)<1\). Put \(z=e^{-tq/2}=q^{-2\pi^2/(\log2)^2}\le q^{-40}\). For \(j\ge1\), \(N+jq/2\le jq\), so the absolute alias tail is at most \(q^2z(1+z)/(1-z)^3<1/16\). The magnitude of the multiplier on the left of (1) is less than \(1/(12qm^2)\). Thus raw error \(qm^2\), followed by error at most \(1/16\) in the scaled multiplication, leaves the rounded integer equal to \(\sigma(N)\). Computing the multiplier to enough precision costs polynomially many bit operations in \(L\) since (1), \(e^{tN}\ge1\), and \(\sigma(N)\le N^2\) give \(|S_q(N)|=O(qm^2(N^2+1))\). The coarsely rounded raw reading itself fits in \(O(L+\log m)\) bits.

Conversely, (1) also gives an evaluator from divisor sums at the explicit integers \(N+jq/2\). After \(0\le j\le J_0\) the unscaled alias tail is at most \(4q^2(J_0+1)^2 q^{-40(J_0+1)}\), and dividing by the multiplier costs \(O(qm^2)\) in absolute error. Hence \(J_0=O(1+b/m)\) with a sufficiently large constant suffices for absolute error \(2^{-b}\) in \(S_q(N)\). This route pays for its own divisor-sum evaluations. The direct bound below uses the original Kloosterman series.

## A direct evaluation cost

For \(P=b+16\lceil\log_2(2Hq)\rceil+32\) and \(T=2HP\), keep the disjoint dyadic rectangles \([X,2X)\times[Y,2Y)\) in positive integers with \(XY\le T\), expanding \(n=xy\) with divisor mark \(x\). Every discarded word has \(xy>T\), and every retained word has \(xy<4T\). Using \(|\mathrm{Kl}_q|\le q\), the omitted absolute contribution is at most
\[
 q2^{-T/(2H)}\sum_{n\ge1}n^2 2^{-n/(2H)}
 \le 1000q H^3 2^{-P}<2^{-b-3}.
\]
There are \(O(\log^2(2T))\) rectangles.

Put \(J=2^{\lceil m/2\rceil}, R=q/J\). In a rectangle write \(x=2^v x'\) with \(x'\) odd, keeping its actual integer range. In the Kloosterman sum substitute \(a=x' a'\), then write \(a'=w+J l\), \(w\) odd modulo \(J\), \(0\le l<R\). Since \(q\mid J^2\), inversion expands to \(\bar w-Jl\bar w^2\pmod q\), for \(\bar w\) the inverse of the chosen representative modulo \(q\). Summing over \(l\) gives
\[
 \mathrm{Kl}_q(N,xy)
 =R\sum_{w\bmod J}^{*}
 {\bf1}_{\,2^v y\equiv N x'w^2\ (R)}
 e_q(N x'w+2^v y\bar w).                                      \tag{2}
\]
This proof retains all valuations \(0\le v\le\log_2(4T)\), including even inputs. Each fixed \(w,v\) leaves an affine lattice in a rectangle. Handle \(x'\) odd and the displayed linear congruence by integer linear congruence elimination, returning empty or an integer parametrization in two coordinates. In those coordinates the box becomes a rational polygon and the phase is rational linear.

On the retained rectangles \(0\le uxy<8P\log 2\). Approximate \(e^{-uxy}\) there by a polynomial in \(xy\) with rational coefficients and uniform error at most \(2^{-b-6}/[q(4T+1)^3]\). Taylor expansion at zero has remainder at most \((8P)^{D+1}/(D+1)!\) through degree \(D\). A sufficiently large constant times \(P+b+\log(2qT)\) suffices. Approximate \(u\) first by a positive dyadic rational with error below that tolerance divided by \(16T\), and use half the tolerance for each error. The degree and expanded coefficient bit lengths after lattice substitution are polynomial in \(L+b+1\). Multiplication by the mark \(x\), at most \((4T+1)^2\) physical sites, and the sum of phase multiplicities at each site, bounded by \(RJ=q\), are covered by that precision. Sum each resulting marked linear character by the fixed-dimensional rational-polygon algorithm. Allocate total absolute numerical error \(2^{-b-3}\) across the \(O(J\log^3(2T))\) calls, accounting also for the external \(R\). The bit lengths of all guards and of the affine parametrizations are polynomial in \(L+b+1\). This proves the stated baseline without constructing the full Fourier table. [Polynomial-marked phase terminal](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md#numerical-degree-polynomial-marks-on-a-quadratic-character)

For odd \(N\), a literal prefix in \(n\) has a different cost. Using the original unit variable in the stationary calculation leading to (2), the root condition is \(Nw^2\equiv n\pmod R\). Each odd target has at most four square roots modulo \(R\), with at most \(J/R\le2\) lifts each; an even target has none. Thus \(|\mathrm{Kl}_q(N,n)|\le8\sqrt q\). The first \(M\) terms have magnitude \(O(\sqrt q M^2)\), using \(\sum_{n\le M}\sigma(n)=\sum_{y\le M}\sum_{x\le M/y}x=O(M^2)\). Equation (1) gives \(|S_q(N)|\gg Nqm^2\), so attaining the stated raw error with that prefix requires \(M=\Omega(\sqrt N\,q^{1/4}m)=\Omega(q^{3/4}\sqrt m)\) since \(q=\Theta(Nm)\). This bound concerns direct truncation before any tail correction or joint summation.
