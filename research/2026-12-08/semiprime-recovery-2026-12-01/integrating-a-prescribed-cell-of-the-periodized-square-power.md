# Integrating a prescribed cell of the periodized square power

The actual power integral on a prescribed cell of the public \(N\)-grid can be computed with a cost polynomial in binary precision and linear in the number of table arms. The integral covers any rational subinterval of that cell. The whole-circle normalization satisfies a separate exact identity. [The periodized power and its center law](periodized-quadratic-power-and-fejer-sampling.md)

Let \(F=F_N\) be the unreduced signed quadratic table sum with \(0\le y<N\) and \(2^k\) arms. Write \(e(z)=\exp(2\pi i z)\) and
\[
 D_J(t)=J^{-1}\sum_{j=0}^{J-1} e(jt),\qquad
 \kappa_J(t)=J|D_J(t)|^2,\qquad
 \Psi_J(\xi)=F(\xi)D_J(N\xi).
\]
Here \(J\ge2\) is an integer and \(\kappa_J\) has integral one on \([-1/2,1/2)\). In cell \(a\), use \(\xi=(a+t)/N\bmod1\), with \(0\le a<N\) and \(t\in[-1/2,1/2)\). An interval \(I\) in this cell's \(t\)-coordinate has unnormalized power
\[
 \frac1{NJ}\int_I |F((a+t)/N)|^2\kappa_J(t)\,dt.                 \tag{1}
\]
This local change of coordinates also applies in the wrapping cell \(a=0\). Cell endpoints have zero measure.

Accuracy parameters can be specified as dyadic precision requests. For arbitrary rational accuracy parameters, include their written bit lengths in every bit-cost bound below.

## Public jitter integrals

Each interval mass of \(\kappa_J\) with rational endpoints can be computed to absolute error \(\epsilon\) in deterministic bit time polynomial in \(\log J,\log(1/\epsilon)\), and the endpoint bit lengths. Precision requests may be supplied as a number of binary places.

On the central interval \(|t|\le1/J\), put \(z=Jt\). The transformed density is
\[
 \kappa_J(t)\,dt
   =\left(\frac{\operatorname{sinc}z}{\operatorname{sinc}(z/J)}\right)^2 dz,
 \qquad \operatorname{sinc}z=\frac{\sin(\pi z)}{\pi z}.
\]
It is analytic and uniformly bounded on \(|z|\le3/2\) for \(J\ge2\), since the denominator is bounded away from zero on \(|z/J|\le3/4\). Its Taylor polynomial of degree \(O(\log(1/\epsilon))\) gives the requisite uniform accuracy on \(|z|\le1\) and is integrated directly.

Partition the positive side outside the central interval into dyadic intervals \([d,\min(2d,1/2)]\) with \(d=2^j/J\). Reflect them on the negative side. For a positive annulus with midpoint \(c\), write \(t=c+d x\), so \(|x|\le1/2\) and
\[
 \kappa_J(t)\,dt
 =\frac1{Jd}\frac{d^2}{\sin^2(\pi(c+d x))}
            \frac{1-\cos(2\pi J(c+d x))}{2}\,dx .
\]
The reciprocal sine factor is analytic and uniformly bounded on \(|x|\le3/4\). The real part of \(c+d x\) has distance at least \(d/4\) from every integer, and \(|\sin(\pi(u+iv))|^2=\sin^2(\pi u)+\sinh^2(\pi v)\). Use Taylor degree \(D=O(\log((1+\log J)/\epsilon))\) on each annulus. Its coefficients are computed by dividing the Taylor series for the scaled denominator, whose constant term is bounded below by an absolute constant. For the central interval use the removable value at zero for the corresponding division.

To integrate the Taylor polynomial against the cosine, integrate each monomial against \(e(Jd x)\). Integration by parts gives the two endpoint terms divided by \(2\pi i Jd\), minus the degree-\((h-1)\) integral multiplied by \(h/(2\pi i Jd)\) for a term of degree \(h\). Since \(Jd\ge1\), intermediate multipliers are bounded by \(O(D!)\). Polynomially many guard bits, including \(O(D\log(2D))\) for the recurrence and polynomial precision for the Taylor divisions, suffice. Summing \(O(1+\log J)\) clipped annuli gives the interval error. This procedure also integrates a polynomial times the kernel. Compose the polynomial with the affine map on each interval before computing the monomial integrals. Its degree, coefficient lengths, and a bound for its magnitude on the integration interval determine the extra Taylor accuracy and guard bits.

A rounded public jitter sample follows by inverse CDF. Use a uniform probability variate and locate its \(b\)-bit output interval by \(O(b+1)\) prefix comparisons. Approximate the prefix probabilities and the variate to absolute error \(c\delta 2^{-b}\) for a small absolute \(c\). The probability of being that close to any of the \(O(2^b)\) dyadic prefix thresholds is at most \(\delta\). This couples the output to the rounded jitter law in total variation at most \(\delta\), with bit work polynomial in \(b,\log J,\log(1/\delta)\).

## Actual power on a prescribed cell

For \(0<\epsilon\le1/2\) and \(J\ge100N^2/\epsilon\), there is a deterministic evaluation of (1) to additive error \(O(\epsilon/(NJ))\) in
\[
  2^k\operatorname{poly}(\log N,\log J,\log(1/\epsilon),
                           \text{endpoint bit lengths}).
\]
The bound is absolute on every cell, including those with zero center power.

Put \(r=1/(\epsilon J)\). Since \(\kappa_J(t)\le1/(4Jt^2)\) away from zero and \(|F|\le1\), discarding \(|t|>r\) loses at most \(\epsilon/2\) before the factor \(1/(NJ)\) in (1). On \(I\cap[-r,r]\) write \(t=r x\) and \(G_a(x)=F((a+rx)/N)\). The function \(G_a(x)\overline{G_a(\bar x)}\) is entire and bounded by an absolute constant on \(|x|\le2\). The coefficient one-norm of \(F\) is at most one, its nonnegative integer exponents are at most \(N^3\), and \(N^2r\le1/100\). By Cauchy's coefficient estimate, keeping degree \(O(\log(1/\epsilon))\) in the two Taylor series gives their product to error \(O(\epsilon)\) uniformly on \(|x|\le1\).

Use \(K=N-1\). The degree-\(h\) coefficient of one arm of \(G_a\), before the signed table average, is
\[
 \frac{(2\pi i r u_b K^2/N)^h}{h!N}
     \sum_{y=0}^{K}(y/K)^{2h}e(au_b y^2/N).
\]
At \(h=0\) the weight is one, also at \(y=0\). The weighted chirp has parameter \(j=2h\) in Hiary's theorem. Its error bound is \(A_1\nu^{\kappa_1}\eta\), with \(\nu=(j+1)\log(K/\eta)\). Taking the internal \(\eta\) a sufficiently small power of \(\epsilon/(2NK)\) makes the total coefficient error \(O(\epsilon)\) and keeps \(\nu\) polynomial in the written input lengths. The prefactor after averaging by \(N\) is bounded in magnitude by \((2\pi N^2r)^h/h!\). The polynomial coefficient one-norms are bounded by the Cauchy estimates. Multiplication and truncation therefore require only polynomially many guard bits. [Hiary, Theorem 1.1, printed page 860](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

Integrate the resulting polynomial in \(t/r\) against \(\kappa_J\) over the clipped interval by the previous algorithm. The affine substitutions have bounded coefficients on every annulus intersecting \([-r,r]\), since such an annulus has \(d\le r\). On the central interval, \(1/(Jr)=\epsilon\). Thus the transformed polynomial and all quadrature errors have polynomial bit accounting. A union over specified cells can use these evaluations separately, charging every cell intersected. A rational subinterval crossing a boundary is split there before integration.

## Exact whole-circle normalization

Write \(F(\xi)=\sum_n c_n e(n\xi)\) and \(C_\ell=\sum_{n-m=N\ell}c_n\overline{c_m}\). These coefficients vanish for \(|\ell|\ge N^2\). The triangular coefficients of \(\kappa_J\) give, for \(J\ge N^2\),
\[
 J\int_0^1|\Psi_J(\xi)|^2\,d\xi=A-\frac{B}{J},\qquad
 A=\sum_\ell C_\ell=\frac1N\sum_{a=0}^{N-1}|F(a/N)|^2,\qquad
 B=\sum_\ell|\ell|C_\ell .
\]
In particular \(|B|\le N^2\) by the coefficient one-norm bound. Exact integrals at two distinct widths recover \(A\) by this affine identity. Alternatively, \(A\in D^{-1}\mathbb Z\) for \(D=(2^kN)^2\). One value of the left side to error at most \(1/(8D)\) at \(J\ge8DN^2\) then recovers \(A\) by rounding.

On a good table selecting the proper squarefree conductor \(s\), the exact center law gives \(NA=\sum_{m\mid N,\ m=s h^2}\varphi(m)/m\). For squarefree \(N\), this is \(\varphi(s)/s\). Its reduced denominator divides \(s\) and exceeds one because the largest prime of \(s\) divides none of the numerator factors \(p-1\) for \(p\mid s\). Thus an exact global normalization at the indicated precision already exposes a proper factor on such inputs. [Exact center law](unreduced-square-peaks-and-resolving-band-power.md#exact-rational-centers)

The cell evaluator pays for the addresses it visits. The public jitter can be sampled independently, while sampling the power law also requires its biased center. The identity for the normalizer supplies neither a global integral at that precision nor an affordable method to select an unknown active cell.
