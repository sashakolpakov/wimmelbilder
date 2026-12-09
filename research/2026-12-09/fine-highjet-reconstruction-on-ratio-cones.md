# Fine high-jet reconstruction on a written ratio cone

A homogeneous ratio cone permits smaller acquired derivative orders and hence a smaller **numerical** outer quadrature inventory. This is a restricted positive sum operation. It does not supply a cover of all factor ratios at quarter cost.

Let \(N\ge4\) be an integer, \(L=\operatorname{bitlen}(N)\), and let \(E\ge N\) be a binary integer. The requested relative accuracy is \(2^{-b}\), with integer \(b\ge1\). Let \(0<r\le1\) be a supplied rational number. Use the full proper cap with the additional symmetric homogeneous guard
\[
 \Omega_r=\{(x,y)\in\mathbb Z^2:2\le x,y<N,\ xy\ge N,
                   |x-y|\le r(x+y)\}.
\]
Write \(s=x+y,d=x-y\), and
\[
 G_r(t)=\sum_{\Omega_r}(4N)^E(s^2-td^2)^{-E},\qquad t\le1.
\]
The case \(r=0\) is the separately paid diagonal sum. All work below charges the written rational guard. There are no unlocated intervals or hidden factor-dependent selectors.

## Fine point values with the smaller order

For any positive integer \(j\) with
\[
                           j/E\ge t r^2,                    \tag{1}
\]
the sum \(G_r^{(j)}(t)\) has a deterministic relative \(2^{-b}\) evaluator polynomial in \(b,L,\log(E+1),\log(j+1)\) and the rational encodings of \(r,t\). In particular, taking
\[
                        m=\max(1,\lceil E r^2\rceil)         \tag{2}
\]
permits every query \(G_r^{(m)}(1-\delta)\), \(\delta>0\), and satisfies \(1\le m\le E\).

Here is the precise transfer from the [fine full-cap high-jet source](fine-relative-high-symmetric-jets-on-the-full-product-cap.md). On \(x<y\), put \(d=y-x>0\), \(u=s/d\), and
\[
 h=\bigl[d^{2j}(s^2-td^2)^{-E-j}\bigr]^{-1/(2E)}
   =d\,(u^2-t)^{(E+j)/(2E)}.
\]
The ratio guard gives \(u\ge1/r\). The perspective is convex there because the sign of its second derivative is the sign of \((j/E)u^2-t\), nonnegative by (1). Replace the proxy polygon in that source by
\[
             2\le x,\quad x+1\le y\le N-1,\quad y-x\le r(x+y).
\]
Its convex proxy levels and the product cap retain paid integer support operations. Keep the legal part of row \(x=2\) separately, exactly as in that source. The contraction about a real optimizer preserves the ratio cone by convexity. The radial scaling in the small real/integer optimum-gap case preserves it by homogeneity. Thus its same dichotomy gives either a constant number of reduced-lattice lines or \(O(1+\sqrt{NT/E})\) ordinary rows, where \(T=O(b+L)\). Each section is summed by the existing fine one-dimensional binary-power evaluator. Since \(E\ge N\), the inventory remains polynomial. This argument adds a written guard to that proof; it assumes no new support oracle. Empty off-diagonal support returns zero, and the opposite orientation is obtained by symmetry.

## Positive reconstruction

For any integer \(m\ge1\), the off-diagonal part satisfies
\[
 G_{r,\mathrm{off}}(1)
   =\frac1{\Gamma(m)}\int_0^\infty
                  \delta^{m-1}G_r^{(m)}(1-\delta)\,d\delta.  \tag{3}
\]
For one word set \(v=4xy/d^2\) and \(W=(N/(xy))^E\). Its contribution after \(\delta=vu\) is \(W\) times the beta-prime probability density with shapes \((m,E)\). This is the [positive high-derivative reconstruction](semiprime-recovery-2026-12-01/high-symmetric-jets-and-endpoint-reconstruction.md), now using the cone's smaller admissible order.

Set \(\delta=(m/E)e^z\). The density with respect to \(z\) becomes the positive mixture
\[
 \Phi(z)=\frac{\delta^m}{\Gamma(m)}G_r^{(m)}(1-\delta)
        =\sum_{\Omega_r,\ d\ne0}W\,k_{m,E}(z-\log v),       \tag{4}
\]
where
\[
 k_{m,E}(a)=\frac1{B(m,E)}
       \frac{[(m/E)e^a]^m}{[1+(m/E)e^a]^{m+E}}.
\]
Each kernel has integral one and its mode at zero. All centers \(\log v\) lie in \([-L,2L+2]\), since \(4/N\le v\le4N^2\). Positive mixture coefficients and their locations need not be enumerated.

## Fine strip quadrature and its actual cost

For \(|\theta|<\pi/2\), \(c=\cos\theta\), the inequality
\(|1+q e^{i\theta}|\ge1+cq\) and a beta integral imply
\[
        \int_{\mathbb R}|k_{m,E}(a+i\theta)|\,da
                                  \le c^{-m}.              \tag{5}
\]
This bound depends on the smaller shape \(m\), not on numerical \(E\). Put \(H=\lceil\sqrt m\rceil\) and \(\theta=1/H\). Since \(-\log\cos u\le u^2\) for \(0\le u\le1\), the right side of (5) is at most \(e\).

There are also uniform real tails after this centering. If \(U\) is beta-prime \((m,E)\) and \(Z=\log((E/m)U)\), then
\[
                      \mathbb E e^{Z/2}\le2,
                 \qquad\mathbb E e^{-Z/2}\le2.              \tag{6}
\]
For \(E\ge2\), Jensen's inequality and \(\mathbb E U=m/(E-1)\) bound the first expectation by \(\sqrt{E/(E-1)}\le\sqrt2\). For \(m\ge2\), use \(\mathbb E U^{-1}=E/(m-1)\) for the second. When \(m=1\), the second expectation equals
\(E^{-1/2}\Gamma(1/2)\Gamma(E+1/2)/\Gamma(E)\le\sqrt\pi\), by Jensen for a gamma random variable of mean \(E\). The sole remaining case \(E=m=1\) has both expectations \(\pi/2\). These prove (6) for all \(1\le m\le E\). Therefore the two tail masses outside distance \(B\) sum to at most \(4e^{-B/2}\). The kernels are increasing to zero and decreasing thereafter, so omitted grid tails are bounded by the corresponding tail integrals with cutoff decreased by one mesh step.

Use the rational mesh
\[
                      h=\frac1{H(b+10)},\qquad B=2b+40,
\]
and retain all nodes \(z=kh\) in \([-L-B,2L+2+B]\). Contour shifting by \(\pm1/H\) and periodization, exactly as in [fine asymmetric beta quadrature](semiprime-recovery-2026-12-01/fine-asymmetric-beta-quadrature.md), bound the infinite-grid relative error by
\[
                    \frac{2e}{e^{2\pi(b+10)}-1}.
\]
The omitted positive tails have relative mass at most \(4e^{-(B-h)/2}\). Together these are smaller than \(2^{-b-10}\). Consequently the number of finely evaluated integrand calls is
\[
                 O\bigl(\sqrt m\,(L+b+1)(b+1)\bigr).        \tag{7}
\]
The factor \(\sqrt m\) is numerical and is explicitly charged.

The ideal \(\delta=(m/E)e^z\) is replaced by a positive rational whose logarithm differs by at most \(2^{-q}/(16E)\), where \(q=b+O(\log(K+1))\) and \(K\) is the inventory in (7). The logarithmic derivative of each integrand kernel lies in \([-E,m]\), hence has magnitude at most \(E\). This perturbation therefore incurs only \(O(2^{-q})\) relative error. Node encodings have polynomial length in \(L,b,\log E,\log m\), and every resulting \(t=1-\delta\) is rational and satisfies (1). Query the fine point source with \(q+O(1)\) relative bits. Evaluate the positive prefactor \(\delta^m/\Gamma(m)\) by its logarithm with binary-exponent guard bits; no factorial or large power is expanded. Positive summation and \(O(\log K)\) guard bits complete a relative \(2^{-b}\) answer. All additional work is polynomial in the written data, \(b\), and the numerical inventory (7).

Finally add the diagonal sum
\(\sum_{\lceil\sqrt N\rceil\le x<N}(N/x^2)^E\), with the lower endpoint raised to two if needed, using the paid one-dimensional source. This proves fine relative evaluation of \(G_r(1)\) with cost polynomial in the input and the inventory (7).

## First derivative and coverage scope

Choosing \(m=\max(2,\lceil E r^2\rceil)\) also acquires
\[
 G'_r(1)=\frac1{\Gamma(m-1)}\int_0^\infty
                       \delta^{m-2}G_r^{(m)}(1-\delta)\,d\delta.
\]
Its positive word coefficients are \(EW/v\), and its conditional beta-prime shapes are \((m-1,E+1)\). The same proof with the smaller shape \(m-1\) gives the same inventory order. There is no new marked inner query, and the diagonal derivative is zero.

Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If \(r\) is a fixed positive constant, (2) still gives \(m=\Theta(E)\). The theorem therefore does not remove the numerical square-root inventory on broad balanced ratio ranges. If \(m=\exp(O(Q_N))\), it does price this specified cone at the quarter scale up to the other charged parameters. At the factor-isolating choice \(E\asymp N\log N\), such a narrow cone already forces a true pair to have \(|x-y|=O(\sqrt{Nm/E})\) when \(r\) is small. Elementary near-square searches cover that factor family at a comparable numerical scale. No new all-input coverage is inferred. Weighted-coordinate cones would require their own written guards, point-source transfer and paid coverage; this theorem does not select them.
