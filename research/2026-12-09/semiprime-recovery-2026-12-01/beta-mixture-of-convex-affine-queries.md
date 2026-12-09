# A beta mixture of acquired convex affine queries

The canonical two-reciprocal sum on a convex hyperbola cap is an explicit positive one-dimensional mixture of lattice sums that can already be evaluated and sampled. This note gives the mixture, its binary-order derivative interface, and a deterministic relative quadrature baseline with a **numerical** square-root dependence on the exponent. It does not supply an outer integrator with cost polynomial in the exponent's binary length.

Let \(N\ge4\), \(L=\lfloor\log_2N\rfloor+1\), and let \(E>F\ge0\) be integers written in binary. Let \(\Omega\) consist of the integer sites of a supplied rational polygon intersected with
\[
 2\le x\le y\le N-1,\qquad xy\ge N.
\]
The polygon may impose further interval or prefix-box restrictions. Its intersection with the positive hyperbola epigraph is convex. Fix \(v(x,y)=x\) or \(y\), and write
\[
 T=\sum_{\Omega}v^F(xy)^{-E},\quad
 \ell_t=tx+(1-t)y,\quad
 Z_F(t)=\sum_{\Omega}v^F\ell_t^{-2E}\qquad(0\le t\le1).                 \tag{1}
\]
An empty domain is detected exactly. All other statements concern \(T>0\). Scientific notation, with a signed binary exponent, is allowed for positive answers. The scale \(N^E\) is kept compact. The full proper-box sum with the original mark \(x^F\) is the sum of two such problems: retain \(x\le y\) with mark \(x^F\), and swap coordinates on \(x>y\), giving \(x<y\) with mark \(y^F\). The diagonal is counted once. The [two-affine-power receiver](../two-affine-powers-on-one-convex-hyperbola-cap.md) specifies how a factor-two approximation to its one global sum recovers a divisor; no new receiver assumption is introduced here.

## The individual rational-parameter queries are paid

For rational \(t\in[0,1]\), the upper level condition for the weight in \(Z_F(t)\) is
\[
       \ell_t\le c\,v^{F/(2E)}\quad(c>0).
\]
The right side is concave on the positive domain. Thus this weight has convex upper levels. The [convex-level construction for products with binary powers](../convex-levels-of-products-with-binary-powers.md) applies to the two positive affine readings \(v,\ell_t\), intersected with the convex guard. It gives a deterministic relative \(\rho\) estimate of \(Z_F(t)\) in \(\operatorname{poly}(L,\log(E+1),\text{polygon and }t\text{ bit lengths},1/\rho)\) bit work. It also gives an exact conditional sample of \((x,y)\) with probabilities proportional to \(v^F\ell_t^{-2E}\), in expected polynomial bit work. The latter uses [exact sampling from convex lattice levels](../exact-sampling-from-convex-lattice-levels.md). These are acquired queries, including integer supports and scale discovery, rather than an assumed summation oracle.

More generally, for any nonnegative **binary** integer \(j\), differentiation of the finite sum gives
\[
 Z_F^{(j)}(t)=(2E)_j
   \sum_{\Omega}v^F(y-x)^j\ell_t^{-(2E+j)}.                         \tag{2}
\]
For \(j>0\), the diagonal contributes zero and is discarded by the convex integer guard \(y-x\ge1\). For \(j=0\), omit this factor and retain the diagonal. Each positive summand in (2), without its constant prefactor, has upper levels
\[
 \ell_t\le c\,v^{F/(2E+j)}(y-x)^{j/(2E+j)}.                      \tag{3}
\]
The exponents are nonnegative and sum to at most one. A weighted geometric mean with that property is concave, including a constant argument carrying the unused exponent. Thus (3) is convex, and the same source supplies relative derivatives and exact conditional samples. Its cost is polynomial in \(\log(j+1)\), not the numerical derivative order. The rising-factorial prefactor is handled by logarithms as described below. The same proof works for an unmarked exponent \(k>0\) in place of \(2E\), and for a mark exponent at most \(k\).

## Equal-power Feynman identity and the common logit kernel

Put \(c_E=\Gamma(2E)/\Gamma(E)^2\). For positive \(x,y\),
\[
 (xy)^{-E}=c_E\int_0^1
 t^{E-1}(1-t)^{E-1}\ell_t^{-2E}\,dt.                            \tag{4}
\]
One proof multiplies the two Gamma integral representations and changes variables from their positive arguments to their sum and ratio; the Jacobian is the sum. Equivalently use [Euler's beta integral](https://dlmf.nist.gov/5.12.E1). All integrands are nonnegative, so summation and integration commute.

With \(t(s)=e^s/(1+e^s)\), define
\[
 \Psi(s)=c_E[t(s)(1-t(s))]^E Z_F(t(s)),\qquad
 k_E(u)=c_E[2\cosh(u/2)]^{-2E}.
\]
Then
\[
 T=\int_{\mathbb R}\Psi(s)\,ds,\qquad
 \Psi(s)=\sum_{\Omega}v^F(xy)^{-E}
       k_E\bigl(s-\log(y/x)\bigr),\qquad \int_{\mathbb R}k_E=1.  \tag{5}
\]
In particular, the large mark \(v^F\) changes the positive mixture weights but not the common kernel. The centers are the actual arithmetic ratios, all in \([0,L]\); none needs to be enumerated to evaluate a rational-parameter query.

The prefactor is computable without writing \(\Gamma(2E)\) or an expanded factorial. To absolute error \(2^{-b}\), \(\log\Gamma(z)\) at a positive integer \(z\) can be evaluated in bit work polynomial in \(b+\log(z+1)\): shift a small argument up to a polynomial in the requested precision, apply Stirling's expansion, and subtract the logarithms of the shifted factors. For positive real arguments the remainder is bounded by the first omitted term. For example, with \(q=O(b+\log(z+1)+1)\), shifting only when needed to \(z'\ge2(q+1)^2\) and retaining \(q\) terms makes the remainder exponentially small in \(q\). The bound \(|B_{2q}|\le4(2q)!/(2\pi)^{2q}\) suffices; exact Bernoulli numbers through that order have polynomial bit length and are generated by their triangular recurrence. Logarithms and \(\pi\) are evaluated with guard bits for the coefficients. This also evaluates \(\log(2E)_j=\log\Gamma(2E+j)-\log\Gamma(2E)\), and the coefficient ratios below, at polynomial cost in their binary arguments and requested precision. [Stirling expansion and its positive-real remainder bound](https://dlmf.nist.gov/5.11#ii)

Thus compute \(\log c_E\), and evaluate a sampled integrand using
\[
 \log\Psi=\log c_E+E\log t+E\log(1-t)+\log Z_F(t).                \tag{6}
\]
The cancellation in (6) is performed with absolute logarithmic accuracy, using \(O(\log(E+1)+\log(B+1)+L)\) guard bits in addition to the requested mantissa precision. Raw logarithms have magnitude \(O(EB+L+1)\) on the parameter range used below, with \(B=L+O(\log(1/\varepsilon))\). Their integer parts and the output scale have polynomial binary length. One does not multiply an enormous expanded Gamma factor by an underflowed reciprocal power.

## A uniform numerical-square-root quadrature baseline

The following bounds hold for every integer \(E\ge1\):
\[
 \|k_E\|_\infty\le\sqrt E,\qquad
 \int|k_E'|\le2\sqrt E,\qquad
 \int_{|u|>A}k_E(u)\,du\le4e^{-A/2}\quad(A\ge4).                 \tag{7}
\]
For the first bound, \(k_E\) is symmetric and unimodal, and \(\log\cosh(u/2)\le u^2/8\). Integrating its ratio to its value at zero on \(|u|\le E^{-1/2}\) gives
\(1\ge 2E^{-1/2}e^{-1/4}k_E(0)\), hence the bound with slack. Unimodality gives total variation \(2k_E(0)\). For the tail use \(\cosh(u/2)\ge e^{|u|/4}\) when \(|u|\ge4\): its integral is at most \(4E^{-1/2}e^{-EA/2}\). By the positive mixture identity,
\[
 \int|\Psi'|\le2\sqrt E\,T,\qquad
 |(\log\Psi)'|\le E.                                           \tag{8}
\]
The second inequality follows because each kernel has logarithmic derivative \(-E\tanh(u/2)\), and the logarithmic derivative of a positive sum is a weighted average.

Fix rational \(0<\varepsilon\le1/2\). Choose the explicitly computable integer
\[
 A=4+2\left\lceil\log_2(32/\varepsilon)\right\rceil,\quad B=L+A,
 \quad m=\left\lceil\frac{32B\lceil\sqrt E\rceil}{\varepsilon}\right\rceil,
 \quad h=2B/m .                                                 \tag{9}
\]
The square-root ceiling is an integer square-root operation. Use the \(m\) midpoint nodes \(s_i=-B+(i+1/2)h\). Equation (7) and the center range imply that the omitted integral outside \([-B,B]\) is less than \(\varepsilon T/8\). For any differentiable function, a midpoint rectangle on a panel differs from its integral by at most the panel length times the integral of the absolute derivative on that panel. Consequently
\[
 \left|h\sum_{i=0}^{m-1}\Psi(s_i)-\int_{-B}^B\Psi\right|
 \le h\int|\Psi'|\le\varepsilon T/8.                            \tag{10}
\]

Only rational \(t\)-queries are used. At each node construct a rational \(\widehat t_i\in(0,1)\) with
\[
 \left|\log\frac{\widehat t_i}{1-\widehat t_i}-s_i\right|
 \le\varepsilon/(64E).                                         \tag{11}
\]
Approximating the logistic function to absolute error at most a sufficiently small constant times \(\varepsilon e^{-B-1}/E\) suffices. Its required bit precision is \(O(B+\log(E+1)+\log(1/\varepsilon))\). Equation (8) bounds the induced relative integrand error by \(e^{\varepsilon/64}-1\). Obtain \(Z_F(\widehat t_i)\) to relative error \(\varepsilon/64\), and compute the scalar in (6) to relative error \(\varepsilon/64\). Positive summation with a further \(O(\log m+\log(1/\varepsilon))\) guard bits makes the rounding error at most \(\varepsilon/64\) of the sum. Scientific values with exponent gaps beyond this precision may be discarded with their total error charged; a common expanded denominator is unnecessary. Together (7)--(11) and these errors give a relative \(\varepsilon\) estimate of \(T\), with ample slack.

The algorithm uses
\[
 O\!\left(\frac{\sqrt E\,[L+\log(1/\varepsilon)]}{\varepsilon}\right)
                                                                  \tag{12}
\]
acquired convex-level queries. Its total bit work is this number times a polynomial in the written domain, \(L,\log(E+1)\), and \(1/\varepsilon\). Empty domains return zero before quadrature. The construction applies separately to both ordered orientations. Restoring \(N^E\) in scientific notation preserves relative error. This is a paid baseline with numerical \(\sqrt E\); for the receiver's large binary exponents it is not an \(\exp(O(Q_N))\) algorithm, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## The positive discrete mixture and what its conditionals provide

Write \(r=1-x/y\in[0,1)\). Expanding \(\ell_t^{-2E}=y^{-2E}(1-tr)^{-2E}\) and integrating each nonnegative Taylor term in (4) gives
\[
 T=\sum_{j=0}^{\infty}\frac{(E)_j}{j!}\,
       \sum_{\Omega}v^F y^{-2E}(1-x/y)^j.                       \tag{13}
\]
Indeed the normalized beta moment is \((E)_j/(2E)_j\), canceling the other rising factorial. Every one of these terms has a paid relative evaluator and a paid exact conditional pair sampler: its site weight is
\(v^F(y-x)^j y^{-(2E+j)}\), the \(t=0\) instance of (2). Its scalar coefficient is computed by the compact logarithmic Gamma procedure, in polynomial work in \(\log(E+1)+\log(j+1)\) and the requested accuracy. Thus even a very large **individual** index \(j\) is accessible.

Conditional on a given pair, the normalized distribution of its index is explicitly
\[
 \Pr(j\mid x,y)=\frac{(E)_j}{j!}(x/y)^E(1-x/y)^j,               \tag{14}
\]
a negative-binomial law of mean \(E(y/x-1)\) and variance \(E(1-x/y)/(x/y)^2\). The unknown mixture weights of these laws are precisely \(v^F(xy)^{-E}/T\). Statements (2), (13), and (14) do not acquire those weights, the normalizer \(T\), or a mixing-time bound for alternating conditional sampling. No such outer sampling or integration theorem is assumed here.

There is a direct limit on replacing a long prefix of (13) by **one** convex-level query. It already appears without the mark, \(F=0\). Put
\[
 A_J(r)=\sum_{j=0}^J\frac{(E)_j}{j!}r^j,\qquad
 W_J(x,y)=y^{-2E}A_J(1-x/y).
\]
For every \(J\ge2\), \(A_J(0)=1\), \(A_J'(0)=E\), and \(A_J''(0)=E(E+1)\). Hence for \(\psi=A_J^{-1/(2E)}\), direct differentiation gives \(\psi''(0)=-1/4\). The degree-one homogeneous gauge of \(W_J\) is \(G(x,y)=W_J^{-1/(2E)}=y\psi(1-x/y)\). Its Hessian on a tangent to a positive level has the sign of \(\psi''\), so it is negative on a neighborhood of the diagonal. More explicitly, at a point with small positive \(r\), choose a nonzero tangent direction to \(G\)'s level. It has nonzero derivative of \(r\), because the only directions keeping \(r\) fixed are radial and the positive degree-one function has nonzero radial derivative. The second derivative of \(G\) along this tangent is \(y\psi''(r)(r')^2<0\). Two nearby points on that tangent therefore have smaller \(G\), and larger \(W_J\), than their midpoint. Choose the point strictly inside the proper ordered real box and \(xy>N\), so both points stay in the actual cap. Its upper levels are not convex.

For \(J=0\) the prefix is \(y^{-2E}\). For \(J=1\) it is \(((E+1)y-Ex)y^{-(2E+1)}\), which does have convex upper levels on \(x\le y\): equivalently \(y\le c((E+1)y-Ex)^{1/(2E+1)}\). The failure at \(J\ge2\) only rules out that one-query convex-level shortcut. Summing a supplied numerical inventory of \(J+1\) separately acquired positive terms remains paid and carries that inventory in the cost. It is not a lower bound on other ways of summing (13), or on the full arithmetic scalar.
