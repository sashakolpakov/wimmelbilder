# Fine asymmetric beta quadrature with a separate inner interface

The choice \(\operatorname{Beta}(E,1)\) gives a fine outer quadrature whose query count and requested accuracy bits are polynomial in \(\log N\) and the output accuracy bits, independently of the numerical exponent \(E\). Its inner query has a negative binary mark. This note does not acquire that inner query or claim an all-input factoring algorithm.

The asymmetric beta identity and its coarse ratio-wedge interpretation already appear in [Changing the beta shape in canonical product powers](../changing-the-beta-shape-in-canonical-product-powers.md). The operation added here is a uniform complex-strip bound and the resulting fine positive trapezoid rule.

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and let \(\Omega\) be the integer sites of a supplied rational convex polygon intersected with
\[
                     2\le x\le y<N,\qquad xy\ge N.
\]
Empty domains may be detected by the existing convex integer-feasibility operation. Assume henceforth that the domain is nonempty. Let \(E\ge1\) and \(F\ge0\) be binary integers, and let \(v=x\) or \(y\). Define
\[
 T_F=\sum_{\Omega}v^F(xy)^{-E},\quad
 \ell_t=tx+(1-t)y,\quad
 H_{E,F}(t)=\sum_{\Omega}v^F y^{1-E}\ell_t^{-(E+1)}.          \tag{1}
\]
All weights are positive. The outer theorem permits any \(F\ge0\); restrictions required by a particular inner evaluator remain its own hypotheses.

The conditional input is an evaluator of \(H_{E,F}(t)\) at rational \(0<t<1\), returning relative error \(2^{-q}\) and a compact binary scientific scale. For output relative error \(2^{-b}\), \(b\ge1\), the algorithm below makes
\[
                       O((L+b+1)(b+1))                      \tag{2}
\]
such calls, at precision \(q=O(b+\log(L+b+2))\). Node encodings have \(O(L+b+\log(E+1)+\log(L+b+2))\) bits. The additional arithmetic is polynomial in these quantities, \(\log(F+1)\), and the domain description. The total work includes the actual costs of every inner call. In particular an inner evaluator polynomial in \(1/\varepsilon\), rather than in its accuracy bits, would not imply fine polynomial total work.

## The common asymmetric kernel

Euler's beta identity in this case gives, word by word,
\[
 (xy)^{-E}
   =E\int_0^1 t^{E-1}y^{1-E}
                      [tx+(1-t)y]^{-(E+1)}\,dt.
\]
Multiplying by \(v^F\), summing, and using positivity yields
\[
                 T_F=E\int_0^1 t^{E-1}H_{E,F}(t)\,dt.       \tag{3}
\]
This is the \(A=E+1\) identity in the linked beta-shape note.

Write \(t(s)=e^s/(1+e^s)\). Set \(s=\log E+z\) and
\[
 \Phi_E(z)=E\,t(s)^E[1-t(s)]\,H_{E,F}(t(s)).
\]
For each word put \(\rho=y/x\). Direct cancellation of powers gives
\[
 \Phi_E(z)=\sum_{\Omega}v^F(xy)^{-E}
                    \kappa_E(z-\log\rho),\qquad
 \kappa_E(z)=e^{-z}(1+e^{-z}/E)^{-(E+1)}.                    \tag{4}
\]
The kernel has integral one, so \(T_F=\int_{\mathbb R}\Phi_E(z)\,dz\). Its centers lie in \([0,L]\). The positive mark changes only mixture coefficients, not the kernel or this center range.

## Uniform strip estimates

Fix \(0<\theta<\pi/2\) and put \(c=\cos\theta>0\). The kernel is holomorphic in \(|\Im z|<\pi/2\). For \(z=u+iv\), \(|v|\le\theta\), set \(r=e^{-u}\). Since
\[
 |1+r e^{-iv}/E|\ge1+cr/E,
\]
one has
\[
 |\kappa_E(u+iv)|\le r(1+cr/E)^{-(E+1)}.                    \tag{5}
\]
The right side attains its maximum at \(r=1/c\), and its integral over \(u\in\mathbb R\) is \(1/c\). Consequently
\[
 \sup_{|\Im z|\le\theta}|\kappa_E(z)|\le c^{-1},\qquad
 \int_{\mathbb R}|\kappa_E(u+iv)|\,du\le c^{-1}.             \tag{6}
\]
These bounds are uniform in the numerical positive integer \(E\).

The same bound gives exponentially small strip tails. The right tail is at most \(e^{-B}\). For the left tail, substituting \(r=e^{-u}\) gives the upper bound
\[
 c^{-1}(1+ce^B/E)^{-E}
       \le \frac1{c(1+ce^B)}
       \le c^{-2}e^{-B},                                   \tag{7}
\]
where \((1+x/E)^E\ge1+x\) for integer \(E\ge1\).
For the real pointwise tails, the convenient uniform estimate is
\[
                         \kappa_E(u)\le2e^{-|u|}.           \tag{8}
\]
For \(u\ge0\), drop the denominator. For \(u\le0\), \(r\ge1\), and the quadratic term of \((1+r/E)^{E+1}\) is at least \(r^2/2\). This proves (8), also for \(E=1\).

Because (4) is a positive finite mixture, (6)--(8) give the same normalized bounds for \(\Phi_E\): strip \(L^1\) norm at most \(c^{-1}T_F\), and tails outside the center interval controlled by \(T_F\). No divisor addresses or mixture coefficients need be discovered to use these inequalities.

## An explicit fine positive trapezoid

Use the Fourier convention \(\widehat f(\omega)=\int f(u)e^{-i\omega u}\,du\). Shift the contour by height \(-\theta\) for \(\omega>0\) and \(+\theta\) for \(\omega<0\). The strip-tail bounds justify the shift and give
\[
                  |\widehat\Phi_E(\omega)|
                    \le c^{-1}T_F e^{-\theta|\omega|}.      \tag{9}
\]
The real exponential tails make the periodization absolutely convergent, and (9) makes its Fourier series absolutely convergent. Evaluating that series at zero proves the trapezoid identity
\[
       h\sum_{k\in\mathbb Z}\Phi_E(kh)
                  =\sum_{m\in\mathbb Z}
                                \widehat\Phi_E(2\pi m/h).
\]
Thus its error from \(T_F\) is at most
\[
               \frac{2c^{-1}T_F}{e^{2\pi\theta/h}-1}.       \tag{10}
\]
This supplies the quadrature estimate directly; no separate numerical smoothness bound depending on \(E\) is used.

Choose the fixed strip height \(\theta=1\), for which \(\cos1>1/2\), and the rational mesh and integer cutoff
\[
                         h=\frac1{b+10},\qquad B=b+20.
\]
Retain exactly the nodes \(z=kh\) in \([-B,L+B]\). Both endpoints are grid nodes. By (8) and \(h/(e^h-1)\le1\), the two omitted grid tails total at most \(4e^{-B}T_F\). Equation (10) and these tails are together less than \(2^{-b-10}T_F\), with ample slack. The number of retained nodes is
\[
                         K=(L+2B)(b+10)+1,
\]
which proves the query inventory (2). Every quadrature coefficient is the same positive rational number \(h\).

## Rational nodes and finite precision

At a retained node \(z\), let \(s=\log E+z\). The ideal parameter \(t(s)\) is generally transcendental. Choose a rational \(\widehat t\in(0,1)\) with
\[
 \left|\log\frac{\widehat t}{1-\widehat t}-s\right|
                           \le \frac{2^{-q}}{16E},          \tag{11}
\]
where, for example,
\[
                        q=b+\lceil\log_2(K+1)\rceil+30.
\]
Such a parameter has the node encoding length stated above. Indeed \(|s|\le\log E+L+B\); an absolute logistic approximation accurate to a sufficiently small constant times
\(2^{-q}e^{-(\log E+L+B)}/E\) suffices. Compute \(\log E\) with matching absolute accuracy before evaluating the logistic. The required precision is polynomial in \(q,L,B,\log(E+1)\), not in \(E\).

The unshifted beta kernel has logarithmic derivative
\[
 E-(E+1)\frac{e^s}{1+e^s}\in[-1,E].
\]
For each word this expression is evaluated at the shifted argument \(s-\log(y/x)\). The logarithmic derivative of the positive mixture is a weighted average of these derivatives. Therefore (11) changes each exact integrand value by a relative factor between \(e^{-2^{-q}/16}\) and \(e^{2^{-q}/16}\), independently of \(F\).

Query \(H_{E,F}(\widehat t)\) to relative error \(2^{-q}\), and form the integrand through
\[
 \log E+E\log\widehat t+
                 \log(1-\widehat t)+\log H_{E,F}(\widehat t).
\]
The first three terms are computable with polynomially many guard bits. Their magnitudes are at most polynomial in the numerical \(E\) times the written logarithmic range; their integer parts still have polynomial binary length. The weights involving \(F\) reside in the supplied inner value and its compact scale. A crude finite-domain bound gives logarithmic output magnitudes \(O((E+F)(L+B)+L)\), so their binary integer-part lengths are polynomial in the charged data. No expanded value of \(\widehat t^E\) or \(v^F\) is required.

Compute the known prefactor to relative error \(2^{-q}\), multiply in scientific notation, and sum the \(K\) positive values with \(O(\log K)\) guard bits. The induced pointwise multiplicative errors add against the positive quadrature total, which is already within \(2^{-b-10}\) of \(T_F\) relatively. The choice of \(q\) also pays ordinary accumulation and final rounding. Together with (10) and the omitted tails, the total relative error is below \(2^{-b}\).

## The inner operation remains separate

For \(E>1\), the new inner reading includes \(y^{1-E}\). In the unmarked case \(F=0\) and at any \(t>0\), its log is
\[
                      -(E-1)\log y-(E+1)\log\ell_t .
\]
The two affine gradients are independent. Its Hessian is positive definite on the positive plane, so its upper levels are not generally convex on an open two-dimensional portion of the actual cap. The existing convex-level theorem therefore does not acquire these queries merely because their exponent encodings are short. This is the smaller-shape distinction already proved in the beta-shape note.

The high symmetric endpoint and continuation suppliers evaluate a different family with the positive numerator \((y-x)^{2j}\). Their nearby numerical parameter values do not supply the negative binary mark in (1). Conversely, if the precise inner readings (1) were finely evaluable at the written nodes with a stated cost, this note would acquire the outer integral with the charged polynomial inventory. No additional outer \(\sqrt E\) factor is needed. This is a conditional interface theorem, not an acquisition of the missing inner sums or an all-input quarter-cost factorization.
