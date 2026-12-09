# Reading the least factor angle from one-sided global values

For each odd nonsquare composite \(N\), a factor-two reading at each of \(O(L)\) rational poles gives a multiplicative interval of log width \(O(L/E)\) around a proper divisor at one of the poles. Here \(L=\operatorname{bitlen}N\) and \(E\ge64(L+3)\) is an integer. At \(E=\Theta(\sqrt N L)\), each interval needs only a constant number of integer tests. At \(E=\Theta(N^{1/4}L)\), a constant number of aligned small-root windows per pole and exact bit length suffices. Both statements use the same all-class masked global-sum contract as the earlier dyadic-menu receiver, with the following choice of poles. [Earlier global-value receiver](semiprime-recovery-2026-12-01/factor-recovery-from-global-guarded-profile-values.md)

## A menu point strictly below every true angle

Handle even inputs directly. Put \(M=2^{L-1}\), so \(N/2<M<N\). For each \(\delta=(4/3)^i\), \(-3L-3\le i\le3L+9\), request a positive global reading \(\widetilde S_\delta\in[S_\delta/2,2S_\delta]\), where
\[
 S_\delta=\sum_{\substack{2\le x<y<N,\ xy\ge N\\xy\equiv N\bmod M}}
 \left(\frac{y-x}{4xy+\delta(y-x)^2}\right)^{2E}.
\]
For a site put \(n=xy,\ \alpha=4n/(y-x)^2,\ A_\delta=(16N\delta)^{-E}\). Dividing its summand by \(A_\delta\) gives \((N/n)^E\operatorname{sech}^{2E}((\log\alpha-\log\delta)/2)\). All logarithms below are natural. A proper true pair has \(xy=N\); such a pair exists, and each has \(4/N<\alpha\le4N\).

Let \(\alpha_*\) be the minimum of these true \(\alpha\)'s, and \(a=\log(4/3)\). Taking \(i=\lfloor\log\alpha_*/a\rfloor-1\) gives a menu point with \(u_*=\log\alpha_*-\log\delta\in[a,2a]\). The stated index range suffices since \((4/3)^3>2\). At this point every true angle is on the same side of the pole, and the minimum attains the largest true summand. Its normalized value is \(w_*=\exp(-2E h(u_*))\), with \(h(u)=\log\cosh(u/2)\). Here \(w_*\ge(24/25)^{2E}\), because \(\cosh a=25/24\). Each false site has \(n\ge N+M>3N/2\); all false summands together, divided by \(A_\delta w_*\), are at most \(N^2[(2/3)(25/24)^2]^E< N^2(3/4)^E<1\). There are fewer than \(N\) true sites. Thus
\[
                  1\le S_\delta/(A_\delta w_*)\le N+1.
\]
This argument allows multiple proper factor pairs. The algorithm processes the whole menu, without prior knowledge of the minimizing pair.

## From the scalar to certified intervals

At each pole evaluate \(-\log(\widetilde S_\delta/A_\delta)/(2E)\) with absolute error at most \(1/(4E)\). At the good pole its distance from \(h(u_*)\) is at most \((L+2)/E\), by the last display and the factor-two contract. Project onto \([h(a),h(2a)]\), then invert \(h\) on that interval. Since \(h'(u)=\tfrac12\tanh(u/2)\ge1/14\) there, the result differs from \(u_*\) by at most \(14(L+2)/E\). A rational approximation \(\widehat u\) to this clamped inverse with additional error at most \(1/E\) suffices. The same calculation gives a bounded estimate at every other pole.

The smaller coordinate on the true hyperbola at angle \(\alpha\) is
\[
 x(\alpha)=\frac{\sqrt N\,\sqrt\alpha}{1+\sqrt{1+\alpha}},
 \qquad \frac{d\log x}{d\log\alpha}=\frac1{2\sqrt{1+\alpha}}\le\frac12 .
\]
Set \(c=x(\delta e^{\widehat u})\), \(\rho=8(L+3)/E\). At the good pole its minimizing pair has smaller coordinate \(p\) in \([ce^{-\rho},ce^\rho]\). Use certified outward rational enclosures of these endpoints adding at most one unit on either side. This prevents integer rounding from losing a divisor. A mantissa and a signed binary exponent encode each positive source output. The exact parameter \(\delta\) has \(O(L)\)-bit numerator and denominator, and \(|\log S_\delta|=O(EL+L)\) throughout the menu. Evaluate \(\log\widetilde S_\delta+E\log(16N\delta)\) to constant absolute precision before division. The binary exponent requires \(O(\log E+\log(L+2))\) bits, and certified log, inverse and center calculations take polynomial work in \(L,\log E\) and the actual output lengths. The bounded inverse can also be evaluated as a Lipschitz function of its argument using bisection with certified evaluations. All binary powers may remain unexpanded.

## Two choices of exponent

* With \(E=64(L+3)2^{\lceil L/2\rceil}\), every center is at most \(\sqrt N\), so every outward-rounded interval contains \(O(1)\) integers. For all \(O(L)\) poles test the integers in the proper range by exact division.
* With \(E=64(L+3)2^{\lceil L/4\rceil}\), intersect each outward-rounded interval with every proper smaller-operand band \(2^h\le x<2^{h+1},\ x\le\sqrt N\). A nonempty intersection has length \(O(1+2^h L/E)\), since an intersecting lower endpoint implies \(c\le e^\rho(2^{h+1}+1)\) and \(\rho\le1/8\). Cover it by the aligned blocks of \(2^{\lfloor h^2/L\rfloor}\) consecutive integers it meets. There are \(O(1)\) such blocks because
\[
                      h-L/4\le h^2/L .
\]
In each block the uniform univariate small-root routine lists and tests candidates in polynomial bit work using the exact bit length \(h+1\); a composite proper divisor suffices. All lengths and unsuccessful blocks cost \(O(L^2)\) block calls across the menu. [Uniform window algorithm and bit bounds, §§1–3](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

Either choice gives one verified split. Square and primality handling and recursive splitting give complete factorization if the reading contract is available on subsequent inputs as well. The bit invoice adds all global source calls, including their preprocessing and output, to the polynomial receiver work. A deterministic or always-correct expected-work source gives the corresponding guarantee. The smaller exponents here improve the receiver's required inputs; acquiring the global factor-two readings on the full product guard at those exponents remains open.
