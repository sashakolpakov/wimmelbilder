# A complete product-resolvent evaluation at broad imaginary height

For integer \(N\ge2\), rational \(1\le h\le N\), and \(b\ge1\), define
\[
     H_{N,h}=\sum_{1\le x,y\le N}\frac{h x}{(xy-N)^2+h^2}.
\]
There is a deterministic algorithm of bit cost
\[
     O\!\left((1+N/h^2)\operatorname{poly}(b,L,\operatorname{bits}(h))\right),
          \qquad L=\operatorname{bitlen}N,
\]
for absolute error \(2^{-b}\). In particular, a height comparable to \(\sqrt N\) permits a polynomial-bit evaluation of the full marked sum. The unit-height [arithmetic recovery theorem](divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md) uses a different parameter regime. The cost here includes the desired precision in the truncated dual length.

## An exact primitive of the third-order trace

On the plane slit along the nonpositive real axis take the principal square root and logarithm. The locally normally convergent function
\[
       \Phi(w)=\sum_{n\ge1}\sigma_1(n)
          \left[\frac1{n+w}-\frac1n+\frac w{n^2}\right]
\]
has \(\Phi''(w)=2F_3(w)\), where \(F_3(w)=\sum_{n\ge1}\sigma_1(n)/(n+w)^3\). For the convergence claims use the cancellation to \(O_w(n^{-3})\) in the bracket and \(\sum\sigma_1(n)n^{-3}=\zeta(2)\zeta(3)\). The weight-two Eisenstein inversion formula yields
\[
  F_3(w)=\frac{\zeta(2)}{2w}-\frac1{4w^2}+\frac1{24w^3}
       -\frac{8\pi^3}{\sqrt w}\sum_{n\ge1}\sigma_1(n)\sqrt n\,K_1(4\pi\sqrt{nw}).
\]
The earlier coefficient calculation gives the derivation and branch conventions. [Eisenstein transformation and Bessel normalization](semiprime-recovery-2026-12-01/bessel-poisson-coefficients-and-divisor-weights.md)

Consequently there are real constants \(A,B\) with
\[
\begin{split}
 \Phi(w)&=A+Bw+E(w)+D(w),\\
 E(w)&=\zeta(2)(w\log w-w)+\tfrac12\log w+\frac1{24w},\\
 D(w)&=-4\pi\sqrt w\sum_{n\ge1}\frac{\sigma_1(n)}{\sqrt n}K_1(4\pi\sqrt{nw}).
\end{split}
\]
Indeed, differentiating twice using \((tK_1(t))'=-tK_0(t)\) and \(K_0'(t)=-K_1(t)\) yields the displayed \(2F_3\). The Bessel series and its derivatives converge locally uniformly because \(\Re\sqrt w\) is positive on the slit plane and bounded away from zero on its compact subsets. The difference is affine on this connected domain. Its values on the positive real axis make both constants real. [Bessel recurrence and derivative identities](https://dlmf.nist.gov/10.29)

Only \(B\) is needed for imaginary parts. Calibrate it as \(\Im[\Phi(i)-E(i)-D(i)]\). Here
\[
        \Im\Phi(i)=\sum_{n\ge1}\frac{\sigma_1(n)}{n^2(n^2+1)} .
\]
For an elementary polynomial-bit evaluation at precision \(p\), take the \(n=1\) term separately and expand the remaining reciprocal \(1/(1+n^{-2})\) geometrically after factoring out \(n^{-4}\). The omitted tail after \(J\) terms has size at most \(4^{-J}\zeta(4)\zeta(3)\). Each retained sum over \(n\ge2\) is \(\zeta(4+2j)\zeta(3+2j)-1\). These zeta values at integer arguments \(s\ge3\) to \(p+O(\log(J+2))\) bits have an elementary polynomial-bit algorithm. Truncate the defining series at \(2^{p+O(\log(J+2))+O(1)}\), which pays its integral-test tail. Divide into dyadic intervals, subdivide each into sixteen panels, Taylor-expand \(u^{-s}\) on a disk of radius one quarter of the panel midpoint, and sum the polynomial by integer power sums. The real half-width is at most one quarter of the disk radius, the analytic bound is \((4/3)^s\), and order \(O(p+s+\log(J+2))\) suffices for the finite sum. Taking \(J=O(p+1)\) gives the calibration precision. The Bessel term \(D(i)\) has exponentially decreasing terms in \(\sqrt n\), and the algorithm below with constant \(\Re\sqrt i\) and \(O((p+1)^2)\) indices evaluates it. Using \(p=b+L+O(1)\) pays for multiplication by \(h\).

## The finite dual length

Put \(w=-N+ih\) and \(\rho=\Re\sqrt w=h/\sqrt{2(\sqrt{N^2+h^2}+N)}\ge h/(3\sqrt N)\). The normalized function \(\sqrt{2u/\pi}\,e^u K_1(u)\) is bounded by an absolute constant for \(\Re u>0,\ |u|\ge1\). Its integral is the average of \((1+t/(2u))^{1/2}\) against \(e^{-t}\sqrt t\,dt/\Gamma(3/2)\). This representation follows first at positive real \(u\), then by continuation. It also gives a polynomial-bit algorithm to evaluate each term with its damping retained. For example, setting \(t=v^2\) removes the endpoint square root. For \(|\arg u|\le\pi/2,\ |u|\ge1\), the points \(\pm\sqrt{-2u}\) are at least a fixed distance from the real axis. The integrand is analytic on a fixed narrower strip there. One truncates at \(v=O(\sqrt p+1)\), then integrates its Taylor approximations on constant-length panels to \(p\) bits. The Gaussian controls both the tail and strip bounds. Elementary complex exponentials, including their phase reductions, require polynomial work in the requested bits and the bit length of the argument. [Integral representation](https://dlmf.nist.gov/10.32.E8) · [Scaled evaluation and precision details](bessel-sums-on-dyadic-operand-rectangles.md)

Using \(\sigma_1(n)\le n^2\), the absolute tail of \(D(w)\) beyond \(M\) is at most
\[
      C\sqrt N\, e^{-2\pi\rho\sqrt M}\sum_{n\ge1} n^2 e^{-2\pi\rho\sqrt n}
       \le C'\sqrt N(1+\rho^{-6})e^{-2\pi\rho\sqrt M}.
\]
The second bound follows by grouping \(l^2\le n<(l+1)^2\) and bounding an exponential series with polynomial weights of degree five. Thus \(M=\lceil C_0(1+N/h^2)(b+L+1)^2\rceil\) suffices with a large absolute \(C_0\). Sieve all \(\sigma_1(n)\) up to \(M\) by adding each divisor to its multiples. This takes \(O(M\log(2M))\) additions of \(O(\log(2M))\)-bit integers. Each remaining scalar operation needs only \(b+O(L+\log(2M))\) absolute guard bits beyond those implied by the written inputs. The elementary terms have size \(O(N\log(2N))\). The same estimates at \(i\) apply with constant scale and \(\rho=1/\sqrt2\). This evaluates
\[
       -\Im\Phi(-N+ih)=
       \sum_{n\ge1}\sigma_1(n)
       \left[\frac{h}{(n-N)^2+h^2}-\frac h{n^2}\right].
\]

## The physical box correction

The correction back to \(1\le x,y\le N\) costs polynomial work in \(b,L,\operatorname{bits}(h)\), uniformly up to \(h=N\). The subtracted box term is \(hH_N^{(1)}H_N^{(2)}\), with \(H_N^{(j)}=\sum_{l=1}^N l^{-j}\). For \(n\ge4(N+h+1)\) the bracket above is at most \(C h(N+h+1)n^{-3}\) in absolute value, by subtraction. Cutting off both operands at \(U=2^{b+C_1}(N+h+2)^2\) rounded up, with an absolute \(C_1\), costs at most \(2^{-b-4}\) by the bound \(\sum_{x>U\ {\rm or}\ y>U}x/(xy)^3\le4/U\).

In the retained exterior all nonunit-axis products have \(n\ge2(N+1)\). Their expansion in \(n^{-1}\) has coefficient at \(n^{-2-j}\) equal to \(\Im(N+ih)^{j+1}\), of modulus at most \((j+1)h|N+ih|^j\). The \(j=0\) term cancels. Since \(|N+ih|/n\le1/\sqrt2\), \(O(b+L+\log U)\) terms suffice even after multiplying by all marks and summing on the two disjoint exterior rectangles. Each term is a product of finite reciprocal power sums. The unit-axis words are summed on dyadic panels in \(n-N\ge1\), where the real parts of \(n-N\pm ih\) stay positive on the enlarged disks. The numerator factor \(h(n+1)\) costs only \(O(L+\log U)\) guard bits. These are the same separated one-dimensional sums as in the [finite-to-infinite correction](regularized-divisor-traces-and-finite-product-resolvents.md). Running the stages with a constant number of extra bits gives the claimed total absolute error.

At \(h=1\) this specific dual-tail estimate permits a numerical number of indices of order \(N\) times precision factors. The [cube-root algorithm](cube-root-evaluation-of-the-fixed-height-product-resolvent.md) is faster in that regime. At large \(h\), turning the acquired values into sharp arithmetic coefficients is a separate operation. The known [general histogram readouts](broad-heights-and-two-height-integer-sampling-for-product-resolvents.md) charge numerical \(h\) in their sample and precision bounds.
