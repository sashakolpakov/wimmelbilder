# Uniform averages on sharp intervals of primitive angular readings

Let \(N\ge3\) be an integer, \(\sqrt N\le H\le2N\) rational, \(J=N/H\), and \(e(v)=\exp(2\pi i v)\). Use
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)},\qquad
 P_H(u,z)=\sum_{h\ge1}(h/H)W(h/H)e(hz+\lfloor hu\rfloor N/h)
                         \mathbf1_{\gcd(h,\lfloor hu\rfloor)=1}.
\]
The function is periodic in \(u\). Let \(a/s\in[0,1)\) be reduced, including \(0/1\), and let \(0\le y_0<y_1\le V/H\), \(V\ge1\), be rational. For rational \(z\) and \(b\ge1\), the **uniform interval average**
\[
 \frac1{y_1-y_0}\int_{y_0}^{y_1}P_H(a/s+y,z)\,dy
 \tag{1}
\]
can be evaluated deterministically to absolute error \(2^{-b}\) in bit work polynomial in the **numerical** \(s,V\), in \(b,\log N\), and in the bit lengths of all rational inputs. This includes intervals that cross the end of the angular period and arbitrarily short written intervals. The cost of a narrow interval includes the bit length of its endpoints. The companion calculation integrates against a one-sided exponential density. Here a uniform density with sharp endpoints produces incomplete Laplace integrals. [Primitive angular readings and their uniform global mean](primitive-angular-readings-and-the-factor-coefficient.md)

## Reducing the uniform interval to finite integer sums

Let \(L=b+\lceil\log_2(2Ns(1+V))\rceil+10\) plus the total rational input bit length. Truncating to \(H/(CL)\le h\le CHL\) costs less than \(2^{-b-3}\) for an absolute \(C\). The small-\(h\) tail uses \(e^{-\pi H/h}\), and summation of the large-\(h\) exponential tail gives \(O((1+H)e^{-cCL})\) including the powers of \(h/H\). This bound applies directly to the normalized average since its primitive phase multiplier has modulus at most one.

Set \(\Delta=y_1-y_0\), \(r=ah\bmod s\in[0,s)\) and \(n_0=(ah-r)/s\). For a uniform \(y\) in the interval, write \(\lfloor h(a/s+y)\rfloor=n_0+l\). For \(l\ge0\) the exact probability is
\[
 \frac{[\min(hy_1,l+1-r/s)-\max(hy_0,l-r/s)]_+}{h\Delta}.
 \tag{2}
\]
Only \(l\le1+CVL\) contribute after truncation. On each of a bounded number of intervals in \(h\), (2) has the form \(c_0+c_1/h\) with rational coefficients. Split when either \(hy_i\) meets either end of \([l-r/s,l+1-r/s]\), counting constants separately when \(y_i=0\). These comparisons also decide the positive part. Round each resulting rational interval to its enclosed integers, assigning shared endpoints once. All coefficients, endpoints and \(1/\Delta\) have bit length \(O(L)\).

The phase in this row is \(e(aN/s)e((l-r/s)N/h)\) in addition to \(e(hz)\). Put \(g=|sl-r|\). Since \(s(n_0+l)=ah+sl-r\), the common divisor of \(h,n_0+l\) divides \(g\). For \(g>0\) test primitivity by \(\gcd(h,n_0+l,g)=1\) on classes modulo \(sg\) with the prescribed \(r\). For \(g=0\), \(r=l=0\) and only \(h=s\) passes, since \(a/s\) is reduced. Evaluate this one integer directly. Each admitted class for \(g>0\) is a finite average of \(sg\) additive characters, changing the linear label to a rational \(z'\) that we reduce modulo one. All these classifications and shifts take polynomially many operations in \(s,V,L\).

Multiplication by \((h/H)(c_0+c_1/h)\) leaves only powers \(x^{m-1/2}\), \(m=0,1,2\), where \(x=h/H\). On any retained integer interval \(u_0\le h\le u_1\) the required sums therefore have the form
\[
 \sum_{h=u_0}^{u_1} f(h),\qquad
 f(t)=(t/H)^{m-1/2}\exp[-\pi(t/H+H/t)]e(z't+\gamma N/t),
 \quad \gamma=l-r/s .
 \tag{3}
\]
We show that each such sum costs polynomial work in \(V,L\), to absolute error \(2^{-C' L}\) for any fixed \(C'\). Increasing \(C'\) pays for the number of terms in the decomposition and the magnitudes of their coefficients.

## Fourier completion with integer endpoints

Evaluate singleton sums directly. For \(u_0<u_1\) put \(I_j=\int_{u_0}^{u_1}f(t)e(-jt)\,dt\). Periodizing \(f\mathbf1_{[u_0,u_1]}\) and applying the midpoint convergence theorem for the Fourier series of a piecewise smooth function gives
\[
 \sum_{h=u_0}^{u_1}f(h)=\tfrac12(f(u_0)+f(u_1))
                         +\lim_{K\to\infty}\sum_{|j|\le K} I_j .
\]
The endpoint convention matters. Merely discarding the nonzero high frequencies would lose boundary terms.

For real \(t\in[u_0,u_1]\), use a complex disk of radius \(\rho=c/[(1+|\gamma|)(1+CL)^2]\) with \(c>0\) sufficiently small. There \(\Re w,\Re(1/w)>0\), \(|w|\asymp t\), and \(|\gamma\Im(N/w)|\le C_1|\gamma|N\rho/t^2=O(1)\), using \(J/H\le1\). Hence \(|f^{(r)}(t)|\le C_2(1+L)^{C_2} r!\rho^{-r}\) by Cauchy's estimate. Take \(M=\lceil C_3 L\rceil\), \(K=\lceil C_4 M/\rho\rceil\). For each \(j\ne0\), integration by parts \(M\) times gives boundary terms
\[
 -\sum_{r=0}^{M-1}\frac{f^{(r)}(u_1)-f^{(r)}(u_0)}
                              {(2\pi i j)^{r+1}},
\]
and a remainder of modulus at most \((u_1-u_0)\sup|f^{(M)}|/(2\pi|j|)^M\). Here \(e(-ju_i)=1\) since the endpoints are integers. Summing the remainders over \(|j|>K\) costs at most
\[
 C_5 (1+H)(1+L)^{C_5} K
        \left(\frac{M}{2\pi\rho K}\right)^M .
\]
With sufficiently large constants this is at most \(2^{-C'L-3}\). For the symmetric high-frequency boundary sum, odd inverse powers of \(j\) cancel. Each surviving even power \(2v\) uses \(2(\zeta(2v)-\sum_{j=1}^K j^{-2v})\). The even zeta values follow from the Bernoulli numbers up to \(M\), computable by their rational recurrence. The endpoint derivatives follow from the elementary truncated Taylor series for (3). Their bit sizes and required guard precision are polynomial in \(L\) since \(M=O(L)\), \(\log K=O(L)\), and \(\rho^{-M}M!\le\exp(O(L^2+L\log L))\). This computes the boundary sum in polynomial work in \(K,L\). [Even zeta values](https://dlmf.nist.gov/25.6.E2)

## Incomplete half-order integrals

For \(|j|\le K\) change variables \(x=t/H\). Apart from the factor \(H\), \(I_j\) is
\[
 Q_m=\int_{x_0}^{x_1}x^{m-1/2}e^{-\alpha x-\beta/x}\,dx,\qquad
 \alpha=\pi(1+2iH(j-z')),\quad \beta=\pi(1-2i\gamma J),
 \quad x_i=u_i/H .
\]
Both real parts equal \(\pi\). Use principal roots \(a_*=\sqrt\alpha,\ d_*=\sqrt\beta\) and set
\[
 w_\pm(x)=a_*\sqrt{x}\pm d_*/\sqrt{x},\qquad
 T_\pm(x)=e^{\pm2a_*d_*}\operatorname{erf}(w_\pm(x)).
\]
Here \(\operatorname{erf}(w)=2\pi^{-1/2}\int_0^w e^{-t^2}\,dt\). Writing brackets for endpoint differences, differentiation gives
\[
 Q_0=\frac{\sqrt\pi}{2a_*}[T_-+T_+],\qquad
 Q_{-1}=\frac{\sqrt\pi}{2d_*}[T_--T_+] .
\]
For \(m=0,1\), integrate the derivative of \(x^{m+1/2}e^{-\alpha x-\beta/x}\) to obtain
\[
 \alpha Q_{m+1}=(m+\tfrac12)Q_m+\beta Q_{m-1}
                         -[x^{m+1/2}e^{-\alpha x-\beta/x}].
\]
These formulas give all three requested moments.

To control precision, evaluate the differences \([T_\pm]\) directly. With \(\sigma\in\{1,-1\}\) chosen so \(\Re(\sigma w)\ge0\), the horizontal Gaussian tail gives
\[
 \operatorname{erf}(w)=\sigma\left[1-\frac2{\sqrt\pi}e^{-w^2}
                   B(\sigma w)\right],\qquad
 B(v)=\int_0^\infty e^{-t^2-2vt}\,dt .
\]
For \(w_+\) the sign is positive at both endpoints. The potentially large constant \(e^{+2a_*d_*}\) therefore cancels **before evaluation**. For \(w_-\) either sign can occur, but \(|e^{-2a_*d_*}|\le1\), since the arguments of \(a_*,d_*\) have magnitude less than \(\pi/4\). Ties can take either sign. The comparison for \(\Re w_-\) is an algebraic sign test after cancelling \(\sqrt\pi\): compare \(x^2(\sqrt{1+4H^2(j-z')^2}+1)\) with \(\sqrt{1+4\gamma^2J^2}+1\). Rational arithmetic and at most a fixed number of squarings, with sign checks, suffice. In every endpoint correction the exponential factor is exactly
\[
 e^{\pm2a_*d_*}e^{-w_\pm(x)^2}=e^{-\alpha x-\beta/x},
\]
whose modulus is at most one. This gives a formula with bounded exponential multipliers for either endpoint difference.

For completeness, \(B(v)\) can be evaluated for \(\Re v\ge0\) to absolute precision \(2^{-P}\) in bit work polynomial in \(P\) and \(\log(2+|v|)\), from an approximation of \(v\) with the corresponding guard bits. Truncate the integral at the integer \(T=\lceil C_6\sqrt{P+1}\rceil\). The absolute tail is bounded by \(\int_T^\infty e^{-t^2}\,dt\). On \([0,T]\), the ordinary exponential series through degree \(O(P+1)\) in \(t^2\) approximates \(e^{-t^2}\) to \(2^{-P}/(10T)\), on choosing a sufficiently large constant in the degree. Since \(|e^{-2vt}|\le1\), this also controls the integrated error. If \(|v|\ge1/2\), evaluate the resulting moments by
\[
 M_0=(1-e^{-2vT})/(2v),\qquad
 2vM_r=rM_{r-1}-T^r e^{-2vT}\quad(r\ge1).
\]
Factorials and powers in this recurrence cost \(O((P+1)\log(2+P))\) guard bits. For \(|v|\le2\) one may instead approximate \(e^{-2vt}\) by its Taylor polynomial and integrate the resulting polynomial directly. The two ranges overlap, so a coarse size comparison suffices. Perturbing an argument within the closed right half-plane costs at most a constant times the perturbation, by differentiation under the integral. Input approximations can have their real parts projected to that half-plane.

In the retained modes all arguments have magnitude at most \(\exp(O(L))\), and the square roots being inverted have moduli at least \(\sqrt\pi\). The fixed number of moment recurrences, the factor \(H\), the number of modes and the endpoint coefficients in (2) require at most polynomially many additional bits. Thus taking \(P=\operatorname{poly}(L)\) with a sufficiently large fixed polynomial pays all errors. The number \(K=O(M(1+|\gamma|)(1+CL)^2)\) is polynomial in \(V,L\). This proves the promised cost for (3) and then (1).

The same proof evaluates a single \(P_H(a/s+y,z)\) at a written offset \(0\le y\le V/H\). Replace (2) by the interval test \(l\le r/s+hy<l+1\) and retain the same gcd and phase. In both applications the admissible region is within \(V/H\) of a specified small-denominator center. Global angular coverage requires a separate estimate.
