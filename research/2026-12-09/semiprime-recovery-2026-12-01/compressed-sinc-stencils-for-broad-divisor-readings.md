# Compressed sinc stencils for broad divisor readings

This note acquires one smooth divisor convolution using only polynomially many broad-height point readings. The stencil has a numerical number of integer addresses, but is summed by polynomial interpolation and integer power sums. The operand square stays fixed throughout. The corresponding Hecke second channel remains separate; no all-input factoring algorithm or fast evaluation of the native unit-height resolvent is claimed.

Let \(N\ge2\), \(b\ge1\), and \(p\ge1\) be integers, with
\[
 L=\operatorname{bitlen}N,\quad \ell=\operatorname{bitlen}p,\quad
 S=b+L+\ell+20,\quad m=64S^2.
\]
Assume \(p\ge12m\). Put \(\operatorname{sinc}t=\sin(t)/t\), with its removable value at zero, and define
\[
 a_j=\operatorname{sinc}(\pi j/p)^{2m}\cos(4\pi m j/p),\qquad
 \mathcal A_{p,m}(N)=\sum_{n\ge1}\sigma_1(n)a_{pN-n}.                 \tag{1}
\]
Then \(a_0=1\) and \(a_{p r}=0\) for every nonzero integer \(r\). The series is absolutely convergent. There is a deterministic algorithm returning (1) to absolute error \(2^{-b}\), with bit cost
\[
       (1+N/p)\operatorname{poly}(b,L,\ell).                       \tag{2}
\]
The polynomial is fixed and can have a large absolute degree. In particular, (2) is a statement about the full first channel, not merely about individual stencil coefficients. Primality of \(p\) is not needed for this theorem. Its proof uses the actual [broad-height Bessel supplier](../broad-height-product-resolvents-from-a-short-bessel-sum.md), with the fixed-square extension proved below. The later Hecke identity requires \(p\) prime.

## 1. The fixed-square broad point source

For an integer \(B\ge p\), a rational real center \(c\in[-B,B]\), and requested precision \(2^{-q}\), write
\[
 V_{B,p}(c)=\sum_{1\le x,y\le B}\frac{p x}{(xy-c)^2+p^2}.
\]
The proof of the linked broad-height supplier gives this value at cost
\[
       (1+B/p^2)\operatorname{poly}(q,\log(B+2),\operatorname{bits}c,\ell). \tag{3}
\]
Here are the changes needed from its native integer-center statement. Use the same regularized trace at \(w=-c+ip\). For every \(|c|\le B\),
\[
 \Re\sqrt w=\frac{p}{\sqrt{2(\sqrt{c^2+p^2}+c)}}\ge\frac{p}{3\sqrt B}.
\]
Thus its Bessel tail has length \(O((1+B/p^2)(q+\log(B+2)+1)^2)\), with exactly the same scaled scalar evaluation and divisor sieve. Rational \(c\) changes only its written height. The calibration constant is unchanged. For the correction from the infinite trace to the fixed square, every exterior nonunit-axis product is at least \(2(B+1)\), and
\[
       \frac{|c+ip|}{2(B+1)}\le\frac1{\sqrt2}.
\]
The reciprocal-power expansion therefore converges geometrically. The unit-axis exterior has \(n>B\ge c\), so the same dyadic rational panels apply. Its infinite tail is cut at a bound of logarithmic size \(O(q+\log(B+2))\). This proves (3), including centers that are negative or smaller than the height. No new curved cutoff is introduced.

The function \(V_{B,p}(c)\) is rational-holomorphic in the strip \(|\Im c|<p\). If \(A_B=\sum_{x,y\le B}x\le B^3\), then
\[
       |V_{B,p}(c)|\le4A_B/p\qquad(|\Im c|\le p/2),                \tag{4}
\]
since each of the two denominator factors has modulus at least \(p/2\). Point evaluations used for interpolation below are at real rational centers; (4) is only their analytic error certificate.

## 2. A compact Fourier window and its inverse coefficients

Let \(\rho_m\) be the probability density obtained by convolving \(2m\) copies of the uniform density on \([-1/2,1/2]\), and set
\[
 w_m(v)=\tfrac12[\rho_m(v-2m)+\rho_m(v+2m)].
\]
It is supported on \(m\le|v|\le3m\), has integral one, and has degree-\((2m-1)\) polynomial pieces with integer knots. Its coefficients are rational of bit height \(O(m\log(m+2))\), for example by
\[
 \rho_m(v)=\frac1{(2m-1)!}\sum_{a=0}^{2m}(-1)^a\binom{2m}{a}
                       (v+m-a)_+^{2m-1}.
\]
For \(|\theta|\le\pi\), define \(P(\theta)=p w_m(p\theta/(2\pi))\), and extend periodically. Its Fourier coefficient at \(j\) is exactly \(a_j\). Its support satisfies
\[
       2\pi m/p\le|\theta|\le6\pi m/p\le\pi/2.                    \tag{5}
\]
Thus the support avoids both zero and the periodic seam.

For \(\kappa_p(j)=p/(p^2+j^2)\), direct integration gives
\[
 \widehat\kappa_p(\theta)=\pi\frac{\cosh(p(\pi-|\theta|))}{\sinh(\pi p)}.
\]
Put \(F=P/\widehat\kappa_p\) and let \(f_j\) be its Fourier coefficients. After \(v=p\theta/(2\pi)\),
\[
 f_j=f(j/p),\qquad
 f(t)=\int w_m(v)J_p(v)e^{-2\pi i t v}\,dv,                         \tag{6}
\]
where on either signed support interval the stable expression is
\[
 J_p(v)=\frac1\pi e^{2\pi|v|}
              \frac{1-e^{-2\pi p}}{1+e^{-2\pi p+4\pi|v|}}.          \tag{7}
\]
There is no formation of \(e^{+\pi p}\), and no numerical-\(p\) precision requirement. In (7), \(|v|\) means the appropriate analytic signed variable on each interval, not a complex absolute value.

The function \(f\) is entire of exponential type at most \(6\pi m\). On disks of radius \(1/16\) around either real support interval, \(|J_p|\le e^{20m}\). The denominator in (7) is bounded away from zero there because \(p\ge12m\). Also \(\|w_m^{(r)}\|_1\le2^r\) for \(0\le r\le2m-2\), by differentiating the uniform convolutions in the distributional sense. Cauchy's estimate and Leibniz's rule give
\[
 \|(w_mJ_p)^{(r)}\|_1\le2e^{20m}r!16^r.
\]
Integration by parts is valid without endpoint terms. Taking \(r=2m-2\) yields
\[
       |f(t)|\le e^{21m}(6m/|t|)^r\quad(t\ne0).                   \tag{8}
\]
In particular, with \(W=p m^{10}\), the integral test gives
\[
 \sum_{|j|>W}|f_j|
 \le\frac{2p e^{21m}(6m)^r m^{-10(r-1)}}{r-1}
 \le p\,2^{-4m}.                                                  \tag{9}
\]
For the last inequality, \(m\ge16\), \(\log_2m\ge4\), and \(r=2m-2\) suffice: the base-two logarithm of the prefactor after removing \(p\) is at most \(113-35m\). In particular \(f\in\ell^1(\mathbb Z)\) as a coefficient sequence, and
\[
                  f*\kappa_p=a                                  \tag{10}
\]
holds exactly by the Fourier identity. All these sequences are even and real.

## 3. Both tails: the infinite divisor sum and the finite stencil

Set \(C=pN\), \(W=p m^{10}\), and \(B=C+W\). Let
\[
 b_n=\sum_{xy=n,\ 1\le x,y\le B}x.
\]
For \(1\le n\le B\), \(b_n=\sigma_1(n)\); for all positive \(n\), \(0\le b_n\le\sigma_1(n)\). The series (1) is absolutely convergent since \(\sigma_1(n)\le n^2\) and \(|a_j|\le\min(1,(p/|j|)^{2m})\). The entire omitted infinite tail, not just the mass inside the square, obeys
\[
\begin{split}
 \left|\mathcal A_{p,m}(N)-\sum_n b_n a_{C-n}\right|
 &\le\sum_{u>W}(C+u)^2(p/u)^{2m}\\
 &\le2p^{2m}\left[\frac{C^2W^{1-2m}}{2m-1}
                      +\frac{W^{3-2m}}{2m-3}\right]\\
 &\le2B^2p\,m^{-10(2m-1)}\le B^3 2^{-4m}.                         \tag{11}
\end{split}
\]
We define \(\sigma_1(n)=0\) for nonpositive integers when using the index \(C-j\); there are no unaccounted negative-target terms.

By (10), with absolute interchange justified by the finite histogram and \(f\in\ell^1\),
\[
       \sum_n b_n a_{C-n}=\sum_{j\in\mathbb Z}f_j V_{B,p}(C-j).
\]
Because \(0\le V_{B,p}(c)\le B^3/p\) on the real line, (9) bounds the error from restricting this sum to \(|j|\le W\) by another \(B^3 2^{-4m}\). Both tails together are below \(2^{-b-10}\). Indeed \(\log_2B\le \ell+L+1+10\log_2m\), and the prescribed \(m=64S^2\) gives this inequality with ample slack. Notice that changing the native square as \(j\) varies would not justify this argument: every reading in the retained sum concerns exactly \([1,B]^2\).

## 4. Summing the numerical stencil in polynomial work

Each value \(f(t)\), for rational \(|t|\le m^{10}+1\), is computable to precision \(2^{-q}\) in polynomial work in \(m,q,\ell,\operatorname{bits}t\). To see this directly, use the explicit polynomial pieces of \(w_m\) in (6). On each unit interval the integrand is the product of that polynomial, (7), and an elementary exponential. Its analytic extension to disks of a fixed radius, separately for each signed piece, is bounded by
\[
                   \exp(O(m\log(m+2)+|t|+1)).
\]
Polynomial interpolation and exact integration of polynomials therefore use polynomial degree and precision. No numerical-\(p\) subdivision is present. For \(e^{-2\pi p}\), a comparison with the requested precision allows direct omission when it is sufficiently small; otherwise its argument is numerically polynomial in that precision. The positive exponent in (7) is only \(O(m)\). This also pays all elementary function and denominator guard bits. Spline knot endpoints are assigned once; polynomial pieces need no analytic agreement across a knot for this integration procedure.

Consider, as a function of the complex variable \(z\),
\[
                  Q(z)=f(z/p)V_{B,p}(C-z).                        \tag{12}
\]
For every real center and \(|\Im z|\le p/(64m)\), (4), (6), and (7) give
\[
                  |Q(z)|\le 4B^3e^{21m}/p.                       \tag{13}
\]
The harmless bound is uniform even outside the real center interval; only its imaginary part is used here. Point calls below remain within \([-B,B]\).

If \(p<1024m\), then \(2W+1\le2048m^{11}+1\), so direct evaluation of every retained summand already has polynomial inventory. Otherwise partition the consecutive integer addresses \([-W,W]\) into blocks of length at most \(\lfloor p/(512m)\rfloor\). There are \(O(m^{11})\) blocks. Each block's real half-width is at most \(p/(1024m)\), while a disk of radius \(p/(64m)\) around its midpoint obeys (13).

Interpolate \(Q\) on each block at real rational equally spaced nodes of degree
\[
 D=\left\lceil100\left(b+\lceil\log_2(B^3+1)\rceil+
               \lceil\log_2(2W+2)\rceil+m+20\right)\right\rceil.   \tag{14}
\]
A constant or singleton block can be handled directly. For the other blocks the Cauchy interpolation remainder has geometric ratio at most \(2/15\), since the interpolation disk radius is at least sixteen times the half-width. Equations (13)--(14) bound the pointwise error by \(2^{-b-8}/(2W+1)\). The Lagrange basis has absolute sum at most \((2e)^D<8^D\) on the real block. Evaluating each node to absolute error at most
\[
                     2^{-b-3D-\lceil\log_2(2W+2)\rceil-20}       \tag{15}
\]
therefore pays the additional node error. Compute (12) using (3) and (6); bounds \(|f|\le e^{21m}\), \(|V|\le B^3/p\) show that only polynomially many further guard bits are needed for their product.

The resulting polynomial is summed over all integer addresses in its block by exact integer power sums. The interpolation nodes, polynomial coefficients, address endpoints and power sums have polynomial bit height in \(D,\log(B+2),\ell\); thus the sum is not performed by enumerating its numerical number of integers. Summing all block errors remains below \(2^{-b-6}\). Together with (11), (9), and a final dyadic rounding this proves the stated absolute accuracy.

For the invoice, \(m=O(S^2)\), \(\log B+\log W=O(S+\log S)\), \(D=O(S^2)\), and the number of calls is \(O(m^{11}(D+1))\). Every real center has polynomial written height and \(|c|\le B\). Each broad call costs (3), with
\[
       1+B/p^2=1+N/p+m^{10}/p
                    \le (1+N/p)(1+m^{10}).
\]
All remaining elementary quadratures, precision guards and exact polynomial sums are polynomial in \(S\). This proves (2), including the written bit growth of the center and the padded square. There is no hidden factor proportional to the numerical value of \(p\).

## 5. The separate second channel

Now assume \(p\) is prime. Define \(\sigma_1(u)=0\) for nonpositive integers. Multiplicativity at the \(p\)-power part gives
\[
 (p+1)\sigma_1(u)-\sigma_1(pu)
       =p\,\mathbf1_{p\mid u}\sigma_1(u/p).
\]
The cardinal zeros of (1) consequently give the exact absolutely convergent identity
\[
 (p+1)\mathcal A_{p,m}(N)
       -\sum_{j\in\mathbb Z}a_j\sigma_1(p^2N-pj)=p\sigma_1(N).      \tag{16}
\]
Only the first channel has been acquired above. Multiplication by \(p+1\) in an attempted receiver costs another \(O(\log p)\) accuracy bits, which the first-channel algorithm permits. The [native integer-center reduction](../divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md) is an earlier arithmetic filtering receiver with a different acquired-input promise.

The residue mask in the second channel has a short description, but its scaling is material. For the absolutely convergent regularized sums
\[
 S_h(T)=\sum_{n\ge1}\sigma_1(n)
              [\kappa_h(n-T)-h/n^2],
\]
prime multiplicativity and \(\kappa_h(pv)=p^{-1}\kappa_{h/p}(v)\) give
\[
 \sum_{p\mid n}\sigma_1(n)[\kappa_h(n-T)-h/n^2]
   =\frac{p+1}{p}S_{h/p}(T/p)
                 -\frac1p S_{h/p^2}(T/p^2).                      \tag{17}
\]
This is also the physical inclusion-exclusion of \(p\mid x\) and \(p\mid y\); their intersection scales both operands. At \(T=p^2N\) and \(h\asymp p^2\), the last term has height comparable to one at \(N\). Applying the exact cardinal taps in (16) makes that intersection exactly \(p\sigma_1(N)\). No paid all-alias contraction follows from this identity.

There is a precise conditioning check for the proposed direct second multiplier. Since the constant Fourier coefficient of \(P\) is one, some \(\phi\) has \(|P(\phi)|\ge1\). Among its \(p\) preimages under \(\theta\mapsto p\theta\) there is one with \(|\theta|\ge\pi-\pi/p\). At that point, for every \(h_i\ge h\ge1\),
\[
       |\widehat\kappa_{h_i}(\theta)|
          \le7e^{-\pi h(1-1/p)}.
\]
Therefore any exact finite paired-height representation
\(\sum_i F_i\widehat\kappa_{h_i}=P(p\theta)\), with absolutely summable coefficient lists \(f_i\), satisfies
\[
        \sum_i\|f_i\|_1\ge\tfrac17e^{\pi h(1-1/p)}.                \tag{18}
\]
This covers two heights as well as any finite number of them. It prices the worst-case absolute-error amplification of this exact linear-multiplier implementation. It is not a lower bound on arbitrary arithmetic combinations, scalar-specific algorithms, or another joint representation. The first-channel construction avoids (18) because its actual multiplier is \(P(\theta)\), supported near frequencies of size \(m/p\), rather than the replicated \(P(p\theta)\).

Thus the acquired operation is a finely evaluated, polynomially compressed first sinc stencil. An affordable evaluation of the second channel, preserving the exact arithmetic information in (16), remains missing.
