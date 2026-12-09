# Gaussian cusp rows with prime-square denominators

Let \(m,N\) be integers with \(m\ge12,\ q=2^m,\ 0<N\le q/(64m)\), and put \(8m\le V\le16m,\ W=8\sqrt m\). Take \(V\) rational or the native \(2\pi m/\log 2\). Write \(e(z)=\exp(2\pi iz)\), \(\xi=N/q,\ t=2\pi V/q\), and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). For one positive denominator \(c\le C_*=\sqrt{q/m}\) consider the unnormalized permuted Gaussian row
\[
 Z_c=\sum_{h\bmod c}^{*}\ \sum_{a\in\mathbb Z\ {\rm odd}}
   e(-Na/q)e^{-(a-qh/c)^2/(2W^2)} A((a+iV)/q).
\]
Changing a representative of \(h\) translates the infinite grid by a multiple of \(q\). For each supplied prime square \(c=p^2\le C_*\), \(Z_c\) can be computed to absolute error \(2^{-b}\) in expected bit work polynomial in \(m,b+1\) and the written length of \(V\). Randomness is used only to find finite-field square roots and never affects the accuracy guarantee. All prime squares in the range can be listed by sieving through \(C_*^{1/2}\), with their per-row work then paid separately. [Gaussian row definition](gaussian-windows-on-the-permuted-cusps-of-the-heat-coefficient.md) · [Native Fourier coefficient](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

## Poisson summation on the odd numerators

Put \(s=a-qh/c,\ G(s)=e^{-s^2/(2W^2)}\), and define
\[
\begin{aligned}
 B_c(s)&=\frac1{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                              -\frac{6iq}{\pi(s+iV)}\right),\\
 f_0(s)&=G(s)B_c(s),\\
 f_\ell(s)&=G(s)\frac{q^2}{c^2(s+iV)^2}\,
             e\!\left(-\frac{\ell q}{c^2(s+iV)}\right)
                   \qquad(\ell\ge1).
\end{aligned}
\]
A determinant-one matrix with bottom row \((c,-h)\) has top-left entry \(-\bar h\bmod c\). It sends \((a+iV)/q\) to \(-\bar h/c-q/[c^2(s+iV)]\) modulo one. The weight-two transformation therefore gives \(G(s)A((a+iV)/q)=f_0(s)+\sum_{\ell\ge1}\sigma_1(\ell)e(-\ell\bar h/c)f_\ell(s)\). Use the trivial character when \(c=1\). [Cusp transformation for \(A\)](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive)

Write \(\widehat f(v)=\int_{\mathbb R}f(s)e(-vs)\,ds\), \(c_c(u)=\sum_{h\bmod c}^{*}e(uh/c)\) and \({\rm Kl}_c(u,v)=\sum_{h\bmod c}^{*}e((uh+v\bar h)/c)\). Poisson summation on \(s=1-qh/c+2\mathbb Z\) gives
\[
 Z_c=\frac12\sum_{j\in\mathbb Z}(-1)^j
 \left[c_c(n_j)\widehat f_0(v_j)
   +\sum_{\ell\ge1}\sigma_1(\ell)\,{\rm Kl}_c(n_j,\ell)\widehat f_\ell(v_j)\right],
 \qquad n_j=N+jq/2,\quad v_j=\xi+j/2 .
\]
Indeed the grid translation contributes \((-1)^j e(-jq h/(2c))\), while the projector contributes \(e(-Nh/c)e(-\xi s)\). Simultaneous negation of the two Kloosterman arguments preserves the sum. This derivation applies to even and odd \(c\).

For absolute convergence and numerical truncation put \(h_y(x)=q y/[c^2(x^2+y^2)]\), where \(y=V+\Im s\). The reciprocal exponential in \(f_\ell\) has modulus \(e^{-2\pi\ell h_y(\Re s)}\). For \(|\Im s|\le V/2\) and \(c\le C_*\),
\[
 1+h_y(x)^{-1}\le C(1+x^2/m^2),\qquad
 \sum_{\ell\ge1}\sigma_1(\ell)e^{-2\pi\ell h_y(x)}
       \le C(1+h_y(x)^{-1})^3 .
\]
These inequalities follow from \(c^2\le q/m,\ y\asymp m,\ \sigma_1(\ell)\le\ell^2\). Thus even the entire transformed series on the real tails is bounded by a polynomial in \(x,m,q\) times the Gaussian. For each \(v\ne0\) shift the integral to \(\Im s=-\operatorname{sign}(v)V/2\), keeping the poles outside the strip. Gaussian integration, including the polynomial factor, gives
\[
 |\widehat f_0(v)|+\sum_{\ell\ge1}\sigma_1(\ell)|\widehat f_\ell(v)|
 \le C W\left(1+\frac qV+\frac{q^2}{c^2V^2}\right)
              e^{V^2/(8W^2)-\pi V|v|}.
\]
At \(v=0\) the real line gives the same bound. These estimates justify the exchanges in the row identity. In particular \(V^2/(8W^2)\le m/2\) and \(\pi V(1/2-\xi)\ge4\pi m-\pi/8\). Using the elementary bound \(c\) for each finite sum, **all** \(j\ne0\) together contribute \(O(q^{-10})\) even summed in absolute value over every integer \(c\le C_*\). Indeed \(\sum_{c\le C_*}c=O(q)\) and each further unit of \(|j|\) gains at least \(4\pi m\) in the exponent.

## Per-row bit cost

For requested raw precision \(2^{-b}\), take \(J=\lceil C(1+b/m)\rceil\) in \(|j|\le J\) by the preceding bound. In the remaining real integrals restrict to \(|s|\le T=C'W\sqrt{b+m+1}\), rounding \(T\) upwards to an integer. The real-tail bound on the whole \(\ell\)-sum pays for all \(O(J+1)\) integrals and their multiplicities, on choosing \(C'\) sufficiently large. In the core \(h_V(s)\ge c_1 m/(b+m+1)\). The geometric tail with polynomial weights now permits \(\ell\le E=\lceil C''(b+m+1)^2/m\rceil\). Absolute constants can make each of these three errors at most \(2^{-b-3}\), accounting for the prefactors of polynomial size in \(q,b+1\). The values \(\sigma_1(\ell)\) through \(E\) follow by a sieve.

Each remaining integral is computable by real-node polynomial interpolation on panels of length at most \(1/4\), followed by integrating each polynomial. Fixed enlarged disks about the panels avoid the pole, the reciprocal exponential has modulus at most one, and the linear Fourier exponential grows by at most \(e^{O(1+J)}\) on these disks. The Gaussian and rational factors have modulus \(O(q^2)\) there before the linear exponential. Chebyshev interpolation thus gives the required absolute errors in polynomial degree and bit precision. At real nodes the exponent arguments have bit lengths polynomial in \(b,m\) and the input lengths, allowing ordinary phase reduction and truncation of tiny exponentials. Divide the remaining error among the polynomially many calls, charging \(O(m+\log(b+2))\) guard bits for finite sums and divisor marks.

At \(c=p^2\) the elementary multiplier is given exactly by \(c_{p^2}(u)=p^2{\bf1}_{p^2\mid u}-p{\bf1}_{p\mid u}\). For \(p\) odd, split each unit as \(a+pk\), \(a\in\{1,\ldots,p-1\}\). Summing over \(k\bmod p\) leaves
\[
 {\rm Kl}_{p^2}(u,\ell)=p\sum_{\substack{a\bmod p,\ a\ne0\\ua^2=\ell\bmod p}}
           e((ua+\ell\bar a)/p^2),
\]
with the inverse of the chosen representative taken modulo \(p^2\). Mixed divisibility by \(p\) gives zero. For two units at most two roots remain. To find them, test the quadratic character of \(\ell/u\). For a nonzero square \(v\), draw \(t_0\bmod p\) until \(D=t_0^2-v\) is a nonsquare. There are \((p-1)/2\) such choices since \((t_0-z)(t_0+z)=v\) has \(p-1\) solutions and \(t_0^2=v\) has two. In \(\mathbb F_{p^2}=\mathbb F_p[\sqrt D]\), the element \((t_0+\sqrt D)^{(p+1)/2}\) squares to \(v\) by the norm identity and so is a root in \(\mathbb F_p\). All powering is binary. When both coefficients are divisible by \(p\) and \(\ell\ge1\), direct enumeration costs at most \(p^2\le E^2\). For \(p=2\) enumerate the units modulo four. This proves the per-row cost for every \(N\). [Related stationary split on a prime-power modulus](the-primitive-dyadic-heat-derivative-and-its-paired-frequencies.md#what-an-index-prefix-can-contribute)

## Signed weight available to coprime prime squares

Normalize by \(2e^{tN}/q\), with \(e^{tN}=O(1)\). If \(p\nmid N\), the \(j=0\) elementary term vanishes and \(|{\rm Kl}_{p^2}(N,\ell)|\le2p\) for every \(\ell\ge1\). On the real core \(|s|\le128m\) put \(D_c=q/(mc^2)\ge1\). Here \(h_V(s)\ge c_2D_c\), and \(\sum_{\ell\ge1}\ell^2 e^{-2\pi\ell h_V(s)}\le C e^{-c_3D_c}\). On the complementary real tails the preceding polynomial majorant and half the Gaussian give \(O(q^{-10})\) after normalization, even after summing over all the denominators. Thus one coprime prime square contributes in normalized absolute value at most
\[
 C\,\frac{q}{m^{3/2}c^{3/2}}e^{-c_3q/(mc^2)}+O(q^{-10}).
\]
This uses \(W\asymp\sqrt m\), the factor \(q^2/(c^2V^2)\), and the complete-sum bound \(2\sqrt c\).

Write \(X=(q/m)^{1/4}\). For \(2^{-i-1}X<p\le2^{-i}X\), summing \(p^{-3}\exp[-c_3(X/p)^4]\) gives \(O(X^{-2}2^{2i}e^{-c_3 2^{4i}})\) just by counting positive integers up to \(2^{-i}X\). Consequently any complex weights \(|w_p|\le1\), including weights chosen separately for each input, satisfy
\[
 \left|\frac{2e^{tN}}q\sum_{p\le X,\ p\nmid N}w_p Z_{p^2}\right|
       \ll \frac{\sqrt q}{m}.
\]
On the native length bands \(N\asymp q/m\) this is \(o(\sqrt N)\). For composite \(N\), a divisor pair with smaller member the least prime factor supplies a proper divisor at least \(\sqrt N\), including the square case. Thus \(N+1\) plus any such normalized weighted sum differs from \(\sigma_1(N)\) by at least \(\sqrt N-o(\sqrt N)\) in absolute value. The complete native normalized heat coefficient differs from \(\sigma_1(N)\) by \(o(1)\) on these bands. A supplied \(p\mid N\) in the range can instead be checked by a gcd. The estimate concerns the coprime prime-square contribution at the stated normalization, includes overlaps with their given weights, and leaves other Gaussian denominators and the signed complement unrestricted. [Native alias bound](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md#exact-identity-and-rounding)
