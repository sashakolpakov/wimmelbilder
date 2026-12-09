# Fourier bound for a bounded response to one prime chart

Take a positive integer \(N\), a trusted odd prime \(d\nmid N\), and \(D=d^2\). Let \(1\le H\le\lfloor\sqrt N\rfloor\) and \(1\le B\le N/D\). For \(1\le w<H,\ d\nmid w\), put one point at \(Y_w=D^{-1}w^2\bmod N\). Let \(C_d(x)\) count these points in the circular half-open interval \([x,x+B)\). The point positions are distinct since \(w^2<N\). Fix any complex function \(g_d\) of the count with \(|g_d|\le1\), including the occupied-window indicator.

Write \(e(t)=\exp(2\pi i t)\) and \(\widehat f(h)=N^{-1}\sum_{x\bmod N}f(x)e(-hx/N)\). For a centered integer \(h\), \(|h|\le N/2,\ d\nmid h\), put \(J=32(1+H/D)\), \(L=4(2+\log D)\). Then
\[
 \left|\widehat{g_d(C_d)}(h)\right|
 \le {\pi\over 2d}\left(2JL+4J^2L^2\right).                       \tag{1}
\]
This individual estimate needs only the given odd prime \(d\) and \(\gcd(d,N)=1\). No factorization or primality assumption on \(N\) enters.

## Window geometry and exact weights

Use the same count for real starts \(X\). Away from integers it equals \(C_d(\lceil X\rceil\bmod N)\). Its integral Fourier coefficient with measure \(dX/N\) is consequently the discrete coefficient times \(\int_0^1e(ht/N)\,dt\), of modulus at least \(2/\pi\) at centered frequencies.

For each \(w\) let \(0\le l_w<D\) represent \(-N^{-1}w^2\bmod D\); the integer point is \(Y_w=(l_wN+w^2)/D\). Write \(DX/N=l+u,\ 0\le u<1\), and \(\delta=DB/N\le1\). At fixed \(u\), the measure over cells is \(1/D\), and the phase is \(e(-h(l+u)/D)\). The first cell contributes those \(w\) with \(l_w=l\) and \(u\le w^2/N<\min(1,u+\delta)\). The second contributes those with \(l_w=l+1\bmod D\) and \(0\le w^2/N<\max(0,u+\delta-1)\). These cut out two ordinary intervals in \([1,H)\), possibly empty, and include the circular wrap.

A contributing cell is a unit modulo \(d\) and has exactly two square roots \(s\bmod D\) of \(-Nl\), paired as \(\pm r\) with \(1\le r\le(D-1)/2\). Indeed two unit roots with the same square agree up to sign modulo \(d^2\), since \(d\) cannot divide both their sum and their difference. There are no admissible roots in the nonunit cells. A sum over occupied modular root classes thus uses weight \(1/2\) per root and \(1/4\) per pair of rooted cells. These weights concern modular representatives even when the selected physical intervals contain a different number of points.

At fixed \(u\), each interval count is constant on at most \(J\) pieces of the canonical \(r\)-range, restricted to \(d\nmid r\). To see this, write the physical representatives as \(w=\pm r+jD\). For each sign only \(-1\le j\le\lceil H/D\rceil+1\) need be considered. Membership for a fixed sign and \(j\) is an interval of \(r\)'s with at most two changes. In particular the piece bound includes a final truncated period. The mask for one piece on arbitrary \(s\bmod D\) is the union of the intervals for \(r,-r\), multiplied by \(\mathbf1_{d\nmid s}\). Its normalized Fourier coefficients have sum of absolute values at most \(L\): an interval on \(\mathbb Z/D\) has Fourier norm at most \(2+\log D\) by summing the geometric-series bound, and the unit mask has norm \(2(1-1/d)\). Fourier norm is submultiplicative.

## Complete sums and the adjacent-cell term

Put \(a=hN^{-1}\bmod D\). For one cell the phase is \(e(as^2/D)\). After expanding its interval masks the normalized complete sum with an additional linear term \(bs\) has magnitude at most \(1/d\). Squaring the sum and summing over differences uses \(D\mid 2a v\), which forces \(v=0\bmod D\). For the neighboring cell alone there is also the fixed phase \(e(h/D)\).

For two adjacent cells the roots satisfy \(t^2-s^2=c\bmod D,\ c=-N\). For every \(b,b'\bmod D\),
\[
 \left|D^{-1}\sum_{t^2-s^2=c\bmod D}
 e\left((as^2+bs+b't)/D\right)\right|\le 4/d.                    \tag{2}
\]
Indeed \(z=t+s\) is a unit and \(t-s=c/z\). Taking \(s=(z-c/z)/2,\ t=(z+c/z)/2\) in \(\mathbb Z/D\) gives a bijection with all \(d(d-1)\) units \(z\). The interval masks will impose the two individual unit restrictions. The phase polynomial on units is
\[
 P(z)=\tfrac a4(z-c/z)^2+\tfrac b2(z-c/z)+\tfrac {b'}2(z+c/z).
\]
Writing \(z=z_0+dv\), one has \(P(z)\equiv P(z_0)+dv P'(z_0)\bmod d^2\). The inner sum over \(v\bmod d\) vanishes unless \(P'(z_0)=0\bmod d\). Multiplication by \(z_0^3\) gives a quartic over the field \(\mathbb F_d\) with nonzero leading coefficient \(a/2\). At most four classes survive. Each contributes at most \(d\) before division by \(d^2\), proving (2).

For the two counts \(b_0,b_1\), expand \(g_d(b_0+b_1)\) as the constant \(g_d(0)\), the two one-cell differences \(g_d(b_i)-g_d(0)\), and their residual \(g_d(b_0+b_1)-g_d(b_0)-g_d(b_1)+g_d(0)\). The constant has zero cell sum. Each one-cell difference vanishes for an empty count and has modulus at most two. With weight \(1/2\) per representative, the two terms together cost at most \(2JL/d\). The residual vanishes when either count is zero. On at most \(J^2\) pairs of canonical pieces it is constant with modulus at most four. Weight \(1/4\), Fourier norm at most \(L^2\) and (2) give \(4J^2L^2/d\). Empty cells and rooted cells containing zero selected points both obey this decomposition. Integration over \(u\) and the discrete conversion prove (1).

## Averaging the charts

Take \(H=\lfloor\sqrt N\rfloor,\ B\asymp\sqrt N,\ M=\lfloor\sqrt{N/B}\rfloor\), and average uniformly over odd primes \(M/2<d\le M\) coprime to \(N\). Their number is \(\gg M/\log M\) for large \(N\). One elementary proof uses \(\vartheta(x)=\sum_{p\le x}\log p\). A dyadic binomial bound gives \(\vartheta(x)-\vartheta(x/2)\le x\log 2+O(\log(x+1))\), whence \(\vartheta(x)\le2x\log 2+O(\log^2(x+1))\). Put \(m=\lfloor M/2\rfloor\). In \(\binom{2m}{m}\ge4^m/(2m+1)\), primes up to \(\sqrt{2m}\) contribute \(O(\sqrt m\log m)\) to its logarithm by the factorial valuation formula. Larger primes have exponent at most one, and none from \((2m/3,m]\) occur. Subtracting \(\vartheta(2m/3)\) and the small-prime error leaves \(\vartheta(2m)-\vartheta(m)\gg m\). Only \(O(\log N/\log(M/2))=O(1)\) primes in the interval divide \(N\).

Likewise each fixed nonzero centered \(h\) has at most \(O(1)\) such prime divisors. Bound their individual coefficients by one; for the others use (1) with \(H/D=O(1)\). Uniformly in \(h\ne0\),
\[
 \mathbb E_d\left|\widehat{g_d(C_d)}(h)\right|
       \ll N^{-1/4}(1+\log N)^2 .
\]
This bounds also the coefficient of the averaged response. It permits a different bounded count response for each chart. Joint processing of counts across several charts and the conditional law of a returned root record lie outside the estimate.
