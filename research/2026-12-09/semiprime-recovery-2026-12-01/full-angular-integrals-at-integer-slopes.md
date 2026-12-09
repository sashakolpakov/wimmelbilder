# Full angular integrals at integer slopes

A change of spatial label makes a full angular integral of the reflected pair computable, even when the modulation frequency is exponentially large in the input bit length. The price below applies to any one requested slope. A finite sum over slopes approximates a positive weighted divisor count, with a uniform absolute error bound for the whole array. This gives a separate test of what the single-slope measurements supply for factoring.

Use \(e(t)=\exp(2\pi i t)\), \(N\ge3\), a rational height \(1\le H\le2N\), and positive integers \(b,s\). Set
\[
 A_h=(x^{1/2}+x^{3/2})e^{-\pi(x+1/x)},\qquad x=h/H.
\]
Write \(P_{M,H}(u,z)=\sum_{h\ge1} A_h e(hz+\lfloor hu\rfloor M/h)\mathbf1_{(\lfloor hu\rfloor,h)=1}\). Define
\[
 T_s(z)=\int_0^1\!\int_0^1 e(-2bNu)\,
     P_{bN,H}(u,y+z+2bsu)\overline{P_{bN,H}(-u,y)}\,dy\,du .
 \tag{1}
\]
The height stays fixed as the input phase and the spatial slope change. [Original primitive angular reading](primitive-angular-readings-and-the-factor-coefficient.md) [Ordinary reflected correlation](reflected-angular-correlation-and-its-coprime-background.md)

## Exact integration on angular cells

Spatial orthogonality leaves equal row indices. Write \(hu=n+v\), \(0<v<1\). The two primitive gates require \((n(n+1),h)=1\). The relative phase from the readings is \(e(bN(2n+1)/h)\). Multiplying by \(e((2bsh-2bN)u)\) gives \(e(bN/h)e(2b(s-N/h)v)\) since \(2bsn\) is an integer. Integrating over \(v\) removes the remaining constant phase, using \(e(bs)=1\). Thus, with \({\rm sinc}(t)=\sin(\pi t)/(\pi t)\) and \({\rm sinc}(0)=1\),
\[
 T_s(z)=\sum_{h\ge1} A_h^2\rho(h)e(hz)\,
                  {\rm sinc}\big(2b(s-N/h)\big),
 \qquad \rho(h)=\prod_{\ell\mid h,\ \ell\ {\rm prime}}(1-2/\ell).
 \tag{2}
\]
The product equals the fraction of adjacent unit pairs modulo \(h\), by the Chinese remainder theorem. It is zero for even \(h\). The empty product at \(h=1\) is one. The absolutely summable row weights justify interchanging sums and integrals.

## Evaluating a prescribed slope

For \(0<\epsilon,\delta<1/2\) and a requested rational \(z\), the bit work to estimate (1) to absolute error \(\epsilon\) with failure probability at most \(\delta\) is polynomial in
\[
 \log(2Nbs),\quad {\rm bits}(H,z),\quad
 1+H^2/(bN),\quad \epsilon^{-1},\quad \log(2/\delta)
\]
in expectation. At \(H=\lceil\sqrt N\rceil\) this holds for **every** positive integer \(b,s\) with only their bit lengths charged. It also holds at all trial heights \(H\le2N\) if \(b\ge4N\).

For \(j=0,1,2\), \(x^j A(x)^2\le 4 e^{-x}\) for \(x>0\), by expanding \(A(x)^2\) and bounding \(x^k e^{-5x}\le1\) for \(1\le k\le5\). Truncate (2) to \(1\le h\le T=\lceil C H\log(2H/\epsilon)\rceil\), choosing an absolute \(C\) so the whole tail costs at most \(\epsilon/4\). Isolate the integer \(h_0\in[1,T]\) nearest to \(x_0=N/s\), with a fixed tie rule. Partition the other integers into shells \(D\le |h-h_0|<2D\), \(D=1,2,4,\ldots\). Every nonempty shell has at most \(4D\) integers and is a union of at most two explicit intervals. On a shell \(|h-x_0|\ge D/2\), including when \(x_0\) is outside the truncated range. The bound
\[
 \frac1{|s-N/h|}=\frac{hx_0}{N|h-x_0|}
             \le\frac hN+\frac{h^2}{N|h-x_0|}
 \tag{3}
\]
therefore controls the sampler uniformly in the distance of the resonance from the band.

In each shell draw \(h\) uniformly and multiply its summand by the shell size. Use one independent uniform \(n\bmod h\) and the bounded indicator \(\mathbf1_{(n(n+1),h)=1}\) in place of \(\rho(h)\). The result is unbiased for that shell. Use the same indicator for the singleton \(h_0\). By \(|{\rm sinc}(t)|\le\min(1,1/(\pi|t|))\), (3) and the weight bounds, each ordinary shell output is at most
\[
 C_1(DH+H^2)/(bN)
       \le C_2(1+\log(2H/\epsilon))\,H^2/(bN)
\]
in modulus. The singleton output is at most four. One round summed over \(O(1+\log T)\) shells has polynomial magnitude in the claimed parameters. Independent rounds and Hoeffding's inequality for the real and imaginary parts give the required success probability. Use integer arithmetic to test a zero sinc argument and reduce every rational phase modulo its period. The nonzero sinc arguments have magnitude at least \(2b/T\) and bit length polynomial in the written inputs and \(\log(2/\epsilon)\). The shell multiplier costs \(O(\log T)\) additional precision bits. Exponentials smaller than the allowed absolute summand error may be truncated. These choices permit a total numerical error below \(\epsilon/4\) in every round. Only elementary arithmetic, function evaluation and gcd tests are used.

## What summing the slopes would measure

For positive integer centers the contribution of any \(h\mid N\) in (2) vanishes except at \(s=N/h\). Define
\[
 V_s(z)=
 \begin{cases}
 A_{N/s}^2\rho(N/s)e((N/s)z),&s\mid N,\\
 0,&s\nmid N .
 \end{cases}
\]
For every \(S\ge1\) and every \(z\),
\[
 \sum_{1\le s\le S}|T_s(z)-V_s(z)|
     \ \ll\ \frac{H^2+H(1+\log(2S))}{b}.
 \tag{4}
\]
In fact, if \(h\nmid N\), its distance \( |s-N/h| \) from the nearest center is at least \(1/h\). After the nearest center in the interval, the remaining reciprocal distances sum to \(O(1+\log(2S))\) by counting at most two integers in each unit-distance shell (treating the second nearest, at distance at least \(1/2\), separately). Apply the sinc bound, then \(\sum_h A_h^2\le4H\) and \(\sum_h h A_h^2\le4H^2\). This proves (4) without a limit in the slope parameter. For instance \(b=N^3\), \(H\le2N\), and \(S\le N\) give error \(O(1/N)\) across the **entire** finite array. The description of this modulation takes \(O(\log N)\) bits.

Here is the resulting bulk measurement question. Take \(z=0\). At each recursive node handle \(1\), test primality, and perform trial division through \(4\lceil\log_2N\rceil\) before treating the remaining composite. Split possible small divisors into the public dyadic bands \([L,2L)\cap[2,\lfloor\sqrt N\rfloor]\), \(L\) a power of two, and set \(H=N/L\) within that band. For a divisor \(s\) in the band, \((N/s)/H\in(1/2,1]\), so \(A_{N/s}^2\ge e^{-5\pi}\). Also \(\rho(N/s)\ge1-2\sum_{\ell\mid N,\ \ell\ {\rm prime}}1/\ell\ge1/2\). Denote \(c_0=e^{-5\pi}/2\). The ideal real sum of \(V_s(0)\) over any subinterval of the band is zero if it has no divisor and at least \(c_0\) if it has one. By (4), for sufficiently large inputs the corresponding sum of \(T_s(0)\) differs by less than \(c_0/8\). A procedure estimating a **requested interval sum** to \(c_0/8\) absolute error would therefore permit bisection for a proper divisor. There are \(O(\log N)\) band and bisection tests per split. A high-probability per-test estimate with inverse-polynomial failure, verification of every divisor, bounded passes with fresh restarts, and recursion retain a quarter-exponent cost if the interval procedure has that cost. Small inputs can be handled directly.

The one-slope routine above charges separately for each requested center. For a long subinterval the number of centers can be of order \(\sqrt N\). Formula (4) identifies the missing bulk operation precisely. Indeed, testing divisibility already identifies the exact support of \(V_s\) at any prescribed \(s\). A whole interval sum at the stated accuracy contains additional information. Earlier bilinear Fourier readings isolate exact products by taking a Fourier coefficient of the product phase. [Earlier product-phase measurements](equal-strength-fourier-labels-at-every-factor-ratio.md)

## Testing a bulk reading near angle one half

There is one interval experiment in which the spatial contraction at *every supplied phase* can include a whole cofactor interval \(I\). Keep the same integrand as (1), sum over \(s\in I\), set \(z=0\), and change the angular sampling law to \(u=1/2+v/(2b)\) with \(v\) uniform on \([-1/2,1/2]\). For odd \(h<2b\), both gates pass and \(2\lfloor hu\rfloor+1=h\) except possibly at endpoints. Even rows fail a gate almost everywhere. The contracted integrand differs from
\[
 Y_I(v)=\sum_{\substack{h\ge1\\h\ {\rm odd}}}A_h^2
                   \sum_{s\in I}e((hs-N)v)
 \tag{5}
\]
by at most \(C|I|H e^{-c b/H}\) almost everywhere, from rows \(h\ge2b\). The constant integer phase \(e(b(sh-N))\) is one. The mean of (5) is exactly the ordinary product Fourier coefficient, with divisor weights \(A_{N/s}^2\) for odd \(N/s\). The short-interval mean of the original integrand differs by at most the displayed tail. The full-circle weights in (4) include the additional \(\rho(N/s)\).

At a rational \(v\), (5) has a deterministic polynomial bit-cost evaluation to absolute error \(2^{-k}\), including the length of the endpoints of \(I\) in the input size. For clarity, truncate \(h/H\) to \([1/(C L),C L]\) with \(L=k+\lceil\log_2(2NH(1+|I|))\rceil+10\). The two tails together cost less than \(2^{-k-2}\) on increasing \(C\). On each dyadic piece \([d,2d]\) approximate \(A(x)^2=(x+2x^2+x^3)\exp[-2\pi(x+1/x)]\) by its Taylor polynomial about \(3d/2\). On the disk of radius \(d\), the real parts of \(x\) and \(1/x\) are positive, and the function is bounded by a polynomial in \(L\). The expansion on the real piece has geometric error \(O(\operatorname{poly}(L)\,2^{-m})\) at degree \(m\). A sufficiently large \(m=O(L)\) thus pays for summation over all \(O(HL|I|)\) pairs. Taylor coefficients are computable by elementary truncated power series with polynomial guard precision, since \(d^{-1}=O(L)\). Reindex the odd \(h\) by a step of two. Each piece is now a polynomially weighted bilinear character sum on two sharp integer intervals, at a given rational phase. Apply the existing bit-polynomial rectangle evaluator and its polynomial-mark construction. The polynomial coefficient and coordinate bit lengths, the degree, and the extra precision to cover the finite rectangle size are all polynomial in the written input. This uses an existing point-evaluation theorem for bilinear sums. [Composite rectangle evaluator](../wimmelbilder/notes/bounded-bilinear-character-acquisition.md) [Polynomial weights and precision](inverse-paired-square-window-labels.md)

Affordable phase evaluations still leave a large sampling variance. For a nonempty \(I\subset[1,N]\) and large \(H\), Parseval gives
\[
 {\rm Var}_{v}\,Y_I(v)
   =\sum_{m\ne N}\left(\sum_{\substack{hs=m,\ h\ {\rm odd}\\s\in I}}A_h^2\right)^2
   \gg H|I|.
\]
All terms at a common product have positive weights. Restrict to odd \(H\le h\le2H\), where \(A_h\) is bounded below. For each \(s\) at most one such \(h\) gives \(hs=N\). The sum of the individual squared weights on all other pairs gives the lower bound. This prices and tests independent uniform-phase averaging of (5). A different way to acquire its product coefficient or to aggregate (1) is still needed.
