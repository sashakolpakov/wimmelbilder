# Factorization from a truncated progression of ternary key frequencies

A single fixed weight on two operands suffices. Given a ternary conductor \(P\), a unit stride \(d\bmod P\), and a length \(H<P\), suppose a reading returns the **sum** of the physical key Fourier coefficients at \(0,d,\ldots,(H-1)d\bmod P\) to absolute error at most one. The coefficients receive weight one, including the frequency zero. For an \(L\)-bit positive integer \(N\), complete factorization reduces to \(O(1+\log L)\) such readings and expected polynomial additional bit work. The combined binary lengths of all requested conductors are \(O(L)\).

## Physical Fourier normalization

Write \(P=3^\nu\), \(\nu\ge1\), \(U_P=(\mathbb Z/P)^\times\), and \(e_P(v)=\exp(2\pi i v/P)\). On units let \(W_j^P(x)=\sum_{\ell\in\mathbb Z}(x+\ell P)^{-j}\) for \(j=10,2\). Define a key trace and its unnormalized Fourier coefficient by
\[
 Z_P(a)=\sum_{\substack{x,y\in U_P\\xy\equiv a\bmod P}}W_{10}^P(x)W_2^P(y),
 \qquad F_P(h)=\sum_{a\bmod P} Z_P(a)e_P(ha).
\]
Nonunit keys have zero trace. Expanding the periodizations gives all signed nonzero integer operands prime to three exactly once. The four signs at positive \(x,y\) sum to \(4\cos(2\pi hxy/P)\), so
\[
 F_P(h)= f(h/P),\qquad
 f(t)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
             x^{-10}y^{-2}\cos(2\pi xyt).
\]
Absolute convergence justifies grouping. With the dimensionless rational circle weight \((P/\pi)^{12}W_{10}^P(x)W_2^P(y)\), the raw Fourier sum is \((P/\pi)^{12}\) times this physical sum. Thus a raw reading with error \((P/\pi)^{12}/2\) suffices if another half unit is reserved for scaling. The magnitude of a physical progression sum is at most \(4H\zeta(10)\zeta(2)<16H\), so \(O(\log(2H))\) relative precision bits on the scale suffice. Its binary exponent and the written raw magnitude are covered by \(O(\log P+\log(2H))\) bits. Each individual rational-angle value is computable to \(b\) fractional bits in time polynomial in \(b+\log P\). [Key Fourier normalization](key-fourier-coefficients-of-periodic-reciprocal-traces.md#the-full-key-coefficient-as-a-continuous-function) · [Fixed-order rational-angle evaluation](factorization-from-unmodulated-complete-angle-grids.md#individual-angle-values)

## An absolute error bound for the entire progression

Let \(\|t\|\) be distance to the nearest integer. The Bernoulli cosine series gives
\[
 \sum_{\substack{y\ge1\\3\nmid y}}\frac{\cos(2\pi yt)}{y^2}
 =\pi^2\left(\frac4{27}-\frac23\min(\|t\|,1/3)\right).
\]
It follows that \(f\) is Lipschitz on the circle with constant at most \((8\pi^2/3)\zeta(9)<128\). This bound also holds across the periodic seam. [Bernoulli series and the ternary unit restriction](key-fourier-coefficients-of-periodic-reciprocal-traces.md#the-full-key-coefficient-as-a-continuous-function)

For a required grid size \(m\ge1\) coprime to three put \(B(m)=\sum_{v=0}^{m-1}f(v/m)\). Choose integers \(D\ge512m^{11}\), \(H=mD\), a power of three \(P\ge2^{20}H^2\), and an integer \(d\) coprime to three with \(|d-P/m|\le2\). Rounding \(P/m\) and moving by at most one if necessary finds such a stride. All \(H\) residues \([jd]_P\) are distinct because \(\gcd(d,P)=1\) and \(H<P\). Periodicity, \(D\) full periods on the comparison grid, and the Lipschitz estimate give
\[
 \left|\sum_{j=0}^{H-1}F_P([jd]_P)-D B(m)\right|
 \le \sum_{j=0}^{H-1}128j\left|\frac dP-\frac1m\right|
 \le \frac{128H(H-1)}{P}<2^{-13}.
\]
The actual query is a truncated progression of period \(P\). Only the comparison grid repeats. For any response \(S\) within one physical unit of that query, the error in \(S/D\) as an estimate of \(B(m)\) is less than \(1/(64m^{11})\).

## Recovery and query sizes

Put \(C=(1-3^{-10})(1-3^{-2})\zeta(10)\zeta(2)\). The fixed-order grid theorem proves that \(m^{11}B(m)/(4C)\) is an integer below \(2m^{10}\). Its rounding guarantee allows absolute errors of \(1/(64m^{11})\) in both \(B(m)\) and \(C\). Consequently the constant-accuracy response above supplies exactly the integer used by that theorem. After stripping factors 2 and 3, use \(m=n,n^2\) in each cube layer of the remaining input. The two recovered integers supply a multiple of \(\Phi_{12}(p)\) for every \(p^a\parallel n\) with \(3\nmid a\). The local splitting trials separate coprime factors, and the product of the deferred cube blocks has exact cube root at most \(n^{1/3}\). This gives the stated number of readings and verified complete factorization. [Euler integer, cyclotomic splitter and cube layers](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

Choose \(D=512m^{11}\) and the least admissible ternary \(P\). Then \(H=512m^{12}\) and \(2^{20}H^2\le P<3\cdot2^{20}H^2\). Each of \(P,d,H\) has \(O(1+\log m)\) binary digits. Summing over all layers gives the claimed \(O(L)\) length bound, even including the strides and lengths. The numerical number of distinct terms is \(H\) in each reading. The complexity statement prices their joint sum as the requested operation.

## A common aperture of exactly \(\sqrt P\)

For every \(m\) above, take **any** power of three \(X\ge 2^{16}m^{13}\), set \(P=X^2\), and use exactly \(H=X\) frequencies starting at zero. Choose the unit stride \(d\) as before. It can be determined uniquely from \(P,m\), for example by taking the nearest integer coprime to three to \(P/m\), breaking ties downwards. Write \(X=mD+r\), \(0\le r<m\). The total drift from \(f(jd/P)\) to \(f(j/m)\) for \(0\le j<X\) is less than \(128X^2/P=128\). The comparison sum has \(D\) full periods and \(r\) further terms. Each has absolute value at most \(4\zeta(10)\zeta(2)<8\). Consequently a unit-accuracy physical reading \(S\) satisfies
\[
 \left|S/D-B(m)\right|
 \le \frac{129+8r}{D}
 \le \frac{137m}{(2^{16}-1)m^{12}}
 <\frac1{64m^{11}}.
\]
Here \(D=\lfloor X/m\rfloor\ge(2^{16}-1)m^{12}\). This proves the same rounding guarantee without evaluating the final partial period. The \(X\) frequencies are distinct because \(X<P\).

One conductor and aperture can serve every input of bit length \(L\). Choose the least ternary power \(X\ge 2^{16+26L}\), since every requested \(m\le N^2<2^{2L}\). Only the stride changes across readings of this common frequency table. Explicitly transmitting each complete triple \((P,H,d)\) now uses \(O(L(1+\log L))\) bits in total. A shared specification of \(P,H\) and the stride rule permits transmitting just the successive \(m\)'s, whose bit lengths sum to \(O(L)\). Alternatively, choosing the least admissible \(X\) separately for each \(m\) gives \(O(L)\) bits even for all the explicit triples, always with \(H=\sqrt P\).
