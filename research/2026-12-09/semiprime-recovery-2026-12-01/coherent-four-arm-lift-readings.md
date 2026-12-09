# Coherent four-arm lift readings at prescribed unit lags

A public four-variable congruence sampler at any prescribed unit lag gives signed observations of an exact lift-periodized Fourier coefficient. It keeps the physical lift index and works with the original quadratic naming table. The signed center term on a unit lag is of order \(N^{-1}\) for balanced semiprimes, so the direct sampling estimate does not reach the required cost.

## A coherent product with three fixed arms

Let \(N=pq\) with distinct odd primes, remove any prime divisor below 31 by trial division, and keep a good quadratic naming table with least positive unit representatives \(u_b\) for \(b\in\{0,1\}^2\). Write \(e(z)=\exp(2\pi i z)\), \(A_b(\xi)=N^{-1}\sum_{y=0}^{N-1}e(\xi u_b y^2)\), \(F=2^{-2}\sum_b\sigma_b A_b\), and \(s\) for the proper conductor selected by the fixed tag \(\sigma_b=(-1)^{v\cdot b}\). At every point of the \(N\)-grid, \(F=0\) off the selected conductor and \(\sigma_b A_b=A_0=F\) on it. Thus the following product fixes three arms to word zero and retains the exact selected fourth power at all grid points:
\[
 T(\xi)=A_0(\xi)^2\overline{A_0(\xi)}\,\overline{F(\xi)},
 \qquad T(K/N)=|F(K/N)|^4.                                      \tag{1}
\]
The corresponding term with last word \(b\) uses the diagonal form
\[
 Q_b(x)=x_0^2+x_1^2-x_2^2-u_b x_3^2.                             \tag{2}
\]
The determinant squareclass of a general coherent quartet of words is the class of their XOR, and its signed coefficient is the tag of that XOR. Indeed the product of their representatives equals the representative of the XOR times the square of the known product of repeated columns, modulo \(N\). Restricting to XOR zero makes the sign constant. The construction below handles all last words in (1). [Complete Gauss sums at the rational centers](unreduced-square-peaks-and-resolving-band-power.md#exact-rational-centers)

## Sample the full quaternary fiber at a unit lag

Let \(R=\mathbb Z/N\), let \(h\in R^*\) be supplied, and write \(B_b\) for the bilinear form satisfying \(B_b(x,x)=Q_b(x)\). Put \(E=(1,0,1,0)\) and \(L=(1/2,0,-1/2,0)\) over \(R\). Both have norm zero and \(B_b(E,L)=1\), so \(S=E+(h/2)L\) is a public point of norm \(h\) for every last word. The following three vectors lie in its tangent module \(S^\perp\):
\[
 E-(h/2)L,\qquad (0,1,0,0),\qquad (0,0,0,1).
\]
They are pairwise orthogonal with unit norms \(-h,1,-u_b\). Together with \(S\) they form a basis over \(R\), as their diagonal Gram determinant and the form determinant are units.

For any known point \(Y\) of norm \(h\), the chart at \(Y\) maps \(W\in Y^\perp\) to
\[
 {\cal C}_Y(W)=\frac{(h-Q_b(W))Y+2hW}{h+Q_b(W)}
\]
when the denominator is a unit. The image has norm \(h\). The chart is bijective onto the points \(X\) of norm \(h\) with \(h+B_b(Y,X)\) a unit. The inverse is \(W=h(X-B_b(Y,X)Y/h)/(h+B_b(Y,X))\). To draw uniform \(W\in Y^\perp\), draw uniform \(V\in R^4\) and project to \(V-B_b(Y,V)Y/h\). This projection is onto the tangent module and has kernel \(RY\) of size \(N\), so there are exactly \(N^3\) equally likely tangent points.

For a finite covering family, let \(W(t)\) have coordinates \((t,t^2,t^3)\) in the displayed basis of \(S^\perp\), and use seeds \(Y(t)={\cal C}_S(W(t))\) for \(0\le t<25\) when defined. To count charts for a fixed target \(X\), exclude zeros of the seed denominator \(h+Q_b(W(t))\) and of
\[
 (h+Q_b(W(t)))(h+B_b(Y(t),X))
  =h(h+B_b(S,X))+(h-B_b(S,X))Q_b(W(t))+2h B_b(W(t),X).
\]
Both are polynomials of degree at most six over every prime factor. The first has constant term \(h\). The second has a nonzero constant term unless \(B_b(S,X)=-h\), in which case its degree-six coefficient is \(2h Q_b((0,0,0,1))\ne0\). At most 12 residues are excluded per prime. The 25 choices of \(t\) are distinct at each prime, so every target lies in at least one chart.

One trial chooses \(t\) uniformly from the 25 indices, rejects an undefined seed, draws uniform \(W\in Y(t)^\perp\), and rejects an undefined chart image. For a generated \(X\), count its valid seed charts by gcd tests and accept with rational probability \(1/C(X)\), where \(C(X)\) is that count. Every \(X\) on the fiber has accepted mass exactly \(1/(25N^3)\). Counting uses the reference law where the gcds are tests. An actual proper gcd may instead end the computation with a factor. A fixed valid chart, for example the chart at \(S\), covers at least \((1-2/p)(1-2/q)N^3\) points. This uses the degree-two bound for zeros of \(h+Q_b(W)\) on its three-dimensional tangent, followed by CRT. Thus expected trials are bounded by an absolute constant. The form, projection, chart validity checks, and rational coin use expected polynomial bit work in \(\log N\). This generalizes the equal-coefficient quaternion charts to these diagonal forms, including nonsquare determinant. [Earlier quaternion completion](alpha-priority-2026-12-02/evidence/e1c2b5b26a56-quaternion-cayley-four-square-completion.md)

## Weighted physical lift records and their precision

Write \(D_J(t)=J^{-1}\sum_{j=0}^{J-1}e(jt)\), for a positive integer \(J\). Take an integer lag \(\ell\) with unit reduction \(h=\ell\bmod N\). Draw \(b\) uniformly from the four words and do one corrected chart trial on the fiber of (2) at \(h\). If accepted, use least nonnegative integer representatives \(y_i\) of its coordinates and form
\[
 \Delta=y_0^2+y_1^2-y_2^2-u_b y_3^2,\qquad
 j=(\Delta-\ell)/N,\qquad
 Z=25\,\sigma_b(1-|j|/J)_+.
\]
On rejection put \(Z=0\). The integer \(j\) records the actual physical lift, not just its modular residue. The mass \(1/(25N^3)\) per accepted point and the triangular Fourier coefficients of \(|D_J|^2\) give
\[
 \mathbb E Z
 =NJ\int_0^1 T(\xi)|D_J(N\xi)|^2 e(-\ell\xi)\,d\xi .              \tag{3}
\]
Indeed a term with raw difference \(\Delta\) contributes exactly when \(\Delta-\ell=jN\), with Fourier coefficient \((1-|j|/J)_+/J\). Extra bounded public weights on the lift records can be included in the same estimator. No sampling of the normalized power enters (3). Each trial uses expected bit work polynomial in \(\log N+\log(2J)+\log(2+|\ell|)\), since all modular and lifted coordinates and rational weights have those written lengths.

Replacing the triangular weight by one gives mean
\[
 \sum_{K=0}^{N-1}T(K/N)e(-K\ell/N)=\frac{c_s(\ell)}{s^2},
\]
where \(c_s\) is the Ramanujan sum and (1) gives the last equality. On a unit lag at a selected prime this is \(-1/s^2\). For \(|\ell|\le N\) and \(J\ge N^4\), each allowed \(|j|=O(N^2)\). The difference between the two weights is \(O(N^2/J)\). It can be estimated separately by putting that difference in the output on every accepted record, giving a bounded measurement of the small lift correction after rescaling by \(J/N^2\). For the full unlifted reading, the one-trial variance is bounded above and below by positive constants, since acceptance has constant probability and the nonzero output has magnitude 25. Its ordinary independent sample mean takes \(\Theta(s^4)\) trials for root-mean-square error a fixed fraction of \(1/s^2\). The lift-weighted version retains variance of constant order at the stated large widths. The weighted correction and the exact complete-center identity supply no quarter-cost way to estimate the full resolving aggregate at its required precision.


The hyperbolic coordinates also explain why an elementary parametrization of only the largest stratum would lose the unweighted sign. In the basis \(E,L,(0,1,0,0),(0,0,0,1)\), the form is \(2xy+z^2-u_b w^2\). For fixed \(x\), the complete count over \(y,z,w\) factors across the primes. Each local count depends only on the local squareclass of \(u_b\), by rescaling \(w\), and those classes are independent under the good table's uniform word law. At a selected prime \(l\mid s\) where \(x\) is nonzero, the equation determines \(y\) uniquely for each \(z,w\) in either class, so the signed local count vanishes. The complete unweighted reading therefore comes from strata with \(s\mid x\). If \(x\) is zero modulo all of \(N\), the residual equation is the binary lift congruence \(z^2-u_b w^2=h\). The full corrected chart sampler in (3) also covers the other strata and allows weights that depend on the retained lift index.
