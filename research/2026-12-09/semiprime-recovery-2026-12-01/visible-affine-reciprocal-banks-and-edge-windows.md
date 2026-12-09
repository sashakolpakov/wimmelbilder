# Recovering factors from visible affine reciprocal banks by edge windows

For the full integer points of a written rational polygon, a sufficiently visible bank of complex affine reciprocal features admits a direct factor receiver. Construct its common approximation cells, inspect their edges, and run the existing small-root completion on a bounded list of intervals. This does not acquire a visible direction or evaluate its Gram. It uses the same visibility premise as the [measurement supplier](complex-affine-reciprocal-measurements-on-lattice-polygons.md), and does not prove that an affordable visible bank exists for every input.

## Input and a uniform approximation

Let \(N>1\) be odd and \(L=\lceil\log_2(N+1)\rceil\). The legal domain is the full set of integer points of a supplied bounded rational convex polygon inside \(2\le X,Y<2^L\). A disjoint written list costs the sum of its invoices. Supply the complex-rational bank from the linked note: written ordinary polynomial numerators divided by products of written nonvanishing complex-affine forms to positive integer powers. Numerical numerator degrees and exponents, all coefficient heights, and the bank size are charged. After realification let there be \(s\) rational features, with a known per-entry numerator/denominator bit bound \(B\).

Write \(G=\sum_w f_wf_w^\top\) and \(T_N=\sum_{XY=N}f_wf_w^\top\). Assume relative visibility at least a supplied \(0<\eta\le1\). The [finite-height lemma](../product-gram-decoding-at-finite-precision.md) gives a known
\[
       \lambda_{\min}^+(G)\ge\kappa
                  =2^{-O(s^2B+s\log(2s))}.                 \tag{1}
\]
This is a bound from the written individual features, not a Gram acquisition.

Let \(W\ge1\) bound the legal point count. Construct the supplier's common integer-affine magnitude cells, and on each cell approximate every feature by an ordinary polynomial of degree at most \(T\), with uniform pointwise error at most
\[
                    \varepsilon\le\frac{\sqrt{\eta\kappa}}
                                                {8\sqrt{sW}}.    \tag{2}
\]
A dyadic \(\varepsilon\) is chosen by rational squared comparisons. Its accuracy in bits and the resulting \(T\) are polynomial in the stated numerical parameters, heights, \(L\), and \(\log(1/\eta)\). Only the cells, polynomial approximation, and degree bound are needed; the weighted lattice summation step is omitted.

For analysis choose a unit Euclidean vector \(a\) in the range of \(G\) with visibility at least \(\eta\), and put \(g(w)=a^\top f_w\). Its energy \(E\) is at least \(\kappa\). The piecewise-polynomial approximation \(\widetilde g\) has total \(\ell_2\) error at most \(\sqrt{sW}\varepsilon\le\sqrt{\eta E}/8\). Its true-pair norm is at least \(7\sqrt{\eta E}/8\), and its total norm is at most \(9\sqrt E/8\). Thus \(\widetilde g\) retains visibility at least \(\eta/4\). Neither \(a\) nor its polynomial coefficients are acquired or enumerated.

Split the integer domain into \(X\le Y\) and \(Y\le X-1\), swapping coordinates and features in the second part. Impose \(X\le\lfloor\sqrt N\rfloor\). All true pairs survive in exactly one oriented part; discarded points are false. Next split by exact length \(h+1\), with \(2^h\le X\le2^{h+1}-1\), and by the approximation cells. These are all polygonal restrictions. Averaging energies shows that one resulting cell, and then one of its fixed-\(X\) rows, has true visibility at least \(\eta/4\). A row has at most one true point, namely \(Y=N/X\).

## Polynomial leverage forces a short row

For an ordinary polynomial \(p\) of degree at most \(T\) on \(n\ge1\) consecutive integer sites, every point satisfies
\[
 \frac{|p(j)|^2}{\sum_i|p(i)|^2}
                  \le\min\left(1,\frac{64(T+1)^2}{n}\right)       \tag{3}
\]
when the denominator is nonzero. Here is an elementary proof. A single site is immediate; if \(T=0\), the ratio is \(1/n\). Otherwise let \(M\) be the maximum magnitude on the real interval of length \(n-1\). [Markov's derivative inequality, Theorem 1](https://www.ms.uky.edu/~larry/paper.dir/markov.baks/markov.pdf#page=1), gives \(\|p'\|_\infty\le2T^2M/(n-1)\); for complex coefficients apply the real inequality after rotating a derivative value. From a maximum there is a one-sided interval of length \((n-1)/(4T^2)\) on which \(|p|\ge M/2\). If \(n-1\ge8T^2\), this interval contains at least \((n-1)/(8T^2)\) integer sites, giving (3). For smaller \(n\), its right-hand bound is trivial.

On the selected row, \(\widetilde g\) is an ordinary polynomial in \(Y\) of degree at most \(T\), and all admitted integers between the polygon's two row endpoints occur. By (3) its number of points is at most
\[
                         K=\left\lceil256(T+1)^2/\eta\right\rceil.
                                                               \tag{4}
\]
The real row interval therefore has length less than \(K+1\). A true point lies within vertical distance \(V=K+1\) of a row endpoint on a written cell edge.

Vertical edges or lower-dimensional vertical cells give explicit \(X\)-coordinates: test any integral proper coordinate by division. Nonvertical lower-dimensional cells give a line and hence an exact quadratic after substituting \(Y=N/X\). Otherwise a row endpoint lies on a nonvertical edge \(Y=\alpha X+\beta\), and its true point satisfies
\[
                  |N/X-\alpha X-\beta|\le V.              \tag{5}
\]
All edges of all oriented, length-restricted rounded cell polygons are enumerated, since the successful cell and row are unknown. Point cells are handled by the same explicit-coordinate test.

## Curvature and the exact small-root scale

On an exact-length interval \([2^h,2^{h+1}]\), the function \(H(X)=N/X-\alpha X-\beta\) has
\[
                  H''(X)=2N/X^3\ge2^{L-3h-3}.             \tag{6}
\]
It is strictly convex, so \(|H|\le V\) consists of at most two intervals. Every connected component has length at most \(4\sqrt{V/\lambda}\), where \(\lambda=2^{L-3h-3}\). Indeed, if an interval of length \(d\) stays within the slab, strong convexity at its midpoint gives \(-V\le V-\lambda d^2/8\). Consequently each component has length
\[
                   O\big(\sqrt V\,2^{(3h-L)/2}\big).      \tag{7}
\]
The component endpoints are determined by rational quadratic inequalities after multiplication by positive \(X\). Exact root isolation and integer rounding have polynomial bit cost, including tangencies and very short intervals.

The oriented true divisor satisfies \(h\le L/2\), and
\[
             (3h-L)/2\le h^2/L,
 \qquad 2h^2-3hL+L^2=(2h-L)(h-L)\ge0.                    \tag{8}
\]
The [uniform small-root receiver](factor-recovery-from-affine-outside-window-projections.md) for exact length \(h+1\) accepts a supplied low-bit window of width
\[
                         w_h=\lfloor h^2/L\rfloor.
\]
Every aligned block of \(2^{w_h}\) consecutive integers fixes the bits outside that lowest window. Covering an arbitrary integer interval of length \(b\) uses at most \(\lceil b/2^{w_h}\rceil+1\) such blocks. Equations (7) and (8), with the constant floor/rounding losses, give only \(O(1+\sqrt V)\) blocks per slab component. This includes unbalanced divisor lengths; when \(w_h\) is small the saved receiver directly enumerates the bounded window. Its lattice dimension and bit costs are polynomial in \(L\), uniformly over \(h\).

Run that receiver on every block, including failures. Check all returned integers by proper divisibility and the original domain guards on the reconstructed pair. The promised true point is present in one tested block. With \(E\) the number of cells plus their total number of edges before the \(O(L)\) orientation/length restrictions, the cost is bounded by a polynomial in the written data and numerical approximation parameters times
\[
                         O\big(L(E+1)(1+\sqrt V)\big).     \tag{9}
\]
One may instead charge the actual final edge list. No factorization of the unknown divisor, exact Gram, or visible coefficient vector is needed. This invocation uses the saved small-root theorem and its stated proof; it does not assume that every short interval can be scanned for free.

## Scope

The construction is deterministic and costs \(\exp(O(Q_N))\) if the bank description, numerical degrees and powers, heights, and \(1/\eta\) have that bound, with \(Q_N=L^{1/4}(\log(L+2))^{3/4}\). The visible-bank premise remains essential and is not supplied on all \(N\).

The full integer-row condition is also essential to this invoice. Odd operands, represented by fixed stride two, only change the vertical-width constant. A general affine lattice coset can have one admitted point far from the physical row endpoints; its row stride must be charged, or a separate arithmetic-progression receiver proved. Arbitrary binary-affine masks and nonlinear domain cuts are outside this shortcut. The measurement supplier's separately priced lattice-coset version remains valid and has a broader domain scope.
