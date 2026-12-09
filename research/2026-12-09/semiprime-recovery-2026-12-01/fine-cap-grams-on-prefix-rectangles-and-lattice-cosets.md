# Fine cap sums and cross-Grams on rectangles and lattice cosets

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and let the positive integer \(E\ge N\) be written in binary. A physical domain is
\[
 \Omega=\{(x,y)\in[a,A]\times[c,C]\cap\Lambda:xy\ge N\},\qquad
 2\le a\le A<N,\quad 2\le c\le C<N,
 \tag{1}
\]
where the endpoints have been integer-tightened and
\(\Lambda=z_0+H\mathbb Z^2\subseteq\mathbb Z^2\) is a supplied full-rank affine lattice coset. The integer matrix \(H\) is nonsingular. Its entries and \(z_0\), or an equivalent written congruence presentation from which an HNF/SNF parametrization is computed, are charged in binary. Empty rectangles and inconsistent congruences return zero. A lower-rank lattice or a rectangle with one constant coordinate is handled directly by the one-dimensional terminal below.

This note extends the [full-cap fine high-jet source](../fine-relative-high-symmetric-jets-on-the-full-product-cap.md). It acquires positive sums to relative error \(2^{-b}\) in deterministic bit work polynomial in \(b,L\), all written rational coefficient heights, and the bit lengths of the powers and lattice data. The lattice index does not enter numerically. Every queried rectangle, coset, and matrix entry is charged. All outputs use a dyadic mantissa and a signed binary scale.

Write \(s=x+y,\ d=|y-x|\), and \(q_t=s^2-td^2\). The uniform sufficient no-pole condition
\[
 t\left(\frac{N-3}{N+1}\right)^2<1
 \tag{2}
\]
ensures \(q_t>0\) on the entire proper physical box. In particular all real rational \(t\le1\) qualify. The same arguments permit a written closed homogeneous convex ratio cone on each order half whenever all denominators are positive there; its linear guards are retained in every operation. The following statements use (2) for a simple uniform contract.

The first acquired sums are the high jets
\[
 \sum_{\Omega}d^{2j}q_t^{-(E+j)},\qquad j>0,\qquad
 \frac jE\ge t\left(\frac{N-3}{N+1}\right)^2 .
 \tag{3}
\]
Thus binary \(j\ge E\) suffices under (2). The second acquired sums are all cross products of the feature readings
\[
 f_t(x,y)=d^{3E}q_t^{-2E},\qquad
 G_{ab}(\Omega)=\sum_{(x,y)\in\Omega} f_{t_a}(x,y)f_{t_b}(x,y).
 \tag{4}
\]
Each \(t_a,t_b\) satisfies (2). The features and all their cross products vanish on the diagonal. Split the two strict raw order halves and add their answers; the rectangle or coset need not be invariant under swapping operands.

## Convex gauges for both types of reading

On \(x<y\), put \(d=y-x>0\) and \(u=s/d\). The weight in (3) is \(h^{-2E}\), where
\[
 h=d(u^2-t)^{(E+j)/(2E)} .
\]
This is a positive homogeneous convex function on the legal cone: it is the perspective of a function whose second derivative has the sign of \((j/E)u^2-t\). The condition in (3) supplies that sign.

The cross weight in (4) is also \(h^{-2E}\), now with
\[
 h=\frac{q_{t_a}q_{t_b}}{d^3}
   =d\,(u^2-t_a)(u^2-t_b).
 \tag{5}
\]
The ratio polynomial has
\[
 \frac{d^2}{du^2}\big[(u^2-t_a)(u^2-t_b)\big]
       =12u^2-2(t_a+t_b)>0.
 \tag{6}
\]
Indeed denominator positivity gives \(u^2>\max(t_a,t_b)\), hence \(t_a+t_b<2u^2\). Thus this cross gauge is convex without a same-parameter restriction. It has degree one under joint positive scaling of the physical coordinates. In both cases \(h\) tends to infinity as a positive physical point approaches the diagonal.

Each weight is a product of fixed-degree rational polynomials to signed binary powers. The [convex-level construction](../convex-levels-of-products-with-binary-powers.md), after substitution \(z=z_0+H\zeta\), gives nested convex semialgebraic proxies with exact integer feasibility and linear support in \(\zeta\in\mathbb Z^2\). Work first on the polygon \(y\ge x+1\) inside the rectangle, then intersect each proxy with the convex positive epigraph \(xy\ge N\). The relaxed real upper-level inclusion is preserved by that intersection. Lattice substitution increases coefficient and coordinate heights polynomially in the basis bit length, not its determinant value.

The primary integer-optimization input is [Khachiyan–Porkolab, Theorem 1.2, p. 208](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2): a convex set with a polynomial formula in a fixed total number of free and quantified variables admits polynomial-bit integer optimization. The proxy construction has that fixed-variable description. It does not use exact lattice counting in a curved cap.

## A paid important-site set

It suffices to discuss one nonempty strict order half. Let \(M\) be its maximum lattice weight. Fix logarithmic tolerance \(1/4\) in the proxy construction. Binary search for the last occupied integer threshold \(i_*\) gives
\[
 2^{i_*-1/2}\le M<2^{i_*+1}.
 \tag{7}
\]
Rational reading heights bound the threshold range with polynomial binary length, even when its numerical endpoints involve \(E\) or \(j\). All failed support calls are included.

Put
\[
 T_0=b+2L+20,\qquad T=T_0+2,\qquad v=\frac{T}{2E}.
 \tag{8}
\]
If \(v>1/16\), then \(N\le E<8T\); enumerate the physical rectangle, checking coset membership exactly, and sum its positive terms. This costs polynomial work in the requested data, even though a full rectangle would usually have numerical area.

Otherwise \(0<v\le1/16\). Every real point of the proxy \(C_{i_*-T_0}\) has weight at least \(M e^{-T}\), and hence gauge at most \(h_Ie^v\), where \(h_I=M^{-1/(2E)}\). Every omitted lattice point has weight less than \(2^{i_*-T_0}\). Their total is at most \(N^2 2^{1/2-T_0}M\).

Remove and sum separately all legal lattice sections on physical coordinate levels
\[
 x<a(1+8v),\qquad
 y<c(1+8v)\ \text{after the first set has been removed}.
 \tag{9}
\]
There are \(O(1+(a+c)v)=O(T+1)\) such integer levels. Empty levels are charged. The cuts are rational. They are sufficient because
\[
 e^{5v}\le\frac1{1-5v}
          \le1+\frac{80}{11}v<1+8v .
\]
Each boundary section is a convex real interval intersected with a one-dimensional affine lattice; it is summed in full, rather than truncated by a log level. The remaining important body is the proxy intersected with
\(x\ge a(1+8v)\) and \(y\ge c(1+8v)\), as well as the cap and all original guards. Call it \(C_0\). It is convex. Its lattice support is acquired by the same fixed-dimensional operations.

## The contraction and narrow-band alternatives with a coset

Let \(h_0\) be the minimum of \(h\) on the real domain consisting of the rectangle, \(xy\ge N\), and the strict order/cone conditions. It is attained when this domain is nonempty: the rectangle is bounded and approaching the omitted diagonal makes \(h\) diverge. The coset has full real affine span, so it imposes no additional real restriction here. Neither \(h_0\) nor its optimizer must be computed.

If \(h_0\le h_Ie^{-4v}\), contract \(C_0\) by \(1/4\) about a real optimizer. The image stays in the real domain and satisfies
\[
 h/h_I\le(3/4)e^{-4v}+(1/4)e^v<1.
 \tag{10}
\]
Consequently it contains no point of \(\Lambda\). This is a coset-relative statement; the contraction need not preserve the coset.

Here is the constructive constant-width consequence. Pull back by \(z=z_0+H\zeta\). In the integer support of \(C_0\), choose points at the extrema of one nonzero coordinate width, and a third point maximizing the absolute determinant against their difference. These are a constant number of support queries. Collinear support is one line. Otherwise their integer triangle matrix \(V\) has nonzero determinant, and every support point has triangle coordinates \(|\xi_1|\le2,\ |\xi_2|\le1\). Gauss-reduce the rows of \(V\), obtaining \(UV\) for unimodular integer \(U\), with shorter row length \(\sigma\).

The reduced angle lies between \(60^\circ\) and \(120^\circ\), so \(\|(UV)^{-1}\|_2\le2/\sigma\). Rounding the \(UV\)-coordinates shows that every triangle-coordinate point is within \(2/\sigma\) of an integer-lattice point in the original \(\zeta\)-coordinates. The standard triangle contains a ball of radius \(1/6\), and its quarter-copy contains a ball of radius \(1/24\). Since a translated quarter-copy is lattice-free, \(\sigma\le64\). The corresponding primitive integer coordinate \(u\cdot\zeta\) varies by at most \(6\sigma\) on the support. Thus a constant number of parallel coset-coordinate lines contains every important site. Reduction and its unimodular transformations have polynomial bit cost. This argument never enumerates a fundamental parallelogram of index \(|\det H|\).

In the other case, \(h_0>h_Ie^{-4v}\), every real point of \(C_0\) satisfies
\[
                         xy\le N e^{10v}.
 \tag{11}
\]
Otherwise scaling the point by \(e^{-5v}\) keeps it above the product cap and, by (9), inside both lower rectangle bounds. Upper rectangle bounds, raw order, and homogeneous cone guards are preserved. Homogeneity would give a smaller gauge than \(h_0\), a contradiction. This use of scaling is entirely real and does not require a scaled point to remain in \(\Lambda\).

For two support points on the raw half \(x<y\), convexity puts their midpoint in \(C_0\). Its product is at least
\[
 \frac{N(x_1+x_2)^2}{4x_1x_2}
 =N\left(1+\frac{(x_1-x_2)^2}{4x_1x_2}\right).
\]
Since \(x_i^2\le x_i y_i\le Ne^{10v}\), (11) yields
\[
 |x_1-x_2|\le2\sqrt{Ne^{10v}(e^{10v}-1)}
          =O\!\left(\sqrt{\frac{NT}{E}}\right).
 \tag{12}
\]
Thus only \(O(1+\sqrt{NT/E})=O(1+\sqrt T)\) physical \(x\)-levels are needed.

The algorithm does not decide which alternative holds. It obtains exact integer support ranges for the physical \(x\)-coordinate and the reduced coset-coordinate, and chooses the smaller range before enumerating its levels. The proof bounds that range. Empty or singleton support and collinear support are handled first. On the opposite raw order half, swap the roles of the physical coordinates and rectangle bounds; do not assume the original coset is swap-invariant.

## Fine summation on every acquired section

A line in integer parameter coordinates, \(u\cdot\zeta=k\), has either no integer solution or a primitive affine integer parametrization. Substitute it through \(z_0+H\zeta\). Intersections with the convex body give consecutive values of that integer parameter; exact feasibility and two support calls supply the endpoints. A physical coordinate line is handled by the same linear Diophantine calculation. Endpoint and coefficient heights are polynomial in the written lattice data.

For (3), the resulting readings are one linear and one quadratic polynomial; for (4), one linear and two quadratic polynomials. Their powers are signed binary integers. The [fine one-dimensional signed-power theorem](../fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) sums the entire interval with precision polynomial in \(b\) and the input bit lengths, independent of its numerical length and the numerical powers. The denominator readings are positive on admitted sites.

The boundary sections and chosen important sections are disjoint. Use \(b+10\) relative bits internally, guard the positive addition over the polynomial number of sections, and restore compact scales. Relative errors add against the positive total. The omitted tail following (8), the section errors, and arithmetic rounding together are less than \(2^{-b}\) times the desired sum. The algorithm returns zero exactly when the off-diagonal support is empty.

## Excluding a rational ratio ray

Let \(\ell(x,y)=\alpha x+\beta y\) be a nonzero primitive integer homogeneous linear form, with its coefficients charged in binary. The preceding theorem also acquires each sum after imposing \(\ell\ge1\), or separately \(-\ell\ge1\). Thus it acquires both sides of the excluded rational ray \(\ell=0\). The weak side \(\ell\ge0\) is already a closed homogeneous cone guard and requires no new boundary treatment.

For the strict integer side \(\ell\ge1\), include its section \(\ell=1\) among the separately summed boundary sections. Give all boundary sections disjoint ownership in a fixed order, so their intersections are not counted twice. The remaining important body has \(\ell\ge2\). In the real comparison domain defining \(h_0\), retain the closed guard \(\ell\ge1\). Contraction about a real optimizer preserves this guard by convexity. In the small-gap alternative, scaling a bulk point by \(e^{-5v}\) preserves it because
\[
                       2e^{-5v}>1,\qquad 0<v\le1/16.
 \tag{13}
\]
All other steps, including the real product-band estimate, are unchanged.

The additional boundary is one rational physical line. Its intersection with the other convex guards and the coset is either empty or a consecutive affine-lattice interval, so the same exact endpoint acquisition and one-dimensional signed-power source apply. Its cost depends on the coefficient bit lengths, not their numerical magnitudes. The opposite side uses \(-\ell\) in the identical construction. The branch \(v>1/16\) still uses the already bounded direct physical enumeration.

This corollary concerns a unit lower threshold on an integer homogeneous form. It does not assert the same invoice for an arbitrary large lower threshold \(\ell\ge B\), where a strip of width proportional to \(Bv\) could require many separately treated levels.

## Prefix and residue Gram invoices

For a written bank of \(r\) parameters \(t_1,\ldots,t_r\), (4) supplies all \(r(r+1)/2\) distinct Gram entries on any domain (1). For \(p\ge2\), the full residue histogram consists of the explicitly charged \(p^2\) restrictions
\[
                x\equiv u\pmod p,\qquad y\equiv v\pmod p,
                \qquad 0\le u,v<p .
 \tag{14}
\]
Intersect each with an existing coset by exact integer linear algebra; the result is another full-rank coset or is empty. Its description has polynomial bit length in the previous lattice data and \(\log p\). Therefore the histogram costs \(p^2r^2\) times a polynomial in the input lengths and precision. For a supplied panel of moduli the separate-histogram cost is charged as \(\sum_p p^2\), not the logarithm of that sum. A same-word product of several modular tests must pay for its requested residue classes or another explicit contraction; these separate histograms do not acquire it automatically.

An MSB-prefix in each physical operand is a contiguous integer interval. Consequently any interleaving that retains MSB order within each operand gives prefix rectangles covered by (1), including further residue-coset restrictions. A written union of rectangles pays for its pieces. Arbitrary binary affine hashes and arbitrary scattered physical bit masks are not asserted to be a single lattice coset or rectangle.

The guarantee here is fine relative accuracy of each positive matrix entry, including actual residue and prefix entries. It is not a relative Loewner-error guarantee for the whole Gram matrix: signed linear combinations may cancel and may require a separately paid precision or conditioning bound. No lower bound on the bank's true-factor visibility, no efficient spectral separator, and no all-input factoring bound is inferred from the entry supplier. The original high-jet and one-dimensional source notes remain unchanged.

