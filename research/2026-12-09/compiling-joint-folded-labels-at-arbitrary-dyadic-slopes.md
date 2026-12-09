# Joint folded labels at arbitrary slopes modulo a power of two

Let \(M=2^m,\ m\ge1\), let \(N\) be odd, and supply \(J\ge1\) integer slopes \(\beta_0,\ldots,\beta_{J-1}\), reduced modulo \(M\). Each odd canonical \(1\le y<M\) gives one word \(x=[N/y]_M\). Its readings are the canonical integers \(c_i=[x+\beta_i y]_M\), all taken on that word. Put
\[
 D=2^d=M/\gcd(M,\beta_1-\beta_0,\ldots,\beta_{J-1}-\beta_0).
\]
Equal slopes, including a single slope, give \(D=1\). The joint distribution with unit mass per word admits a representation by \(O(\sqrt D+m)\) bounded affine lattice charts with explicit multiplicities. Their dimension is at most \(J+1\). For variable \(J\), a separate construction uses \(O((D+m)(J+1))\) intervals in one integer coordinate. The input slopes may all be odd.

This extends the common-dyadic-factor construction from the joint-label discussion. The differences use only \(y\bmod D\). The new ingredient is the image of the base label on each such residue, including where its derivative is even. [Common-factor charts and fixed-dimensional measurement costs](joint-folded-labels-at-slopes-with-a-common-dyadic-factor.md) · [Single-label folded histograms](physical-and-modular-sums-on-the-dyadic-inverse-permutation.md)

## Image and multiplicity on a regular residue

Use \(f(y)=\beta_0 y+N/y\), interpreting odd denominators by modular inversion. At depth \(1\le e\le m\) fix an odd \(r\bmod 2^e\), using \(1\le r<2^e\) for its representative. The residue is regular if \(v=\nu_2(\beta_0r^2-N)<e\); take the valuation of zero as infinity. For \(y,y'\equiv r\bmod 2^e\),
\[
 f(y)-f(y')=(y-y')\bigl(\beta_0-N/(yy')\bigr).
\]
The second factor has exact valuation \(v\). With \(T_e=2^{\min(m,e+v)}\), the \(c_0\) values are exactly the residues \(c_0\equiv f(r)\bmod T_e\) in \([0,M)\), each with multiplicity \(T_e/2^e\).

Indeed if \(e+v<m\), write \(y=r+2^e t\). The function \((f(r+2^e t)-f(r))/2^{e+v}\) preserves the valuation of differences of \(t\)'s. It consequently induces a permutation modulo \(2^{m-e-v}\), by injectivity on that finite ring. The remaining \(v\) high bits of \(t\) are free. If \(e+v\ge m\) all \(M/2^e\) words have the same base label. Once \(e\ge d\), every other label satisfies
\[
 c_i-c_0\equiv(\beta_i-\beta_0)r\pmod M.                       \tag{1}
\]
This uses \(M\mid(\beta_i-\beta_0)D\) and holds throughout every deeper residue.

## Grouping the regular residues

First suppose \(d\ge1\). At depth \(e=d\) group the regular \(r\)'s with the same \(v<d\), starting with \(T=T_d\). Choose
\[
 b=\max\{v+1,\ \lceil(\log_2 T)/2\rceil\}\le d .
\]
Enumerate the admissible odd \(a\bmod 2^b\) with \(\nu_2(\beta_0a^2-N)=v\). Within one class write \(r=a+2^b z,\ 1\le r<D\). Since \(2^{2b}=0\bmod T\), the inverse expansion gives
\[
 f(r)\equiv f(a)+2^b(\beta_0-Na^{-2})z\pmod T .
\]
One chart uses integer coordinates \(z,c_0,\ldots,c_{J-1}\), bounds \(0\le c_i<M\), the displayed affine condition on \(c_0\), and (1) with \(r=a+2^b z\). Every chart site represents precisely \(T/D\) words. Charts are disjoint in the retained residue coordinate; projections with coincident reading tuples add their multiplicities.

For even \(\beta_0\), every odd residue has \(v=0\). For odd \(\beta_0\) and \(v\ge1\), exact valuation requires an odd root of \(a^2=N/\beta_0\bmod 2^v\). There are at most four such residues at each precision: for two roots their ratio \(w\) satisfies \(2^v\mid(w-1)(w+1)\); for \(v\ge3\) this forces \(w=\pm1\bmod 2^{v-1}\). Start with \(1\bmod2\), test both successors per root, keep exactly valuation \(v\) at depth \(v+1\), then enumerate their lifts to depth \(b\). Thus at most \(O(2^{b-v})=O(1+2^{(d-v)/2})\) classes are generated for this \(v\); the same count holds for \(v=0\) by direct enumeration at depth \(b\). Summing the geometric part and the \(d\) constant terms costs \(O(\sqrt D+d)\) charts, with polynomial preprocessing and work per chart.

At depth \(d\) the remaining critical residues satisfy \(\beta_0r^2=N\bmod 2^d\). Only an odd \(\beta_0\) can have them and there are at most four. Split each critical residue into its two children, recomputing the valuation. Stop a branch when it is regular and use its single \(c_0\) progression with multiplicity \(T_e/2^e\) at the stopping depth \(e\). At \(e=m\) a single canonical word remains and can be stored directly, even for infinite valuation. At most four residues continue per depth, hence \(O(m)\) further charts suffice. When \(D=1\) start from \(r=1\bmod2\), apply the same stopping and splitting rules, and take all shifts in (1) to be zero. This also handles \(m=1\).

## Measurement and sampling costs

All finite congruences can be put into affine lattice coordinates by integer normal form, with polynomial bit height and work in the input and chart description. For fixed \(J\), exact sums of written polynomial marks on the \(c_i\) follow by fixed-dimensional lattice polynomial summation. Fine relative positive sums and factored relative polynomial Grams follow for the weight classes of the common-factor note when their real shape and complex regularity conditions hold on the chart pieces. These prices charge numerical polynomial degrees, coefficient heights, power-parameter bit lengths, requested accuracy bits, actual regularity certificates in the working dimension, and every constructed chart. A common pivot frame for a Gram uses the maxima over all charts with their multiplicities. The complexity is polynomial per chart for fixed \(J\), with dimension-dependent powers. [Fixed-dimensional extension and sampling invoice](joint-folded-labels-at-slopes-with-a-common-dyadic-factor.md#bit-costs-and-eligible-weights)

For arbitrary \(J\), enumerate each odd \(r\bmod D\) when \(D>1\) and apply the same critical refinement without grouping regular residues. There are \(O(D+m)\) stopped classes, also for \(D=1\) by the preceding start rule. Within each class \(c_0\) runs along one progression with constant multiplicity. Each \(c_i=[c_0+s_i]_M\) for a fixed shift \(s_i\) from (1). Sort the at most \(J-1\) wrap positions \(M-s_i\), skipping zero shifts and merging duplicate cuts. Intersect the resulting intervals with the \(c_0\) progression. On each surviving piece all readings are affine in its one progression index. This gives the stated variable-\(J\) count, including singletons. Exact polynomial moments on an interval and the fine univariate signed-binary-power input class are available after substitution: for example a product of absolute values of written real rational polynomials raised to signed integer powers, with no admitted pole, and polynomial feature rows. Charge substitution, its numerical degrees and coefficient heights, interval queries and sorting; the one-dimensional theorem applies to each resulting written reading. [Univariate fine summation](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) · [Polynomial banks and global leverage sampling](semiprime-recovery-2026-12-01/global-polynomial-banks-on-folded-inverse-sums.md)

For a nonzero positive law on the readings, or the positive-rank global leverage law, sample a chart site using its **full word multiplicity**. The cited mass and cumulative-distribution algorithms charge chart selection, clipped values and all requested precision. Work is polynomial in the total chart invoice in expectation for exact sampling. The final conditional choice within a site is uniform over its represented words. At a regular site with \(e+v<m\), recover the prescribed low bits of \(t\) one at a time: test its two candidate successors at precision \(e+v+i\) for the \(i\)th low bit. Exactly one matches \(c_0\) by the valuation identity. Append the \(v\) remaining independent fair bits. In the saturated case \(e+v\ge m\) draw all \(m-e\) bits freely; a depth-\(m\) singleton uses none. Finally set \(x=[N/y]_M\). This reconstruction costs polynomial bit work in \(m\). It supplies samples and sums for the specified same-word label functions. Concentration on any desired subset of physical words requires a separate argument.
