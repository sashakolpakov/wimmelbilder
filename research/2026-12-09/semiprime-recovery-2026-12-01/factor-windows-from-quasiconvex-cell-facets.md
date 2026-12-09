# Factor windows from quasiconvex cell facets

A visible polynomial bank with a common weight that is separately quasiconvex on written polygon cells supplies directional facet strips containing a true pair. Their width is measured in the larger operand, which makes their conversion to smaller-operand windows affordable at every factor size. The receiver needs neither a normalizer nor the coherent coefficient vector.

## Domain and statement

Let \(N>1\) be odd, \(L=\operatorname{bitlen}N\), and \(B=2^L\). Use the digit grid
\[
 \mathcal D=\{(x,y):1\le x<B,\ x\text{ odd},\ 0\le y<4B\}.
\]
A written finite family of bounded rational convex polygon cells with disjoint lattice ownership selects \(S\subseteq\mathcal D\). Include all domain facets. A planar arrangement and integer tightening of strict rational inequalities acquire such cells from a written affine sign partition, with their actual description cost charged. Lower-dimensional cells are allowed.

Let \(W\) be a common finite nonnegative weight on \(S\). On each two-dimensional cell assume its real restriction is quasiconvex along every horizontal and vertical segment: an intermediate value is at most the larger endpoint value. Supply ordinary complex-rational polynomial features of numerical total degree at most \(d\). A coherent combination \(P\) may have arbitrary complex coefficients; their heights are not inputs to the receiver. Suppose some such \(P\) has positive total energy and
\[
 \sum_{\substack{(x,y)\in S\\xy=N,\ x,y>1}}W(x,y)|P(x,y)|^2
 \ge\eta\sum_{(x,y)\in S}W(x,y)|P(x,y)|^2,
 \qquad0<\eta\le1.                                           \tag{1}
\]
The receiver is given a rational lower bound \(\eta\), but not \(P\). Put
\[
 H=\left\lceil1024(d+1)^2/\eta\right\rceil .                  \tag{2}
\]
If \(K\) counts the listed facet lines and support lines of segments, a verified factor is found with
\[
                   O(KL(1+\sqrt H))                          \tag{3}
\]
small-root window tests. Isolated sites are checked directly. Every window costs polynomial bit work in \(L\); acquiring the intervals and exact line tests costs polynomial work in the written catalogue, its coefficient heights, \(L\), and \(\log(H+1)\). This is an all-factor-size receiver under (1). It does not construct a visible bank on every input. The dependence on \(\eta\) is numerical, through \(\sqrt H\), not polynomial in \(\log(1/\eta)\).

The base argument also works on the full integer grid and Cartesian grids of coordinate steps at most two. The supplied-lattice extension below prices larger periods by retaining their quadratic congruence; it does not use the unit-step argument without adjustment.

## A globally acquired digit-bank interpretation

Take \(M=4B^2\) and the even folded slope \(\beta=B\). The coordinate
\[
 c=[X+B Y]_M=a+Bh,\quad1\le a<B\text{ odd},\quad0\le h<4B
\]
is a bijection from the canonical inverse graph \(XY=N\bmod M\) to \(\mathcal D\). The even-slope isometry and its unique odd Hensel inverse are proved in the [global folded-bank construction](global-polynomial-banks-on-folded-inverse-sums.md). Every exact pair has \(X,Y\le N<B\), so its digits are \((a,h)=(X,Y)\). Conversely if \(ah=N\), the canonical word \((a,h)\) has that label; uniqueness identifies it with the decoded word. Thus total energy, true energy and visibility of any bank in these two digits equal those of the same bank on the independent rectangle, also for proper targets.

The [real-affine reciprocal-power Gram source](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md) acquires global polynomial banks on this digit rectangle and supplied polygon clips. Affine readings may depend jointly on both digits. Label prefixes \(a+Bh\le t\) are disjoint unions of at most two rectangles; fixed-frame clipped Grams and the normalized inverse-CDF proof in the folded-bank note therefore give exact expected-polynomial leverage sampling and bounded-work finite-TV sampling. The [one-sided polynomial source](../fine-polygon-sums-from-one-sided-polynomial-bounds.md) supplies further common-weight Gram classes under its stated shape conditions.

For real affine reciprocal powers, active-reading sign cells have convex \(\log W\), hence both directional quasiconvexity properties used here. Handle integer poles according to the source convention. Noninteger pole lines inside the rectangle are allowed: they become facets in the paid catalogue. Under (1), the present receiver can search those facets directly without forming the Gram. This is distinct from the [Cauchy-profile center receiver](../divisor-windows-from-the-centers-of-coherent-product-profiles.md), whose centers come from a different comparison.

## Heavy half-rows and the directional strips

On an \(n\)-site arithmetic progression a complex polynomial \(Q\) of degree at most \(d\) satisfies, at any site \(z_0\),
\[
 |Q(z_0)|^2\le\frac{64(d+1)^2}{n}\sum_z|Q(z)|^2.              \tag{4}
\]
The bound may be capped at one. After rescaling to \(0,\ldots,n-1\), Markov's derivative bound and a one-sided interval at a continuous maximum give (4) by counting sites on which the magnitude is at least half that maximum; short intervals and constants use the unit bound. For complex polynomials rotate the derivative at a tested point and apply real Markov to the real part. [Explicit progression leverage proof](../factor-search-with-weighted-operand-incidence.md#target-dependent-polynomial-weights-on-broad-operand-intervals)

If the vertical segment \((p,q+t)\), \(|t|\le H\), remains in the target's cell, quasiconvexity guarantees one whole half with weight at least \(W(p,q)\). Otherwise a strictly lower-weight point on each side would contradict quasiconvexity at the target. There are at least \(H/2\) grid sites in that half, including the target as an endpoint. Equation (4) gives
\[
 W(p,q)|P(p,q)|^2\le\frac{128(d+1)^2}{H}
                  \sum_{\text{selected half-row}}W|P|^2.     \tag{5}
\]
The horizontal version is identical. Zero target weight or mark contributes nothing.

First test each listed line \(u x+v y=c\) for an exact proper pair: solve the nonzero polynomial \(u x^2-cx+vN\), treating vertical lines directly, and verify integer roots by division. Test isolated sites too. This is polynomial work. If no test succeeds, no target lies on a boundary or a lower-dimensional cell, so each remaining target has a unique interior owner.

Split targets by \(p\le q\) and \(p>q\). For the first group vary the larger operand vertically. If every facet with \(v\ne0\) satisfies
\[
                       |u p+v q-c|>|v|H,                    \tag{6}
\]
then the vertical radius-\(H\) segment stays in the cell. Facets with \(v=0\) cannot obstruct a vertical movement. Distinct true pairs have distinct first coordinates, so their selected half-rows are disjoint. Summing (5) bounds this group's far-target energy by \(128(d+1)^2/H\) times the total energy. For the second group use horizontal half-columns, which are also disjoint within that group. Counting both groups costs at most their sum, hence their combined far-target fraction is at most \(\eta/4\) by (2).

Thus (1) forces a true pair near a facet in its larger-operand direction. After possibly swapping coordinates,
\[
 p\le\sqrt N,\quad q=N/p,\qquad
                  |u p+vN/p-c|\le|v|H,\quad v\ne0.           \tag{7}
\]
The algorithm tests both orientations of every listed normal. No coefficient of \(P\) is needed.

## Isolating the intervals and paying every window

Fix an orientation with \(v\ne0\), and a smaller-factor bit band \([X,2X)\), \(X=2^h\), clipped at \(\sqrt N\). Divide (7) by \(|v|\) and put
\[
 f(t)=N/t+(u/v)t-c/v,
 \qquad f''(t)=2N/t^3\ge N/(4X^3).                            \tag{8}
\]
The bound is independent of the slope, including nearly vertical or horizontal lines. The derivative has at most one zero, so \(\{|f|\le H\}\) has at most two interval components in the band. Each has length at most
\[
                         8\sqrt{HX^3/N}.                     \tag{9}
\]
Indeed if an interval of length \(\ell\) stays in \([-H,H]\) under a function with second derivative at least \(\kappa\), its midpoint value is at most the endpoint average minus \(\kappa\ell^2/8\). The average is at most \(H\), while the midpoint is at least \(-H\). Hence \(\ell\le4\sqrt{H/\kappa}\), giving (9), even for a component crossing the critical point.

Integer runs are acquired without enumerating their sites: for \(t>0\), (7) is exactly
\[
             -|v|Ht\le u t^2-ct+vN\le |v|Ht.                 \tag{10}
\]
Clear denominators and solve the degree-two sign inequalities on the bit band. The [discrete sign-interval algorithm](../fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md#sign-intervals-on-the-integer-grid) is one explicit polynomial-bit implementation. Clip at \(\lfloor\sqrt N\rfloor\) exactly. The runs have spans bounded by (9), with only an additive constant for integer endpoints.

Put \(w_h=\lfloor h^2/L\rfloor\). Test every aligned block of \(2^{w_h}\) consecutive integers meeting an acquired run. It fixes divisor bits outside one low contiguous window. The [uniform small-root window theorem, Sections 1–3](factor-recovery-from-affine-outside-window-projections.md) lists and verifies candidates in polynomial bit work per block, including failed blocks and composite divisors. Verify properness and divisibility directly. Membership in the original cell is unnecessary for accepting a valid factor.

Write \(n=\log_2N\). For \(h\le n/2\),
\[
 3h/2-n/2\le h^2/n,\qquad
 h^2/n-\lfloor h^2/L\rfloor
 \le1+\frac{h^2(L-n)}{nL}\le5/4.                             \tag{11}
\]
The first inequality is \((h/n-1/2)(h/n-1)\ge0\). Therefore (9) divided by \(2^{w_h}\) is at most \(8\,2^{5/4}\sqrt H\). With two runs and a constant number of partially intersected blocks, each line orientation and bit band costs \(O(1+\sqrt H)\) tests. Iterating all proper smaller-factor lengths proves (3). All normals, failed intervals and windows are charged. Short windows use the direct cases of the same small-root receiver.

## Supplied affine lattices with unfactored periods

The same window invoice holds when each polygon cell carries its own supplied affine integer lattice coset. Each piece must retain complete lattice sections inside its polygon; an extra unpriced mask or holes in a section are not allowed. Pieces have disjoint site ownership, for example disjoint polygon interiors with paid boundary ownership. Count facet-lattice incidences in \(K\), rather than deduplicating a line shared by distinct lattices. Charge every lattice description and its Hermite-form computation.

Rank-zero pieces are tested as sites; rank-one pieces lie on a known line and are tested by the exact product equation. For a full-rank coset, in one chosen orientation, write row Hermite form
\[
 x=x_0+a z,\qquad y=y_0+s z+B_0 w,
 \qquad a,B_0>0,\quad\Delta=aB_0.                            \tag{12}
\]
A fixed first-coordinate row has spacing exactly \(B_0\) in the second coordinate. Use a physical vertical segment of radius \(B_0H\). Its heavy half has at least \(H+1\) lattice sites; (4) applies after parametrizing it by \(w\). The disjoint-row and disjoint-column proof remains valid. For the other target orientation compute row Hermite form after transposing the physical coordinates. This uses its actual horizontal spacing rather than assuming it equals \(B_0\).

If \(\Delta\ge N\), the [unfactored-period lattice receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md#the-large-area-index-case) already acquires constantly many Gauss-reduced lines per dyadic factor band and checks their product equations in polynomial bit work. It covers every proper pair in the whole lattice, so a failed call leaves no target in the cell. If \(\Delta<N\), a nontrivial \(\gcd(N,\Delta)\) is a proper factor; even inputs are handled directly. The remaining case has \(\gcd(N,aB_0)=1\).

Use the actual local block compiler in that source, not just its global running-time bound. Starting from
\[
 (x_0+a z)(y_0+s z)-N\equiv0\pmod {B_0},
\]
it computes \(g\mid a^2\), coprime factors \(U,V\) of \(B_0/g\), and a unique acquired class modulo \(U\), without factoring \(B_0\). It either proves that the lattice has no true pair, or reduces possible first coordinates to a progression
\[
 x=c_0+bz',\qquad b=aU,
\]
with a monic quadratic condition modulo \(V\). Its effective physical stride satisfies
\[
                    aU\sqrt V\ge\max(a,\sqrt{B_0}).           \tag{13}
\]
The source prices the gcd, modular powers, contracting iteration for the \(U\)-root, and monic normalization, all in polynomial bit work.

For exact divisor length \(h+1\), that compiler admits a block of progression indices of length
\[
 T_h=2^{\max(0,\,\lfloor h^2/L\rfloor+
                  \lfloor(\operatorname{bitlen}(V)-1)/2\rfloor-4)}.
\]
It combines the quadratic congruence at known modulus \(V\) with the linear congruence at an unknown divisor of \(N\) in a uniform LLL lattice. Every translated block is priced. With \(W_h=2^{\lfloor h^2/L\rfloor}\), its physical block length satisfies
\[
              bT_h\ge\frac{aU\sqrt V}{64}W_h
                    \ge\frac{\sqrt{B_0}}{64}W_h.             \tag{14}
\]
The first bound also holds for \(T_h=1\); then \(\sqrt V W_h\) is bounded by the same absolute constant. This is the explicit radius formula of the [mixed-divisibility block proof](../divisor-search-in-an-affine-lattice-with-unfactored-period.md#a-block-with-both-divisibility-conditions).

Failure to have a heavy vertical half-section now gives the strip
\[
                  |u p+vN/p-c|\le |v|B_0H.                   \tag{15}
\]
Equations (8)–(9) replace its width by \(8\sqrt{B_0H X^3/N}\) on \([X,2X)\). Acquire its integer runs by the same quadratic sign inequalities with \(B_0H\) in place of \(H\), and intersect them with the progression \(c_0+bz'\). Enumerate the aligned \(T_h\)-blocks meeting those runs. By (14) and (11), their number per facet and band is
\[
 O\left(1+
 \frac{\sqrt{B_0H}X^{3/2}}{\sqrt N\,aU\sqrt V\,W_h}\right)
                         =O(1+\sqrt H).                     \tag{16}
\]
This cancels the physical vertical period and charges only its bit length. Verify roots by ordinary divisibility; polygon and lattice membership are explicit if requested, but unnecessary for accepting a factor. Every target in the supplied piece is covered. Wrong-cell candidates and failed blocks cost the same invoice. Transposed Hermite form supplies the other orientation. Thus (3) holds for the supplied lattice family, without numerical-period or period-factorization costs.

## A simultaneous failure certificate

Run the catalogue search at any integer \(H\ge1\), without supplying \(W\), \(P\), or a visibility threshold. If it returns no proper factor, every target in the pieces is away from the tested exact lines and all relevant directional strips. Equations (4)–(6), using the correct lattice section spacing when needed, imply simultaneously
\[
 \sum_{xy=N,\ x,y>1}W|P|^2
 \le\frac{256(d+1)^2}{H}\sum_S W|P|^2.                       \tag{17}
\]
This holds for every eligible common weight and every ordinary polynomial numerator of degree at most \(d\); the ratio may be capped at one. For any fixed eligible weight and polynomial feature row, it says that the true Gram is at most \(256(d+1)^2/H\) times the full Gram in positive-semidefinite order. No true Gram is computed. The certificate is the complete failed line-and-window search together with this implication under the cell hypotheses. Choice (2) forces success under (1), and exhibits the \(1+(d+1)/\sqrt\eta\) window factor.

## Scope

The algorithm does not need values of \(W\), the successful coherent coefficients, a target Gram, or a useful normal selected in advance. It acquires windows from the complete written facet catalogue and the visibility threshold. Real-affine reciprocal-power sign cells are part of the paid polygon-source preparation. For another weight family, a separately quasiconvex cell decomposition must itself be supplied or acquired at charged cost; existence alone is insufficient.

If the catalogue size, degrees, facet heights and \(1/\eta\) are bounded by \(\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the receiver has that cost. Constructing visible banks or useful facet catalogues for every composite remains open. Interior logconcave envelopes and coherent mixtures of different denominator profiles need not satisfy the common-weight directional hypothesis and are not covered by this reduction.
