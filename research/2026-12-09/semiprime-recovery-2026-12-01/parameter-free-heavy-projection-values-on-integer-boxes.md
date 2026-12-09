# Parameter-free heavy projection values on integer boxes

This deterministic selector covers a continuum of unknown weights and polynomial coefficients on a **supplied complete integer box**. It lists heavy values of an integer linear projection, even when a value is spread over a large fiber. It does not assume that the marginal is quasiconvex, and does not turn an arbitrary affine polytope into a box.

The discrete polynomial inequality used below is
\[
 |p(0)|^2\le {64(d+1)^2\over K+1}\sum_{j=0}^{K}|p(j)|^2,
 \qquad \deg p\le d.                                           \tag{1}
\]
It holds for complex coefficients and every integer \(K\ge0\); a constant exceeding one is harmless. The Markov-plateau proof is in the [positive affine-resolvent source](factor-recovery-from-positive-affine-resolvents.md).

## The acquired list

Supply an injective integer parametrization of a physical chart by
\[
 z\in Q=\prod_{i=1}^n([a_i,b_i]\cap\mathbb Z),\qquad
 \pi(z)=\pi_0+\sum_{i=1}^n q_i z_i,                             \tag{2}
\]
with integer endpoints and integer projection coefficients. The physical map may be any written affine lattice map; its bit lengths are charged. Empty boxes are discarded. Let \(A=\{i:q_i\ne0\}\) and \(r=|A|\). Let \(P\) be any ordinary complex polynomial of total degree at most \(d\). Let \(W\ge0\) be any weight quasiconvex on each real line in an active coordinate. Joint quasiconvexity is sufficient. Neither \(W\), its parameters, nor the coefficients of \(P\) need be evaluated.

For an integer \(K\ge1\), let \(E_i\) contain the first \(K\) and last \(K\) integer values of \([a_i,b_i]\), clipped to the actual interval and with duplicates removed. In particular it contains the entire interval when that axis is short. List
\[
 \mathcal V_K=\left\{\pi_0+\sum_{i\in A}q_i e_i:
                                  e_i\in E_i\right\}.          \tag{3}
\]
Inactive coordinates do not affect \(\pi\). If \(r=0\), this is the single value \(\pi_0\). Otherwise its size is at most \((2K)^r\), and it is acquired in that many polynomial-bit arithmetic operations. The cost uses the numerical \(K\), but not the numerical axis lengths or projection coefficients.

For every nonzero law \(Z=\sum_{z\in Q}W(z)|P(z)|^2\) and every \(c\notin\mathcal V_K\),
\[
 { \sum_{\pi(z)=c}W(z)|P(z)|^2\over Z}
               \le {64r(d+1)^2\over K+1}.                    \tag{4}
\]
Indeed each \(c\)-site has an active coordinate outside its endpoint set; otherwise (3) would contain \(c\). Assign its first such coordinate \(i\). The complete row contains the centered \(2K+1\)-point progression through this site. The strict lower sublevel of the quasiconvex row weight is an interval excluding its center, so one whole \(K+1\)-point half is at least as heavy as the center. Apply (1) to the restricted polynomial and multiply by the central weight. For fixed \(i\), every row contains at most one \(c\)-site, because \(q_i\ne0\). Its right-hand row sums are therefore disjoint. Summing over active coordinates costs only \(r\), proving (4). Zero central weight needs no argument.

For \(C\) disjoint supplied box charts, take the union of their endpoint lists. A known chart-constant multiplicity simply multiplies its law. Summing (4) gives the same bound with the maximum active-coordinate count \(r\), and list size at most \(C(2K)^r\). A nonconstant multiplicity may be absorbed into \(W\) only if the resulting weight has the stated line quasiconvexity. An arbitrary affine polytope or incomplete lattice section does not satisfy (2) merely because it has an affine-lattice description.

Thus \(K+1>64r(d+1)^2/\eta\) lists every individually \(\eta\)-heavy projection value for all these unknown laws simultaneously. A supplied decoder is applied to each listed value, with its actual cost charged. Aggregate mass on many successful values requires their actual population or another argument; it is not the same premise.

## One free even slope: an actual modular application

Let \(N>1\) be odd, \(M=2^m\), \(m\ge1\). For odd canonical \(1\le y<M\), put \(x=[Ny^{-1}]_M\). Let the even slope \(\beta\) range freely over all residues modulo \(M\), and read the odd label \(c=[x+\beta y]_M\). Then
\[
 (y,\beta)\longleftrightarrow(y,c),\qquad
 \beta=[(c-[Ny^{-1}]_M)y^{-1}]_M
\]
is a bijection onto the complete odd-by-odd rectangle \(1\le y,c<M\). The inverse slope is even. Thus \(y=1+2z_1,\ c=1+2z_2\) supplies actual integer box coordinates without enumerating slopes.

Call \((\beta,c)\) successful if some proper pair \(pq=N\) satisfies \(q+\beta p=c\bmod M\). For even \(\beta\),
\[
                     \beta p^2-cp+N=0\bmod M
\]
has exactly one odd root: its derivative \(2\beta p-c\) is odd, so one-bit Hensel lifting is unique. That root is the supplied \(y\). Therefore success is exactly the event that \(y\) is the residue of a proper divisor of \(N\). Divisors may exceed \(M\); a canonical word need not itself be an exact factor pair.

Take any law on this raw rectangle proportional to \(W(y,c)|P(y,c)|^2\), with ordinary degree at most \(d\), and \(W\) quasiconvex in \(y\) at each fixed \(c\). Apply (4) to projection \(y\), which has one active axis. If \(N=pq\) is an odd semiprime, at most two distinct \(y\)-residues are successful, including the square and residue-collision cases. If the successful-label mass is at least \(\eta\), choose
\[
                    K=\left\lceil256(d+1)^2/\eta\right\rceil .
\]
One successful residue must be among the first \(K\) or last \(K\) odd residues modulo \(M\), since otherwise (4) bounds their total mass by less than \(\eta\). These are \(O((d+1)^2/\eta)\) known candidates, acquired without knowing or sampling the law.

For each candidate class \(y=r\bmod M\), the [unfactored-period divisor receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md) completes it across all proper divisor lengths at cost \((1+N^{1/4}/M)\operatorname{poly}(\operatorname{bitlen}N,m)\). All candidates are verified by division. Total work is
\[
 O\!\left({(d+1)^2\over\eta}(1+N^{1/4}/M)\right)
                  \operatorname{poly}(\operatorname{bitlen}N,m). \tag{5}
\]
In particular, \(M\ge N^{1/4}\) makes each residue completion polynomial-bit. For general composites, a supplied bound on the actual number of distinct proper-divisor residues replaces the number two and multiplies the endpoint inventory. No unrestricted divisor-count factor is silently included in a quarter-scale budget. Failure of the complete candidate search also gives, by (4), a simultaneous successful-mass bound for this whole shape class. No all-input law with the assumed mass has been constructed here.

## Related operations and the precise general-polytope boundary

Individual heavy **sites** admit a related selector on arbitrary supplied rational affine-lattice polytopes. Triangulate the original real domain with relative-face ownership. At actual sites, each nonzero barycentric coordinate is at least \(2^{-\Gamma}\), for an acquired polynomial-height \(\Gamma\). Subdivide every dyadic magnitude interval into \(K'\) equal half-open bins, with dyadic \(K\le K'<2K\), and include zero and one. This gives \(O(K(\Gamma+1))\) bins of ratio at most \(1+1/K\), and endpoint bit length \(O(\Gamma+\log K)\). Exact counting and bisection list every singleton bin.

If distinct \(a,b\) share a bin, all \(a+t(a-b)\), \(-K\le t\le K\), stay in the same simplex face and affine lattice. Joint quasiconvexity gives a no-lighter half, and (1) bounds the central point mass by \(64(d+1)^2/(K+1)\). Thus every heavier site is listed. The conservative invoice is the chart count times
\[
 I^{O(n^2)}[O(K(\Gamma+1))]^{n+1}
                   (I+\log(K+1))^{O((n+1)^3)},               \tag{6}
\]
from the [uniform exact-count construction](explicit-dimension-costs-for-joint-folded-label-sources.md). This proof preserves positive and zero barycentric coordinates, hence face ownership. Weight parameters are absent. Large fibers are not singleton sites.

Under joint quasiconvexity, a recursive heavy-value construction works on general polytopes only with its actual numerical facet inventory charged. In acquired integer coordinates choose \(v\) with \(\pi(v)\ne0\). For each integral facet \(A_i z\le b_i\), retain its first \(K|A_i v|\) integer slack levels as lower-dimensional sections, with disjoint first-facet ownership. Remaining bulk points support \(z+t v\), \(|t|\le K\). Bound them by (1), and recurse on the retained complete induced-lattice sections. Empty sections are discarded, and a constant-projection terminal contributes its one value. Depth is at most \(n\). Distinct \(c\)-sites use distinct parallel rows, and nodes at a common depth are disjoint; the bound for an omitted value is \(64n(d+1)^2/(K+1)\). Every node, each of its \(\sum_iK|A_i v|\) sections, new coordinate heights and exact counts must be paid. Large coefficients can make this invoice numerical rather than polynomial in their bit lengths.

There is also a local fiber improvement. In one barycentric bin of ratio \(1+1/(2K)\), fix \(b\) with \(\pi(b)\ne c\). For each \(a\) in that bin with \(\pi(a)=c\), use \(a+2t(a-b)\), \(|t|\le K\). The selected half-progression sums are jointly injective: \(1+2t\ne0\), and different \(t\)'s have distinct projections \(c+2t(c-\pi(b))\). Hence (1) bounds the entire \(c\)-fiber mass from this one bin without its population factor. Images from different bins may overlap; multiplying by their \(K\)-dependent count does not prove a small global invoice. Neither this local fact nor (6) replaces the known box-coordinate hypothesis in (2).
