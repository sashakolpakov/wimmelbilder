# Quadratic phases at the integer scale of a quasiconvex energy

Let \(\Omega\) be the integer sites of a bounded rational polygon, or of its supplied injective affine lattice parametrization of rank at most two. Let \(q\) be a rational polynomial quasiconvex on that polygon, \(p\) a polynomial with rational real and imaginary coefficients, and \(Q\) a real rational polynomial of degree at most two. Numerical polynomial degrees, coefficient heights, the lattice map and the entire polygon description are charged.

There is a deterministic algorithm, polynomial in those data and an integer precision \(b\), which detects whether \(p\) vanishes on all sites. Otherwise it acquires
\[
 \mu=\min\{q(z):z\in\Omega,\ p(z)\ne0\}
\]
and approximates
\[
 S_\mu=\sum_{z\in\Omega}p(z)e^{-(q(z)-\mu)}e^{2\pi iQ(z)}
 \tag{1}
\]
to additive error \(2^{-b}\). The original answer is represented as \(e^{-\mu}S_\mu\), without expanding that scale. There is no numerical bound on the phase conductor beyond its binary input length. This is normalized absolute accuracy; relative accuracy for a signed sum needs a separately justified lower bound.

The acquisition of \(\mu\) and the retained rational polygons is the companion's [fine-moment theorem](../fine-moments-of-quasiconvex-polynomial-energies.md). The extension here retains the quadratic phase exactly and supplies a polynomial-degree marked version of the existing [hard-polygon quadratic-character terminal](../wimmelbilder/notes/gaussian-mask-quadratic-acquisition.md). It does not assert a new higher-degree infinite-theta evaluator.

## Numerical-degree polynomial marks on a quadratic character

First take an explicit bounded rational polygon \(D\), a rational-complex polynomial \(A(z)=\sum_\alpha a_\alpha z^\alpha\) of numerical total degree \(d\), and a rational quadratic \(Q\). Pull an affine lattice map into these expressions first. Choose binary-written bounds \(R\ge1\), \(V\ge1\), \(C\ge1\) such that all integer coordinates have absolute value at most \(R\), there are at most \(V\) sites, and \(\sum_\alpha|a_\alpha|\le C\). Sums of absolute real and imaginary coefficient parts give a rational bound for the last quantity.

For real \(s=(s_1,s_2)\), put
\[
 F(s)=\sum_{z\in D\cap\mathbb Z^2}e^{2\pi i(Q(z)+s\cdot z)}.
\]
The hard-polygon terminal acquires \(F\) at every rational \(s\) to any requested absolute precision in polynomial bit work. Uniformly for real \(s\), every partial derivative through order \(d+1\) has modulus at most
\[
 B=V(7R)^{d+1}.
 \tag{2}
\]
Indeed each derivative multiplies a summand by coordinate powers and a corresponding power of \(2\pi i\). The desired marked sum equals
\[
 \sum_\alpha a_\alpha(2\pi i)^{-|\alpha|}\partial^\alpha F(0).
 \tag{3}
\]

Choose a positive dyadic \(h\le1\) with
\[
 h\le\frac{2^{-b-6}}{(d+1)CB}.
 \tag{4}
\]
Use the shared grid \(s=h(i,j)\), \(0\le i,j\le d\). For each multi-index \(\alpha\), the forward quotient \(h^{-|\alpha|}\Delta_h^\alpha F(0)\) is the average of \(\partial^\alpha F\) over sums of \(\alpha_1\) and \(\alpha_2\) independent intervals of length \(h\). The mean-value estimate from (2) bounds its difference from \(\partial^\alpha F(0)\) by \(|\alpha|hB\). After (3) the total differentiation error is at most \(CdhB\le2^{-b-6}\).

The total absolute coefficient of the sampled \(F\)-values is at most
\[
 C\,2^d h^{-d}.
 \tag{5}
\]
Thus acquiring each grid value with
\[
 b+8+\lceil\log_2 C\rceil+d+d\log_2(1/h)
 \tag{6}
\]
precision bits suffices, allowing additional polynomial guard bits to approximate the constants \((2\pi i)^{-j}\) and perform the final dyadic rounding. For example even the crude bound \(2^d h^{-d}V\) for any unscaled difference has polynomial binary length, so those constant approximations also need only polynomially many bits. Every coefficient, phase sample and requested precision in (2)--(6) has size polynomial in \(b,d\) and the original bit data. There are at most \((d+1)^2\) samples. Segments and points are already covered by the polygon terminal, or can be parametrized separately.

This proves absolute acquisition of \(\sum A(z)e^{2\pi iQ(z)}\) with numerical-degree cost. Differentiation is used only on a finite physical sum. No numerical expansion in the phase modulus or domain diameter occurs.

## Applying the energy construction

The companion theorem acquires the exact rational \(\mu\), including when \(p\) vanishes at all unmarked minima. Its nonzero-mark cap test either enumerates polynomially many integer lines or finds a full integer grid on which a nonzero polynomial cannot vanish. Binary search in a common denominator of \(q\) gives \(\mu\).

For binary bounds \(V\ge\max(1,|\Omega|)\) and \(H\ge\max(1,\max_\Omega|p|)\), choose a cutoff
\[
 T=b+\lceil\log_2(VH)\rceil+O(1).
\]
Nonzero-mark sites with \(q>\mu+T\) contribute at most \(VH e^{-T}\) in normalized absolute value. The phase in (1) has modulus one and does not change this tail.

The energy theorem replaces the integer cutoff cap by explicitly written retained rational polygons or integer segments. In its thick planar branch, an integer-support triangle and numerical-degree Markov estimate bound \(|q-\mu|\) on the integer hull. A polynomial-size support polygon and a Chebyshev extrapolation then give \(|q-\mu|\le16T\) on the retained real polygon. In the thin branch, the retained segments are explicit and \(0\le q-\mu\le T\) at every site with nonzero mark. Sites where the mark is zero contribute exactly zero, even if \(q-\mu\) is far below zero there.

Take a Taylor polynomial \(J\) for \(e^{-t}\) whose degree and coefficient lengths are polynomial in \(T,b,\log(VH)\), with uniform error at most \(2^{-b-O(1)}/(VH)\) on \([-16T,16T]\). On each retained piece compute
\[
 \sum_z p(z)J(q(z)-\mu)e^{2\pi iQ(z)}
 \tag{7}
\]
using the marked character terminal above. The total degree of the written mark in (7), and all its expanded planar coefficient lengths, are polynomial in the charged data. Allocate the absolute error across the polynomially many pieces. The pointwise Taylor error, the omitted tail and the terminal errors sum to at most \(2^{-b}\), with fixed slack in the precision choices.

The phase terminal is invoked on explicit rational polygons and segments, never directly on the curved cap \(q\le\mu+T\). This distinction is necessary: polygonization is part of the acquisition proof. The rational shift \(q-\mu\) is formed exactly; evaluating \(e^\mu\) as an expanded number is unnecessary.

## Accuracy and arithmetic scope

For an unphased nonnegative squared mark, the companion supplies a lower bound from an actual nonzero site and therefore obtains fine relative energy accuracy. Quadratic phases can cancel those positive contributions. Formula (1) alone gives neither relative accuracy for a nonzero signed answer nor a relative multi-profile Gram guarantee. A supplied bound \(|S_\mu|\ge2^{-c}\), with \(c\) charged, permits the usual extra \(c\) absolute precision bits.

A finite written list of such terms can be combined with an explicit absolute error budget, charging every term, its scale and any cancellation bound. This theorem supplies no cheap acquisition of that list or of a continuous superposition of phases.

The actual factor energy \((xy-N)^2\) fails quasiconvexity on a broad positive box: two distinct points of \(xy=N\) have a midpoint above the hyperbola and hence positive energy. The theorem therefore does not price that full product contraction. It also does not extend the rational-polygon terminal to one additional curved guard for arbitrary weights. In particular, on \(xy\ge N\) the separable positive weight \((N/(xy))^E\) can already isolate exact factors for binary-written \(E=O(N\log N)\). Handling that sharply weighted curved domain remains a distinct missing operation. No all-input \(L[1/4,O(1)]\) factoring bound follows here.
