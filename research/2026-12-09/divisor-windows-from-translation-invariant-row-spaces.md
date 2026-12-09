# Divisor windows from translation-invariant row spaces

A sequence from a translation-invariant space of dimension \(r\) has at most \(r/(H+1)\) of its squared mass at the middle of a string of \(2H+1\) consecutive indices. Applied along a physical operand row, this gives a factor-window search for coherent exponential-polynomial readings with arbitrary gaps between their slopes. The search uses the written polygon facets and lattice congruence data from the [physical facet receiver](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md).

## The centered estimate

Let \(V\) be a complex space of sequences on \(\mathbb Z\), closed under integer translations, of dimension at most \(r\). A sequence given only on a finite row may be the restriction of such a space. Put \(U=V|_{\{0,\ldots,H\}}\), and let \(P_U\) be its orthogonal projector for counting measure. For \(v\in V\), \(j_0\in\mathbb Z\) and \(0\le s\le H\), restrict \(v\) to \([j_0-s,j_0-s+H]\). Translated to \([0,H]\) it belongs to \(U\), with its \(s\)-th coordinate equal to \(v(j_0)\). Cauchy–Schwarz gives
\[
 |v(j_0)|^2\ \le\ (P_U)_{ss}\sum_{j=j_0-H}^{j_0+H}|v(j)|^2 .
\]
The inequality holds for every \(s\), and the diagonal sums to \(\dim U\le r\). Averaging gives the asserted factor, capped at one. This argument uses complete centered strings; individual windows of length \(H+1\) may have much larger endpoint leverage.

For a common positive energy multiplier \(W\), suppose each tested center has a real \(\ell\) such that on its centered string
\[
              W(j_0+t)\ge W(j_0)\,e^{\ell t}/\Gamma ,
                 \qquad |t|\le H,\quad \Gamma\ge1.                   \tag{1}
\]
The tilt \(e^{\ell j/2}V\) has the same dimension and is translation invariant. Apply the centered estimate to the tilted sequence and use (1). It gives
\[
 W(j_0)|v(j_0)|^2\le\frac{\Gamma r}{H+1}
              \sum_{j=j_0-H}^{j_0+H}W(j)|v(j)|^2.                  \tag{2}
\]
Zero-weight centers contribute zero. A positive logconvex \(W\) on a real section admits (1) with \(\Gamma=1\), by a supporting line to \(\log W\) at the center. A lower supporting affine estimate for \(\log W\) with additive defect \(A\) permits \(\Gamma\ge e^A\). The tilt and the supporting slope are used only in the proof.

For example, a coherent amplitude along the progression can be \(\sum_{i=1}^k p_i(j)e^{\lambda_i j}\), with arbitrary complex coefficients in the polynomials \(p_i\) of degree at most \(d\). Translations preserve the span of \(j^a e^{\lambda_i j}\) for \(0\le a\le d\), giving \(r\le k(d+1)\), including coincident slopes and exact cancellations. Affine changes to the progression origin and spacing preserve this form. The \(\lambda_i\) can vary from row to row and have arbitrary heights. Even large transverse energy variation is permitted. For instance \(q_i(x,y)=g_i(x)+s_i y\) gives amplitudes of this kind in \(y\) for every fixed \(x\), for arbitrary \(g_i\). If a common nonlinear part is put in \(W\), its **energy** multiplier must satisfy (1) on each relevant string. Separate bounded errors in individual columns do not give (2) for their coherent sum. On a finite set, replacing \(1\) and \(e^{-\delta j}\) by identical approximations can erase the entire direction with coefficients \(1,-1\), however small the positive \(\delta\).

## From complete sections to a physical strip

Use the physical domain of the facet receiver for an odd integer \(N>1\), \(L=\operatorname{bitlen} N\). The digit rectangle has odd \(1\le x<2^L\) and \(0\le y<4\cdot2^L\). More generally use the receiver's supplied bounded convex rational polygon cells and affine integer lattice cosets there, with disjoint ownership and complete sections inside each cell. Charge their description, boundary ownership and lattice preprocessing. Handle even inputs and perfect squares directly. Write \(S\) for the union and \(Z=\sum_S W|f|^2>0\) for the energy of a direction. Suppose proper sites \(xy=N,\ x,y>1\) have mass at least \(\eta Z\), where a rational \(0<\eta\le1\) is supplied.

For targets \(x\le y\), require every relevant vertical section of \(f\), in its own integer progression index, to extend to a translation-invariant space of dimension at most \(r\). Use (1) there. For targets \(y<x\) require the horizontal counterpart. On a domain with a prescribed ordering only its indicated direction is needed. The spaces, multipliers and center slopes may differ between sections. For this implication the algorithm needs the written cells, lattice data and valid numerical bounds \(r,\Gamma,\eta\); no evaluations, bases, or slopes are queried. Acquiring or certifying the section promises for a different source has its own cost.

Take the integer \(H=\lceil4\Gamma r/\eta\rceil\) with \(r\ge1\) and a supplied rational upper bound \(\Gamma\). Rank-zero cells are tested directly. Rank-one cells and all boundary lines are tested by their exact product equations. For a full-rank cell, orient the coordinates with the smaller operand first and write row Hermite form
\[
                   x=x_0+a u,\qquad y=y_0+s u+Bv,\quad a,B>0 .
\]
In a fixed \(x\) row the spacing is \(B\). If a target is farther than \(|c_2|BH\) from each relevant facet in the sense \(|c_1 x+c_2 y-c_3|>|c_2|BH\) for all \(c_2\ne0\), its centered string of \(2H+1\) sites lies in the cell. Facets with \(c_2=0\) do not obstruct this string. Distinct product targets have distinct fixed \(x\), so summing (2) costs at most \(\Gamma rZ/(H+1)\) for all such far targets in one orientation. For the other orientation transpose the lattice and recompute its row spacing. The two orientations together cost at most \(2\Gamma rZ/(H+1)<\eta Z\). Thus some target occurs on an exactly tested line or in a tested facet strip. On an ordered domain the first summation alone suffices. The same argument bounds all eligible directions simultaneously after a complete failed search.

## Window costs

Include all listed supporting and facet lines with their corresponding lattices. An exact line \(c_1x+c_2y=c_3\) is tested by the quadratic \(c_1x^2-c_3x+c_2N=0\) and integer verification. In a band \(X=2^h\le x<2X,\ x\le\sqrt N\), the directional strip is
\[
      |N/x+(c_1/c_2)x-c_3/c_2|\le BH,\qquad c_2\ne0 .
\]
Its left-hand expression before the absolute value has second derivative at least \(N/(4X^3)\). There are at most two intervals, each of length at most \(8\sqrt{BH X^3/N}\), by the midpoint bound for a function with this lower curvature. Clear denominators and solve the two quadratic inequalities on the integer interval. All intercepts and slopes retain their written binary costs. [Interval acquisition and curvature estimate](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md#isolating-the-intervals-and-paying-every-window)

For the ordinary grid the available small-root blocks in this band have width \(W_h=2^{\lfloor h^2/L\rfloor}\), and \(X^{3/2}/\sqrt N=O(W_h)\). For a full-rank supplied lattice of determinant at least \(N\), the earlier reduction tests constantly many Gauss-reduced lines per band. For smaller determinant a nonunit gcd gives a proper factor. In the remaining case the mixed quadratic-congruence block construction covers a physical interval of length \(D\) using \(O(1+D/(\sqrt B\,W_h))\) block tests, including its actual progression and modulus reduction. This pays the row spacing without factoring the vertical period. The proof and finite-width block constants come from the [supplied affine lattice receiver](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md#supplied-affine-lattices-with-unfactored-periods).

Consequently the number of verified small-root window tests is
\[
                  O\!\left(KL\,[1+\sqrt{\Gamma r/\eta}]\right),
\]
where \(K\) counts written facet and supporting-line incidences with their lattices. All orientations, empty strips, failed blocks and direct tests are charged. Each block takes polynomial bit work in the earlier receiver's data, alongside the polygon, lattice and interval preprocessing. The numerical dependence on the allowed defect and visibility is explicit. This theorem transfers a supplied row-space property and a visibility premise to a search; it does not establish the existence of a visible direction for every input.
