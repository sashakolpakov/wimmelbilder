# Secant search from symmetric product derivatives

Let \(N\ge16\) and \(L=\operatorname{bitlen}(N)\). The legal integer sites are \(2\le x,y<N,\ xy\ge N\). On the half \(x<y\), put \(d=y-x\) and \(A=4xy/d\). Use \(E=N^{32}\), which has \(O(L)\) bits. For rational \(h\ge0\), the unscaled full symmetric derivative of order \(E\) at \(t=1-h\) is
\[
 S(h)=2\sum_{x<y}(A+hd)^{-2E}.
\]
Indeed \(q_{1-h}=4xy+hd^2\), and the site weight is \(d^{2E}q_{1-h}^{-2E}\). The diagonal contributes zero. The full-cap theorem evaluates this scalar to prescribed relative accuracy in polynomial bit work in the input lengths and requested relative bits. The known derivative normalization can equivalently be removed in scientific notation. [Full-cap theorem](fine-relative-high-symmetric-jets-on-the-full-product-cap.md)

There is a deterministic search using a constant number of scalar readings per exposed vertex of the lower chain of the points \((d,A)\) in the queried slope interval. Every proper off-diagonal divisor pair has an exposed vertex in the search range. The work charges the false vertices too. Squares can be handled directly, or their diagonal pair can be added separately when listing all factors. Smaller inputs can be enumerated directly. The underlying single convex minimum also has a direct geometric supplier. [Convex minima on the product cap](semiprime-recovery-2026-12-01/fine-interior-symmetric-jets-from-convex-minima.md)

## Exact support values and the word on either side of a tie

Write \(g(h)=\min(A+hd)\). A factor-two reading \(\widehat S\) puts \(g(h)\) between \(\widehat S^{-1/(2E)}\) and \((4N^2/\widehat S)^{1/(2E)}\). For \(0\le h\le4N+2\), clip the upper endpoint to the known bound \(9N^2\) on every score. The resulting interval has length at most \(9N^2\log(4N^2)/(2E)\). If \(h\) has denominator \(H\le8N^9\), every score has denominator at most \(Q=NH\). The interval length is below \(1/(4Q^2)\). Compute its endpoints outwards to absolute error \(1/(16Q^2)\) apiece, then recover its unique rational of denominator at most \(Q\) by continued fractions. Logs and exponentials here use a binary exponent and polynomially many guard bits, including the bit length of the exponent. For example \(g\) is between 1 and \(9N^2\), and its log is obtained by division by \(2E\) before exponentiation.

Every intersection of two different-slope site lines has denominator at most \(N^3\), from \(A_i=4x_i y_i/d_i\) and \(|d_1-d_2|<N\). Parallel lines with larger intercept never minimize. At any queried slope \(0\le h\le4N+1\) of denominator at most \(N^3\), no different breakpoint lies within \(N^{-6}\). With \(e=1/(8N^6)\), both \(h\) and \(h+e\) qualify for exact value reconstruction in the stated range. Thus \((g(h+e)-g(h))/e\) gives the **smallest** minimizing gap \(d\), including at a multiple tie. A backward difference gives the **largest** one whenever \(h\ge e\). Recover \(A=g(h)-hd\) and \(xy=Ad/4\). The unique positive ordered pair at that gap and product follows from \((x+y)^2=d^2+4xy\). These steps use one fixed order and constant relative accuracy for each scalar.

## The outer search and the cost of a false anchor

All feasible points \((d,A)\) obey \(A\ge4N/d\), with equality exactly for true divisor pairs. Strict convexity of \(4N/d\) uniquely exposes each true point at \(h=4N/d^2\). Query the endpoints \(4/N\) and \(4N+1\). Every true supporting slope is strictly inside, since \(1\le d<N/2\) for a proper factor pair. Use the smallest minimizing gap at each query. Store each returned pair and check its product.

For two stored anchors with gaps \(d_1<d_2\) exposed in descending slope order, query their exact secant \(h=(A_1-A_2)/(d_2-d_1)\). Its slope lies between the two original query slopes by optimality. If \(g(h)=A_1+hd_1=A_2+hd_2\), the line joining the anchors supports the full set from below. Every interior point on that line has \(A>4N/d\), by strict convexity and the endpoint inequalities. All other interior points are above the line. The entire open gap interval is certified free of factors. Otherwise the new optimum is strictly below the common score. Monotonicity of the smallest minimizing gap in the slope gives a strictly intermediate anchor. Split there. Equal initial gaps need one check only. This method enumerates the strict lower-chain vertices between the initial anchors, and tests every true gap even if several false words lie on one supporting line.

The recursion makes \(O(1+V)\) calls, with \(V\) the number of chain vertices visited, each costing \(\operatorname{poly}(L)\) bit operations. A verified factor can end a witness search early. For a full list, a prescribed call cap may instead switch each unresolved gap interval to square tests of \(d^2+4N\). Use disjoint unresolved integer gaps, check parity, positivity and the reconstructed product, and charge the sum of the numbers of gaps scanned. This fallback needs no assumption on the false vertices. One can also start with a narrower slope range for a supplied interval of true gaps by using its extreme true tangents, including endpoint square tests.

There are two concrete budget qualifications.

* Extending the search down to \(h=0\) can add \(\Omega(N)\) false anchors. On \(x=2\), each \(d\in[\lceil N/2\rceil-2,N-3]\) has \(A=8+16/d\) and its tangent \(h=16/d^2\) selects it uniquely on that row. Its score \(8+32/d<12\) for large \(N\) is below every \(x\ge3\) intercept. The lower slope \(4/N\) avoids these tangents.
* Even in the stated slope range, all integer gaps \(1\le d\le N^{1/4}/4\) are exposed for large \(N\). The least legal product at such a gap exceeds \(N\) by at most \(3\sqrt N\): rounding the positive root of \(x(x+d)=N\) up to an integer costs at most \(\sqrt{4N+d^2}+1\). At \(h=4N/d^2\), a different gap \(d'\) has excess over the true tangent minimum of at least \(4N(d'-d)^2/(d^2d')\ge4N/[d^2(d+1)]\), whereas rounding at \(d\) costs at most \(12\sqrt N/d\). The latter is smaller in the indicated range. All true gaps up to \(D=\lceil N^{1/4}\rceil\) can instead be checked together by scanning integer operand sums between \(2\sqrt N\) and \(\sqrt{4N+D^2}\), an interval of bounded length. For the remaining gaps use upper slope \(4N/D^2\). This removes the need to enumerate that initial family. No bound of subpolynomial size on the remaining chain is assumed.

## Recovering every word tied at a supplied secant

The neighboring-slope procedure returns the extreme gaps. All tied words, including collinear interior ones, can also be recovered with five scalar readings of orders \(E,\ldots,E+4\) at that same slope. To see the multiplicity bound, use coordinates \((x,d)\) and objective
\[
  4x + 4x^2/d + hd .
\]
Between two distinct positive sites, the convex perspective \(x^2/d\) is strictly below its linear interpolation unless their ratios \(x/d\) agree. If the ratios agree, homogeneity and equality of their strictly positive scores force the sites to coincide. Two different minimizing sites with the same coordinate parities would therefore have an integer midpoint with smaller score. The midpoint remains legal since \(y\ge N/x\) is a convex epigraph and the range and order restrictions are linear. Thus there are at most four minimizers, one per parity pair.

Let \(S_\ell\) be the full unscaled order-\(E+\ell\) sum at \(t=1-h\). Then
\[
  \tfrac12 g(h)^{2E+\ell} S_\ell
   =\sum_{x<y} d^\ell\bigl[g(h)/(A+hd)\bigr]^{2E+\ell}.
\]
For \(0\le\ell\le4\), rounding this number gives the exact integer power sum of the gaps of all minimizing words. Indeed nonminimal scores exceed \(g\) by at least \(1/Q^2\). All scores are at most \(9N^2\), so their total contribution is at most \(N^6\exp[-2E/(9N^2Q^2)]<1/8\) for \(N\ge16,\ Q\le8N^{10}\). The scaled sum is at most \(N^6\), so \(O(L)\) relative bits suffice, with the scale multiplication performed in scientific notation. The zeroth sum gives the multiplicity. Newton identities give the monic polynomial of degree at most four with precisely those gaps as roots. Polynomial-bit rational polynomial factorization or real-root isolation recovers the integer roots; the support value and gap then give the original word as above. This finer tie list is optional for the secant recursion. Both constructions use the given scalar evaluations and pay for their required precision.
