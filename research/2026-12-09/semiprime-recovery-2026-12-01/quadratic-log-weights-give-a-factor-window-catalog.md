# A supplied quadratic log weight already gives a factor-window catalog

Let \(N>1\) be odd. Supply a bounded physical rectangle, a rational quadratic polynomial
\[
 \ell(x,y)=A x^2+2Bxy+C y^2+D x+E y+F,
\]
and an ordinary complex polynomial numerator \(P\) of degree at most \(d\). The positive weight is \(W=\exp(\ell)\). The target is actual proper integer pairs \(xy=N\) in the domain. Assume their energy under \(W|P|^2\) is at least a fraction \(\eta>0\) of its nonzero total. Before using the cited receiver, intersect the supplied rectangle and lattice with its canonical domain \(\mathcal D=\{1\le x<B_0\text{ odd},\ 0\le y<4B_0\}\), where \(B_0=2^L>N\) and \(L=\operatorname{bitlen}N\). This retains every proper target and can only increase its energy fraction. The rectangle clip adds only constantly many facets, and intersecting a supplied affine lattice coset with odd \(x\) is an acquired affine lattice coset or the empty set. Thus the receiver is invoked only on its stated domain.

There is a directly acquired, constant-size affine catalog to which the [reviewed physical facet receiver](factor-windows-from-quasiconvex-cell-facets.md) applies. No evaluation of the weight, its sum, or a Gram is needed for recovery. The search needs only the degree bound and visibility promise, not the coefficients of the successful numerator. In the full integer or odd-coordinate rectangle, the resulting search uses
\[
 O\!\left(L\left(1+\frac{d+1}{\sqrt\eta}\right)\right)
\]
aligned divisor-window calls, each with polynomial bit work in the input heights; \(L=\operatorname{bitlen}N\). All candidates are verified by division. The quoted receiver also supplies its separately proved extension to an explicitly given affine lattice coset, with its stated HNF, gcd and large-index branches. No numerical lattice-index or slope factor is added by this corollary.

The catalog is obtained by splitting the rectangle along the nontrivial zero lines of
\[
                   \partial_x\ell=2Ax+2By+D,\qquad
                   \partial_y\ell=2Bx+2Cy+E.                  \tag{1}
\]
There are at most four two-dimensional convex cells. Retain the line and boundary faces with disjoint ownership, as in the facet source. An identically zero derivative needs no cut. On every cell the two derivatives have fixed signs, so \(W\) is monotone or constant along each complete physical coordinate section. It is therefore separately quasiconvex there. The same assertion holds on owned faces after cutting by the other derivative line; zero-dimensional sections are trivial. Ordinary polynomial degree is preserved under the affine restrictions. The number of cells, faces and written facet lines is bounded by an absolute constant, and their rational coefficient heights are polynomial in those of \(\ell\) and the rectangle. This verifies every new premise needed by the cited receiver.

Positive semidefiniteness is unnecessary for this recovery argument. In particular it covers a supplied Gaussian \(W=\exp(-Tq)\) for a rational convex quadratic \(q\) and \(T\ge0\): for \(T>0\), use the two lines \(\partial_xq=0,\partial_yq=0\), and for \(T=0\) use the unsplit rectangle. The scalar \(T\) need not be evaluated. This does not assert an analytic summation source for every indefinite quadratic exponential.

The direct row interpretation is also useful. If the coefficient of \(y^2\) in a convex \(q\) is positive, its unconstrained row minimum is an affine function of \(x\). Otherwise the row is monotone or constant. A true point far from the closest allowed row minimizer has \(K\) consecutive no-lighter sites toward that minimum. The degree-\(d\) endpoint bound gives a fraction at most \(64(d+1)^2/(K+1)\) of its row energy. Assigning each factor pair to its larger-operand direction makes the row sums disjoint within each orientation, with no divisor-count factor. Thus the Gaussian supplies either a known affine strip or a physical endpoint strip. The cited facet receiver already prices their exact quadratic intersections with \(y=N/x\) and the resulting small-root windows, uniformly over factor sizes and rational slopes. This observation is an explanation of the reduction, not a second source theorem.

Consequently, an algorithm that constructs such quadratic parameters and an affordable \(d,\eta^{-1}\), with a proof of the required visibility, already supplies enough information for verified factor recovery by the displayed search. Conversely, after a proper pair \((p,q)\) is known, the quadratic
\[
                         q_0(x,y)=(x-p)^2+(y-q)^2
\]
has its unique integer minimum at that pair. On any supplied finite rectangle containing it, \(W=\exp(-Tq_0)\), \(P=1\), and \(T\ge\log(4V)\), with \(V\) a written upper bound on the number of sites, give target fraction at least \(4/5\). An integer \(T=O(\operatorname{bitlen}V+1)\) suffices; parameters have polynomial bit lengths. If a specified polynomial mask is required, is nonzero at \((p,q)\), and has squared-value ratio at most a supplied \(R\ge1\) relative to that site, use \(T\ge\log(4VR)\) instead and charge the bit length of that bound. Hence useful quadratic-parameter acquisition and factor acquisition have this explicit reduction in both directions. This is not a complexity lower bound.

The conclusion concerns actual product hits on the stated physical domain. It does not turn a merely successful modular label into a physical hit without its paid completion map. Nor does it produce an all-input visible Gaussian. For higher-degree log weights the derivative zero sets can be curved rather than affine; this corollary provides no uncharged polygon partition or contraction across those curves.
