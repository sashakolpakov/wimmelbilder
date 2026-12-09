# Exact protected sums and a uniform error bound for intervals

Suppose a rational tensor \(F\) is approximated on a selected tree by successively applying local orthogonal projectors. A certified squared-error bound is \(\|F-\widehat F\|_2^2\le\Delta\). One can preserve a supplied list of product-weighted sums exactly, while retaining the [construction and error bounds for changing trees](approximating-a-written-tensor-on-a-different-tree.md).

For each weight \(g(x)=\prod_i g_i(x_i)\) and each nonroot target node \(A\), seed its basis with \(g_A(x_A)=\prod_{i\in A}g_i(x_i)\). Discard dependent seeds by exact Gram elimination. Continue selecting actual slices of \(F\) for the residual orthogonal to this initial space. The same per-cut drop bound applies, starting with energy at most \(\|F\|_2^2\). With \(K\) listed weights the edge dimension grows by at most \(K\) beyond the stated row budget. Each seed is available on the original tree as a product of leaf values, so its Gram products, prefix measurements and assembly terms have the same polynomial bit-cost guarantee with the seed descriptions and \(K\) included.

Every local projector \(P_A\), lifted by the identity on exterior digits, fixes each full \(g\). Thus \(\langle P_A Y,g\rangle=\langle Y,g\rangle\) at each step, including steps whose projectors fail to commute. The final tensor gives exactly \(\langle F,g\rangle\) on every protected weight. In the small-energy case one may project \(F\) onto the global span of the listed weights after checking tree viability. That tensor is a sum of at most \(K\) product terms, preserves all the protected values and has squared error at most \(\|F\|_2^2\). With no protected weights this is the zero tensor.

## Ordered binary addresses

Let \(H=2^D\) addresses be ordered as integers, and take \(K=2^\ell\le H\) equal consecutive bins. Each bin indicator is a product of single-digit functions: it fixes the first \(\ell\) bits and leaves the rest free. Protecting these \(K\) weights gives a bound for **all intervals simultaneously**, including intervals selected after seeing the result.

Write \(Z=F-\widehat F\) and \(G\) for the span of the bin indicators, so \(Z\perp G\). For a query weight \(v\), Cauchy–Schwarz bounds its error by \(\sqrt\Delta\,\|v-\Pi_Gv\|_2\). For an interval indicator, projection onto \(G\) replaces its value in each bin by its bin average. A fraction \(f\) of a bin contributes \((H/K)f(1-f)\) to the squared residual. Only the at most two partially occupied bins contribute. Therefore

\[
 \left|\sum_{x\in I} (F(x)-\widehat F(x))\right|
 \le \sqrt{\Delta H/(2K)} .
\]

A union of complete bins has error zero. A sum of \(\widehat F\) on an arbitrary binary interval can be obtained by decomposing it into \(O(D)\) prefix cylinders and contracting the resulting digit restrictions on its written tree. The same lookup on the original tree gives the exact interval sum of \(F\) directly. The approximation theorem is useful when the output must be available on another tree or only the compressed output is retained. A cheap original representation of the entire summand already suffices for the interval query.

## What the certificate alone can guarantee

Let \(1\le K\le H/2\), and consider any subspace \(G\) of dimension at most \(K\) for exact linear measurements. Take \(2K\) disjoint consecutive intervals of length \(L=\lfloor H/(2K)\rfloor\). Their normalized indicators are orthonormal. The sum of their squared projection norms onto \(G\) is at most \(K\), so some interval indicator \(v\) has \(\|v-\Pi_Gv\|_2^2\ge L/2\). A real error vector proportional to this residual, with norm \(\sqrt{\Delta}\), satisfies all \(K\) protected equalities and has interval error at least \(\sqrt{\Delta L/2}\) (the statement at \(\Delta=0\) is immediate).

Thus dyadic bins attain the optimal dependence on \(H/K\), up to constants in this range, for a guarantee using only the global squared error and \(K\) protected linear readings. An input-specific restriction on the actual error vector can yield more. The construction assumes the original tensor and its product weights are supplied; existence of an interval statistic by itself supplies neither representation.
