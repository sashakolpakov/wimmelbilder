# Divisor lines from separated integer exponential profiles

On a bounded rational convex polygon with a supplied injective affine lattice parametrization of rank at most two, let \(S\) be its sites in integer parameters. Consider the feature row
\[
 F_i(z)=P_i(z)e^{-Q_i(z)},\qquad G=\sum_{z\in S}F(z)^*F(z).
\]
The marks \(P_i\) are written complex-rational polynomials. The rational polynomials \(Q_i\) are quasiconvex on the polygon and integer-valued on its sites. In rank two assume that every \(Q_i\) and every difference \(Q_i-Q_j\) for \(i\ne j\) is a nonconstant polynomial in the actual parameters, after removing identically zero columns. The integer values of a difference can coincide at arbitrarily many sites.

For each integer \(b\ge1\) the algorithm constructs a union \(\mathcal L\) of explicitly listed lattice lines satisfying
\[
       \sum_{z\in S\setminus\mathcal L}F(z)^*F(z)\ \preceq\ 2^{-b}G.       \tag{1}
\]
It uses \(k^{O(k)}\) times a polynomial in \(b\), the numerical degrees, and the written input length, where \(k\) is the number of retained columns. The same lines work for every complex coefficient vector, including vectors in the kernel of \(G\). The algorithm uses polynomial optimizations and integer comparisons. It never evaluates an unknown coherent direction or its score.

An empty support or empty list takes no lines. In rank one return the supplied support line, and in rank zero inspect the point directly. A collinear set of sites in a planar polygon can likewise be covered by one line, found by integer linear optimization. In what follows the integer hull is two-dimensional and \(k\ge1\). Clear the marks' coefficient denominators. Nonzero values are then Gaussian integers of modulus at least one. This scaling preserves (1) for the original columns by congruence. From a bounding box and the coefficients compute integers \(n\ge\max(1,|S|)\) and \(U\ge1\) bounding all mark moduli on \(S\). Only their binary lengths enter the cost. A common squared-polynomial measure can be included by multiplying each mark by its polynomial factor.

## Acquiring the lines

For a positive integer \(t\) put \(\ell(t)=\lfloor\log_2 t\rfloor+1\). Use the integer budgets
\[
 K=\ell(4kU),\qquad B=b+\ell(4nk^2U^2)+2.
\]
In particular \(K>\log(2kU)\), where \(\log\) denotes the natural logarithm. At a node keep a forest on the column indices. Each edge has an oriented integer label \(C_{st}=-C_{ts}\). For two indices in the same component write \(C_{st}\) for the signed sum along their unique path, oriented from \(s\) to \(t\), and \(l_{st}\) for its length. Initially every vertex is isolated.

Form a polynomial \(D\) by multiplying all the marks and, for each connected pair \(s<t\), the factors
\[
 Q_s-Q_t-C_{st}-v,\qquad v\in\mathbb Z,\quad |v|\le(l_{st}+1)K .
\]
Every factor is formally nonzero by the hypotheses. Thus \(D\) is a nonzero polynomial, although it may vanish on all sites. A complex guard can be replaced by \(|D|^2\) for a real support test. If \(D\) vanishes on every site, cover the entire polygon's sites by the thin-cap procedure below and stop this branch. Otherwise obtain, for every \(i\), the exact integer minimum \(\mu_i=\min_{z\in S:D(z)\ne0}Q_i(z)\) and one attaining site \(w_i\). Any choices among ties suffice. The supported minimizer is acquired by testing for a nonzero mark on convex sublevels and extracting a site at the least occupied energy. [Marked minimum and witness construction](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

Add lines covering the sites of every cap \(Q_i\le\mu_i+B\). On this whole cap the polynomial
\[
                   D(z)\prod_{v=0}^{B}\bigl(Q_i(z)-\mu_i-v\bigr)
\]
vanishes at all lattice sites. At sites with \(D\ne0\) this follows from integrality and the minimum. The polynomial is formally nonzero since \(Q_i\) is nonconstant. A convex cap whose lattice points annihilate a nonzero polynomial of degree \(a\) admits a constructive cover by \(O(a+1)\) lattice lines. After building a triangle from extremal sites and reducing its lattice coordinates, either a short coordinate gives the lines or the cap contains a complete \((a+1)\)-by-\((a+1)\) interpolation grid. Vanishing on that grid is impossible. Empty and collinear caps use at most one line. In the whole-polygon case use \(D\) itself. All these calls use fixed-dimensional convex-cap supports on the given lattice. [Thin-cap line construction](fine-grams-with-independent-polynomial-marks-and-integer-energies.md#a-sparse-residual)

For each \(w_i\) and every \(s<t\) in different components, create a child adding the edge with label \(C_{st}=Q_s(w_i)-Q_t(w_i)\). Use every child. When there are no such pairs the node is terminal. Return the union of lines across all nodes, including nodes whose edge labels will never describe any direction of interest.

## Why one branch suffices for each direction

Fix arbitrary complex coefficients \(a_i\), at least one nonzero. Call a branch consistent if every stored edge joins nonzero coefficients and
\[
      \left|\log |a_s/a_t|-C_{st}\right|\le K .
\]
The empty forest is consistent. At a consistent node with a nonempty \(D\ne0\) set, let \(i\) maximize \(M=\max_j |a_j|e^{-\mu_j}>0\) and take \(w=w_i\). Its \(i\)-th term has magnitude at least \(M\), since all marks at \(w\) are nonzero. If the largest term at \(w\) has no other term of magnitude at least \(1/(2k)\) times its own, the magnitude of the entire sum at \(w\) is at least \(M/2\) by the triangle inequality. Outside the lines from this node every \(Q_j>\mu_j+B\). Consequently
\[
 \sum_{S\setminus\mathcal L}|F(z)a|^2
 \ \le\ n k^2 U^2 e^{-2B} M^2
 \ \le\ 2^{-b}\sum_{S}|F(z)a|^2 .                                    \tag{2}
\]

In the other case choose the largest term and a competitor within the stated factor, with indices \(s,t\). Both are nonzero. Since each mark modulus at \(w\) lies in \([1,U]\), in either orientation
\[
     \left|\log|a_s/a_t|-\bigl(Q_s(w)-Q_t(w)\bigr)\right|
                   \le\log(2kU)<K .
\]
If \(s,t\) were already connected, consistency along the path would put the integer \(Q_s(w)-Q_t(w)-C_{st}\) between \(-(l_{st}+1)K\) and \((l_{st}+1)K\). Its guard factor would vanish at \(w\). Thus they are in different components, and the child for this witness and unordered pair is consistent. Each such step joins two components. After at most \(k-1\) steps a whole-support cover or (2) must occur. A zero coefficient never needs an edge, and ties for the largest term fall into the competitor case. Since the output includes all these lines independently of \(a\), (2) gives (1).

## Cost and consequence for proper products

There are at most \(k\binom{k}{2}\) children per node, giving \(k^{O(k)}\) nodes including the root. Each guard has \(O(k^3K+k)\) factors, and cap tests add \(B+1\) factors. Labels and path sums have polynomial bit length from the coordinate and coefficient bounds, even when their numerical values are large. All products are in at most two variables. Their expanded degrees and coefficient lengths, the integer optimizing sites, and all output line descriptions have polynomial cost per node. No root search over the unknown coefficients or numerical precision for evaluating exponentials is required.

Suppose the physical coordinates are positive operand coordinates on the desired part of the polygon and some direction of positive total energy places fraction at least \(\eta>0\) on proper pairs \(xy=N,\ x,y>1\). Choose \(b\) with \(2^{-b}<\eta\), for example \(b=\lceil\log_2(2/\eta)\rceil\) for \(0<\eta\le1\). Then a listed line contains such a pair. Map each line back into physical coordinates, clear denominators and write it as \(Ax+Cy=D_0\). For \(N>1\), solve \(Ax^2-D_0x+CN=0\) on positive integers, including the linear case, and test the candidate roots by exact integer square roots, division, properness and domain membership. The polynomial cannot vanish identically for a genuine line. A segment or isolated point is treated with its actual bounds. Charge polynomial bit work for every line, including failed tests. The theorem assumes visibility and includes the polynomial degree and line inventory in the cost.

The same construction in fact works *simultaneously* for amplitudes \(P_i e^{-\lambda Q_i}\) at all \(\lambda\ge\lambda_0>0\) given a positive rational lower bound. Use \(K=\lceil\ell(4kU)/\lambda_0\rceil\), \(B=\lceil[b+\ell(4nk^2U^2)+2]/\lambda_0\rceil\), and define consistency using \(\lambda^{-1}\log|a_s/a_t|\). The labels remain integer energy differences, and the tail factor is \(e^{-2\lambda B}\). The number of factors and lines pays the numerical dependence on \(1/\lambda_0\). Without separation of the phase polynomials a guard could be identically zero, and a constant phase alone can give an ordinary polynomial amplitude spread across the polygon. The line guarantee uses the stated separation and integrality.
