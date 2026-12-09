# Fine Gram blocks for rational quasiconvex exponential banks

On the sites \(S\) of a bounded rational convex polygon in a supplied injectively parametrized affine lattice of rank at most two, let
\[
 F_i(z)=P_i(z)e^{-Q_i(z)},\qquad G=\sum_{z\in S} F(z)^*F(z).
\]
The independent \(P_i\) are known complex-rational polynomials, and the real rational polynomials \(Q_i\) are individually quasiconvex on the polygon. The energies may have either sign and arbitrary numerical range. There are \(k\) columns. Write \(d,D\) for the maximum numerical degrees of the marks and phases. The algorithm constructs compact matrices \(B_j\) and ordinary positive-semidefinite integer Hermitian matrices \(C_j\) with
\[
 (1-2^{-b})G\ \preceq\ \sum_j B_j^* C_j B_j\ \preceq\ (1+2^{-b})G
 \qquad (b\ge1).                                                     \tag{1}
\]
Integer Hermitian here allows Gaussian integer entries. The entries of the exact maps \(B_j\) are rational real or complex numbers times exponentials of written rational numbers, including zero. The construction and output cost have the form \(\mathcal F(k,d,D)\operatorname{poly}(b,\text{written input length})\), with the parameter factor of the patch comparison below enlarged by fixed polynomial overhead. In particular this is polynomial in the requested **number of bits** at fixed degrees and bank size. There is no factor proportional to the numerical energy range. The maps may be stacked with block-diagonal \(C_j\); no matrix relating nearly dependent rows from different pieces has to be inverted.

The construction also represents the individual approximate row at every admitted site. As a consequence, using the same maps and precision on a polygonal clip gives additive error between \(-2^{-b}G\) and \(2^{-b}G\). A relative comparison against the clipped Gram itself follows by starting on that clip.

## Input from the patch comparison

Work in the actual integer parameters on a convex piece. Merge phases differing by a formal constant, choosing a representative \(Q_g\) in each group. For any column coefficients \(a_i\), its group mark is the ordinary polynomial
\[
             p_g(z)=\sum_{i\in g} a_i e^{-c_i} P_i(z),
             \qquad c_i=Q_i-Q_g .
\]
The difference \(c_i\) is rational and constant on this parameter chart. On a line, substitute the line parameter in the **original** columns before repeating the grouping. This allows additional constant differences and polynomial identities on the line.

We use the following comparison on a genuinely two-dimensional site set. Its construction uses only the representative phases, the allowed mark degree and the written geometry.

* Either it covers all lattice sites by explicitly computed lines at the stated cost, or for every representative it finds a rational cutoff \(\mu_g\) and lines covering all sites with \(Q_g<\mu_g\).
* In the latter case it supplies a bound \(A_*\ge0\), of numerical size \(\mathcal F(k,d,D)\operatorname{poly}(\text{written length})\), such that simultaneously for every choice of the group polynomials of degree at most \(d\),
\[
 \left\|\sum_g p_g e^{-Q_g}\right\|_{2,S}
   \ \ge\ e^{-A_*}\max_g e^{-\mu_g}\|p_g\|_{\mathrm{coef},\infty}.     \tag{2}
\]
All monomial coefficients in this norm refer to the current integer parameters. In particular (2) applies to the actual, possibly canceled \(p_g\) above. Lower bounds against the original coefficients before phase merging would fail even for identical columns.

The comparison chooses the first cap of \(Q_g\) with full ordinary interpolation rank at a prescribed numerical degree. Below its last rank increment the sites annihilate an ordinary polynomial, giving the lines. At that increment the cap admits a full integer patch. On a patch, centered rational jets control the analytic rank of a cluster of phases with bounded differences. Polynomial approximation and discrete Remez estimates give an actual witness, after separating clusters by variation of their phase differences. Applied to the group maximizing the right side of (2), this gives a lower bound on the whole domain even when the witness is on a listed line. Both the normalization by the specified \(\mu_g\) and this full-domain norm are used here. [Patch comparison and cutoff construction](factor-windows-from-rational-quasiconvex-exponential-banks.md)

Partition the polygon by the listed lines and its boundary, with disjoint lattice ownership. Relatively open rational linear inequalities can be tightened to closed inequalities at integer parameters. Empty cells are discarded. Treat the one-dimensional faces as individual integer segments and the vertices as sites. When all sites have been covered by lines, only these lower-dimensional tasks remain. Otherwise the remaining two-dimensional cells have \(Q_g\ge\mu_g\) at all their sites for every \(g\). Singleton sites, empty or collinear domains, and rank-zero or rank-one lattices can go directly to the corresponding lower-dimensional procedure.

## Polynomial approximants on the remaining cells

Put \(t_d=\binom{d+2}{2}\) in two dimensions. Use binary bounds \(n\ge\max(1,|S|)\) and \(X\ge\max(1,\|z\|_\infty:z\in S)\) from the written polygon. Fix \(\delta=2^{-b-4}\). For every group and regular cell construct a piecewise rational polynomial \(L_g\) satisfying, at its integer sites,
\[
          |L_g(z)-e^{-(Q_g(z)-\mu_g)}|\le 2^{-p},\qquad
          \sqrt n\, k t_d X^d\, 2^{-p} e^{A_*}\le\delta .               \tag{3}
\]
The numerical choice of \(p\) costs \(b+O(1+A_*+\log(n+1)+\log(k t_d+1)+d\log(2X))\) bits of accuracy. A certified upper bound for \(A_*\) is sufficient.

Here is the implementation of the first inequality in (3). Use the convex cap \(Q_g\le\mu_g+T\) inside the regular cell, with \(T=p+3\). Its lattice sites have \(0\le Q_g-\mu_g\le T\). An empty cap permits \(L_g=0\). When its integer hull is thin in the reduced coordinates of the planar energy source, enumerate the complete integer segments of the cap on the polynomially many short-coordinate lines, finding exact lattice endpoints by convex support. On those segments use a rational Taylor polynomial of \(e^{-s}\) at \(s=Q_g-\mu_g\); elsewhere put zero. Collinear and singleton caps are included.

In the thick case apply the unmarked norming and outer-polygon construction of the energy source to \(Q_g-\mu_g\). Its proof needs precisely the bound \(|Q_g-\mu_g|\le T\) at the cap's lattice sites. The reference value \(\mu_g\) can be below the actual minimum in the current cell. The construction obtains a rational outer polygon containing the integer hull, with \(|Q_g-\mu_g|\le16T\) throughout that outer polygon. Intersect it with the current cell. A Taylor polynomial of numerical degree \(O(T+p)\) gives absolute error \(2^{-p}\) on the retained region, by the exponential remainder estimate. Outside, every site has \(Q_g>\mu_g+T\), so returning zero also meets (3). The phases can be arbitrarily large elsewhere. All cutoffs are achieved using integer support optimization on the convex cap, followed by rational polygons, integer segments, and singletons. [Thin and thick caps, outer polygons and Taylor error](fine-moments-of-quasiconvex-polynomial-energies.md#retaining-a-cap-at-the-scale-of-the-mark)

Overlay the actual retained polygons, segment supports and endpoints of all groups with disjoint ownership. On every resulting piece the row of approximate basis functions consists of \(z^\nu L_g(z)\), \(|\nu|\le d\), with a zero polynomial where a group was discarded. The map from the original coefficients to the coefficients of this row is exact:
\[
     \beta_{g,\nu}=e^{-\mu_g}[z^\nu]p_g
         =\sum_{i\in g} a_i e^{-(\mu_g+c_i)}[z^\nu]P_i.                 \tag{4}
\]
In particular \(\|\beta\|_\infty\) is exactly the maximum on the right of (2) before its factor \(e^{-A_*}\). If \(\widetilde F\) denotes these approximate rows after (4), summing (3) over **all** regular sites \(R\) gives
\[
 \|(\widetilde F-F)a\|_{2,R}
       \le\sqrt n\, k t_d X^d\,2^{-p}\|\beta\|_\infty
       \le\delta\|F a\|_{2,S}.                                        \tag{5}
\]
There is only one use of \(n\) for this entire part, regardless of how many cells the arrangement creates. The right side is the full-domain norm. A direction supported mainly on an early line can have an arbitrarily smaller regular-cell norm.

## Recompute the comparison on an exceptional line

Write a nonempty owned integer segment in primitive lattice parameters as \(z=z_0+t v\), \(0\le t<m\). Restrict the original marks and phases exactly and merge constant differences again in the variable \(t\). The two-dimensional patch theorem itself gives an economical proof of the line comparison. Consider the auxiliary square \([0,m-1]^2\) with phases \(Q_g(t)\) and marks \(p_g(t)\) constant in the second coordinate. Sublevel sets are products of intervals, so the hypotheses still hold. Compute the theorem's public interpolation degree \(h_0\) and bound \(A_*\) from these written data, including \(\log(m+1)\). When \(m\le h_0\), list the \(m\) exact rows. Singletons can always be handled directly.

Otherwise each cap in the auxiliary square has full degree-\(h_0\) monomial evaluation rank precisely when its first-coordinate interval contains at least \(h_0+1\) integers. Sufficiency follows by univariate interpolation successively in each coordinate. For necessity take the polynomial vanishing at all available first coordinates. Thus all groups attain full rank. Their first qualifying levels \(\mu_g\) are found by binary search in the common denominator of \(Q_g(t)\), using the two integer extrema of each convex sublevel interval to count its sites. The bit length of the search range comes from the coefficients and \(m\). Applying (2) to the square, where each line site is repeated \(m\) times, gives
\[
       \|F a\|_{2,\mathrm{line}}\ \ge\
       e^{-A_*}m^{-1/2}\max_g e^{-\mu_g}\|p_g\|_{\mathrm{coef},\infty}.
                                                                    \tag{6}
\]
Only the parameters of the auxiliary square enter the calculation. Its sites are never listed.

There are at most \(h_0\) actual indices per group with \(Q_g<\mu_g\); the strict cap is an interval and its ends are computable by denominator clearing. Return exact singleton rows on the union of these indices. On each remaining interval, split at the exact integer ends of all the caps \(Q_g\le\mu_g+p+3\). Use the scalar Taylor polynomial on each group's cap and zero outside. In (3) use the line bounds \(n=m,\ X=\max(1,m)\), \(t_d=d+1\) and \(A_*+\tfrac12\log m\) to allow for (6). The error on the entire owned line is then at most \(\delta\|F a\|_{2,\mathrm{line}}\). This construction includes phases that become constant after restriction and directions that vanish exactly on the line.

## Forming and restricting the blocks

On each polynomial piece let \(\Phi(z)\) be the row of ordinary approximate basis polynomials and let \(R\) be the coefficient map in (4), using the parameters and levels of that piece's parent problem. Choose one positive integer \(D_\Phi\) clearing all coefficients of \(\Phi\). Output
\[
   B_j=R/D_\Phi,\qquad
   C_j=\sum_{z\text{ in piece }j}(D_\Phi\Phi(z))^*(D_\Phi\Phi(z)).
\]
Empty pieces and identically zero rows can be dropped. On an exact singleton use \(B_j=(P_i(z)e^{-Q_i(z)})_i,\ C_j=[1]\). The approximate Gram is exactly the displayed block sum, so its positivity also holds at the level of its representation. Its exponentials have rational exponents of polynomial *written* size. Keeping them as exact factors preserves cancellations in the input-to-block maps, including those coming from constant phase differences. Replacing their entries independently by rounded mantissas would need its own conditioning analysis.

Each entry of \(C_j\) is an exact ordinary polynomial sum on a rational polygon, integer segment or single site. In the planar case use the fixed-dimensional weighted lattice sum in the energy source. On a segment use exact power sums after primitive affine substitution. The polynomial row degree is at most \(d+O(D(p+1))\). The common denominators, polynomial coefficient bit lengths and bit lengths of their integer sums are polynomial in the written data and the numerical approximation degree: Taylor expansion uses a factorial and a power of a written denominator, and substitution at sites adds at most the degree times their coordinate bit length. Computing the planar overlays and their disjoint boundary ownership takes polynomial work in their actual total number of facets, lines and segments. The dimensional reductions have bounded depth. These operations give the cost stated in (1), including certified convex support calls for each individual phase. Cross terms are summed only after polynomialization on common polygonal pieces. The sum of two quasiconvex phases need not be quasiconvex. [Exact polynomial sums and bit bounds](fine-moments-of-quasiconvex-polynomial-energies.md#a-rational-polygon-for-polynomial-weighted-summation)

To combine errors, the planar part contributes at most \(\delta^2\|F a\|_{2,S}^2\) by (5). The disjoint early lines together contribute at most \(\delta^2\sum_\ell\|F a\|_{2,\ell}^2\le\delta^2\|F a\|_{2,S}^2\), and exact sites contribute zero. Thus
\[
             \|(\widetilde F-F)a\|_{2,S}\le\sqrt2\,\delta\|F a\|_{2,S}.
\]
For any site mask \(C\subseteq S\), restrict these same rows. Cauchy–Schwarz bounds the absolute difference of the two squared norms on \(C\) by \((2\sqrt2\,\delta+2\delta^2)\|F a\|_{2,S}^2\le2^{-b}\|F a\|_{2,S}^2\). Taking \(C=S\) proves (1) for every complex \(a\), including equality of the exact and represented nullspaces. For a written polygonal clip, intersect its inequalities with the existing pieces and recompute the ordinary \(C_j\); their costs include the clip. Relative accuracy measured against a much smaller clipped Gram follows by rerunning the entire construction on that domain. An arbitrary site mask satisfies the inequality algebraically, but computing its block sums requires access to its polynomial moments.
