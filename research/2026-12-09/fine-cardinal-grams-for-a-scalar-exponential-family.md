# Fine cardinal Grams for a scalar exponential family

Let \(S\) be the lattice sites of a bounded rational polygon in a supplied injective affine lattice of rank at most two. Use its actual integer parameters. Supply real rational polynomials \(q_0,h\), rational numbers \(c_i\), and the features
\[
 F_i(z)=e^{-q_i(z)/2},\qquad q_i=q_0+c_i h,\qquad 1\le i\le k .
\]
Assume the \(q_i\) are convex on the polygon. More generally it suffices that the individual \(q_i\) and every pair average \((q_i+q_j)/2\) are quasiconvex there. Allow one common measure \(|p(z)|^2\) with a written complex-rational polynomial \(p\), including \(p=1\). The target is \(G=\sum_{z\in S}|p(z)|^2 F(z)^*F(z)\).

For any \(b\ge1\) there is a deterministic construction of an exact compact matrix \(B_{\rm out}\) and an ordinary dyadic symmetric matrix \(\widehat A\) satisfying
\[
 (1-2^{-b})G\preceq B_{\rm out}^*\widehat A B_{\rm out}
                  \preceq(1+2^{-b})G.                               \tag{1}
\]
The bit cost is polynomial in \(b,k\), the numerical degrees, and all written geometry and coefficient lengths. The rows of \(B_{\rm out}\) are feature evaluations at actual sites, up to a common rational factor. Each entry is specified by the exponential of a written rational, with that factor. This output convention permits exponentially separated scales. The proof prices the exceptional levels even for nonlinear \(h\). It uses planar convexity for that step.

After affine substitution clear a common positive denominator \(D_p\) of the coefficients of \(p\). Write \(p_0=D_p p\), \(w=|p_0|^2\), and \(S_+=\{z\in S:p_0(z)\ne0\}\). Use integer bounds \(n\ge\max(1,|S|)\) and \(U\ge1\) with \(1\le w(z)\le U\) on \(S_+\). Bounding monomials on a rational box gives polynomial bit lengths for both bounds. Work with \(w\) and divide the final basis by \(D_p\). The marked energy source tests empty support, finds an actual minimizer of a quasiconvex polynomial on a polynomial's nonzero support, and computes fine absolute moments at that minimum's exponential scale. An exact threshold in an energy cap can be rounded to the rational grid of energy values after coefficient denominator clearing. Duplicate rates are merged and their columns copied back at the end. Empty support or an empty feature list gives zero. [Marked planar energy source](fine-moments-of-quasiconvex-polynomial-energies.md) · [Cardinal coordinates for Cauchy profiles](cardinal-coordinates-for-grams-of-cauchy-product-profiles.md)

## Actual representatives and a determinant bound

Call the rational number \(h(z)\) a level. Within a level, the site of least \(q_0\) on \(S_+\) maximizes every feature there. For each column, minimize \(q_i\) successively on the nonzero support of
\[
 p_0(z)\prod_{u\ {\rm already\ selected\ in\ this\ column}}(h(z)-u).
\]
Record the minimizing site and its level, stopping at \(k\) levels or exhaustion. The degree added is at most \(k\deg h\). A site returned is a maximizing representative of its entire level. Ties at a level give identical feature rows. There is no optimization of the mark's magnitude in this step. Pool the distinct selected levels from all columns, keeping one such representative at each. Exhaustion before \(k\) gives every level in \(S_+\) and is treated below. Otherwise let \(\mu_i\) be the last (largest) of the \(k\) selected energies for column \(i\), and let \(\sigma_i=e^{-\mu_i/2}\). Off its selected levels one has \(F_i\le\sigma_i\).

For two strictly increasing rational lists \(x_1<\cdots<x_l,\ y_1<\cdots<y_l\) of bit height at most \(H\), every square subproblem of length at most \(k\) satisfies
\[
 \det[e^{x_i y_j}]\ \ge\ \delta\, \exp\!\left(\sum_i x_i y_i\right),
 \qquad \log_2(1/\delta)=O(k^2(H+\log(k+1))).                       \tag{2}
\]
Here bit height bounds the bit lengths of signed numerators and positive denominators, so distinct numbers are separated by at least \(2^{-2H}\). Choose \(\xi=2^{-2H-4}/(k+1)^2\). Factor \(e^{y_1x_i}\) from each row and subtract successive rows, working from the last row up. Expand in the first column and integrate each remaining difference of exponentials. For \(D_l=\det[e^{x_i y_j}]\) this gives
\[
 D_l=e^{y_1\sum_i x_i}\prod_{j=2}^l(y_j-y_1)
       \int_{[x_1,x_2]\times\cdots\times[x_{l-1},x_l]}
           D_{l-1}\big(u,(y_2-y_1,\ldots,y_l-y_1)\big)\,du .
\]
Induction gives a nonnegative integrand, strictly positive in the interior. At each recursion retain only \(x_{i+1}-\xi\le u_i\le x_{i+1}\). Across all steps a surviving row coordinate differs from its corresponding original one by at most \(k\xi\), so successive gaps remain positive and these intervals fit. Column gaps remain the original gaps. Relative to the diagonal product at a parent, the extracted row factors times the child's diagonal product lose at most \(\exp[-l\xi(\max y-\min y)]\). The total exponent loss is at most one by the choice of \(\xi\). Volume and column-gap factors give, for instance, \(\delta=e^{-1}(\xi 2^{-2H})^{k(k-1)/2}\). A smaller dyadic bound may be used in all precision budgets. This proof allows negative entries in either input list. Positive row multipliers preserve (2) at its diagonal scale.

Order representatives by \(x=h(z)\) and columns by \(y=-c_i/2\). The log entry is \(g_{ij}=-q_0(z_i)/2+x_i y_j\). Let \(V\) be the largest product assigning all \(k\) columns to distinct supported levels, taking their representatives. An unpooled assigned level can be replaced by an unused member of that column's \(k\) selections without decreasing its value. Iterating gives an optimum entirely in the pool. Exchanging an inversion increases the log sum by the product of the two corresponding gaps. The maximizing ordered subsequence of \(k\) pool rows is found by the usual skip-or-assign dynamic program, using \(O(k\,|\mathrm{pool}|)\) exact rational log-sum comparisons. Let \(B\) be the resulting square matrix of feature rows. Its diagonal product is \(V\). The bit height bound \(H\) for all rates and all site levels follows from the supplied rational data, numerical degrees and coordinate bounds.

For \(\psi(z)=F(z)B^{-1}\), Cramer's rule and (2) give \(|\psi_j(z)|\le C\) on \(S_+\), where \(C=k!/\delta\). In a distinct-level replacement numerator, every permutation product is at most \(V\), even if the replacing site is below its level maximum. Repeated levels give proportional rows and a zero determinant. For \(V_{-i}\), the maximum for the remaining \(k-1\) columns, one has \(V\ge\sigma_i V_{-i}\) by filling the missing column from its \(k\) choices. Cofactor bounds therefore give \(|T_{ij}|\le C\) for \(T=\operatorname{diag}(\sigma)B^{-1}\). At the chosen sites the cardinal rows are the unit rows, and their weights are at least one. Thus
\[
 A=\sum_{S_+}w(z)\psi(z)^*\psi(z)\succeq I,\qquad
 G=(B/D_p)^* A (B/D_p).                                            \tag{3}
\]

All nonzero minor ratios above can be evaluated to \(b'\) relative bits with polynomial work. In each sorted square subproblem use the natural logs \(g_{ij}\), which are rational, and solve the assignment dual explicitly. Take \(v_1=0,\ v_{j+1}-v_j=g_{j,j+1}-g_{jj},\ u_i=g_{ii}-v_i\). Since \(g_{i,j+1}-g_{ij}\) increases with \(i\), one has \(g_{ij}\le u_i+v_j\), with equality on the diagonal. The scaled exponentials lie in \([0,1]\) with diagonal one and scaled determinant at least \(\delta\). Each can be rounded to absolute precision, truncating very small entries. The permutation expansion bounds the change in a determinant of order \(l\) by \(l!\,l\,2^{l-1}\) times the max-entry error for errors at most one. Hence \(b'+O(\log(1/\delta)+k\log(k+1))\) bits suffice. Compute each rounded determinant by rational elimination and retain the extracted rational exponential scale in compact form. Restore permutation signs and use one for the empty minor. Adding the logs of scale factors before exponentiating also permits absolute approximations of bounded ratios such as \(T_{ij}\). A binary scientific exponent and a bounded mantissa can be obtained by reducing a rational log modulo \(\log 2\), paying guard bits for its binary length. The input never requires exponentially many mantissa bits on account of that scale alone.

## Which level sets must be summed

In full rank the problem in forming \(A\) directly is that \(F_i/\sigma_i\) can be huge on a few levels. A cap for column \(i\) resolves this at polynomial cost. If \(h\) is a constant polynomial in the actual parameters, use the single-level case below. Otherwise the nonzero polynomial
\[
       p_0(z)\prod_{u\ {\rm selected\ in\ column}\ i}(h(z)-u)
                                                                        \tag{4}
\]
vanishes at **every lattice site** of the convex cap \(q_i<\mu_i\) in the polygon. Indeed every site with positive mark there lies on a selected level. Use the integer energy denominator to express the strict cap as a closed cap with the same lattice sites. If \(m\) is the degree of the polynomial in (4), the rank-two cap's lattice sites lie on \(O(m+1)\) explicitly obtainable lattice lines.

For this last assertion, construct the extremal integer triangle and Gauss-reduced coordinates of the marked cap test. Empty or collinear caps give zero or one line. For a two-dimensional integer hull, let \(s_0\) be the shorter reduced row length in those coordinates. When \(s_0\le64(m+1)\), the short coordinate ranges over \(O(m+1)\) integer lines. Otherwise the cap contains a complete \((m+1)\)-by-\((m+1)\) patch in unimodular grid coordinates. A nonzero polynomial of degree at most \(m\) cannot vanish on the patch. Apply this with \(m\) the degree of (4). The construction uses polynomially many fixed-dimensional integer linear optimizations on the convex cap. Pull the lines back to the original parameter plane. For a rank-one input simply use its whole line; a point can be evaluated directly. [Thin-cap construction and polynomial grid test](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

Pool all the lines and form their planar arrangement in the polygon. It has polynomially many faces, including lower-dimensional faces. Assign lattice sites disjointly, using relatively open faces and separate boundary faces. Rational strict linear inequalities become closed at integer parameters after denominator clearing. Off the pooled lines every supported site satisfies \(F_i/\sigma_i\le1\) for every \(i\).

On a pooled line, restrict \(h\) to its integer line coordinate. When it is nonconstant, solve \(h=u\) for every pooled level \(u\) by ordinary rational univariate polynomial algorithms, testing its integer roots against the segment. Isolate these individual sites, plus line intersections if needed for disjointness. On the remaining intervals every supported site again has \(F_i/\sigma_i\le1\). For an isolated site with positive mark, evaluate its cardinal row by the determinant method above, and add \(w\psi^*\psi\).

If \(h\) is constant along a segment, find a supported maximizer \(z_*\) of any single \(F_i\) on it. All supported rows on the segment are proportional to \(F(z_*)\). Its contribution is \(\psi(z_*)^*\psi(z_*)\) times
\[
       \sum_{z\ {\rm on\ segment}}w(z)\exp[-(q_i(z)-q_i(z_*))] .
\]
This is a marked energy moment at its acquired minimum, bounded by \(nU\). Omit empty supported segments. The same operation handles constant-level polygon faces of dimension zero or one. In particular **no oracle for a nonlinear level sum on the original two-dimensional polygon has been used**.

For each remaining piece with bounded normalized columns obtain the entries
\[
 J_{ij}=\sum_{\rm piece}w(z)\exp\!\left[-\tfrac12(q_i(z)+q_j(z)-\mu_i-\mu_j)\right].
\]
The minimum of the pair average on its supported sites is at least \((\mu_i+\mu_j)/2\). Obtain the signed-moment source's absolute approximation there, and rescale by an exponential at most one. All entries are in \([0,nU]\). The contribution in cardinal coordinates is \(T^*JT\). This operation uses only polygonal or one-dimensional input pieces for the moment source. Convex polynomial caps were used for support discovery, with no presumption that arbitrary moments on a curved cap have a polygonal supplier.

## Fewer levels, errors and scope

If the selection exhausts \(p'<k\) supported levels, take one maximizing representative per level in a rectangular \(B\), with all \(k\) columns. The row rank is \(p'\) by (2) on any \(p'\) columns. On level \(u\) every feature row is its representative times \(\exp[-(q_i(z)-q_i(z_u))/2]\). Thus \(A\) in (3) is diagonal, with entries the sums of the squared ratios times \(w\) on each level. Each diagonal entry is in \([1,nU]\). For nonconstant \(h\) the polynomial (4), using the full exhausted level list, vanishes on the entire grid. The same thin-cover argument now applies to the original polygon. Sum constant-level segments and actual singleton roots on the resulting lines. For each nonempty supported piece at level \(u\) with local minimum \(\nu\) of \(q_i\), multiply its moment at scale \(\nu\) by \(e^{-(\nu-q_i(z_u))}\le1\) and add it to the \(u\)-th diagonal. If \(h\) is identically constant, use one marked energy moment on the original polygon at its supported minimum. Empty support and rank-zero parameters are immediate. This procedure also applies when the polygon or its integer hull happens to be lower dimensional.

There are polynomially many pieces, pooled levels, sites isolated on lines, and entries. Within each, bounded cardinal coordinates and \(T\) entries are at most \(C\) in magnitude, and scalar sums or cross entries are at most \(nU\). For example, if all entries of \(J,T\) have absolute errors at most \(\zeta\le1\), the max-entry error in \(T^*JT\) is at most \(3k^2(C+1)^2(nU+1)\zeta\) by replacing the three factors successively. The same order bounds point and segment outer-product errors. Add guard bits for the number of terms, \(k\), and final dyadic rounding to make the total max-entry error at most \(2^{-b}/k\). This costs \(b+O(\log(nU)+\log C+\log(k+1)+\log(\#\mathrm{pieces}+1))\) precision bits, in addition to the determinant and source guard bits above. The spectral norm error is at most \(2^{-b}\). Equation (3) proves (1), including all complex coefficient directions and exact null directions. The ordinary dyadic output has integer parts of at most \(O(\log(nU)+2\log C)\) bits.

The same full-domain frame supports polygonal clips and supplied affine sublattice restrictions with error measured against the original \(G\), by intersecting the already constructed pieces and retaining their full-domain scales. Price each such restriction, its actual parameterization and all resulting segment or singleton tests. A separate relative guarantee on a clip follows by rerunning the construction on that clip. Independent exponential numerators, general signed measures, and curved domains would require additional hypotheses or suppliers. The present construction exploits one common level parameter, one common polynomial measure, and the fixed physical dimension in the acquisition of its exceptional lines.
