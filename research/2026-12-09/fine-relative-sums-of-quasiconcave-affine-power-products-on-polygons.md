# Fine relative sums of quasiconcave affine-power products on polygons

Let \(P\) be a bounded rational convex polygon in coordinates of a supplied lattice of rank at most two. Work in its integer parameters. Given real rational affine forms \(L_i\) and signed binary integer exponents \(m_i\), set
\[
                  W(x)=\prod_{i=1}^k |L_i(x)|^{m_i}.
\]
Assume \(W\) has convex real upper levels on each region where its active forms have fixed nonzero signs, relative to \(P\). For every integer \(b\ge1\), the sum of \(W\) on the lattice sites has a deterministic relative \(2^{-b}\) approximation. The bit cost is polynomial in \(b\) and the entire written input, including a variable number \(k\) of forms and the bit lengths of the powers. Output uses a signed binary exponent. Empty support and a zero sum are detected exactly.

Ignore exponents zero. A site where a negative-power form vanishes is reported as a pole, including if another positive-power form also vanishes there. If the specified domain explicitly excludes all pole sites, omit them instead. A zero of a positive-power form at a regular site contributes zero. Any desired algebraic cancellation of coincident forms must be reflected in the input's convention for values at their zeros. These cases are settled before taking logarithms.

## A polynomial for the logarithm on each face

An integer coordinate bound and the coefficient denominators give an integer \(D\ge1\) of polynomial numerical size such that every nonzero \(|L_i|\) at a lattice site lies in \([2^{-D},2^D]\). Use the planar arrangement of the polygon's facets, the zero lines and the lines \(L_i=\pm2^h\) for \(-D\le h\le D+1\). Constant forms are handled by their values. The number of faces of all dimensions is at most quadratic in the number of lines, including degeneracies. Pairwise rational intersections, sorting and face traversal have polynomial bit cost. Use disjoint relatively open faces. Clear each rational strict inequality and tighten its integer right hand side by one unit, obtaining a closed rational polytope with exactly that face's lattice sites and lying inside its original face. Keep lower-dimensional faces in their affine spans. Integer feasibility detects the poles, zeros and empty faces under the stated conventions.

On each nonempty positive face \(P_0\), every \(|L_i|\) is affine of known sign after taking the absolute value. Choose \(h_i\) so that \(1\le 2^{-h_i}|L_i|\le2\) on this face, treating positive constants directly. Put \(z_i=(2/3)2^{-h_i}|L_i|-1\). The bound \(|z_i|\le1/3\) holds everywhere on \(P_0\). Write \(\ell=\log_2W\). For \(\zeta=2^{-b-12}\) we can construct a rational polynomial \(f\) such that \(|f-\ell|\le\zeta\) everywhere on \(P_0\). Indeed the \(i\)-th logarithm is
\[
 h_i+\log_2(3/2)+\log(1+z_i)/\log 2 .
\]
The Taylor series for the last numerator has tail at most \(2\cdot3^{-d}\) after degree \(d\). Taking \(d=O(1+b+\log(1+\sum_i|m_i|))\), and rounding the universal constants with the corresponding guard bits, gives the desired uniform error after multiplication and addition. The integer shifts \(h_i\) are exact. There are only \(O((d+1)^2)\) monomials in each expansion. Coefficient denominators through degree \(d\), including the Taylor denominators, have polynomial total bit length after clearing, as do the summed coefficients. No numerical exponent is charged.

## A witnessed scale and a convex set near the maximum

For integer \(s\) let \(C_s=\operatorname{conv}\{x\in P_0:f(x)\ge s\}\). The true upper levels of \(\ell\) are convex, giving the real inclusions
\[
 \{x\in P_0:\ell(x)\ge s+\zeta\}\ \subseteq\ C_s\
       \subseteq\ \{x\in P_0:\ell(x)\ge s-\zeta\}.
\]
Indeed every point used to make the hull belongs to the relaxed true level. The polynomial \(f\) itself need not have convex upper levels. The hull has a fixed-variable semialgebraic formula using at most three points, their barycentric weights and the written face inequalities. Fixed-dimensional elimination followed by convex integer optimization gives exact integer feasibility and linear supports, also with a rational line constraint. These are the same cap operations as in the coarse relative scheme. Its rational gradient test can check the true shape premise on the positive cells if needed. [Convex level proxies and integer support](convex-levels-of-products-with-binary-powers.md)

The nested \(C_s\) permit binary search for the largest integer \(\alpha\) with a lattice site in \(C_\alpha\). The index range has polynomial binary length since \(|\ell|\le D\sum_i|m_i|\) at lattice sites. Lexicographic integer support supplies a vertex site of the hull of \(C_\alpha\)'s lattice sites. Its weight is at least \(2^{\alpha-\zeta}\), while every site of \(P_0\) has weight less than \(2^{\alpha+1+\zeta}\). Thus the binary scale \(2^\alpha\) is obtained from the actual input with a witness, even if the maximizing site is in the interior of \(P_0\).

Let \(B_0\ge1\) bound the number of sites in the entire polygon, using its bounding box. Choose \(T=b+\lceil\log_2(B_0+1)\rceil+12\) and use \(C=C_{\alpha-T}\). The total normalized weight \(2^{-\alpha}\sum W\) outside this cap on the face is at most \(B_0\,2^{-T+\zeta}\). Every lattice site of \(C\) satisfies
\[
                         |f-\alpha|\le T+2 .
\]

## Summation on a rational polygon or integer segments

Apply the geometric construction for fine moments of polynomial energies to \(C\) and \(g=f-\alpha\), using degree \(d\). If the cap sites are collinear, integer supports find their endpoint segment. Otherwise three extremal sites determine a triangle in whose coordinates their integer hull \(K\) contains a fixed-radius ball and lies in a fixed square. Gauss reduction then gives either \(O((d+1)^2)\) integer slices covering the sites or a lattice dense enough that the site bound implies \(\sup_K|g|\le 2(T+2)\). In the slice case the two integer endpoints of each nonempty slice give a segment wholly in \(C\).

In the dense case the bound follows by contracting a point of \(K\) slightly toward its inner ball, rounding to an integer site still in \(K\), and applying the degree-\(d\) Markov gradient bound relative to \(\sup_K|g|\). A mesh of \(O((d+1)^2)\) directions then uses exact integer supports of \(C\) to produce a rational outer polygon \(D_0\). It contains \(K\) and sits in its dilation by \(1+(d+1)^{-2}\) about the inner center. The univariate Chebyshev bound on each radial segment gives \(\sup_{D_0}|g|\le16(T+2)\). These norm estimates use only convexity of the cap, integer support access, the degree of \(g\) and its bound at cap sites. They apply to the polynomial \(g\) obtained here regardless of the shape of its own level sets. The referenced construction gives explicit reduction thresholds, mesh and polynomial bit costs. [Integer norming, slice construction and rational outer polygon](fine-moments-of-quasiconvex-polynomial-energies.md)

In the dense case sum on \(D_0\cap P_0\). In the thin case sum on the returned integer segments, including the singleton case. All cap sites are retained, all retained sites lie in \(P_0\), and all omitted sites are covered by the cutoff error. On retained integer sites approximate \(2^g\) to absolute error \(2^{-b-9}/B_0\) by a rational polynomial. Put \(H=16(T+2)\ge |g|\). Take a rational \(c\) approximating \(\log2\) with \(|c-\log2|\,H e^{2H}\le2^{-b-11}/B_0\). Taylor expansion of \(e^{cg}\) at zero through degree \(O(H+b+\log(2B_0))\) in \(g\) suffices, by the exponential remainder and factorial bound. The required precision of \(c\), the resulting total polynomial degree and its expanded coefficient bit lengths are all polynomial. Sum this polynomial exactly by power sums on the integer segments or by fixed-dimensional polynomial-weighted lattice summation on the rational polygon. [Polynomial-weighted polytope sums, Lemma 3 and Algorithm 4](https://arxiv.org/pdf/0706.2354#page=4)

Replacing \(2^{\ell-\alpha}\) by \(2^g\) on the retained sites changes their total by a factor between \(2^{-\zeta}\) and \(2^\zeta\). The subsequent polynomial approximation contributes absolute normalized error at most \(2^{-b-9}\). Adding the cutoff error still leaves relative error below \(2^{-b-5}\) on this face, since the witnessed normalized sum is at least \(2^{-\zeta}\). Restore \(2^\alpha\) in scientific notation. Add all positive face estimates with \(b+O(\log(2+\#\text{faces}))\) mantissa guard bits, discarding exponent gaps that fall below the cumulative error allowance. Final relative error is at most \(2^{-b}\).

The real upper-level condition permits mixed signed powers here. In one dimension the signed-power supplier permits arbitrary nonmonotone weights. The reciprocal-only theorem on polygons has a different analytic proof and also controls polynomial Gram matrices. The present construction ends by summing a polynomial on an explicit polygon or segment. Adding a curved guard at that last step would require another lattice summation result. [Signed powers on integer intervals](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) · [Fine relative Gram theorem for reciprocal affine powers](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)
