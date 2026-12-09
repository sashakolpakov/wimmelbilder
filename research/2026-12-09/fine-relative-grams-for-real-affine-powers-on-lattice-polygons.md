# Fine relative Gram estimates for real affine powers on lattice polygons

Let \(S\) be the lattice sites of a bounded rational polygon in dimension at most two. An explicitly given affine lattice coset is allowed. Use its injective integer coordinates, including its actual rank. A disjoint list of polygons costs the sum of its descriptions and the work below. At each site set
\[
 W(z)=\prod_{\nu=1}^k |L_\nu(z)|^{-e_\nu},
\]
where the \(L_\nu\) are real rational affine readings, the \(e_\nu\) are positive binary integers, and each active reading is nonzero on \(S\). Let \(v(z)\) be a row of \(m\) written complex-rational polynomials of numerical degree at most \(d\). For \(b\ge1\) there is a deterministic bit-polynomial algorithm returning a factored Hermitian matrix \(\widehat G\) such that
\[
 (1-2^{-b})G\preceq\widehat G\preceq(1+2^{-b})G,\qquad
 G=\sum_{z\in S}W(z)v(z)^*v(z).
\]
The polynomial charges \(k,m,d,b\), the polygon and lattice description, and the bit lengths of the coefficients and exponents. Ordinary rational matrix factors and powers of two with signed binary exponents suffice for output. Relative accuracy holds simultaneously for every complex coefficient vector, including directions with exact zero energy. The scalar \(m=1\) result permits a polynomial numerator vanishing at every maximizer of the unmarked weight.

## Lattice calculations and signs

We use exact sums of a rational polynomial over the lattice points of a bounded rational polytope of fixed dimension. Their bit cost is polynomial in coefficient and input lengths and the numerical degree. Apply this to real and imaginary parts after clearing denominators. The short generating function of Lemma 3.1 can be evaluated at one by the specialization used in the proof of Lemma 3.3. This also prices emptiness, counting, and integer-coordinate bisection for a site when a nonnegative rational polynomial sum is positive. [De Loera, Hemmecke, Köppe and Weismantel](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3)

Work on convex pieces with disjoint lattice ownership. A rational polygon can first be triangulated. Strict rational facets can be cleared and tightened by an integer unit on integer coordinates. Test the zero lines of the active forms for a lattice pole. Split the polygon by their planar arrangement, retaining the nonzero signs of all readings on admitted sites. There are \(O((k+1)^2)\) sign faces before intersecting with the supplied pieces. A lower-dimensional input can use the arrangement on its affine hull. After tightening strict inequalities, each resulting closed sign piece has signed readings \(q_\nu=\pm L_\nu>0\) on its whole real extent. Constant readings can be carried as constant scales.

On any such piece \(\log W=-\sum_\nu e_\nu\log q_\nu\) is convex. For the holomorphic continuation \(F(z)=\prod_\nu q_\nu(z)^{-e_\nu}\), every \(z\) whose real part is in the piece satisfies
\[
 |F(z)|\le W(\operatorname{Re}z).
\]
Indeed \(|q_\nu(z)|\ge q_\nu(\operatorname{Re}z)>0\) factor by factor. Both inequalities use real affine coefficients.

## Finding the hull of the sites with a nonzero mark

Given a complex-rational polynomial \(P\) of degree \(d'\), we can construct the convex hull of the lattice sites of a closed rational sign piece on which \(P\ne0\), or establish that it is empty. Triangulate the piece, using closed simplices for this discovery step. In a simplex each barycentric coordinate on its affine span is rational affine in the integer coordinates. A nonzero coordinate at a lattice site is at least \(1/D_0\) for a common denominator \(D_0\) of polynomial bit length, obtained from the vertex matrix. Treat segments and points in their affine spans.

Bin every barycentric coordinate into zero and multiplicative intervals of ratio \(1+1/(d'+1)\) up to one. Use the lower bound for the first positive bin and deterministic boundary ownership. There are polynomially many rational cells of polynomial bit height, since the dimension is fixed. For each cell test the sum of \(|P|^2\) and recover any one nonzero site by bisection if the sum is positive. Clearing strict inequalities in these tests preserves lattice membership.

To verify sufficiency of those representatives, suppose \(a,b'\) are distinct nonzero sites of one cell. For each \(1\le t\le d'+1\), the lattice point \(a+t(a-b')\) stays inside the closed simplex. For each barycentric coordinate \(\lambda\), its value is at least \(\lambda(a)(1-t/(d'+1))\), including the case \(\lambda(a)=0\). The polynomial \(P(a+t(a-b'))\) is nonzero at zero, so at least one of those \(d'+1\) forward sites has a nonzero mark. The point \(a\) lies strictly between that site and \(b'\). Thus a vertex of the desired hull is alone among the nonzero sites in its cell and is recovered. The hull of all representatives is exact. A point added in taking this hull belongs to the original closed convex piece. Any added lattice sites where \(P=0\) contribute zero to the marked sum. This argument concerns the support \(P\ne0\).

## Fine absolute sums with a known binary scale

On one sign piece form the support hull \(H\) for the polynomial mark \(P\) to be summed, and let \(M=2^A>0\) be a supplied scale with \(W/M\le C\) on every vertex of \(H\). Here \(\log_2(2+C)\) is charged and \(A\) is written in signed binary. Convexity and the complex inequality give \(|F(z)|/M\le C\) for \(\operatorname{Re}z\in H\). All summation below occurs on \(H\). For an empty support the sum is exactly zero.

Triangulate \(H\) with disjoint ownership of open faces, including edges and vertices. On each simplex choose a largest barycentric coordinate \(\lambda_0\), breaking ties by a fixed order. Bin the other positive coordinates independently in intervals \([u_i,v_i]\) with \(v_i/u_i\le1+1/32\), and use zero as a separate case. Ownership rules are used in the lattice sum. The analytic bounds may use closures. There are polynomially many cells by the same denominator estimate. Only cells with lattice sites need be processed.

Use the full interval midpoints as the independent barycentric center and the full widths \(v_i-u_i\) as complex polydisk radii. Zero or fixed coordinates are held fixed. Throughout a disk each real independent coordinate stays positive. Relative to any actual site in the cell each such coordinate can increase by at most \(3(v_i-u_i)/2\). Their summed increase is at most \(3/64\), since \(v_i-u_i\le u_i/32\) and the lower endpoints sum to at most one. At the site \(\lambda_0\ge1/3\). Therefore real parts throughout the polydisk stay inside the simplex even when its center lies outside the largest-coordinate subcell. Faces with fewer variables satisfy the same estimate.

The normalized Taylor series \(F/M\) on this polydisk is bounded by \(C\). Physical sites have coordinate displacements at most half the radii. Cauchy's coefficient estimate followed by a geometric sum bounds the uniform error of rectangular truncation to degree \(T\) in each variable by \(8C\,2^{-T}\). Choose \(T\) to pay the requested absolute accuracy, the logarithm of the number of lattice sites, and \(\log_2(2+\max_S|P|)\). A bounding box and the written coefficients give conservative polynomial-bit bounds for both logarithms. Disjoint ownership permits this single pointwise error budget across all cells.

To acquire the Taylor polynomial at the rational center \(c\), write
\[
 F(c+\xi)=F(c)\prod_\nu(1+B_\nu(\xi))^{-e_\nu}
\]
for the normalized linear increments \(B_\nu\) in barycentric variables. For the rectangular jet, total degrees through \(2T\) suffice. The coefficients \(\binom{-e_\nu}{j}\) for \(j\le2T\) have \(O(T\log(2+e_\nu+T))\) bits. A common denominator for the normalized jet is the product over forms of the corresponding increment denominators to power \(2T\). Its bit length, the elementary coefficient growth, and the number of coefficients are polynomial in the stated input. Rational affine substitution back to physical coordinates also has polynomial bit cost. Multiply the normalized jet by \(P\) and sum exactly on the rational cell with the lattice polynomial algorithm.

Multiply that exact rational or complex-rational sum by \(F(c)/M\) at the end. This scalar is at most \(C\). Its logarithm is computed from logs of positive rationals and \(A\log 2\), with guard bits for the binary heights of \(e_\nu,A\). A polynomial number of absolute precision bits suffices after charging the bit length of the known exact rational sum and the number of cells. If the logarithm certifies a negligible scalar, round it to zero. Otherwise the exponential is evaluated on a polynomial-size logarithmic range at the requisite precision. This avoids writing the exact value of any enormous binary power. It gives a certified \(2^{-b'}\)-absolute approximation to \(\sum W P/M\) for any requested \(b'\), including complex signs and cancellations.

For scalar energy with a mark \(p\), clear its coefficient denominators so nonzero \(|p|^2\) on a site is at least one. Use \(P=|p|^2\) and choose \(M\) by taking the largest approximate log weight over all nonempty support-hull vertices of all pieces. For example, work within \(1/4\) of a bit and round the largest approximate log plus \(1/4\) upward. Then \(\max_{\{p\ne0\}}W\le M\le4\max_{\{p\ne0\}}W\). The total energy at this scale is at least \(1/4\) from one vertex. Hence a constant number of extra bits yields relative accuracy, and the cleared coefficient denominator can be restored exactly.

## One calculation for a whole polynomial space

Greedily select independent *actual evaluation rows*. Suppose the rows chosen so far span \(U\). Compute a rational complex basis \(a_j\) for their right nullspace and use the real polynomial \(P(z)=\sum_j |v(z)a_j|^2\) to find the support hulls of sites outside \(U\) on every sign piece. If all are empty, the row space is complete. Otherwise select a vertex \(z_i\) whose log weight is within one bit of the largest eligible log weight, using the convexity on each hull. This can be done with \(1/4\)-bit log evaluations at the vertices. Then \(W_i=W(z_i)\) is at least half of the maximum outside the earlier span. Repeat at most \(m\) times. All nullspaces may be computed from the original pivot rows, whose evaluation heights are polynomial in the degree and the input. Minors bound the bit heights without iterative accumulation.

Let \(r\) be the number of pivots, and write their rows as an \(r\)-by-\(m\) matrix \(B\). Rank zero gives the exact zero Gram. Choose \(r\) independent columns of \(B\). Using that minor, form the polynomial row \(\ell(z)\) with \(v(z)=\ell(z)B\) on all admitted sites and \(\ell(z_i)\) equal to the \(i\)-th unit row. Its coefficients have polynomial bit heights. If \(\ell_i(z)\ne0\) on an admitted site, its row lay outside the span before pivot \(i\), so \(W(z)\le2W_i\).

Choose \(s_i=2^{a_i}\) by log approximation and rounding so that \(1/2\le s_i/\sqrt{W_i}\le2\). Store \(a_i\) in binary and write \(D_s=\operatorname{diag}(s_i)\). For \(f=\ell D_s^{-1}\) the Gram \(G_f=\sum W f^*f\) contains pivot contributions \(\operatorname{diag}(W_i/s_i^2)\succeq I/4\). To compute its \(ij\) entry take the polynomial mark \(\overline{\ell_i}\ell_j\) (conjugate coefficients on real sites) and scale \(M=s_i s_j\). At every site of its support,
\[
 W(z)\le2\min(W_i,W_j)\le 8s_i s_j .
\]
The good vertices are actual support sites. Thus \(C=8\) works on every support hull of this mark and every complex polydisk used there. Compute each entry in these coordinates to absolute error at most \(2^{-b}/(16r)\), including the sum over sign pieces. Symmetrize to get a dyadic Hermitian \(\widehat G_f\). The operator error is at most \(2^{-b}/16\). The pivot lower bound gives the asserted spectral relative accuracy in these coordinates. Return
\[
 \widehat G=B^*D_s\,\widehat G_f\,D_s B.
\]
The congruence preserves the exact kernel. The normalized entries have polynomial bit length because each summand on its support is bounded by \(8|\ell_i\ell_j|\) and the number of sites has polynomial bit length. The diagonal scales can differ by exponentially many *bits* in their ordinary expanded values. No such expanded value is needed.

The same pivot frame gives absolute normalized entries for subsequently clipped sums. For a rational subpolygon or supplied subcoset recompute the support hulls there with the same \(B,D_s\), retaining the bound \(C=8\). For \(xy\bmod p\) guards with a numerical small prime \(p\), enumerate the allowed pairs of residues at cost at most \(p^2\) cosets. The global Gram supplies the pivot lower bound. For an arbitrary clipped Gram its smallest positive eigenvalue can change.

## A complex case covered by the same inequalities

If the nonzero slopes of a complex-rational affine factor are real multiples of one another, division by one such slope writes it as \(\alpha(t+i\tau)\) with real rational affine \(t\) and real rational constant \(\tau\). For a weight \(|L|^{-2e}\) this gives a constant times \((t^2+\tau^2)^{-e}\). On either region \(|t|\ge|\tau|\) the real log weight is convex. For real \(t,s\),
\[
 |(t+is)^2+\tau^2|^2=(t^2+\tau^2)^2+2(t^2-\tau^2)s^2+s^4 .
\]
Thus the same holomorphic bound holds on its tails. Split by the rational lines \(t=\pm\tau\) for all such readings and use this extension when all admitted sites lie in certified tails for every active factor. Exclude zeros as above, splitting signs when \(\tau=0\). Normalized jets now use quadratic increments with zero constant term. Their truncated bit bounds still use the binary exponents. The constant complex scales only enter through the positive real weights \(|\alpha|^{-2e}\).

For a single complex factor whose real and imaginary slopes have rank two in the plane, write its modulus square as \(Q(x)=\|Ax+b'\|^2\) with \(A\) invertible. At a point with \(Ax+b'\ne0\), take a small nonzero \(v\) with \(Av\) perpendicular to \(Ax+b'\). The holomorphic continuation has \(Q(x+iv)=Q(x)-\|Av\|^2\), violating the single-factor bound in every complex neighborhood. Products can still require a separate joint estimate. The known factor-detecting weight uses a product with interior concentration, and acquiring its broad polygon sum remains open. [Binary-powered factor-detecting weight](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md)

The earlier monotone-row construction gives sparse physical nodes shared across polynomial numerators at a cost polynomial in inverse relative error. The present calculation returns a factored relative Gram with polynomial cost in accuracy bits for the specified real-affine class. A separate midpoint Abel–Plana argument gives fine rectangle sums using analyticity on vertical strips. [Shared polynomial measurements](shared-polynomial-measurements-with-binary-affine-powers.md) · [Midpoint Abel–Plana construction](semiprime-recovery-2026-12-01/binary-power-real-affine-sums-by-midpoint-abel-plana.md)
