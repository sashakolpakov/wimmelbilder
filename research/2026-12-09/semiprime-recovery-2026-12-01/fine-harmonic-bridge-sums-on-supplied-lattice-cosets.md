# Fine harmonic-bridge sums on supplied lattice cosets

Let \(\mathcal P\subset[1,\infty)^2\) be a bounded convex rational polygon, including segments and points, and let \(\Lambda=z_0+B\mathbb Z^d\subset\mathbb Z^2\) be a written affine lattice coset of its actual rank \(0\le d\le2\). The map from its integer coordinates is injective. For a positive rational \(t\), put
\[
 \mathcal S=\mathcal P\cap\Lambda,\qquad
 H_t(x,y)=\frac1{xy(y^2+t x^2)},\qquad
 Z_t=\sum_{(x,y)\in\mathcal S}H_t(x,y).                       \tag{1}
\]
For every integer \(b\ge1\), there is a deterministic algorithm which detects \(\mathcal S=\varnothing\) exactly and otherwise returns a positive rational \(\widehat Z_t\) satisfying
\[
             |\widehat Z_t-Z_t|\le2^{-b}Z_t.                 \tag{2}
\]
Its bit work is polynomial in \(b\), the polygon and coset descriptions, and the numerator and denominator bit lengths of \(t\). There is no numerical dependence on the lattice index, coordinate extent, or the value of \(t\). A written disjoint list of domains costs the sum of these invoices.

The denominator powers in (1) are fixed. We use two acquired operations from the real-affine polygon construction: the exact convex hull of the lattice sites of a rational polygon, and exact sums of rational polynomials of numerical degree \(D\) on such sites, both with polynomial bit cost in their stated inputs and \(D\). The hull operation is the constant-mark case of its support-hull construction. These operations do not use the new weight. [Real-affine polygon source and its polynomial lattice-sum dependency](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)

## Log-convexity and an actual scale

The change \(u=\sqrt t\,x,\ v=y\) gives
\[
 H_t(x,y)=\sqrt t\,H(u,v),\qquad
                       H(u,v)=\frac1{uv(u^2+v^2)}.
\]
This change is only for the proof; the algorithm uses rational \(t\), without computing \(\sqrt t\). Homogeneity reduces the Hessian calculation to \(v=1\). With \(z=u^2>0\),
\[
 \nabla^2\log H(u,1)=
 \begin{pmatrix}
 \dfrac{3z^2+1}{z(z+1)^2}&\dfrac{4\sqrt z}{(z+1)^2}\\[4pt]
 \dfrac{4\sqrt z}{(z+1)^2}&\dfrac{z^2+3}{(z+1)^2}
 \end{pmatrix},\qquad
 \det\nabla^2\log H(u,1)
       =\frac{3(z^2-1)^2}{z(z+1)^4}\ge0.                    \tag{3}
\]
Here the matrix means the full two-variable Hessian evaluated at \((u,1)\). Its diagonal is positive. The Hessian at \((u,v)\) is \(v^{-2}\) times the displayed matrix at \(u/v\), so \(\log H_t\) is convex on the positive quadrant.

First detect emptiness and construct \(K=\operatorname{conv}\mathcal S\). It lies inside the original convex polygon. Every lattice site added by taking this hull is already in \(\mathcal S\), so summation on \(K\cap\Lambda\) is identical to (1). Every vertex of \(K\) is an actual site. Evaluate (1) exactly at its vertices and set
\[
                           A=\max_{\operatorname{vert}K}H_t.
\]
These rationals, their comparisons, and \(A\) have polynomial bit lengths. Log-convexity implies \(H_t\le A\) throughout \(K\), and one actual site gives \(Z_t\ge A\). A zero-dimensional hull is evaluated directly.

## A constant holomorphic bound on written cells

Work in the coset's integer coordinates and triangulate \(K\) with disjoint lattice ownership, including its lower-dimensional faces. On a simplex of dimension at most two, choose a largest barycentric coordinate \(\lambda_0\), breaking ties. Bin the other positive coordinates in rational intervals \([u_i,v_i]\) with
\[
                         v_i/u_i\le1+1/32;
\]
zero coordinates are separate faces. A nonzero barycentric coordinate at an integer-coordinate site is at least the reciprocal of a denominator of polynomial bit length, obtained from the simplex vertex matrix. Thus the number and descriptions of the cells are polynomial. Process only cells containing a lattice site. Strict boundary ownership is retained in the lattice sums.

Set \(w_i=v_i-u_i\). For each independent coordinate use center \((u_i+v_i)/2\) and complex radius \(w_i\). Fixed coordinates need no radius. Throughout these full polydisks,
\[
 \Re\lambda_i\ge u_i-w_i/2\ge63u_i/64,\qquad
 \frac{|\Im\lambda_i|}{\Re\lambda_i}\le\frac2{63}
                                                        \tag{4}
\]
for every independent nonfixed coordinate. Since \(\sum_iw_i\le1/32\) and some actual site in the cell has \(\lambda_0\ge1/3\), the dependent coordinate satisfies
\[
 \Re\lambda_0\ge\frac13-\frac3{64}=\frac{55}{192},\qquad
 |\Im\lambda_0|\le\frac1{32},\qquad
 \frac{|\Im\lambda_0|}{\Re\lambda_0}\le\frac6{55}<\frac18.   \tag{5}
\]
The zero and fixed coordinates also satisfy \( |\Im\lambda_i|\le\Re\lambda_i/8 \). All real barycentric coordinates are nonnegative and sum to one; the real part of the physical point remains in \(K\).

All physical vertices have positive \(x\) and \(y\). Applying the triangle inequality to their barycentric combinations gives
\[
          |\Im x|\le\Re x/8,\qquad |\Im y|\le\Re y/8.
\]
Consequently, for \(Q(x,y)=y^2+t x^2\),
\[
 \Re Q(x,y)\ge\frac{63}{64}Q(\Re x,\Re y)>0,\qquad
 |H_t(x,y)|\le\frac{64}{63}H_t(\Re x,\Re y)
                         \le\frac{64}{63}A.                \tag{6}
\]
Also \(\Re x,\Re y>0\), so none of the three denominator factors vanishes. The rational function is holomorphic on a neighborhood of each polydisk. This joint bound uses narrow barycentric disks; it does not assert that the quadratic factor has the same bound in every imaginary direction.

## Taylor acquisition and all precision costs

Physical sites in a cell have independent-coordinate displacements at most half the corresponding radii. By Cauchy's coefficient estimate, rectangular Taylor truncation to degree \(T\) in each of at most two independent variables approximates \(H_t/A\) there with uniform absolute error at most
\[
                           8(64/63)\,2^{-T}.               \tag{7}
\]
Let \(V\ge1\) be an explicitly computed upper bound on the number of lattice sites, for example the product of the integer-coordinate bounding-box lengths plus one in each coordinate. Its bit length is polynomial in the domain and lattice descriptions. Take
\[
                  T=b+\lceil\log_2 V\rceil+8.              \tag{8}
\]
Disjoint cell ownership makes the total truncation error less than \(2^{-b}A\), and hence less than \(2^{-b}Z_t\).

The Taylor polynomials are actually acquired. At a rational center, \(x\) and \(y\) are affine in the independent increments and \(Q\) is quadratic, with positive rational center values. Expand the three reciprocals formally, discarding total degrees above \(2T\), and divide by \(A\). For the quadratic reciprocal, the finite geometric expansion of \(1/(Q_c+\Delta Q)\) through power \(2T\) supplies every coefficient needed, since \(\Delta Q\) has zero constant term. Rectangular truncation then keeps the desired coefficients. There are \(O((T+1)^2)\) coefficients; all coefficient heights, common denominators, and arithmetic costs are polynomial in \(T\) and the written input heights. No power depending numerically on \(t\) or on a lattice extent is expanded.

Substitute back into the integer lattice coordinates and use the acquired polynomial lattice-sum operation on each owned rational cell. The numerical polynomial degree is \(O(T)\). Centers, strict-facet tightening, coset substitutions, and exact summation denominators all have the polynomial bit bounds just charged. Exact rational addition over the polynomial number of cells remains polynomial-bit. Multiplication by the exact rational \(A\) produces \(\widehat Z_t\). There is no numerical integration or hidden fine-relative oracle in this step. Equations (7)–(8) already bound its only approximation error. The estimate is positive because \(b\ge1\) and \(Z_t>0\).

The same construction applies after any supplied rational polygon clip. Thus a nonempty domain also admits normalized conditional sampling: bisect bounding intervals in the coset's integer coordinates, querying the two child masses. Relative approximations give certified probability intervals; zero children are detected exactly. Comparing these intervals with a lazy fair-bit uniform variable gives exact decisions with expected polynomial precision, since the probability that a comparison remains unresolved after \(q\) accuracy bits is \(O(2^{-q})\). There are polynomially many coordinate-bit decisions. A finite prescribed precision instead gives any requested total-variation accuracy with the corresponding logarithmic precision budget.

## Application to individually supplied inverse-graph fibers

Let \(M=2^m>N\) with \(N\) odd, and use complete canonical odd coordinates \(1\le x,y<M\) subject to \(xy\equiv N\pmod M\). Put \(R=2^{\lceil m/2\rceil}\). A supplied odd residue \(a\bmod R\) gives the exact inverse-affine coset
\[
 x=a+Rz,\qquad y=\eta+\sigma z+Mw,\qquad
 \eta=[Na^{-1}]_M,\quad \sigma=[-NRa^{-2}]_M.                \tag{9}
\]
The identity follows from the inverse Taylor formula and \(M\mid R^2\). Intersecting (9) with the canonical square and a rational ratio cone \(r\le x/y\le2r\) leaves a rational polygon in an explicit lattice coset. Hence (1)–(2), exact zero, and conditional sampling are paid in polynomial bit work for that domain.

More generally, the supplied full affine-feature fiber \(a_1x+b_1y=c\pmod M\), for odd units \(a_1,b_1\), is an empty set or a disjoint union of at most two such inverse-affine cosets with sufficiently large periods. Its fine \(H_t\) mass and conditional law are therefore paid. The regular-slope low-precision construction also permits \(J\asymp\sqrt M\) with a constant coset inventory in its stated regime, despite combining many full-precision labels. These assertions use the already acquired root-class and coset constructions; they do not enumerate a full residue period. [Full affine-feature fibers](affine-feature-heat-bath-on-a-dyadic-product-guard.md) · [Low-precision affine-feature batches](low-precision-affine-feature-batches-on-the-full-product-guard.md)

A union of \(B\) explicitly supplied disjoint cosets costs \(B\) times the per-coset invoice. The whole inverse graph, all feature values, or all ratio-cone masses are not acquired by this theorem. In particular the integer hull used above is that of one supplied lattice polygon, not an assumed hull of the complete modular graph. This proves a fine source for the central harmonic bridge on each supplied domain; global feature selection and joint aggregation remain separate. The fixed-power bound (6) does not automatically give a binary-power theorem for \(H_t^e\), since its immediate constant would be \((64/63)^e\).

