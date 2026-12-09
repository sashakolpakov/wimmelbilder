# Fine moments of quasiconvex polynomial energies on planar lattices

Let \(P\) be a bounded rational convex polygon with a supplied injective rational affine parametrization of its lattice of rank at most two. Use the actual integer parameters and write \(S=P\cap\mathbb Z^r\) in these coordinates. Let \(q\) be a polynomial with real rational coefficients of degree \(d\), quasiconvex on \(P\), and \(p\) a polynomial of degree \(m\) with rational real and imaginary coefficients. Degrees below are numerical. If \(p\) is nonzero on at least one site, the algorithm finds the exact rational number
\[
       \mu=\min\{q(x):x\in S,\ p(x)\ne0\}.
\]
For each integer \(b\ge0\) it computes the normalized signed moment
\[
       \sum_{x\in S} p(x)\exp[-(q(x)-\mu)]
\]
to absolute error \(2^{-b}\) in deterministic time polynomial in \(b,d,m\) and the written input size. If \(p\) vanishes on \(S\), it reports this and returns zero. In particular the scalar sum with \(p=1\), and the energy with mark \(|p|^2\), admit relative error \(2^{-b}\) at polynomial cost in **\(b\)**. The original scale can be returned in binary scientific notation.

Clear denominators after affine substitution. A bounding rectangle supplies an integer \(B_0\ge\max(1,|S|)\) and an integer \(H\ge\max(1,\max_S|p|)\), with polynomial binary lengths, by bounding each monomial. These bounds use the coordinate and coefficient lengths and the numerical degrees. Quasiconvexity can be supplied or checked. A differentiable polynomial fails the segment test for quasiconvexity precisely when there are \(x,y\in P\) with \(\nabla q(x)\cdot(y-x)>0\) and \(\nabla q(y)\cdot(y-x)<0\). A strict intervening peak gives the derivative signs at two ordered points by the mean value theorem. Conversely the two signs force a segment maximum above both endpoints. This uses fixed-dimensional real polynomial decision. For rational \(s\), the cap \(E_s=P\cap\{q\le s\}\) is convex. The algorithm uses exact linear optimization over its integer sites, including emptiness, and also over a cap restricted to a rational line. These operations have polynomial bit cost in fixed dimension. [Khachiyan–Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

## Testing for a nonzero mark on a cap

An empty cap returns false. In rank zero inspect the site directly. On a cap whose integer sites are collinear, find the endpoints and use a primitive lattice step. Test \(p\) on the first \(\min(m+1,n)\) sites, where \(n\) is the segment's site count. A univariate polynomial of degree at most \(m\) vanishing at \(m+1\) distinct parameters vanishes along the line. This includes rank one and singleton caps.

For a planar cap take integer sites \(a_0,a_1\) at the two horizontal extrema. If horizontal width is zero, use the vertical segment. Otherwise choose the integer site \(a_2\) of largest absolute \(\det(a_1-a_0,x-a_0)\) by two linear optimizations. A zero determinant gives the collinear case above. In the remaining case put \(B=[a_1-a_0,\ a_2-a_0]\), and use triangle coordinates \(v=B^{-1}(x-a_0)\). Let \(K\) denote the convex hull in these coordinates of the cap's integer sites. It contains the unit triangle with vertices \(0,e_1,e_2\). Determinant extremality gives \(|v_2|\le1\) on \(K\), and horizontal extremality gives \(0\le v_1+\gamma v_2\le1\) with \(0\le\gamma\le1\). Thus \(K\subset[-2,2]^2\). About \(o=(1/3,1/3)\), \(K\) contains the Euclidean ball of radius \(r_0=1/6\) and is contained in the ball of radius \(R_0=4\). Every lattice site in \(K\) belongs to the original cap by convexity. All support values on \(K\) are available by pulling linear directions back to the cap.

Gauss-reduce \(B^\top\mathbb Z^2\), tracking a unimodular integer matrix \(U\) so the rows of \(J=UB\) are the transposes of a reduced basis. Let \(s_0\) be the shorter row length. The inter-row angle has sine at least \(\sqrt3/2\). The product of the singular values equals the absolute determinant, and the larger singular value is at most the Frobenius norm. Hence \(\|J^{-1}\|_2\le2/s_0\). The integer grid coordinates are \(Jv=U(x-a_0)\). The short coordinate varies over at most \(6\lceil s_0\rceil+1\) integer lines on \(K\), since \(\|v\|_2\le\sqrt8\).

If \(s_0\le64(m+1)\), test the segments on these lines as above. Otherwise a complete patch of \((m+1)^2\) sites fits inside \(K\). More generally, given any \(v_0\), round \(Jv_0\) to two nearest integers and add all integer offsets in \(\{0,\ldots,m\}^2\). Each resulting site has triangle-coordinate distance at most
\[
              \rho=4(m+1)/s_0
\]
from \(v_0\), by the bound on \(J^{-1}\). Take \(v_0=o\) for this first test. Since \(\rho<r_0\), the patch is inside the cap. A nonzero polynomial of total degree at most \(m\) cannot vanish on such a product grid in the two integer coordinates, by applying the univariate root bound in each coordinate successively. Detect the identically zero parameter polynomial directly. Testing the patch thus decides nonzero support and can exhibit a site. The reduction, exact size comparisons by squaring, line supports and grid tests have polynomial bit cost. The same test applies to the entire polygon.

If nonzero support exists, clear a common denominator of \(q\) on integer arguments. Binary search in that integer scaling, using the preceding cap test, finds \(\mu\). The endpoint sizes follow from the coefficient and coordinate bounds, so the number of tests is polynomial. This step permits the mark to vanish at every unmarked minimum.

## Retaining a cap at the scale of the mark

Take the positive integer \(T=b+\lceil\log_2(B_0H)\rceil+4\), and use the cap \(E_{\mu+T}\). The normalized absolute contribution of all nonzero-mark sites outside it is at most \(B_0H e^{-T}\le2^{-b-4}\). Recompute the geometry above for this cap.

In the collinear case, or when \(s_0\le8192(m+1)(d+1)^2\), retain its integer segments, enumerating the short-coordinate lines when needed. Their lattice endpoints follow from cap supports. At each retained site with \(p\ne0\), \(0\le q-\mu\le T\). At a site with \(p=0\), multiplication by the mark gives exact zero for the exponential and for every polynomial approximant. This is enough for summation even when \(q-\mu\) is very negative there. In rank zero evaluate the single-site contribution.

In the remaining planar case write \(f(v)=q(a_0+Bv)-\mu\) and \(A=\sup_K|f|\). We first bound \(A\) from nonzero-mark samples. For any \(z\in K\), restrict \(f\) to the two segments from \(z\) to \(o\pm r_0 e_i\). Both univariate restrictions on \([0,1]\) have norm at most \(A\), so Markov's polynomial inequality bounds each derivative at zero by \(2d^2 A\). Subtracting the directional derivatives yields \(|\partial_i f(z)|\le2d^2 A/r_0\).

Contract \(z\) toward \(o\) by the fraction \(\rho/r_0\). A ball of radius \(\rho\) about the resulting point lies in \(K\), by convexity and the inner ball. The entire patch from the cap test fits there. One patch site has \(p\ne0\), lies within \((1+R_0/r_0)\rho\) of \(z\), and has \(|f|\le T\). Applying the gradient estimate inside \(K\) and taking the supremum gives
\[
    A\le T+(2\sqrt2/r_0)(1+R_0/r_0)d^2\rho\,A\le T+A/2.
\]
The last inequality uses the stated lower bound on \(s_0\). Hence \(A\le2T\). This is a norm estimate for the proof. Constructing a patch at every point is unnecessary.

## A rational polygon for polynomial-weighted summation

Choose \(h=256(d+1)^2\). Take rational normals on the boundary of the unit \(\ell_\infty\) square by stepping along each side in increments of \(1/h\). Intersect their exact supporting halfspaces of \(K\) with \([-2,2]^2\), obtaining an outer polygon \(D\). This uses \(O(h)\) cap support calls. To check the dilation, write \(h_K(u)=\max_{v\in K}u\cdot(v-o)\). For any \(\|u\|_\infty=1\), choose a sampled direction within \(1/h\) in sup norm. Since \(\|v-o\|_1<5\) on the bounding square, every \(x\in D\) satisfies
\[
 u\cdot(x-o)\le h_K(u)+10/h
             \le[1+(d+1)^{-2}]h_K(u).
\]
Here \(h_K(u)\ge r_0\). The halfspace description of a closed convex body therefore gives \(K\subseteq D\subseteq o+[1+(d+1)^{-2}](K-o)\).

Every point of \(D\) is an extrapolation to parameter \(1+(d+1)^{-2}\) along a segment from \(o\) to a point of \(K\). On the segment \(f\) has norm at most \(2T\). The Chebyshev extremal inequality on \([0,1]\) gives on all of \(D\)
\[
 |f|\le 2T\,T_d(1+2/(d+1)^2)\le 2e^2 T<16T .
\]
Here \(T_d\) is the degree-\(d\) Chebyshev polynomial, and the exponential bound follows from \(\cosh u\ge1+u^2/2\). Map \(D\) back to the original integer parameters and intersect it with \(P\). This rational polygon retains every lattice site of the cutoff cap. Every omitted site lies outside that cap, so the previous tail bound applies. All its facet and vertex heights are polynomial in the charged data.

Use the Taylor polynomial for \(e^{-t}\) at zero through degree \(n=O(T+b+\log(2B_0H))\) to obtain absolute error at most \(2^{-b-3}/(B_0H)\) on \([-16T,16T]\). For example the remainder is bounded by \(e^{16T}(16T)^{n+1}/(n+1)!\), so an absolute constant multiple of the stated degree suffices. Substitute \(t=q-\mu\), multiply by \(p\), and sum the resulting polynomial exactly on the retained rational polygon. On the thin branch sum on the retained integer segments, where the error estimate is needed only at sites with nonzero mark. Faulhaber's formula suffices on a segment. In the planar case the fixed-dimensional weighted lattice-point algorithm is polynomial in written size and numerical degree, by computing the weighted rational generating function and evaluating at one. [De Loera et al., Lemma 3 and Algorithm 4(2)](https://arxiv.org/pdf/0706.2354#page=4)

The polynomial being summed has total degree at most \(m+dn\). All expansions are in at most two variables. Clearing common denominators of \(q-\mu\) to power \(n\), the denominator of \(p\), and \(n!\) costs polynomially many bits. The same holds for the coefficient growth and the primitive segment substitutions. The accumulated pointwise error is at most \(2^{-b-3}\), leaving room for the tail and final dyadic rounding. The calls on the cap only optimize linear objectives. The exact polynomial sum runs on rational polygons or segments with explicit facets or endpoints.

For a squared mark, clear a positive common denominator \(D_p\) of the coefficients of \(p\). At any nonzero site \(|p(x)|^2\ge D_p^{-2}\). A nonzero site at energy \(\mu\) therefore gives that same lower bound on the normalized energy. Apply the signed-moment algorithm to \(|p|^2\) with \(b+2\lceil\log_2 D_p\rceil+3\) absolute precision bits to obtain relative error with room for scale rounding. For the unmarked scalar take \(p=1\). To restore \(e^{-\mu}\), approximate \(-\mu/\log 2\) within \(1/4\) to choose a nearby integer binary exponent. Evaluate the bounded residual exponential \(\exp(-\mu-j\log 2)\) to the requested relative accuracy, including guard bits for the written length of \(j\). This avoids expanding a possibly enormous scale. For a general signed moment the guarantee is absolute at its stated scale because cancellation can make that moment zero.

A separate Gram construction uses pivots to compare many squared polynomial marks. Convex upper levels also give a supplier for products with signed binary powers, with polynomial dependence on the inverse relative error. [Joint Gram construction](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md) · [Convex-level product construction](convex-levels-of-products-with-binary-powers.md)
