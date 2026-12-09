# Growing-dimension traces and sampling of affine rational products

Let \(t=(t_1,\ldots,t_k)\) range over the integer points of a supplied rational polytope \(\mathcal P\) inside a binary box \(0\le t_j<P_j\). Further written linear constraints are allowed. Put
\[
 y_i=[a_i\cdot t+b_i]_{n_i},\quad Z_i=e_{n_i}(y_i),\quad
 e_n(u)=\exp(2\pi i u/n),\quad d=\max(1,k+r),\quad 1\le i\le r.
\]
Moduli, affine coefficients and box endpoints are binary integers. The dimension is part of the input. Let \(S\ge2\) be the sum of ordinary input bit lengths, numerical degrees and occurrences of listed univariate factors, numbers of written operations and constraints, numerical guard parameters, requested absolute accuracy \(b\), and \(k+r\). Increasing \(S\) by a fixed polynomial changes none of the following bounds.

The absolute-trace algorithm of [affine rational products](affine-orbit-traces-of-products-of-rational-phases.md) has the uniform invoice
\[
                         (2S)^{O(d\log(d+1))}.                  \tag{1}
\]
Its weight can be a Gaussian-rational linear combination \(F\) of written products of univariate rational functions of the \(Z_i\). It can also be \(F/D\), where \(D=\lambda+\sum_\ell c_\ell B_\ell\), the coefficients are nonnegative rationals, each written product \(B_\ell\) is promised real and nonnegative at occupied tuples, and \(D\ge2^{-g}\) is supplied. After univariate gcd cancellation supply a guard \(2^{-g_0}\) for each reduced denominator. Charge guards numerically in \(S\); genuine occupied poles are excluded. The output is the trace to absolute error \(2^{-b}\).

For a pure product
\[
                       w(t)=\prod_{i=1}^r U_i(Z_i)/D_i(Z_i),    \tag{2}
\]
promised real and nonnegative, the algorithm instead acquires denominator guards, decides whether the support is empty, and acquires a polynomial-bit lower bound for positive total mass. It then gives an **exact normalized sampler** with expected cost (1), also on further written linear restrictions. No automatic mass guard for a signed sum is asserted.

All constants are absolute. With \(L=\lceil\log_2(2N)\rceil\) and \(Q=L^{1/4}(\log(L+2))^{3/4}\), the operation has target cost when
\[
                         d\log(d+1)\log(2S)=O(Q).              \tag{3}
\]
Thus \(S=\operatorname{poly}(L)\), \(d=O(Q/\log^2(L+2))\) suffice. A written bank of size \(\exp(O(Q))\) does not automatically satisfy (3) when \(d\) grows. No useful all-input factor weight is selected here.

## A uniform weighted lattice terminal

A bounded rational polytope of dimension at most \(d\), with description length \(\operatorname{poly}(S)\), has its exact polynomial-weighted lattice sum computed in (1) when the numerical total weight degree and the bit heights of its rational coefficients are \(\operatorname{poly}(S)\). A dense list of \(S^{O(d)}\) weight monomials is permitted.

Find the rational affine hull by linear algebra and exact linear programming. Smith normal form either certifies no integer point in that hull or parametrizes its integer lattice, reducing to a full-dimensional bounded problem in dimension \(u\le d\) with polynomial-bit data. Enumerating simplex bases lists all vertices in \(S^{O(d)}\) work. At each vertex triangulate the **dual** tangent cone using its supplied facet normals. There are \(S^{O(1)}\) normals and \(S^{O(d)}\) simplices. Polarize these simplices once to obtain a generating-function identity in primal simplicial cones, modulo cones containing lines, whose rational generating functions vanish. This avoids a larger triangulation of the primal ray set. Initial primal rays and rational apices have polynomial bit heights. See [Köppe and Verdoolaege, §§1–2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v15i1r16/pdf/) for Brion's identity, polarization and exact half-open cones.

Now work in the **primal** space. For integral simplicial generator matrix \(B\in\mathbb Z^{u\times u}\), put \(\Delta=|\det B|\). When \(\Delta>u^u\), exact Euclidean shortest-vector computation in \(B^{-1}\mathbb Z^u\) finds a nonzero \(\alpha\) with
\[
 \|\alpha\|_2\le\sqrt u\,\Delta^{-1/u},\qquad w=B\alpha\in\mathbb Z^u.
\]
This is Minkowski's bound from the cube of side \(2\Delta^{-1/u}\), with a limiting argument at equality. Clear the determinant denominator before the shortest-vector call. [Micciancio and Voulgaris, revised 2012, §2 and the main theorem](https://eccc.weizmann.ac.il/report/2010/014/revision/1/download/) give deterministic \(2^{O(u)}\) work times a polynomial in entry bit lengths, explicitly allowing arbitrary entry bit lengths.

The exact half-open primal signed decomposition replaces one column at a time by \(w\), creates at most \(u\) full-dimensional children, and handles boundaries by facet flags without a tree of lower-dimensional corrections. Each child satisfies
\[
 \Delta_i=|\alpha_i|\Delta
 \le\sqrt u\,\Delta^{1-1/u}
 \le\Delta^{1-1/(2u)}.                                         \tag{4}
\]
Use [Köppe and Verdoolaege, §2.3](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v15i1r16/pdf/), whose facet rules require polynomially many rational sign operations per split. Degenerate children are omitted as in that construction. For \(u=1\) primitive rays already have index one. Stop at the **actual primal** index \(\Delta\le u^u\).

The depth is \(O(u\log\log(\Delta+2))\), so the node count is \(S^{O(u\log(u+1))}\). Heights are controlled: if current entries have modulus at most \(M\), then
\[
 |w_j|\le\sqrt u M\|\alpha\|_2\le uM\Delta^{-1/u}<M
\]
at every nonterminal node. Primitive reduction only decreases coordinates; apices stay fixed. At a terminal cone enumerate its at most \(u^u\) fundamental-parallelepiped points by Smith normal form, with polynomial work and output bit height per point, including half-open conventions. Thus the generating function has \(S^{O(d\log(d+1))}\) terms
\[
                  \epsilon\,\frac{z^a}{\prod_{j=1}^u(1-z^{b_j})} \tag{5}
\]
with polynomial-bit integral exponents. Explicit enumeration formulas and cone-tree bounds appear in [Breuer and Zafeirakopoulos, Theorem 3.4 and Lemmas 4.10–4.11](https://www3.risc.jku.at/publications/download/risc_5153/PolyhedralOmegaRR.pdf). The stop occurs after return to primal cones: polarizing a terminal dual cone could raise its index to \(\Delta^{u-1}\), which would not justify this invoice.

For polynomial weights there is no need for an \(S^{O(d^2)}\) interpolation grid. Let \(D_0=\operatorname{poly}(S)\) bound the degree, and \(N_0\) count all denominator rays in (5). Choose a positive integer \(s\) such that every
\[
 c=(s,s^2,\ldots,s^u)+v,\qquad v\in\{0,\ldots,D_0\}^u
\]
has nonzero dot product with every denominator ray. Each ray/grid pair excludes at most \(u\) choices of \(s\), since its polynomial in \(s\) is nonconstant. A scan through \(uN_0(D_0+1)^u+1\) choices suffices. Even direct testing against all pairs costs \(N_0^{O(1)}S^{O(d)}\); the resulting \(c\)'s have polynomial bit heights.

Substitute \(z_i=\exp(c_i T)\) in (5), expand the Laurent series through degree \(D_0\), and add exactly. Pole order is at most \(u\), so exponential and Bernoulli series through degree \(D_0+u\) suffice. Multiplying the coefficient of \(T^j\) by \(j!\) yields \(\sum_x(c\cdot x)^j\). For each \(j\le D_0\), tensor interpolation on the translated grid recovers this polynomial in \(c\), hence all moments \(\sum_x x^\nu\), \(|\nu|=j\), by division by known multinomial coefficients. The grid has only \((D_0+1)^u=S^{O(d)}\) points. Series and interpolation coefficients have polynomial bit heights per summand. Even direct common-denominator arithmetic over the whole list costs a polynomial in its length. Multiplying by the input weight coefficients preserves (1). Negative Laurent powers cancel exactly. Dimension zero is direct point evaluation.

## Analytic panels and coefficient precision

Use the root-landmark panels of the fixed-dimension affine-orbit proof. Its scale constant uses the **sum** of degrees in each written product, not a dimension-independent number of factors. Each axis has \(\operatorname{poly}(S)\) panels and the Cartesian inventory is \(S^{O(r)}\). On an occupied panel, that proof gives a holomorphic weight on a fixed larger polydisk, bounded by \(C\) with \(\log C=\operatorname{poly}(S)\). Guards, factor occurrences and outer coefficient heights are included in \(S\).

For angle panel endpoints \(L_i,U_i\), introduce one quotient variable \(h_i\) and impose
\[
 t\in\mathcal P,\qquad
 L_i\le a_i\cdot t+b_i-n_i h_i\le U_i.                           \tag{6}
\]
Every original tuple has unique quotients. This is a bounded polytope in \(k+r\le d\) variables with polynomial-bit data. The terminal above detects empty panels before division at a singleton and finds witnesses by coordinate bisection. The original tuple count is at most \(V=\prod_jP_j\), with \(\log V\le S\).

Degree \(T=\operatorname{poly}(S)\) per nonsingleton angle gives tensor Taylor error below \(2^{-b}/(4V)\). The tensor DFT has \(\operatorname{poly}(S)^r\) nodes. Its explicit alias bound in the affine-orbit proof remains valid for growing \(r\) when the stated \(r\log(T+2)\) guard is retained. Conversion to a rational polynomial in \((t,h)\) has degree at most \(rT=\operatorname{poly}(S)\), at most \(S^{O(d)}\) monomials, and coefficient norms of polynomial bit length. Site bounds and rounding losses require only polynomially many extra bits. Apply the weighted terminal on each panel and budget error over the disjoint original tuples. This establishes (1), including root isolation, elementary-function precision and all tensor inventories.

## Automatic guards and exact sampling for a pure product

Merge the factors on each axis of (2), cancel polynomial gcds over \(\mathbb Q(i)\), and clear Laurent monomials. Heights and degrees increase by a fixed polynomial in \(S\). The exact torsion-root test of [the positive fixed-axis sampler](exact-sampling-of-rational-products-on-affine-cyclic-grids.md) is uniform here: a torsion root of order \(q\) of a degree-\(D\) polynomial over \(\mathbb Q(i)\) satisfies \(q\le8D^2\). Enumerate those orders dividing \(n_i\) and test primitive roots in \(\mathbb Q(\zeta_{\operatorname{lcm}(q,4)})\). This handles splitting over \(\mathbb Q(i)\); testing divisibility by an unsplit cyclotomic polynomial is not a substitute.

Each actual grid root \(y_i=c\) pulls back to the affine congruence \(a_i\cdot t+b_i\equiv c\pmod {n_i}\). Its intersection with the domain is counted by the same terminal. If a reduced denominator has an occupied root, return a pole certificate and decline that representation; cross-axis cancellations are not inferred. Otherwise the univariate nonzero-value bounds in the cited sampler give denominator gaps \(2^{-\operatorname{poly}(S)}\).

There are at most \(\deg U_i\) distinct numerator grid roots on axis \(i\), with disjoint preimages on that axis. Inclusion–exclusion over axes uses at most
\[
                      \prod_i(1+\deg U_i)\le(1+S)^{O(r)}
\]
affine-congruence intersection counts. This finds the exact number of nonzero-weight sites without scanning residue labels. Generalized CRT alone is not assumed for several parameters: Smith normal form and the bounded lattice count handle each intersection in at most \(k+r\) dimensions. If the count is positive, coordinate bisection finds one site. There all numerators are nonzero, so the univariate gap bound and denominator coefficient-norm upper bounds give \(w(t)\ge Z_*=2^{-\operatorname{poly}(S)}\). Positivity makes this a lower bound on \(Z=\sum w\). The same coefficient bounds give \(w(t)\le2^{\operatorname{poly}(S)}\).

For exact sampling order the parameter box lexicographically and use one uniform binary tape \(U\in[0,1)\). A prefix of that order is a union of at most \(k\) boxes, so every unnormalized prefix mass and \(Z\) has invoice (1). Compare \(UZ\) with prefix masses using refined absolute enclosures. At relative error scale \(2^{-p}\), at most \(V+1\) CDF boundaries exist, so the unresolved event has probability \(O(V2^{-p})\). No lower bound for the masses of later conditioned cells is assumed. If \(a=C d\log(d+1)\) bounds the exponent in (1), start with
\[
             p\ge\lceil\log_2(V+1)\rceil+4a+20
\]
and include \(\log_2(1/Z_*)\) in the absolute precision. Refinement \(j\) has probability \(O(2^{-j})\) and cost at most \((\operatorname{poly}(S)+j)^a\). Since the initial precision is at least a constant times \(a\), summing against \(2^{-j}\) preserves \(S^{O(d\log(d+1))}\), including the growing precision exponent. Coordinate or lexicographic bisection needs only \(O(\log V)\) comparisons. The resulting sampler is exact and obeys (1) in expectation.

## What a short score description may add

A supplied score \(\sum_i c_i[a_i\cdot t+b_i]_{n_i}\) is affine in \((t,h)\); a threshold adds one inequality and no dimension. A word-wide floor or remainder of an affine expression adds one integer quotient with exact bounds, rather than one variable per bit. Boolean gates and comparisons of bounded integral affine expressions have a constant number of binary registers and linear constraints per gate. Charge every register, bound and constraint in \(d,S\), and require a unique auxiliary assignment for each original tuple to retain its intended multiplicity.

Alternatively, polynomial-size tables constant on supplied canonical residue intervals refine the angle panels. On each Cartesian table cell their values are fixed, so a written Boolean score circuit can be evaluated there before the trace. The cost is \(S^{O(r)}\), without scanning individual residues. A selected bit at position \(j\) of an affine integer expression is one residue coordinate modulo \(2^{j+1}\) and one half-interval test.

These are eligible descriptions, not a compiler for arbitrary arithmetic circuits. Variable-by-variable multiplication, squaring a variable, or thresholding an arbitrary rational analytic expression is not an affine gate and requires its own paid representation. A circuit expanded into \(\Theta(L)\) independent carry or bit variables cannot use the small-\(d\) conclusion merely because its original word description was short.

The uniform determinant invoice originated in discussion with the norm-one branch. The primal stopping correction, weighted specialization and automatic-guard audit were developed in the paired ROOT discussion. The source acquires the stated traces and positive samples; it does not establish factor visibility for an all-input family.
