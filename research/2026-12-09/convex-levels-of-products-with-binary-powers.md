# Constructing convex level sets for products with binary powers

Let \(P\) be a bounded rational convex polygon with a supplied injective parametrization of its lattice, of rank at most two. Work in these integer coordinates. On \(P\) let \(q_1,\ldots,q_k\) be positive rational polynomials and
\[
 w(x)=\prod_{i=1}^k q_i(x)^{m_i},\qquad m_i\in\mathbb Z .
\]
The powers are written in signed binary. The number of factors, numerical polynomial degrees, polygon, coefficient heights and exponent bit lengths are all charged. There is a polynomial-time test of whether \(w\) has convex real upper level sets on \(P\). When it passes, all the following operations are paid.

- Construct convex semialgebraic approximations to upper level sets. They support exact linear optimization over their lattice sites, including after further convex polynomial constraints.
- Draw an exact sample from the lattice distribution proportional to \(w\), with expected polynomial bit work on a nonempty domain.
- Estimate the lattice sum deterministically to relative error \(\varepsilon\) in time polynomial in the written input, numerical degrees, and \(1/\varepsilon\). The binary scale of the answer is written in scientific notation.
- On the proper positive operand domain, if a fraction at least \(\eta>0\) of the total weight is on \(xy=N\), find a verified factor pair in \(O(\eta^{-1/2}\operatorname{poly}(\text{input},\log(1/\eta)))\) bit operations.

The number of power factors can vary with the input. The algorithms use approximate logarithmic levels with certified inclusions and sum positive quantities.

## Testing the shape on the real domain

Check strict positivity of every active \(q_i\) on \(P\) by fixed-dimensional real polynomial decision. Set \(g=\log w\), whose gradient \(\sum_i m_i\nabla q_i/q_i\) is rational. A strict valley on a line segment occurs if and only if there are points \(x,y\in P\) for which
\[
 \nabla g(x)\cdot(y-x)<0,\qquad \nabla g(y)\cdot(y-x)>0 .
\]
If some intermediate value is below both endpoints, apply the mean value theorem on the two parts of the segment. The negative derivative precedes the positive derivative. Conversely, the displayed signs give a smaller value somewhere than each corresponding endpoint, so a minimum on that segment is below both. Absence of such a valley is equivalent to quasiconcavity, meaning convexity of all real upper level sets. This includes a segment domain by restriction to its affine span.

Multiply the gradient expression by the positive polynomial \(\prod_i q_i\). The two-point test has four real variables. Its degree, expanded coefficient length and number of monomials are polynomial in the charged data because the dimension is fixed. The fixed-variable real decision and quantifier-elimination bounds therefore price the test. [Renegar, real polynomial decision](https://www.sciencedirect.com/science/article/pii/S0747717110800033) · [Quantifier elimination](https://www.sciencedirect.com/science/article/pii/S0747717110800057)

## Approximating the logarithm with a rational function

Find a positive integer \(D\), of polynomial **numerical** size, such that every \(q_i\) at an admitted lattice site lies in \([2^{-D},2^D]\). A common denominator of each polynomial's coefficients bounds its smallest positive value on integer arguments. Its coefficient sum, degree and a coordinate bound give the upper estimate. We impose these two bounds on real points only while constructing the approximation. They allow every lattice site of \(P\).

For \(0<\zeta<1/2\), approximate \(\log_2 s\) on \([2^{-D},2^D]\) uniformly to error \(\zeta\), by one rational function of degree and coefficient bit length polynomial in \(D+\log(1/\zeta)\), with positive denominator there. To see this, use
\[
 \log s=\int_0^\infty\left(\frac1{1+t}-\frac1{s+t}\right)\,dt .
\]
Cut the integral at \(2^{-D-E-4}\) and \(2^{D+E+4}\). The two errors sum to at most \(2^{-E-2}\), by bounding the lower integrand by \(1+2^D\) and the upper integrand by \(2^D/t^2\). On every dyadic panel \([a,2a]\) expand \(1/(s+t)\) in \(t-3a/2\) through degree \(h\), retaining the denominator \(s+3a/2\), and use the same expansion at \(s=1\). The geometric ratio is at most \(1/3\). Integrated remainder per inverse is at most \(3^{-h}\), uniformly in \(s\). With \(O(D+E)\) panels, \(h=O(E+\log(D+E+2))\) suffices for error \(2^{-E}\). All polynomial integrals are rational, and combining fractions costs only the product of the polynomially many positive denominators to powers at most \(h+1\). Dyadic panel heights and integration denominators have polynomial bit length. Multiply by a rational approximation to \(1/\log 2\), using \(O(E+\log(D+2))\) bits. Taking \(E=\lceil\log_2(1/\zeta)\rceil+O(1)\) proves the claim.

Given a rational logarithmic tolerance \(0<\tau\le1/4\), choose \(\zeta\le\tau/(1+\sum_i|m_i|)\). Compose the approximant with each \(q_i\) and sum with coefficients \(m_i\) to obtain a rational function \(G\) with
\[
 |G(x)-\log_2 w(x)|\le\tau
\]
where all magnitude bounds hold. Clearing its positive denominator on this set costs polynomial bit work even for variable \(k\): its total degree is at most the sum of the composed degrees and there are polynomially many planar monomials. Only the logarithms of the numerical powers enter the requested approximation precision.

For a rational threshold index \(j\), form the compact semialgebraic subset
\[
 A_j=P\cap\{2^{-D}\le q_i\le2^D\ \forall i\}\cap\{G\ge j-\tau\}.
\]
Let \(C_j=\operatorname{conv}(A_j)\). Its description uses at most three points of \(A_j\) with nonnegative real barycentric coefficients summing to one. This gives a fixed-variable polynomial formula, even as the number of factors grows. For a fixed choice of \(G,\tau\), these convex bodies are nested with \(j\) and satisfy
\[
 \{x\in P\cap\mathbb Z^2:w(x)\ge2^j\}
 \subseteq C_j\cap\mathbb Z^2
 \subseteq \{x\in P\cap\mathbb Z^2:w(x)\ge2^{j-2\tau}\}.
\]
The first inclusion follows at each actual lattice site. The second follows because \(A_j\) lies in the **real** relaxed upper level and that level is convex. This step permits a rational-function approximation which by itself need not have convex levels.

The convex formula for \(C_j\) permits polynomial-bit membership, integer feasibility, and exact integer linear optimization in fixed dimension. Intersecting it with a further supplied convex set of fixed-variable polynomial description preserves that access. Supporting points can be refined to vertices by lexicographic tie-breaking. [Khachiyan and Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

On a nonempty lattice domain \(|\log_2 w|\le D\sum_i|m_i|\). This bound has polynomial binary length. Binary search for the highest occupied \(C_j\) on an integer or rational evenly spaced index grid uses the logarithm of the numerical index range. On the integer grid, if this index is \(j_*\), then \(2^{j_*-2\tau}\le\max w<2^{j_*+1}\). Thus an upper scale within a constant of the maximum can be found without comparing two power products exactly. The [vertical rejection sampler](exact-sampling-from-convex-lattice-levels.md) applies with dyadic scales, constant relaxation \(2^{2\tau}\), these exact support operations, and ordinary pointwise logarithm evaluation for the acceptance test. At a lattice site its log can be obtained to any absolute accuracy using guard bits for the exponents. This supplies exact samples at expected polynomial cost.

## Deterministic relative counts of planar convex lattice caps

Here a cap \(C\) can be any bounded closed convex set with paid integer supports and membership, also allowing restriction to a rational line. The following count uses polynomially many such operations in \(1/\alpha\) to obtain a relative \(\alpha\) approximation. Empty, singleton and segment cases can be decided exactly by support and the primitive direction of any lattice segment.

For a cap containing three noncollinear lattice sites, choose integer extrema \(a,b\) along a coordinate of nonzero width, in increasing order. Choose a lattice site \(c\) maximizing \(|\det(b-a,c-a)|\) with two support queries. Set \(B=[b-a,c-a]\) and \(\Delta=|\det B|\ge1\). The triangle of the three sites supplies at least \(\Delta/2\) lattice sites by Pick's theorem. For any site \(z=a+Bv\), determinant extremality gives \(|v_2|\le1\), and the chosen coordinate gives \(v_1+\gamma v_2\in[0,1]\) with \(0\le\gamma\le1\). Thus \(|v_1|\le2\).

Gauss-reduce the rank-two lattice \(B^\top\mathbb Z^2\), tracking its unimodular transformation, to get \(y_i=B^\top u_i\) with \(\|y_1\|\|y_2\|\le2\Delta/\sqrt3\). Indeed a reduced planar basis has angle with sine at least \(\sqrt3/2\). Its construction is the binary-polynomial two-dimensional lattice reduction algorithm. In the unimodular coordinates \(s_i=u_i\cdot(z-a)\), enclose the sites by \(|s_i|\le L_i\), where \(L_i=3\lceil\|y_i\|\rceil\). The coordinate side cardinalities \(M_i=2L_i+1\) satisfy \(M_1M_2=O(\Delta)\), since the nonzero integer \(y_i\) have length at least one.

Partition each integer coordinate range into at most \(J\) consecutive blocks of length at most \(\lceil M_i/J\rceil\). If either \(M_i\le J\), enumerate all lines in that direction and use two supports per nonempty line for the exact interval count. In the other case, count fully every block rectangle whose four integer corners lie in \(C\). This is a lower bound. Any omitted occupied rectangle meets the boundary of the convex hull of **all cap lattice sites**, since a corner is missing and the rectangle contains an admitted point. A convex planar polygon boundary splits into at most a constant number of arcs monotone in both coordinates. Each such arc meets \(O(J)\) block rectangles: grid row and column indices are monotone along it, with at most constant multiplicity on grid edges or vertices. Singleton coordinate blocks are harmless; one can enclose each block by its half-unit-expanded grid tile, whose interiors are disjoint, and apply the same boundary count. Each rectangle has at most \(4M_1M_2/J^2\) integer sites. The total omission is \(O(\Delta/J)\). Choosing \(J\) a sufficiently large absolute multiple of \(1/\alpha\) gives relative error \(\alpha\), by the initial triangle. The proof needs no algorithm for enumerating the full cap hull. The algorithm uses \(O(J^2)\) membership tests or \(O(J)\) slice-support calls, plus planar lattice reduction.

For the weighted sum take \(0<\varepsilon\le1/2\), \(h=1/\lceil64/\varepsilon\rceil\), \(\tau=h/4\). Use the nested caps on the grid \(j=ih\). Let \(i_*\) be the highest occupied index, and let \(B_0\ge1\) bound the number of admitted lattice sites. Take \(i_0\) low enough that \(2^{i_0h}\le\varepsilon\,2^{i_*h}/(128B_0)\) with only \(O(h^{-1}\log(2B_0/\varepsilon))\) retained levels. Sum the estimated counts of \(C_{ih}\) times \(2^{ih}-2^{(i-1)h}\) for \(i_0\le i\le i_*\), using relative count error at most \(\varepsilon/16\) per level. With exact cap counts this sum lies between
\[
 2^{-h}\sum w-B_0\,2^{i_0h}
 \quad\text{and}\quad 2^{2\tau}\sum w .
\]
For the lower bound each word contributes all complete levels up to its weight, except the clipped bottom interval. For the upper bound its included levels cannot exceed \(2^{2\tau}w\). The discarded term is at most \(\varepsilon\,2^{2\tau}\sum w/128\). All summands have positive coefficients, so relative count and rounding errors are charged against the sum. Compute the heights as powers relative to the top scale, with precision including \(\log B_0\), \(\log(1/h)\) and the number of levels, then restore the binary scale in scientific notation. The promised relative \(\varepsilon\) follows with slack. This is a deterministic fully polynomial approximation scheme. A separate construction handles fixed physical dimension and a fixed number of jointly log-concave power factors using exact levels. [Fixed-factor discrete sum theorem](semiprime-recovery-2026-12-01/discrete-logconcave-power-sums-with-binary-exponents.md)

## Finding a factor pair at a visible level

Use integer levels, \(c=2^{2\tau}\le2\), and let \(Z=\sum w\), \(A=\sum_{xy=N}w\ge\eta Z\). With \(j_*\) as above, take \(j_0=j_*-\lceil\log_2(2cB_0/\eta)\rceil\), or use the rational upper bound \(2\) for \(c\). Write \(u_j,n_j\) for the true and total counts in \(C_j\). Over \(j_0\le j\le j_*\) the inclusions give
\[
 \sum_j2^ju_j\ge A-B_0\,2^{j_0}\ge\eta Z/2,\qquad
 \sum_j2^jn_j\le 2cZ.
\]
Each site's complete dyadic sum up to its weight is at least that weight, which gives the first estimate. Its proxy levels are bounded by \(cw\), which gives the second. Thus some nonempty cap has \(u_j/n_j\ge\eta/(4c)\). In a convex lattice cap the true points are in strictly convex position, and the planar area bound gives \(u_j\le5n_j^{1/3}\). Hence this good cap has at most \(K=\lceil(20c/\eta)^{3/2}\rceil\) sites.

In each retained cap intersect with the convex positive epigraph \(xy\ge N\) and enumerate integer hull vertices, stopping after more than \(5K^{1/3}+2\) vertices or exhausting the hull. The support of this curved intersection is covered by the same fixed-dimensional theorem. Every true point is exposed there by its tangent, and on the good cap the inventory is small enough to finish. Direct multiplication verifies candidates from every cap. The [cap witness proof](factor-witnesses-from-concentrated-gaussian-mixtures.md) gives the area bound, lower-dimensional cases and support enumeration. This establishes the stated cost over all levels, including failed caps.

The full arithmetic weight \(\Phi_N\) is outside the quasiconcavity premise, even on the positive ordered real half-box for odd composite \(N\ge9\). Both proper real points \((2,N/2)\) and \((3,N/3)\) are on the true hyperbola and have weight at least one. Their midpoint has product \(N+N/24\) and weight strictly below one by the uniform logarithmic estimate on the real box. This example concerns real levels and makes no assertion that a particular integer factor occurs near either point. [Uniform estimate for the arithmetic bank](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md)
