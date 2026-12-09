# Discrete log-concave power sums with binary exponents

This deterministic fixed-dimensional relative-sum construction counts the original lattice. It is assembled from strong-separation rounding and elementary lattice and volume arguments, not an unqualified replacement by a real integral. It acquires a fixed number of grouped positive quartic factors in their log-concave range with binary-written large exponents. The complete concentrated factoring bank is not in this class.

## 1. Input and conclusion

Fix the physical dimension and the number of factors. Supply a bounded rational polytope P, an injective rational affine lattice parametrization x=c+Bz, z in Z^d, and a rational outer bound for the parameter coordinates. Lower lattice rank is allowed. Supply explicitly written rational polynomials Q_1,...,Q_k, positive on the whole closed real domain P, and binary integer exponents e_i. Assume f(x)=prod_i Q_i(x)^(e_i) is log-concave on P. Numerical polynomial degrees, coefficient and lattice heights, and binary exponent lengths are charged. The concrete subclass below has a direct concavity certificate.

For this explicit polytope class, positivity and joint log-concavity can also be checked in the same polynomial bit budget. Compute the rational affine hull first and restrict to it. Check Q_i>0 throughout P by fixed-dimensional real algebraic decision. Then form
\[
 \operatorname{Hess}\log f=
 \sum_i e_i\frac{Q_i\operatorname{Hess}Q_i-
            (\nabla Q_i)(\nabla Q_i)^T}{Q_i^2}.
\]
Multiplying by the positive product of all Q_i^2 gives a polynomial symmetric matrix. All principal minors of its negative must be nonnegative on P; their number is dimension-dependent. The decision procedure is polynomial for fixed dimension, with numerical degrees and coefficient heights charged; see [Basu's author account, Theorem 2.27, including the intermediate bit bounds](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf#page=16). Binary e_i appear only as coefficients. No Q_i^(e_i) is expanded. A failed check rejects this supplier's class, not the instance's feasibility or the possibility of another method.

For rational 0<epsilon<1/2, the lattice sum Z=sum_{x in P intersect (c+B Z^d)} f(x) has a relative-epsilon approximation in epsilon^(-O(d+1)) poly(input) bit work. The polynomial may depend on the fixed factor count. The empty lattice domain is detected exactly. The output for a nonempty domain is a rational mantissa times 2^j, with j written in binary; an expanded rational output can be exponentially long. Complexity is polynomial in 1/epsilon, not merely log(1/epsilon).

A bounded convex domain with a paid polynomial-output strong separator may replace P. Each extra domain/prefix restriction must retain that contract. Rational halfspaces are allowed. An arbitrary nonlinear mask, binary affine hash, or union of many pieces needs its own paid representation.

Primary ingredients are [Dadush--Peikert--Vempala, Theorem B.5, Lemma B.7 and section 4.5](https://arxiv.org/pdf/1011.5666#page=39), for rounding/sections, and [Etessami--Stewart--Yannakakis, Proposition 3.7(2)](https://arxiv.org/pdf/1304.5429#page=10), for exact fixed-length products-of-powers comparisons. The fixed factor count is essential to the stated unconditional polynomial bit bound. The count and weighted reductions below are our derivations.

## 2. Paid strict superlevel separation

At rational x in P, both Q_i(x) and g(x)=grad log f(x)=sum_i e_i grad Q_i(x)/Q_i(x) are rational of polynomial bit length. Thresholds have compact form t=2^j(1+rho)^(-a), with binary integer j,a and rational rho>0. Comparison of f(x) with t is a fixed-length rational product-of-powers comparison, paid by ESY. Equality is accepted in the closed set K_t={x in P:f(x)>=t}.

If f(x)<t, put Delta=log(t/f(x))>0. For every y in K_t, concavity gives g(x) dot (y-x)>=Delta>0. Thus -g(x) is a strict rational separator in DPV Definition B.2, which asks only for a normal strictly separating all feasible points from the query. An offset is optional: ESY's effective logarithmic-form bound and certified logs find rational 0<delta<Delta in polynomial work, giving offset -g(x) dot x-delta. If g(x)=0, the superlevel is empty. Queries outside P first use its domain separator. Rational affine sections preserve separation; a projected zero normal certifies an empty section (DPV Lemma B.7).

Precision is polynomial in binary exponent lengths and rational base heights, for fixed factor count. Positivity and concavity hold on the whole real convex domain, not just its admitted lattice points.

## 3. Relative counting, including thin sets

In fixed dimension a bounded convex set K with a rational outer bound and polynomial-output strong separator has its lattice count approximable relatively in epsilon^(-O(d+1)) poly(data) work. Zero is reported exactly, including empty and lower-dimensional cases.

Work in rational coordinates on the current span, with a full-rank lattice coset c+Lambda. Write det(Lambda) for its rational basis determinant. DPV rounding supplies a rational ellipsoid t+E containing K, E={u:u^T A u<=1}, and either
\[
 \operatorname{vol}E\le\tfrac12\det\Lambda,
 \quad\hbox{or}\quad t+c_d E\subseteq K,
 \qquad c_d=1/[d(d+1)].                                   \tag{1}
\]
We deliberately use this smaller rational inner constant than the one displayed in the source; d>=1 in this step. The tiny-volume cutoff has polynomial-bit description. This alternative avoids an inner-radius promise or prior acquisition of a lower-dimensional affine hull. The rational ellipsoid procedure handles the empty set by its tiny-ellipsoid alternative as well.

LLL-reduce a dual basis y_1,...,y_d of Lambda* with parameter 3/4 and rational squared norm y^T A^(-1)y. Put K_d=d^2 3^d and choose 0<sigma<1/4. If
\[
                    \|y_1\|_{E^*}\le K_d/(\sigma c_d),     \tag{2}
\]
divide out the gcd of its integer dual coordinates. All lattice points of K lie on O_d(1/sigma) hyperplanes y_1 dot (x-c) in Z: the outer ellipsoid's width in that direction is 2||y_1||_(E*). Outward rational rounding of the two algebraic endpoints adds only constantly many levels. Enumerate them, parametrize each lattice section by integer linear algebra, and recurse in dimension d-1. Sections are disjoint. Dimension zero uses exact membership. Basis and coordinate heights remain polynomial; recursion depth is fixed, as in DPV's section construction.

If (2) fails, the basis x_1,...,x_d dual to the reduced y-basis has centered fundamental tile C=sum_i[-1/2,1/2)x_i satisfying
\[
                              C\subseteq\sigma c_d E.       \tag{3}
\]
Indeed its dual Gram--Schmidt lengths obey alpha_i>=2^(-(d-1)/2)||y_1||_(E*). The size-reduced triangular matrix has off-diagonal entries of modulus at most 1/2, so its inverse has operator norm at most d(3/2)^(d-1). Dualizing bounds the tile radius by K_d/||y_1||_(E*), with slack. All calculations use rational quadratic forms; no exact irrational square-root matrix is required.

The tiny alternative in (1) is then impossible: vol(C)=det(Lambda)<= (sigma c_d)^d vol(E)<det(Lambda). Thus t+c_d E is contained in K. The union of tiles centered at lattice points of K lies in K+C and contains K eroded by C, up to measure-zero boundaries. Since C lies in sigma times the inner ellipsoid, convexity gives
\[
 t+(1-\sigma)(K-t)\subseteq K\ominus C,
 \qquad K+C\subseteq t+(1+\sigma)(K-t).
\]
Consequently
\[
 (1-\sigma)^d\frac{\operatorname{vol}K}{\det\Lambda}
 \le\#(K\cap(c+\Lambda))\le
 (1+\sigma)^d\frac{\operatorname{vol}K}{\det\Lambda}.         \tag{4}
\]

The thick-branch volume is paid by an elementary grid. A polynomial-bit rational change of coordinates approximately whitens E, putting K between concentric balls of dimension-dependent radius ratio. A regular rational grid of mesh O_d(sigma) in the bounded outer box has sigma^(-O(d)) cells. Exact membership at their centers and the same tile/erosion argument using the known inner ball approximate volume relatively to O(d sigma). Include the determinant of the rational coordinate change. Thus no original-lattice count is being silently replaced by a continuous-volume oracle. [Dadush's deterministic volume theorem](https://homepages.cwi.nl/~dadush/papers/epsilon-nets.pdf#page=2) could alternatively supply this volume terminal.

Take sigma a sufficiently small dimension-dependent multiple of epsilon. Every terminal count has relative error at most epsilon. Positive summation over disjoint sections preserves the bound without subtracting estimates. A thick branch is necessarily nonempty in lattice points: the lattice center of the tile containing t lies in t plus the closed tile and hence in K. Thus the algorithm does not return a positive estimate for an empty section. The branching tree and all grids have epsilon^(-O(d+1)) total size. This proves the count lemma with exact zero detection.

## 4. Integer scale and positive layer cake

First use the count lemma on the lattice domain itself, returning zero if empty. The written coordinate bounds give a point-count upper bound V with polynomial-bit logarithm. Each rational Q_i evaluated at an admitted lattice point has numerator and denominator height at most a computable polynomial H in the input and numerical base degrees. Therefore
\[
                   |\log_2 f(x)|\le H\sum_i|e_i|=:B_0.     \tag{5}
\]
Although B_0 may have enormous numerical value, its binary length is polynomial.

Binary-search integer exponents j in [-ceil(B_0)-1,ceil(B_0)+1], using exact nonemptiness of K_(2^j). Polynomially many calls find j_0 such that
\[
          2^{j_0}\le\max_{\text{admitted lattice }x} f(x)<2^{j_0+1}.
\]
Set T=2^(j_0+1), stored compactly. For small rational rho>0, put t_i=T(1+rho)^(-i). Choose J=O((log(V+1)+log(1/rho))/rho) so that V t_J<=rho T/2. With exact C_i=#K_(t_i), set
\[
                    S=\sum_{i=0}^{J-1}(t_i-t_{i+1})C_i.     \tag{6}
\]
A weight v>=t_J contributes t_l-t_J, where t_l<=v<(1+rho)t_l; a weight below t_J contributes zero. Consequently
\[
                         Z/(1+\rho)-Vt_J\le S\le Z.        \tag{7}
\]
As Z>=T/2, the omitted bottom is at most rho Z. Approximate each C_i relatively by the count lemma. Every coefficient in (6) is positive, so the errors combine directly, without differences of approximate counts. Taking rho and internal count error to be sufficiently small constant multiples of epsilon proves the asserted relative approximation.

All thresholds remain fixed-length products of rational powers with polynomial description in input and 1/epsilon. After factoring out T, (6) uses ordinary polynomial-height rational arithmetic. Its mantissa is between positive constants and V, up to harmless error. This proves the output convention and avoids numerical lattice extent, numerical powers, or a numerical log-weight-range loop.

## 5. A grouped-quartic supplier and its limit

Let ell_i be rational affine forms, c_i>0 rational, and M_i>=1 binary integers. On a written rational bounding box assume c_i ell_i(x)^4<=3 for all i; bounds on |ell_i| at the corners certify this. Then
\[
                   W(x)=\prod_{i=1}^k(1+c_i\ell_i(x)^4)^{-M_i}
\]
is log-concave, because
\[
 \frac{d^2}{dt^2}\log(1+ct^4)
       =\frac{4ct^2(3-ct^4)}{(1+ct^4)^2}\ge0.              \tag{8}
\]
The theorem acquires its relative lattice sum on every supplied convex polygon/coset inside that box. It uses the grouped quartic itself. Splitting
1+4 delta^4 z^4=Q_+(z)Q_-(z), where Q_+=(1+delta z)^2+(delta z)^2 and Q_-=(1-delta z)^2+(delta z)^2,
and paying separate global quadratic minima is unnecessary. The 4^M normalization loss of that particular positive Gamma construction does not occur here.

This is an actual positive part of the explicit affine-power bank, not its full aggregate. Its inverse negative-quartic factors (1-delta^4 ell^4)^(-M) are log-convex on their positive intervals, and the complete bank approximates a curved ridge with nonconvex high superlevels. Factorwise log-concavity of selected pieces and their separately acquired sums do not supply the joint product. No all-input visibility promise, cheap log-concave-piece cover, general signed-mixture reading, or factoring complexity bound follows.
