# Recovering vanishing equations from lattice moments

Fix the dimension \(k\). For a supplied list of bounded rational polytopes in \(\mathbb R^k\), one can compute all rational forms of a given homogeneous degree that vanish on their integer points. One can also return actual points whose evaluation rows span those of the entire set. The cost is polynomial in the written input and the numerical degree, independent of the number of integer points. The same holds for polynomials of total degree at most the specified degree and for the positive support of a supplied polynomial weight. This extends the [planar moment and Gram argument](../wimmelbilder/notes/polynomial-moment-sampling.md) to fixed-dimensional lists of rational polytopes.

Applied to the dyadic cover from the [exact norm-listing proof](exact-norm-listing-in-coefficient-boxes-2026-12-05.md), the method obtains equations for the qualifying points without enumerating the relaxed points. When the numerical range of the norm values is small enough, it also obtains the exact vanishing space for the original bounds.

## Integer points and positive weights

Write the polytopes as \(P_1,\ldots,P_m\). If a supplied lattice restriction is used in the original coordinates, substitute \(x=Tz+c_0\) in the inequalities, where \(T\) is nonsingular and integral and \(c_0\) is integral. The polytopes in the new coordinates are bounded and rational. The moments and rows below can be taken in the \(x\)-coordinates by composing their weight polynomials with this affine map before summation. With no lattice restriction take \(x=z\).

Supply an integer polynomial \(W(x)\) that is nonnegative on the integer points under consideration, with \(W=1\) for the unweighted case. Let \(\Sigma\) be the set of distinct images \(x\) on which \(W(x)>0\). If cells overlap, include every incidence of an integer point with a cell in the sums. This gives positive multiplicities on \(\Sigma\) and does not change the vanishing kernel. The sums are weighted moments, including these multiplicities.

For each bounded rational polytope in fixed dimension, compute a short rational generating function for its integer points by Barvinok's algorithm. Lemma 3 of De Loera, Hemmecke, Köppe and Weismantel applies polynomial weights in time polynomial in the written size and numerical degree. Then evaluate the weighted generating function at the all-ones point by the residue step in their Algorithm 4(2). This gives exact polynomial sums. The nonnegativity requirement in the optimization application is no restriction here. For a signed entry one can use the difference of two nonnegative square sums by polarization. For example, for two monomials \(M_1,M_2\), use
\[
  4WM_1M_2=W(M_1+M_2)^2-W(M_1-M_2)^2 .
\]
The polynomials in the right side are integral and nonnegative on the cells. [De Loera et al., Lemma 3 and Algorithm 4(2)](https://arxiv.org/pdf/0706.2354#page=4)

## Vanishing equations and a basis of evaluation rows

Let \(v_D(x)\) be the vector of monomials of degree exactly \(D\), or use all monomials of degree at most \(D\) for the inhomogeneous version. Compute the exact matrix
\[
       G_D=\sum_{i=1}^m\ \sum_{z\in P_i\cap\mathbb Z^k}
                    W(x)v_D(x)v_D(x)^{\mathsf T} .
\]
For a coefficient vector \(u\), its quadratic form is the corresponding sum of \(W(x)(u^{\mathsf T}v_D(x))^2\). Thus \(\ker G_D\) is exactly the space of polynomials in the chosen monomial span that vanish on \(\Sigma\). Rational nullspace computation writes a basis. The number of monomials is polynomial in \(D+1\) for fixed \(k\), and the summation degrees are at most \(2D+\deg W\). The written heights of the exact moments are polynomial in the written input and numerical degrees. For instance the logarithms of the coordinate bounds, the point counts and the sizes of the individual polynomial values are bounded by these quantities. No enumeration of lattice points is used.

One can also acquire a basis of explicit evaluation rows. Maintain a set of previously selected points and compute a rational basis for the polynomials that vanish on them. If their evaluation rows have rank less than \(\operatorname{rank}G_D\), at least one basis polynomial \(f\) is outside \(\ker G_D\). After clearing denominators it has a strictly positive sum of \(Wf^2\) over some cell. Locate such a cell by exact sums, then bisect each integer coordinate range in the cell. At each split the integer inequalities \(z_j\le a\) and \(z_j\ge a+1\) partition its integer points, and at least one child retains a positive sum. Continuing produces a single feasible integer point with \(W(x)>0\) and \(f(x)\ne0\). Its evaluation row increases the rank. Bounded rational polytopes have coordinate bounds of polynomial written length, so the bisection uses polynomially many queries. At most \(\operatorname{rank}G_D\) such stages are needed. A zero Gram matrix requires no selections.

There is an exact completion test with the monomials of total degree at most \(D\). Let \(r_D\) denote the evaluation rank on \(\Sigma\). If \(r_D=r_{D+1}\), the two nested spaces of functions on \(\Sigma\) are equal. Multiplying a function in the first space by any coordinate stays in that space. It contains the constant function, so it contains all polynomial evaluations. Polynomial interpolation on finitely many distinct points gives every function on \(\Sigma\): for each chosen point use a product of affine linear functions separating it from the other points, then normalize its value to one. Hence \(r_D=|\Sigma|\). The row extraction above then lists every distinct point. This test is conditional on the checked equality of ranks. It does not assert that a given degree is sufficient.

## Application to supplied norm forms

Supply \(k\) pairwise distinct monic irreducible integer polynomials \(f_i\), each of degree \(d_i\ge k\), and take
\[
        F_i(c)=\operatorname{Res}\left(f_i,\sum_{j=0}^{k-1}c_jX^j\right).
\]
These homogeneous forms have degree \(d_i\) and have no common nonzero zero over \(\overline{\mathbb Q}\). Indeed a common zero would give a polynomial of degree less than \(k\) vanishing at one root of each \(f_i\), hence at \(k\) distinct roots. Its coefficients would all be zero.

Given a coefficient box and positive bounds \(A_i\), the dyadic-face construction in the exact norm-listing proof extends directly from two forms to these \(k\) forms. Use all their roots in the comparisons, with accuracy from the sum of their degrees, and retain a face if it passes the product bound for every \(f_i\). For every nonzero integer point each norm value \(F_i(c)\) is a nonzero integer, by irreducibility and the degree bound on the evaluated polynomial. This supplies the same individual lower bound for the magnitude of each root evaluation as in the two-form proof. The kept faces contain every qualifying nonzero integer vector and exclude the origin. At every integer point in them, \(|F_i(c)|\le16^{d_i}A_i\) simultaneously. Clearing denominators turns a strict integer-valued inequality into a weak inequality with threshold one, so the integer points of the kept faces are given by bounded rational polytopes. Their number and written lengths are polynomial in the input for fixed \(k\).

With \(W=1\), the computed homogeneous kernel is exact for this kept cover. Its equations vanish on the original qualifying set too. If a primitive integer residue vector and modulus satisfy the hypotheses of the [multivariate evaluation rank bound](multivariate-small-values-and-evaluation-rank-2026-12-05.md), apply that bound using the relaxed thresholds \(16^{d_i}A_i\). Whenever its determinant criterion forces nonzero nullity, the present procedure writes the equations themselves at the claimed degree. The relaxed support can contain extra points, so this unweighted kernel need not equal the kernel on the original set.

For a separate exact version, put \(L_i=\lfloor16^{d_i}A_i\rfloor\) and use the nonnegative integer polynomial
\[
         W(c)=\prod_i\prod_{\substack{a\in\mathbb Z,\ |a|\le L_i\\ |a|>A_i}}
                          (F_i(c)-a)^2 .                            \tag{1}
\]
On the kept cells each \(F_i(c)\) is an integer in its stated interval. The weight vanishes exactly when at least one actual bound fails. Thus the support is precisely the qualifying nonzero integer points. The procedure now computes their exact vanishing space and returns actual spanning evaluation rows. It can list them at a degree that passes the total-degree rank equality test. An empty forbidden set contributes an empty product of one. Further restrictions such as primitivity are outside the exact support unless supplied through the cells or the weight.

The cost of the exact version includes constructing (1) and its numerical degree, bounded by \(2\sum_i d_i(2L_i+1)\). In fixed dimension the coefficient lengths after multiplying its displayed factors grow at most polynomially in the number of factors, their degrees and written sizes. Thus this refinement is affordable when the enlarged value intervals are numerically small enough. Large intervals with short binary descriptions do not by themselves give a polynomial-cost exact filter.

For example, with fixed \(k\), polynomial written input size in \(n\), and \(D\) polynomial in \(n\), suppose \(\max_i(d_i+\log_+ A_i)=O(n^{1/4})\), where \(\log_+ A_i=\max(0,\log A_i)\). Then the filter has expanded degree and written size \(\exp(O(n^{1/4}))\). The exact vanishing-space and spanning-row computation has the same bit cost. For \(n=\log N\) this is \(\exp(o(Q_N))\), where \(Q_N=n^{1/4}(\log n)^{3/4}\). This bound does not use the cardinality of the relaxed set.

These operations acquire equations and spanning points from supplied cells or norm forms. They leave the construction of useful inputs and the original same-draw matching and saved-root probability open. The all-input quarter-exponent goal remains unproved.
