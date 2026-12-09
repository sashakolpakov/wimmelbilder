# Mixed logarithmic gradients and fine polygon sums

On a bounded rational convex polygon \(P\), in the integer coordinates of a supplied affine lattice of rank at most two, consider
\[
 W(x)=\exp(H(x))\prod_{i=1}^k p_i(x)^{e_i},\qquad
 \ell(x)=\log W(x)=H(x)+\sum_i e_i\log p_i(x).
\]
The field \(H\) and factors \(p_i\) are written real rational polynomials. Charge their **numerical** degrees and coefficient bit lengths. The exponents \(e_i\) are signed integers supplied in binary. Ignore zero exponents. Assume \(p_i>0\) on the real polygon and \(\ell\) is quasiconvex there, meaning its real sublevel sets are convex. Impose one further local regularity condition on each factor, specified below. For example each factor may be positive quasiconcave, or have nonnegative Bernstein coefficients on a supplied triangulation. Different factors may use different certificates.

Under these hypotheses the lattice sum of \(W\) has a deterministic relative \(2^{-b}\) approximation in polynomial bit work. With a row of written complex-rational polynomial marks \(v\), the algorithm gives a factored spectral relative approximation to \(\sum W v^*v\) with the same accuracy, preserving its kernel. The cost includes \(b\), all numerical degrees, the number and heights of terms, the lattice and polygon input, and construction of the regularity certificates. In the general radius formulation it also includes the numerical inverse radius. Signed binary powers alone introduce no numerical exponent cost. Output uses rational factors and powers of two with binary exponents.

## Separate real and complex hypotheses

Positivity on a closed polygon and the real shape hypotheses can be tested by fixed-dimensional real polynomial decision. In particular let
\[
 Q=\prod_i p_i,\qquad G=Q\nabla H+\sum_i e_i\nabla p_i\prod_{j\ne i}p_j .
\]
Thus \(G=Q\nabla\ell\) with \(Q>0\). Quasiconvexity fails exactly when some \(x,y\in P\) satisfy
\[
 G(x)\cdot(y-x)>0>G(y)\cdot(y-x).
\]
These signs force an interior value above both endpoints along the segment. Conversely, a strict interior peak above the two endpoint values gives two ordered points with these signs by the mean value theorem. The test works also on an edge. The expanded degrees and coefficient bit lengths are polynomial, including the binary coefficients \(e_i\). Reversing both inequalities tests quasiconcavity of an individual factor using its own gradient. [Two-point shape tests and fixed-dimensional decision sources](convex-levels-of-products-with-binary-powers.md)

The regularity condition is needed on the simplices used to sum on supports, including simplices inside the original pieces. At a relative-interior rational center \(c\) use independent barycentric coordinates on its face, excluding a coordinate \(\lambda_0\) with \(\lambda_0(c)\ge1/4\). A normalized displacement \(z_j\) changes an independent coordinate by \(\lambda_j(c)z_j/16\). Their sum determines the change in \(\lambda_0\). The real unit box stays in the simplex, and each coordinate changes in complex modulus by at most its center value times \(\|z\|_\infty\). Uniformly over those centers, require an acquired rational \(0<r\le1\) such that on the complex polydisk \(\|z\|_\infty\le r\),
\[
              |p_i(c+z)/p_i(c)-1|\le 1/[4\max(1,k)]
              \quad\text{for every }i .                              \tag{1}
\]
Here and below \(c+z\) denotes the indicated affine coordinate map. In particular \(\tfrac12 Q(c)\le|Q(c+z)|\le2Q(c)\) and the logarithms have analytic branches. When \(k=0\), use \(Q=1,r=1\). Two explicit ways to acquire (1) are as follows.

* If \(p_i\) is positive quasiconcave of degree \(d_i\), one entire half of every real diameter through \(c\) lies in \(0<p_i\le p_i(c)\). Apply the one-sided polynomial estimate with amplitude \(p_i(c)\). It gives relative variation at radius \(r\) of at most \(\exp(4\mathrm e\,d_i^2r)-1\). Thus \(r=[128(k+1)(1+\max_i d_i)^2]^{-1}\) suffices for these factors. Restriction to any contained simplex preserves this certificate. [One-sided Markov and polarization estimate](fine-polygon-sums-from-one-sided-polynomial-bounds.md)
* If \(p_i=\sum_\alpha b_\alpha\lambda^\alpha\) in barycentric coordinates of a simplex with \(b_\alpha\ge0,\ |\alpha|=d_i\), its ratio to its center value is a convex combination of monomial ratios. Each differs from one by at most \((1+r)^{d_i}-1\). This proves (1) at the same stated radius. Terms vanishing identically on a face are omitted there. Nonnegativity of the written polynomial's Bernstein coefficients is checked by an exact change of basis of polynomial cost in the planar numerical degree and input heights. Each barycentric coordinate of the original simplex is a nonnegative combination of those of a contained simplex, so the certificate passes to all triangulations of the support hull.

For example, let a factor be a positive sum of products of even powers of real rational affine forms, with the degrees charged numerically. Split by the planar arrangement of all their zero lines. After taking the signs, the individual linear readings on each simplex have nonnegative values at every vertex and hence nonnegative barycentric coefficients. Multiplication, addition with nonnegative coefficients, and homogenization by \(\sum\lambda_i=1\) preserve that property. Use disjoint lattice ownership for sign faces, tightening strict affine inequalities in integer coordinates. This keeps every strictly signed reading away from zero throughout its closed piece. On a face an identically zero factor has to be treated under the input convention for poles or vanishing contributions. More general pieces or guards need their own paid construction. Mere absence of zeros at lattice sites does not imply (1) or positivity throughout the real hull.

Even a positive monotone rational weight can have genuine complex poles close to an interior center of an unsplit interval. For rational \(0<\delta\le1/4\), take on \([-1,1]\)
\[
 W(x)=\frac{x^2+\delta^2}{(2+x)(x^2+\delta^2)+\delta^4/1000}.
\]
Its reciprocal is \(2+x+\delta^4/[1000(x^2+\delta^2)]\), with derivative at least \(1-\delta/500>0\). Thus \(\log W\) is quasiconvex. On \(|z|=2\delta\) the magnitude of \((2+z)(z^2+\delta^2)\) is at least \(3\delta^2\), so Rouché's theorem places two denominator zeros inside. Neither is a numerator zero. Their distance from the center can be exponentially small in the bit length of \(\delta\) at fixed degree. This limits an unrefined degree-only disk argument. It leaves room for input-dependent piece selection.

## A degree bound for the logarithmic derivative

Let \(K\) be the current support hull, let \(K\) lie in one positive piece, and put \(U=\max_K\ell\), \(\Delta=U-\ell(c)\). The maximum equals a vertex value by quasiconvexity. Rescale the box in (1) to unit radius. Put \(D=1+\deg H+\sum_i\deg p_i\), assigning degree zero to a zero or constant polynomial for this bound. For a real direction \(\|v\|_\infty\le1\) write \(\ell_v(t)=\ell(c+rtv)\). On at least one of the two unit half-segments \(\ell_v(t)\ge\ell_v(0)\) throughout, since lower values on both sides would contradict quasiconvexity at zero. On that half the function is nondecreasing away from zero, by quasiconvexity between zero and each farther point. Its total variation is at most \(\Delta\).

The directional numerator \(A_v(t)=Q(c+rtv)\ell'_v(t)\) is a polynomial of degree at most \(D\), by the displayed gradient formula. Its integral of absolute value over the chosen half is at most \(2Q(c)\Delta\). For any real polynomial \(A\) of degree at most \(D\) on a unit interval, Markov's inequality bounds its derivative by \(2D^2\|A\|_\infty\). On a subinterval of length at least \(1/(4D^2)\) adjacent to a maximizer of \(|A|\), its magnitude is at least \(\|A\|_\infty/2\). Hence \(\|A_v\|_\infty\le16D^2 Q(c)\Delta\) on the half, endpoints included.

At the endpoint zero, iterated Markov bounds the \(j\)-th derivative of \(A_v\) by \((2D^2)^j\|A_v\|_\infty\). The Taylor polynomial therefore gives \(|A_v(t)|\le 32D^2 Q(c)\Delta\) for complex \(|t|\le s=1/(256D^2)\). Divide by \(Q(c+rtv)\) on the disk and integrate from zero to \(t\). It follows that \(|\ell_v(t)-\ell(c)|\le\Delta/4\) on that disk for the branch based at \(c\).

Cauchy's bound now controls the real diagonal evaluations of the degree-\(j\) Taylor coefficient of \(\ell(c+rz)\) by \((\Delta/4)s^{-j}\) for \(j\ge1\). The real polarization formula for a symmetric \(j\)-linear form loses at most \(j^j/j!\le\mathrm e^j\) from the diagonal norm to its operator norm. Expanding complex inputs into real and imaginary parts costs at most another \(2^j\). At \(\|z\|_\infty\le s/16\) the geometric sum is bounded by \(\Delta/4\), since \(2\mathrm e/16<1/2\). The analytic branch exists there by (1). At \(\Delta=0\) all the nonconstant jets vanish. In the original normalized coordinates we have proved the bound
\[
        |W(c+z)|\le \exp U,\qquad
        \|z\|_\infty\le \rho=\frac{r}{4096D^2}.                    \tag{2}
\]
The result uses the variation of the **joint** log weight. Factorwise maxima could have come from different vertices.

## Lattice sums, scale and output

Use the support-hull, lattice polynomial-sum and pivot procedures in the prior polygon Gram theorem. For a written polynomial mark \(P_0\) they find the hull \(K\) of the actual sites with \(P_0\ne0\), including its vertices or an emptiness certificate, in polynomial bit work. Its lattice sites added on taking the hull have zero mark. Work inside each input simplex with disjoint lattice ownership. Evaluate a point directly and use one independent coordinate on a segment. At vertices of nonempty hulls evaluate \(H+\sum_i e_i\log p_i\) to a fixed additive fraction of a bit to select a scientific scale within a fixed factor of the attained maximum of \(W\). Positive rational site readings, field evaluations, and exponents have polynomial bit height. The necessary guard precision includes the bit lengths of the \(e_i\). The scale exponent can be numerically large and has polynomial binary length. [Support hull, signed sums and simultaneous pivot-frame construction](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)

On a support-hull simplex bin the independent positive barycentric coordinates with multiplicative ratio at most \(1+\rho/64\), holding zero coordinates fixed. Exclude a largest coordinate at each site with deterministic tie handling. The full bin midpoints then have \(\lambda_0(c)\ge1/4\), because the site's largest coordinate is at least \(1/3\) and the summed displacement is at most \(\rho/64\). Every site in the cell is within half the disk radii in (2) in normalized coordinates. Nonzero lattice barycentric coordinates have polynomial-bit lower bounds from simplex denominators, so the number of rational cells and their heights are polynomial in the input and \(1/\rho\). Nonsingleton interval boundaries can be obtained via integer powers of the chosen rational bin ratio with polynomial bit length. The earlier lattice summation procedure handles the disjoint clipped faces.

On each cell approximate \(W\) relative to the selected scale by its rectangular Taylor jet. By (2) and the half-radius bound, Cauchy gives a uniform truncation error of order \(2^{-T}\) times the maximum-to-scale ratio for degree \(T\) per coordinate. Pay \(b\), the log of a bounding site count, the log magnitude bound for \(P_0\), and the log of any admitted maximum-to-scale ratio. For the jet at rational \(c\), expand
\[
 \frac{W(c+\xi)}{W(c)}
 =\exp\!\big(H(c+\xi)-H(c)\big)
     \prod_i\left(1+\frac{p_i(c+\xi)-p_i(c)}{p_i(c)}\right)^{e_i}.
\]
The increments have zero constant term. Total degrees through \(2T\) suffice in dimension two. The exponential uses factorials through \(2T\), and the binomial factors use \(\binom{e_i}{j}\) of \(O(T\log(2+|e_i|+T))\) bits for \(j\le2T\). Rational centers, input coefficients, reciprocal \(p_i(c)\) and coordinate substitutions have polynomial bit heights. Each factor's increment denominators can be cleared to power \(2T\), with their product as a common denominator across the factors. In fixed dimension the coefficient bit lengths and the number of monomials are polynomial in the charged inputs. Sum the resulting polynomial times the mark exactly by fixed-dimensional lattice polynomial summation. Finally evaluate \(W(c)\) divided by the scale via its logarithm, with guard bits covering the exact rational cell sum. A negligible ratio can be dropped within the assigned absolute budget. This avoids expanding binary powers or exponentials of large rational values.

For a scalar energy \(|P_0|^2\), clear coefficient denominators to ensure a nonzero site has squared magnitude at least one. A maximizing support vertex then bounds the normalized total below by a positive constant, turning additive accuracy into relative accuracy. For complex signed marks the direct guarantee is absolute at the supplied scale. For a whole Gram, successively acquire, across all pieces, linearly independent actual evaluation rows at within a factor two of the heaviest eligible weight. In the resulting pivot coordinates, scaled by the square roots of the pivot weights up to a factor two, those rows contribute a Gram of at least \(I/4\). Each cross-entry mark has its own support hull and vertex-to-pivot-product scale ratio bounded by a constant, as in the cited construction. Equation (2) applies anew on each such hull. Polynomially many absolute guard bits then give the spectral relative error after undoing the congruence. The algorithm retains binary scientific exponents in this final representation. It applies to polygonal lattice sums with the certified regularity and real shape specified above.
