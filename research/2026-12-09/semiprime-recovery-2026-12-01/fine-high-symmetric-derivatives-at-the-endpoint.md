# Fine high symmetric derivatives at the endpoint

This is a source for individual endpoint derivatives, not for their positive outer reconstruction integral. No numerical target or factoring fixture is used.

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and let positive integers \(E,j\) be written in binary, with
\[
                         j\ge E,\qquad P=E+j\ge N.                 \tag{1}
\]
Let \(\Omega\) be the integer sites in a written axis rectangle, intersected with
\[
                  2\le x<y\le N-1,\qquad xy\ge N.
\]
Rational rectangle endpoints are tightened to integer endpoints first. The rectangle and exponents are charged. For every integer \(b\ge1\), there is a deterministic algorithm computing
\[
 Z=\sum_{(x,y)\in\Omega}W(x,y),\qquad
 W(x,y)=\frac{(y-x)^{2j}}{(xy)^P},                              \tag{2}
\]
to relative error \(2^{-b}\) in bit work polynomial in \(b,L,\log(E+1),\log(j+1)\) and the rectangle description. It detects emptiness exactly. A positive answer is returned in binary scientific notation, with its signed exponent written in binary.

For \(s=x+y,d=y-x\), the derivative of
\[
 G(t)=\sum_{\Omega}(4N)^E(s^2-td^2)^{-E}
\]
at \(t=1\) is
\[
                 G^{(j)}(1)=(E)_j(4N)^E4^{-P}Z.                \tag{3}
\]
The same result therefore evaluates this high derivative finely. The scalar in (3) is handled through logarithms, without expanding a binary-large factorial. A symmetric rectangle can be split into its two ordered orientations; the diagonal contributes zero when \(j\ge1\).

The result is narrower than the existing coarse-relative convex-level source for arbitrary rational parameters. Its proof uses monotonicity specific to \(t=1\), the numerical inequality \(P\ge N\), and axis rectangles. It does not apply unchanged to arbitrary polygons, cosets, or \(t<1\).

## An explicit corner and a short row inventory

Write the tightened bounds as \(a\le x\le A\), \(c\le y\le C\), already clipped to \([2,N-1]\). If any interval is empty, return zero. Put
\[
                        x_0=\max(a,\lceil N/C\rceil).
\]
The domain is empty exactly when \(x_0>A\) or \(x_0>C-1\). Otherwise \((x_0,C)\) is admitted. Indeed each row's exact admitted interval is
\[
             \max(c,x+1,\lceil N/x\rceil)\le y\le C.            \tag{4}
\]
These endpoints use ordinary integer division; no factor or fractional optimization oracle is required.

The logarithmic derivatives are
\[
 \partial_x\log W=-\frac{2j}{y-x}-\frac P x<0,
 \qquad
 \partial_y\log W=\frac{j-E}{y}+
                         \frac{2jx}{y(y-x)}>0.                \tag{5}
\]
Consequently \(M=W(x_0,C)\) is the actual maximum, so \(Z\ge M\). More specifically, at every admitted site,
\[
 W(x,y)\le W(x,C)
       \le (x_0/x)^P M.                                      \tag{6}
\]
The second inequality also uses \(C-x\le C-x_0\).

Choose the explicit integer \(T=b+2L+20\). If \(2T\ge P\), retain every possible row. This is polynomial work: \(N\le P\le2T\). Otherwise retain only
\[
             x_0\le x\le\min(A,C-1,x_0+2T).
\]
For any omitted row, \(x-x_0>2T\). Since \(x_0\le N\le P\) and \(2T/P<1\),
\[
 P\log(x/x_0)>P\log(1+2T/P)\ge T,
\]
using \(\log(1+z)\ge z/2\) for \(0\le z\le1\). There are fewer than \(N^2\) sites. Equations (6) and the choice of \(T\) bound all omitted rows by
\[
                 N^2e^{-T}M<2^{-b-15}M\le2^{-b-15}Z.          \tag{7}
\]
Thus only \(O(b+L)\) rows remain, including failed or empty rows. The cutoff uses no approximate exponential or unknown useful parameter.

## A fine one-dimensional row sum

Fix a retained row \(x\), and let its nonempty interval (4) be \([B,C]\). The factor \(x^{-P}\) is constant. Set
\[
 f(y)=(y-x)^{2j}y^{-P},\quad g(y)=\log f(y),\quad
 D(y)=g'(y)=\frac{j-E}{y}+\frac{2jx}{y(y-x)}.                  \tag{8}
\]
For real \(y>x\), \(D>0\) and \(D\) is decreasing. The row maximum is exactly \(f(C)\).

Put \(T_1=b+L+20\). Retain an integer terminal interval \([B',C]\) satisfying
\[
 g(C)-g(y)\le T_1+1\quad(B'\le y\le C),
 \qquad
 g(C)-g(y)\ge T_1-1\quad(B\le y<B').                         \tag{9}
\]
Here is a paid construction. If the lower endpoint has gap at most \(T_1\), up to a certified absolute uncertainty \(1/4\), use it. Otherwise bisect integer positions. Compute each gap to absolute error \(1/4\); continue toward its definite side when its error interval does not contain \(T_1\). If the interval contains \(T_1\), use that position as \(B'\). If the two bracket positions become adjacent, use the upper position. Monotonicity gives (9), with the stated slack. This uses \(O(L)\) logarithm evaluations with guard bits for the binary exponents. If all sites are retained, the second assertion is vacuous.

All discarded row sites contribute at most \(Ne^{-T_1+1}f(C)<2^{-b-15}f(C)\). The retained row therefore needs a fine approximation only on an interval where its logarithmic variation is \(O(b+L)\).

Partition the integer values of \(q=y-x\) into disjoint consecutive panels using the rational geometric thresholds \((33/32)^h\), starting at \(1\), with deterministic boundary ownership. Empty panels are discarded. There are \(O(L)\) panels and their endpoints have polynomial bit length. Intersect with \([B',C]\). Each resulting integer panel \([l,r]\) satisfies
\[
                         r-l\le(l-x)/32.                     \tag{10}
\]
Evaluate a singleton directly. For a nonsingleton panel take its rational center \(c_0=(l+r)/2\) and the complex disk of radius \(r-l\). Every integer site in the panel lies within half that radius. The disk is pole-free and its real parts are greater than \(x\).

We claim the uniform normalized holomorphic bound
\[
                  |f(z)|/f(C)\le\exp(C_0(T_1+1))              \tag{11}
\]
on this disk, for an absolute constant \(C_0\). The bound is independent of the numerical exponents. For \(z=u+iv\), direct calculation gives
\[
\begin{split}
 \log|f(z)|-g(u)
 &=j\{\log(1+v^2/(u-x)^2)-\log(1+v^2/u^2)\}
       +\tfrac{j-E}{2}\log(1+v^2/u^2)\\
 &\le v^2\{j[(u-x)^{-2}-u^{-2}]+(j-E)/(2u^2)\}
 \le v^2D(u)/(u-x).                                         \tag{12}
\end{split}
\]
The first inequality uses \(\log(1+A)-\log(1+B)\le A-B\) for \(A\ge B\ge0\); the final inequality follows termwise from (8). Condition (10) makes \(u-x\) comparable to \(l-x\), and every positive summand in \(D(u)\) comparable, within an absolute factor, to its value at \(r\). Also
\[
             (r-l)D(r)\le g(r)-g(l)\le T_1+1.
\]
Thus (12) is \(O(T_1+1)\). The small real extension of the disk past \(r\) increases \(g\) by at most an absolute multiple of \((r-l)D(r)\); for real parts at most \(r\), monotonicity gives \(g(u)\le g(C)\). This proves (11).

Cauchy's estimate now bounds the error after degree \(n\) in the Taylor series at \(c_0\), normalized by \(f(C)\), by
\[
                    2\exp(C_0(T_1+1))2^{-n}
\]
at every panel site. Choose \(n=O(b+L)\), with a sufficiently large fixed constant, so that summing the error over at most \(N\) sites gives less than \(2^{-b-12}f(C)\). The panel inventory is disjoint, so the same pointwise error budget covers every panel.

The Taylor coefficients are acquired from
\[
 \frac{f(c_0+\xi)}{f(c_0)}
    =(1+\xi/(c_0-x))^{2j}(1+\xi/c_0)^{-P}.                   \tag{13}
\]
Through degree \(n\), the binomial coefficients have \(O(n\log(2+j+P+n))\) bits. All denominators, coefficient growth, and affine substitutions have polynomial bit length in the charged input and \(n\). Sum the rational Taylor polynomial exactly over the integer panel using power sums, or Faulhaber's recurrence. Its number of terms and coefficient heights are polynomial. Only afterward multiply by \(f(c_0)/f(C)\), computed to the charged absolute precision from its logarithm. This scalar is at most one; sufficiently tiny scalars can be discarded after allowing for the written height of the exact rational polynomial sum. No expanded value of a binary-large power is written.

Adding panels and the cutoff tail gives the row sum relative to its known scale \(f(C)\), with absolute error less than \(2^{-b-10}f(C)\). Since the row includes its maximum, this is also a relative guarantee. Restore \(x^{-P}\) in scientific notation.

## Assembly, marks, and scope

All retained row sums are positive. Their relative error bounds therefore add against their total; ordinary positive scientific-notation summation needs only an additional polynomial number of guard bits. Include the row-inventory tail (7). The displayed slack gives total relative error below \(2^{-b}\). The number of rows and panels, Taylor degrees, logarithm precisions, and exact rational heights are all polynomial in the theorem's input.

For (3), evaluate \(\log(E)_j=\log\Gamma(E+j)-\log\Gamma(E)\), using the finite Stirling-and-shift procedure already written in the beta-source note; alternatively the derivative scalar can be retained symbolically as a separate normalized output. Its requested logarithmic accuracy takes polynomial bit work in the binary arguments and accuracy bits. This common positive scale does not change the relative error.

The same proof permits a written rational polynomial mark strictly positive at every admitted site, such as \(x^2\), \(y^2\), or \(x^2+y^2\), with its numerical degree and coefficient lengths charged. Clear a positive common denominator of its coefficients. The scaled mark then takes positive integer values on admitted sites, so it is at least one at the known mode. If its degree is \(d\) and the sum of absolute values of the cleared coefficients is at most \(2^B\), its maximum is at most \(2^B N^d\). Increase the tail and Taylor budgets by \(O(B+dL)\), multiply the Taylor polynomials by the ordinary mark, and use the same exact power sums. Restore the cleared denominator at the end. This statement does not cover a binary-large numerical degree, a mark vanishing at the known mode, or a signed mark whose total may cancel.

The coarse convex-level source allows much more general convex guards and parameters, but charges inverse relative error. The present fine endpoint source avoids its curved counting problem by retaining a polynomial inventory of physical rows, each with the exact interval endpoint (4). At \(t<1\), row weights can have an interior maximum below their legal lower endpoint, and the corner argument (5)--(6) no longer applies. Consequently this theorem neither supplies the required outer integral nor establishes fine relative evaluation at every rational parameter.

Sources used: the derivative and logarithmic Gamma conventions in the [beta-source note](beta-mixture-of-convex-affine-queries.md); the [coarse convex-level source](../convex-levels-of-products-with-binary-powers.md); and the distinction between ordinary polynomial marks and binary numerator powers in the [fine real-affine polygon source](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md). The row truncation and the joint complex estimate (12) are the operations added here.
