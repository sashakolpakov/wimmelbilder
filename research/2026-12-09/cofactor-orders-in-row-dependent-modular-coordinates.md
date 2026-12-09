# Recovering factor pairs from bit orders in modular coordinates

A short list of promising labels can be computed in coordinates that depend on the unknown row operand. To use those labels, their preimages on \(xy=N\) must be recoverable without testing every row. For a family of fractional-linear coordinate changes this recovery reduces to solving explicitly acquired integer lines against the product. A two-dimensional lattice minimizes the rectangular span that bounds the number of levels per label. The actual number also depends on the residue and interval endpoints.

## From transformed bits to a modular line

Fix \(N>1\), a written interval \(I\) for \(x\), and \(y=y_0+D u\) with \(D>0,\ 0\le u<R=2^n\). The domains consist of proper operand candidates. For \(n=0\), test the unique \(y\). All endpoints, integer coefficients, \(n\), and any further verification conditions are included in the work. For \(n\ge1\) let \(a(x),b(x),c(x),d(x)\) be affine integer functions, writing \(a(x)=a_1x+a_0\) and likewise for the others. Use the label

\[
 z=[(a(x)u+b(x))/(c(x)u+d(x))]_R .
\]

For every allowed \(x\), require \(c(x)\) even, \(d(x)\) odd and \(a(x)d(x)-b(x)c(x)\) odd. It suffices to check the attained parities of \(x\). These conditions make every denominator a unit and give a permutation of the full row. The difference at \(u,v\) equals the determinant times \(u-v\) divided by the two unit denominators, so distinct inputs have distinct labels. An affine example is \(z=[(s x+b_0)u+c_1'x+d_0']_R\) with odd row slope. Fractional-linear examples include \(z=u/(1+2u)\bmod 8\), whose values at \(0,1,2\) are \(0,3,2\).

Assume a paid finite list of labels contains the label of a genuine pair. One way to acquire it is the bit-order theorem applied in the \(z\) bits. Every comparison word is present by the row permutation. The monotonicity promise, and any degree bound on a coherent numerator, concern these transformed bits. Hashes or clipped row domains require independent justification for keeping the comparison words. Charge the complete list construction, including repeated labels if processed repeatedly. [Acquisition from unknown bit orders](finding-hidden-positive-denominators-and-monotone-operand-orders.md)

For a candidate \(z\), put \(A_i=a_i-zc_i,\ B_i=b_i-zd_i\). Cross-multiplication gives \((A_1x+A_0)u+B_1x+B_0=0\bmod R\). Multiply by \(D\), substitute \(Du=y-y_0\), and use the exact product. The resulting constraint is

\[
 \beta y+\gamma x\equiv K\pmod M,\qquad
 M=DR,\quad \beta=A_0,\quad \gamma=DB_1-y_0A_1,\quad
 K=y_0A_0-A_1N-DB_0 .
\]

On a true strided pair the algebra is reversible, including even \(D\), because \(M=DR\). A necessary line can still be used if it has extra solutions. Every result is checked for range, stride, properness, the original label and exact multiplication.

## Choosing the line with smallest rectangular span

Let \(\Delta Y=D(R-1)\), and let \(\Delta X\) be the difference of the extreme allowed \(x\) values. Handle empty or singleton ranges directly. A chosen normal \((p,q)\ne(0,0)\) in

\[
 \Lambda=M\mathbb Z^2+\mathbb Z(\beta,\gamma)
\]

has a multiplier \(v\) with \((p,q)\equiv v(\beta,\gamma)\bmod M\). Thus the true pairs with this label satisfy \(p y+q x\equiv vK\bmod M\). A nonunit \(v\) is allowed because only retention of the true pairs is required. Compute the least and greatest values of \(p y+q x\) from the endpoints with the appropriate signs. Their difference is exactly \(W=\Delta Y|p|+\Delta X|q|\) on the Cartesian box. The intervening interval contains at most \(1+\lfloor W/M\rfloor\) intercepts congruent to \(vK\); enumerate their actual integer index interval by ceiling and floor division. For \(p q\ne0\), each intercept \(k\) gives \(q x^2-kx+pN=0\), solved with exact square and divisibility tests. If one coefficient vanishes, solve the fixed-coordinate equation and divide \(N\). Each nonzero line contributes at most two proper pairs.

The minimum of \(W\) over \(\Lambda\setminus\{0\}\) is computable in polynomial bit work. Scale the two coordinates of the three lattice generators by \(\Delta Y,\Delta X>0\), take an integer lattice basis, and apply two-dimensional LLL with parameter \(3/4\). For its reduced basis \(g_1,g_2\), write \(g_2=\mu g_1+g_2^*\), with \(g_2^*\perp g_1\). Then \(|\mu|\le1/2,\ \|g_2^*\|_2\ge\|g_1\|_2/\sqrt2\). The shortest nonzero vector in the weighted problem is the shortest in the ordinary one-norm of this scaled lattice. Its Euclidean norm is at most \(\|g_1\|_1\le\sqrt2\|g_1\|_2\). Writing it as \(i g_1+j g_2\) gives \(|j|\le2,\ |i+j\mu|\le\sqrt2\), hence \(|i|\le2\). Test all nonzero pairs of integers in this constant box. Undo the scaling and recover the multiplier through the basis operations or by solving \(v\beta=p,\ v\gamma=q\bmod M\) with extended gcd and generalized CRT. All dimensions are fixed, with bit costs polynomial in the written coefficients, operand lengths, and modulus bit length. [LLL reduction conditions, §1](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

The resulting work, beyond constructing the label list, is polynomial bit work times \(\sum_z(1+W_z/M)\) using the measured minimum \(W_z\) separately for each label. Trying just \((\beta,\gamma)\) gives an explicit baseline for any nonzero written normal. The vectors \((M,0),(0,M)\) always supply the direct enumeration of the shorter physical span. When \(\beta=\gamma=0\bmod M\), an inconsistent residue may be discarded; a consistent one leaves only this baseline under the stated normalization. A zero vector is never counted as a successful line. For example, take \(D=1\), odd \(x\) and \(z=[x u+x y_0-N]_R\). The label zero is shared by every genuine product and gives a tautology. Conversely a sum label \([x+y-s]_R\) reduces to the explicit lines \(x+y=s+z+jR\), often only a few per label on balanced boxes. Placing a true pair in a small discovered label list on every input while also maintaining affordable total line spans remains an arithmetic coverage requirement.
