# Layer-cake angles for projected polynomial tensors

Alexander Kolpakov — Thanksgiving 2026

A function that is polynomial on a fixed number of arithmetic intervals loses little squared norm when projected onto simultaneous zero residue-class margins, provided the prime divisors of the ambient modulus are large. The bound depends on the number of pieces and the degree, but not on coefficient heights or the lengths of the intervals. It holds on the whole polynomial space at once. Consequently it tensorizes for arbitrary coefficient tensors, including entangled ones. The argument is an exact finite layer-cake calculation; it does not require the factors in order to state the bound, and does not claim to compute the hidden projection.

## Residue margins and the projection

Let \(n\) be an odd composite integer and give \(\mathbb Z/n\mathbb Z\) normalized counting measure. Write \(\mathcal P(n)\) for its distinct prime divisors. For \(r\in\mathcal P(n)\), define
\[
 A_r f(x)=\frac r n\sum_{y\equiv x\pmod r}f(y),\qquad
 Jf=\frac1n\sum_y f(y),\qquad B_r=A_r-J.
\]
These are the margins at the prime residue fields, also when \(n\) has repeated prime factors. Each \(B_r\) is an orthogonal projection. The Chinese remainder theorem gives \(A_rA_s=J\) for distinct prime bases \(r,s\), hence \(B_rB_s=0\). The orthogonal projection onto simultaneous zero margins is
\[
 \Pi=I-J-\sum_{r\in\mathcal P(n)}B_r.
 \tag{1}
\]
For a centered function, \(Jf=0\), its exact loss is therefore
\[
 \|f\|_2^2-\|\Pi f\|_2^2
   =\sum_{r\in\mathcal P(n)}\|B_rf\|_2^2.
 \tag{2}
\]

There is a divisor interpretation for one physical coordinate. The translate \((X-a)(X-a-1)\) has simple zeros at \(a,a+1\). If an integer coefficient array has residue margins \(m_j\) modulo an odd prime \(r\), the resulting finite divisor has coefficients \(m_j+m_{j-1}\). Their simultaneous vanishing forces all \(m_j=0\), because the cycle length is odd and the coefficients are integers. The pole at infinity then vanishes too. Thus the complex span of the integer simultaneous relation lattice is exactly the range of (1). Repeated prime powers do not alter this statement about the residue-field fibers.

An arithmetic interval means an ordered set
\[
 I=\{a+vt\bmod n:0\le t<H\},\qquad
 0\le H\le n,\quad \gcd(v,n)=1.
\]
It has no repeated sites. A sign-monotone piece is a real function supported on such an interval whose values along the indicated order are monotone and have one sign; zero values are allowed. Different pieces may use different unit strides.

**Theorem 1.** Suppose a real centered \(f\) is the sum of \(M\) sign-monotone pieces with disjoint supports. Then
\[
 \|\Pi f\|_2^2\ge
 \left(1-M\sum_{r\in\mathcal P(n)}\frac r n\right)\|f\|_2^2.
 \tag{3}
\]
For a complex function, apply the hypothesis to its real and imaginary parts, with piece counts \(M_1,M_2\); one may use \(M=\max(M_1,M_2)\). In every case the lower bound can be replaced by zero if its displayed coefficient is negative.

If every prime divisor exceeds \(P_0\ge2\), then
\[
 \sum_{r\in\mathcal P(n)}\frac r n\le\frac2{P_0},
 \qquad
 \|\Pi f\|_2^2\ge(1-2M/P_0)\|f\|_2^2.
 \tag{4}
\]
This includes prime powers. Indeed, for \(n=r^a\), \(a\ge2\), the sum is at most \(1/r\). With two distinct prime bases the squarefree sum is \(1/r+1/s\le2/P_0\). Adding another prime \(t\) replaces a previous sum \(S\) by \((S+1/N)/t\), where \(N\) is the previous squarefree product; this preserves the bound. Repeated exponents only increase the denominator.

## The exact layer-cake calculation

For any function on the circle write its centered residue counts as
\[
 C_r f(j)=\sum_{x\equiv j\pmod r}f(x)-\frac1r\sum_x f(x).
\]
Here the norm of the count vector is the unnormalized sum over its \(r\) entries. Consider two prefixes of lengths \(H,H'\) with the same initial site and stride. Put \(u=H\bmod r\) and \(u'=H'\bmod r\). Their full periods contribute only constants. Their remaining arcs have the same initial site in the cyclic order induced by the stride and are nested. Consequently
\[
 \left\langle C_r1_{I_H},C_r1_{I_{H'}}\right\rangle
 =\min(u,u')-\frac{uu'}r,
 \qquad
 0\le\min(u,u')-\frac{uu'}r\le\min(H,H').
 \tag{5}
\]
The physical, unnormalized Gram entry of the two prefixes is \(\min(H,H')\).

A nonnegative decreasing sequence is a nonnegative linear combination of its prefix indicators: take successive downward differences of its values. A nonnegative increasing sequence is treated by reversing the order. Expanding the squared norm and using (5) term by term proves
\[
 \sum_{j<r}|C_rg(j)|^2\le\sum_{x<n}|g(x)|^2
 \tag{6}
\]
for a single sign-monotone piece. A negative sign has no effect on this inequality. This is the finite nested-set version of the usual layer-cake representation; see Elliott H. Lieb and Michael Loss, *Analysis*, second edition, American Mathematical Society, 2001, Theorem 1.13 ([author's book page](https://loss.math.gatech.edu/Analysis.html)).

If \(f=\sum_{i=1}^M g_i\), Hilbert-space Cauchy–Schwarz and disjoint support give
\[
 \sum_{j<r}|C_rf(j)|^2
 \le M\sum_i\sum_{j<r}|C_rg_i(j)|^2
 \le M\sum_x|f(x)|^2.
 \tag{7}
\]
The averaging normalization is important:
\[
 \|B_rf\|_2^2
   =\frac r{n^2}\sum_{j<r}|C_rf(j)|^2
   \le M\frac r n\|f\|_2^2.
 \tag{8}
\]
Combining (8) with (2) proves Theorem 1. The real operator \(B_r\) acts separately on the real and imaginary parts, proving the stated complex version.

## Uniform polynomial spaces and their tensor products

Fix a disjoint partition of the whole circle into \(K\) arithmetic intervals. On each interval let the value be a polynomial of degree at most \(d\) in its ordered integer parameter. Subtract the global mean. This operation preserves the degree bound and the partition because the pieces cover the entire domain. For a support-only description one must instead include the complementary pieces, or assume the function was already centered.

A nonzero real polynomial of degree \(d\ge1\) has at most \(d\) real zeros and its derivative at most \(d-1\). Cutting at these locations gives at most \(2d\) intervals of constant sign and monotonicity. Restricting to the integer sites and assigning zero sites to adjacent pieces gives the same bound; identically zero pieces can be omitted. For degree zero use one piece. Thus every complex function in this fixed centered space satisfies (3) with
\[
 M=K\max(1,2d).
 \tag{9}
\]
The roots, and therefore the monotone subdivisions, may depend on the coefficients. Only their uniform number is used. Neither coefficient heights nor cancellation among coefficients appears in (9).

Choose any finite spanning list \(f_1,\ldots,f_b\) for the space, including redundant or zero directions if convenient. Let \(G\) be its physical Gram matrix and \(G_\Pi\) its projected Gram matrix. With
\[
 \theta=M\sum_{r\in\mathcal P(n)}r/n,
 \qquad \lambda=\max(0,1-\theta),
\]
the bound for every coefficient vector is precisely the positive-semidefinite order statement
\[
                 \lambda G\preceq G_\Pi\preceq G.
 \tag{10}
\]
No inversion of a possibly singular Gram matrix is needed.

Now take \(t\) such spaces, allowing different moduli, partitions and degrees, and write their data as \(G_j,G_{\Pi,j},\lambda_j\). For every coefficient tensor \(c\),
\[
 c^*\left(\bigotimes_{j=1}^tG_{\Pi,j}\right)c
 \ge\left(\prod_{j=1}^t\lambda_j\right)
 c^*\left(\bigotimes_{j=1}^tG_j\right)c.
 \tag{11}
\]
Indeed a tensor product of positive-semidefinite matrices is positive semidefinite, as follows by tensoring their square roots. Expand \(G_{\Pi,j}=\lambda_jG_j+H_j\), \(H_j\succeq0\), and retain the term with no \(H_j\). This proves (11) without assuming that \(c\) is a product tensor. It also applies to mixtures of coefficient tensors by linearity. For the general positive-matrix framework see Rajendra Bhatia, *Positive Definite Matrices*, Princeton University Press, 2007 ([publisher DOI](https://doi.org/10.1515/9781400827787)).

Equation (11) concerns the tensor product of the one-dimensional projections. When all moduli equal \(n\), a second operator projects functions on \((\mathbb Z/n)^t\) onto zero margins at each full residue vector modulo \(r\). Its margin operator is \(A_r^{\otimes t}\). The range of \(\Pi^{\otimes t}\) lies in every kernel of \(A_r^{\otimes t}\), so this second orthogonal projection retains at least as much norm. Therefore (11) remains a lower bound for it on the stated tensor space, although the two projectors are generally different.

## Why the number of pieces must be paid

Let \(n=pq\) and take \(g(x)=1_{p\mid x}\). It is the sum of \(q\) singleton pieces. Direct counting gives
\[
 \frac{\sum_{j<p}|C_pg(j)|^2}{\sum_x|g(x)|^2}
      =q(1-1/p).
 \tag{12}
\]
Thus the factor \(M\) in (7) cannot be replaced by an absolute constant. After centering, \(f=g-1/p\) is entirely in the image of \(B_p\), so \(\Pi f=0\). In canonical order it has \(2q\) constant sign-monotone pieces, consisting of the positive singletons and the intervening negative runs. Increasing piece complexity can therefore destroy the angle bound even for bounded-height, degree-zero profiles. This is a limitation of the class, not a factoring lower bound.

## Exact finite controls and scope

A preregistered standard-library Python suite used exact integers and rational numbers throughout. It checked (5) on 49,920 prefix pairs at primes \(3,5,7,11,13,17\), including multiple full periods, two starts and two unit strides. On moduli \(35,45,75,105,143,225,385,1573\), it checked 288 monotone profiles, exact idempotence and cross-orthogonality of the local projections, and 96 full-space inequalities (10). The spaces used one, two or three partition pieces and degrees zero through three. Positive-semidefiniteness was checked by rational elimination, so these grades cover every coefficient combination in each finite space; 67 had a strict retention lower bound. Another 96 complex profiles used large integer coefficients.

The tensor check used centered degree-two spaces at \(n=143\) and \(n=1573\), with coefficient matrix \(\left(\begin{smallmatrix}1&2\\3&-1\end{smallmatrix}\right)\), of determinant \(-7\). Its guaranteed retention was \(69419/224939\); its exact measured retention was \(16803597297786110/17029801330697247\). Three fixtures checked (12) and the centered complete-loss example. Two independent final executions produced byte-identical results, SHA-256 `c6181d96ed44fa33e65f13e9af5e322dff204a73b916f5f265972dcfe848573b`.

The finite program uses the native factors to construct and grade the projection. The theorem is an angle and Gram statement; it supplies neither prescribed-site values of the hidden projector nor a sampler from every projected polynomial profile. Those are separate arithmetic tasks. All norm and tensor conclusions above are unconditional mathematical inequalities.
