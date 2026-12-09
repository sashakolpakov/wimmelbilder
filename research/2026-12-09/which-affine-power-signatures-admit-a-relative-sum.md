# Which affine power signatures admit a relative sum?

Fix an integer vector \(\alpha\). The input consists of rational affine forms \(L_i\) positive throughout a bounded convex planar domain \(D\), a binary integer \(m\ge1\), a written rational bounding box, and a semialgebraic formula for \(D\). Charge the formula length, numerical polynomial degrees and coefficient bit lengths, with a fixed total number of real variables including quantified variables. In the given integer coordinates put

\[
 P(z)=\prod_i L_i(z)^{\alpha_i},\qquad
 Z=\sum_{z\in D\cap\mathbb Z^2} P(z)^m .
\]

There is a deterministic fully polynomial relative approximation scheme for every input with the fixed signature in either of the following cases. On nonempty lattice domains there is also an exact sampler from the weights in expected polynomial bit work.

* All entries of \(\alpha\) are nonnegative.
* There is one negative entry \(-B\), and the sum of the positive entries is at most \(B\).

For every other fixed signature, a factor-two approximation to \(Z\) is NP-hard. This already holds on the intersection of a box and one convex quadratic inequality, with all readings arbitrarily close to one. The relative estimates throughout use a mantissa and binary-encoded signed exponent. An empty lattice domain has exact sum zero.

## The tractable signatures have convex upper level sets

In the first case \(\log P\) is concave, including the constant case. In the second, write \(A=\sum_{\alpha_i>0}\alpha_i\) and \(V\) for the form with exponent \(-B\). For any rational \(t>0\) the inequality \(P\ge t\) is equivalent to

\[
 \left(\prod_{\alpha_i>0} L_i^{\alpha_i/B}\right)
           1^{1-A/B}\ \ge\ t^{1/B} V .
\]

The left side is a concave weighted geometric mean of positive affine functions, with weights summing to one. Thus each level is convex, also when \(A=B\) or \(A=0\). For actual computation clear the denominators in \(P\ge t\) using positivity. The resulting polynomial inequality has degree bounded by the fixed signature. Intersect it with \(D\) for lattice feasibility, membership and integer linear optimization. Fixed-dimensional semialgebraic integer optimization applies to strict as well as weak domain comparisons. The bounding box ensures that a nonempty lattice set attains its extrema. [Khachiyan and Porkolab, Theorem 1.2](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2)

There is no need to expand any polynomial to degree \(m\). From the bounding box and the rational coefficients find a polynomial-size numerical bound \(D_0\) on \(|\log_2 P|\) at lattice sites. For each form a common coefficient denominator bounds its smallest positive lattice reading from below, and the box bounds its magnitude from above. For a grid step \(0<h\le1\) and requested level \(2^j\) of \(P^m\), compute a positive dyadic \(t_j\) between \(2^{(j-h/4)/m}\) and \(2^{j/m}\). Approximate the exponential at the midpoint in log scale with relative error at most \(h/(100m)\). Over the search range \(|j|\le mD_0+O(1)\), this needs polynomial bit work in \(D_0,\log m\), the encoding of \(j,h\), and \(\log(1/h)\). For levels \(j\) spaced by \(h\), the thresholds are strictly ordered. The convex cap \(D\cap\{P\ge t_j\}\) includes every site of weight at least \(2^j\), and every site in it has weight at least \(2^{j-h/4}\).

These caps supply the integer supports, membership and rational-line slices used by the planar relative counting scheme. Its triangle and boundary estimates use the convex hull of the admitted lattice sites. They apply to a bounded convex domain with the stated support operations, including one with a strict boundary. It first brackets the maximum by binary search in the log scale. For \(h\) of order \(\varepsilon\) it counts caps on \(O(h^{-1}\log(2B_0/\varepsilon))\) levels below that maximum, where \(B_0\) bounds the number of box sites. The omitted bottom levels have total weight \(O(\varepsilon Z)\). The cap relaxation is within the tolerance of the relative count proof. A threshold below the bracket can also be replaced by the whole domain when \(j\le-mD_0\). The result costs polynomial bit work in the input and \(1/\varepsilon\). At dyadic levels the exact vertical rejection sampler uses the same operations and pointwise log evaluation with guard bits for \(m\). Its precision refinements and rejected trials are included in its expected cost. [Deterministic cap counts and relative summation](convex-levels-of-products-with-binary-powers.md) · [Exact vertical rejection sampler](exact-sampling-from-convex-lattice-levels.md)

## Every remaining signature has a two-form reduction

If there are two negative entries, take them for \(A,B\) and set all other readings to one. In the remaining case take \(B\) to be the sole negative entry, and set every positive reading equal to the same form, giving their sum \(A>|B|\) as its exponent. In both cases the effective fixed exponents \(A,B\) are nonzero and

\[
 c=-AB(A+B)/2>0 .
\]

Start from the Manders–Adleman problem of deciding whether \(H(x,y)=a x^2+b y=C\) has a nonnegative integer solution. Its inputs are binary nonnegative integers. Zero-coefficient and zero-target cases are decided by divisibility, integer square testing, or inspection, so we use positive \(a,b,C\). Every solution lies in \([0,C]^2\). Supply the closed convex domain \(D=[0,C]^2\cap\{H\le C\}\), which always contains the origin. [Manders and Adleman, Theorem 1](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1976/Archive/ERL-m-615.pdf) · [Journal version](https://doi.org/10.1016/0022-0000(78)90044-2)

Put \(h_0=cb/(Aa)\) and take two affine readings

\[
 u=1+B\delta x+h_0\delta^2 y,\qquad v=1-A\delta x,\qquad g=A\log u+B\log v .
\]

All logs in the reduction are natural. Define \(D_1=1+(|A|+|B|+|h_0|)(C+1)\), \(M=4(|A|+|B|+1)D_1^3\). For \(0<\delta\le1/(4D_1)\), both deviations from one are at most \(D_1\delta\le1/4\) everywhere on the box. There the quadratic expansion satisfies

\[
 \left|g-\frac ca\delta^2 H\right|\le M\delta^3 .
\]

Indeed the linear terms in \(x\) cancel, the \(y\)-coefficient is \(Ah_0\delta^2\), and the \(x^2\)-coefficient is \(-[AB^2+BA^2]\delta^2/2\). The remaining quadratic cross and \(y^2\) terms cost at most \(2|A|D_1^2\delta^3\). The remainder of \(\log(1+s)\) after its quadratic term is at most \(|s|^3\) for \(|s|\le1/4\), by summing the absolute tail.

Set \(G=(C+1)^2\), \(\lambda=4(\lfloor\log_2 G\rfloor+7)\), \(\mu=\lambda a/c\), and \(J=(c/a)(aC^2+bC)\). Take \(\delta\) to be the largest power of two with integer exponent at most zero satisfying

\[
 \delta\le\min\left\{\frac1{4D_1},\frac{\mu}{1+\mu},
               \frac1{256(1+\mu M+J+M)}\right\}.
\]

Round \(\mu/\delta^2\) to the nearest integer \(m\), breaking ties either way. It is at least one before rounding. Since \(|g|\le(J+M)\delta^2\), we obtain uniformly

\[
 |mg-\lambda H|\le\mu M\delta+(J+M)\delta^2/2 < 1/100 .
\]

All parameter choices here use rational arithmetic and binary lengths polynomial in the decision input for the fixed signature. To require readings within an additional prescribed \(2^{-s}\) of one, also impose \(\delta\le2^{-s}/D_1\), costing \(O(s)\) extra bits. The numerical value of the common power can be large.

If a solution exists, its weight is at least \(\exp(\lambda C-1/100)\). Otherwise all admitted integer sites have \(H\le C-1\), so

\[
 Z\le G\exp(\lambda(C-1)+1/100)<0.01\exp(\lambda C).
\]

Thus a factor-two estimate of the **raw** sum decides the instance. Subtract the known integer \(\lambda C\) from the natural log of the estimate and compare to \(-2\). Even an additional \(1/8\) error in this computation preserves the gap. The origin contributes one and \(\log Z\le\lambda C+\log G+1/100\) on every input. Consequently the signed exponent of a factor-two estimate in binary scientific notation takes polynomially many bits. Its conversion to a log needs guard bits for that exponent, and the comparison costs polynomial bit work in the input and returned encoding.

The classification concerns a universal guarantee over the stated semialgebraic domains for each fixed signature. Individual instances on the hard side can still have convex levels or permit another method of summation. The reduction uses the public guard \(a x^2+b y\le C\). A separate result enforces the boundary using the product of the very same two affine readings for two equal reciprocal powers. [Two affine powers on one convex hyperbola cap](two-affine-powers-on-one-convex-hyperbola-cap.md)
