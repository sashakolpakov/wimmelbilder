# Exact listing of simultaneous small norms in a coefficient box

Supply dense monic irreducible polynomials \(f,g\in\mathbb Z[X]\) of degrees \(d,e\). Supply \(2\le r\le\min(d,e)\), an integer \(H\ge1\), and positive rational bounds \(A_0,B_0\). The inputs are written in binary. Write \(P_c(X)=\sum_{j=0}^{r-1}c_jX^j\), and consider all nonzero \(c\in\mathbb Z^r\) in \([-H,H]^r\) satisfying
\[
 |\operatorname{Res}(f,P_c)|\le A_0,\qquad
 |\operatorname{Res}(g,P_c)|\le B_0.                              \tag{1}
\]
An integral affine lattice \(c\in c_*+T\mathbb Z^r\) with supplied nonsingular integral basis \(T\) and integral shift \(c_*\) can also be imposed. Let \(S\) be the total written input bit length, including the lattice data if present. Let \(Z\) count the nonzero integer vectors in the box satisfying the two relaxed bounds \(16^d A_0,16^e B_0\), allowing the full integer box for this count. There is a deterministic complete listing of (1) in
\[
                         S^{O(r)}(1+Z)                           \tag{2}
\]
bit operations. The complexity counts all rejected candidates. In the degree range below, the previously proved cardinality estimate makes (2) a quarter-scale cost even for boxes with very large numerical \(H\).

## Dyadic linear forms for every root evaluation

Put \(D=d+e\). Choose an integer \(R\ge2\) bounding the modulus of every root of \(f,g\), for example \(2+\max(\|f\|_\infty,\|g\|_\infty)\). Put \(U=rHR^{r-1}\), \(\ell=\lceil\log_2 U\rceil\), and \(\mu=2^{-D\ell}\). For every \(c\) in the real coefficient box and every root \(\theta\) of either polynomial, \(|P_c(\theta)|\le U\). For nonzero integral \(c\), the product of the evaluations over the roots of either polynomial is a nonzero integer. It is nonzero by irreducibility and the degree bound on \(P_c\). The upper bound on the other factors therefore also gives \(|P_c(\theta)|\ge\mu\) for each root at every such integer vector.

Approximate all roots by complex dyadics \(\widetilde\theta\) with
\[
        |\widetilde\theta-\theta|
            \le \min\{1,\mu/[8Hr^2(R+1)^{r-1}]\}.
\]
A dyadic precision of polynomial bit length in \(S\) suffices, since \(\log_2(1/\mu)=D\ell\) and \(\ell=O(1+\log(rH)+r\log R)\). The degrees and coefficient lengths are bounded by the dense input length. Certified complex root isolation and refinement supply these dyadics in polynomial bit time, since the monic inputs are squarefree and the number of distinct roots is their degree. The difference-of-powers identity gives \(|P_c(\widetilde\theta)-P_c(\theta)|\le\mu/8\) throughout the real box. Both component forms \(\Re P_c(\widetilde\theta)\) and \(\Im P_c(\widetilde\theta)\) are exact dyadic linear forms of polynomial written length. [Mehlhorn–Sagraloff–Wang, complex root isolation and refinement](https://arxiv.org/abs/1301.4870)

For a nonzero integral vector in the box write \(z_\theta=|P_c(\theta)|\), and let \(y_\theta\) be the larger absolute value of the two approximate components. The componentwise error bound and \(\|w\|_\infty\ge |w|/2\) for a complex number \(w\) imply
\[
                  z_\theta/4\le y_\theta\le 2z_\theta .
\]
Insert both signed thresholds \(\pm2^j\) for each component form, with \(-D\ell-3\le j\le\ell+2\). These thresholds cover the entire possible range \([\mu/4,2U]\) of \(y_\theta\) on nonzero integer vectors. A sign face, with equality allowed at every threshold, determines the bin \(2^j\le y_\theta<2^{j+1}\). Call its upper bound \(u_\theta=2^{j+1}\). If both components are below the smallest absolute threshold for any root, discard that face. This can discard no nonzero integer vector. The upper end of the threshold range exceeds all component magnitudes on the box. Constant component comparisons, such as an identically zero imaginary part, can be assigned their fixed signs directly.

For every nonzero integer vector of a retained face, the exact \(u_\theta\) are fixed by its sign vector and satisfy
\[
                  z_\theta/4\le u_\theta\le4z_\theta .
\]
Keep the face if
\[
        \prod_{\theta:f(\theta)=0}u_\theta\le4^d A_0,\qquad
        \prod_{\theta:g(\theta)=0}u_\theta\le4^e B_0.
\]
The products and comparisons are exact dyadic or rational computations. Every vector counted in (1) lies on a kept face. Every nonzero integer point of a kept face satisfies the relaxed bounds \(16^d A_0,16^e B_0\). An equality at a dyadic boundary is assigned to the bin starting at that boundary, so the same inequalities hold there. This construction classifies real faces, while the counting guarantee is for the nonzero integer points on them. In particular the origin lies below the smallest threshold and is discarded.

## Enumerating the faces and their integer points

Let \(m\) be the number of inserted hyperplanes, including the box walls. It is polynomial in \(S\) by the precision and threshold counts above. The number of sign faces of \(m\) affine hyperplanes in \(\mathbb R^r\), in all dimensions, is at most \(\sum_{j=0}^r2^j\binom mj\). To see this, insert the last hyperplane. Each old face cut through its relative interior and having both signs is replaced by three faces instead of one. These cut faces inject into the faces of the previous arrangement restricted to the new hyperplane, by the old sign vector of their intersection. Old faces lying entirely in the new hyperplane or on one side do not increase the count. This gives the recurrence with additive term twice the number in dimension \(r-1\), including the cases of repeated or dependent hyperplanes. Clipping to the box only discards some sign vectors.

Generate realized sign vectors incrementally by testing the three extensions at each insertion. To test a sign vector, impose its zero rows as equalities, include the closed box, and for all strict rows require the signed affine values to be at least a common slack \(\sigma\in[0,1]\). Strict feasibility is equivalent to this bounded rational polytope having a point with \(\sigma>0\). The maximum of \(\sigma\) is attained at a vertex if the polytope is nonempty. It is enough to enumerate subsets of \(r+1\) independent active rows, solve exactly, and test their vertices against all constraints. This also handles a lower-dimensional polytope, since a vertex has a full set of independent active normals in the ambient \(r+1\) variables. The arithmetic uses polynomial bit length by determinant bounds. Together with the face count, the total work through all insertions is \(S^{O(r)}\).

For a kept face, clear its affine denominators with positive multipliers. On integer vectors a strict positive integer-valued row is equivalent to a weak lower bound of one. A strict negative row is handled with the opposite sign, and an equality becomes two weak bounds. If the optional lattice is imposed, substitute \(c=c_*+Tz\) with \(z\in\mathbb Z^r\). Preserve the original box restrictions on \(c\). Nonsingularity of \(T\) keeps the region bounded in the variables \(z\), and all transformed rows have polynomial written length. Apply integer linear feasibility in dimension \(r\). Its bit cost is \(r^{O(r)}\operatorname{poly}(S)\), also for lower-dimensional feasible sets. [Kannan, §5 and Theorem 5.4](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kannan/Kannan1.pdf)

List all integer points by bisecting the integer intervals of the \(c\)-box, testing feasibility at each visited box and expanding only feasible ones. The tests continue to use \(z\) if a lattice is supplied. The children partition the integer \(c\)-values of their parent, and the depth is at most \(r\lceil\log_2(2H+1)\rceil\) by splitting one coordinate at a time. Every feasible box at a given depth contains a different candidate within that face, and every failed child can be charged to a feasible parent. The initial test for each kept face is charged even if it is empty. The faces themselves are disjoint as sign sets. Thus the number of tests over all faces is at most the number of kept faces plus \(2Zr\lceil\log_2(2H+1)\rceil\). At each singleton compute the original integer resultants, test (1) exactly, and output only the genuine candidates. These evaluations have polynomial bit cost in the written inputs and \(\log H\), by standard Sylvester determinants or the monic multiplication matrices. The preceding counts give (2) without assuming that a single relaxed witness from a face satisfies both original bounds.

## Applying the explicit cardinality bound

Assume now \(d,e\ge2r\). Apply the [previous norm-form count](higher-degree-norm-pencils-and-small-value-count-2026-12-05.md#an-explicit-count-without-a-coefficient-cutoff) with relaxed thresholds. They have product \(16^D A_0B_0\), so for \(M=\max(1,16^D A_0B_0)\),
\[
 \log(1+Z)
   \ll r^3\log(2D)+r^2\log(2+\log M)
            +(r+\log r)\frac{\log M}{D}.
\]
The previous argument establishes the individual norm-form nondegeneracy from the degree bound \(d,e\ge2r\). Its count is uniform in the numerical height and also bounds the relaxed points outside the current box. [Evertse, Theorem 1](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

Put \(n=\log N\) and \(Q_N=n^{1/4}(\log n)^{3/4}\). Suppose \(S\) is polynomially bounded in \(n\), the degrees are written densely, \(r=O(n^\gamma)\) with \(0<\gamma<1/12\), \(D\gg n^{\gamma+1/4}\), and \(\log\max(1,A_0B_0)=O(\sqrt{n\log n})\). Retain \(d,e\ge2r\). Then \(D\le S\) is polynomial in \(n\), and the added \(D\log 16\) in \(\log M\) costs only \(O(r+\log r)\) in the last term. The three terms are \(O(n^{3\gamma}\log n)\), \(O(n^{2\gamma}\log n)\), and \(O(n^{1/4}\sqrt{\log n}+n^\gamma)\). All are \(o(Q_N)\), as is the listing overhead \(O(r\log S)\). The total bit cost is \(\exp(o(Q_N))\). For fixed \(r\) the same conclusion holds with \(D\gg n^{1/4}\). The cost permits large numerical coordinate boxes and supplied lattice indices as long as their written lengths obey the stated bound.

This is a complete deterministic listing in a supplied box for supplied forms. The proof leaves selection of the forms and box, sufficient density of useful listed atoms, and their joint matching and saved-root conditions open. The all-input \(L_N[1/4]\) goal remains open.
