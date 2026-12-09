# Exact uniform primitive Gaussian sampling in the full thin annulus

Fix \(0<\eta<1/6\). Let \(V,J\) be positive integers, with \(V\) sufficiently large in terms of \(\eta\), and suppose \(V^{1/3+\eta}\le J\le V\). There is an exact uniform sampler for
\[
 \mathcal W=\{x+iy\in\mathbb Z[i]: V<x^2+y^2\le V+J,
                         \ \gcd(x,y)=1,\ x+y\text{ odd}\}
\]
in expected polynomial bit work in \(\log V\). Given a supplied primitive Gaussian integer \(\alpha_0\) of odd norm \(s\) and the rational prime factors of \(s\), there is also an exact uniform sampler for all elements \(\alpha_0z^2\) with \(z\in\mathcal W\) and \(\alpha_0z^2\) primitive. It returns the square-factor generator \(z\). This work is polynomial in the written input, including the supplied factor list.

The previously proved [thin-annulus census](thin-gaussian-norm-sampler-2026-12-04.md#1-divisor-incidence-in-a-short-interval) gives \(|\mathcal W|=4J/\pi+o_\eta(J)\) uniformly in this range. Its sampler uses selected sections with a uniformly small coefficient box. Here sections with larger boxes receive additional proposal slots, computed on demand, so every point of the annulus has the same proposal probability.

## 1. Geometry and coefficient boxes

When \(J\ge V/16\) and \(V\) is sufficiently large, \(J\ge16\sqrt V\), and the [wide-interval full-annulus sampler](gaussian-annular-square-completion-2026-12-04.md#an-exact-uniform-primitive-annulus-law) applies. Assume below that \(J<V/16\). Write
\[
 R=\lfloor\sqrt V\rfloor,\quad L=\lfloor\sqrt J/64\rfloor,\quad
 W=J/R,\quad A=LW,\quad m=\left\lfloor\sqrt{\lfloor(V+J)/2\rfloor}\right\rfloor.
\]
For large \(V\), \(L\ge1\), \(L^2\asymp J\), and \(A\gg V^{3\eta/2}\). Work in the octant \(0<x<y\). Every point in it with norm at most \(V+J\) has \(1\le x\le m\). Let \(K=\lceil m/L\rceil\), and cover these integers by half-open sections \([a_j,a_j+L)\), \(a_j=1+jL\), \(0\le j<K\). We retain the bound \(x\le m\) in the final section. Thus \(K\asymp R/L\) and \(KA\asymp J\).

Put \(f(x)=\sqrt{V-x^2}\). Compute dyadic \(c_j,t_j\) approximating \(f(a_j),f'(a_j)\) with errors at most \(W/1024,L/(32R)\), with one fixed rounding rule. Only requested indices are evaluated. The padded range of \(x\) is below \(3\sqrt V/4\) for sufficiently large \(V\), since \(m\le\sqrt{17V/32}\) and \(L\le\sqrt V/256\). On that range \(|f''(x)|\le4/R\); Taylor's formula and \(L^2\le J/4096\) give
\[
 |f(x)-c_j-t_j(x-a_j)|
 \le (2+1/32)L^2/R+W/1024 < W/64.
\]
Also \(\sqrt{V+J-x^2}-f(x)\le J/(2f(x))<W\) on the same range. Consequently every actual octant point belonging to section \(j\) is inside the fixed box \(\Omega=[0,1]\times[-1,2]\) after the affine change
\[
 \mathcal T_j(x,y)=\left(\frac{x-a_j}{L},\frac{y-c_j-t_j(x-a_j)}{W}\right).
\]
The rounded slopes satisfy \(|t_j|<2\) and are strictly decreasing with separation at least \(L/(4R)\). The latter follows from \(|f''|\ge1/\sqrt V\) and the two slope errors. Dyadic evaluation, including all comparisons, takes polynomial bit work in \(\log V\).

The image of \(\mathbb Z^2\) under \(\mathcal T_j\) is a translate of the rational lattice
\[
 \Lambda_j=\{(q/L,(p-t_jq)/W):q,p\in\mathbb Z\},\qquad\det\Lambda_j=1/A.
\]
Use exact two-dimensional Gauss reduction. Its basis lengths \(\ell_1\le\ell_2\) give a shortest vector \(\ell_1\) and an angle of sine at least \(\sqrt3/2\). Pulling the four corners of \(\Omega\) back into translated basis coordinates gives two intervals of lengths at most \(4/\ell_1,4/\ell_2\), since \(\operatorname{diam}\Omega=\sqrt{10}\). The box of integer coefficients between the ceilings of the minima and floors of the maxima contains at most
\[
     (1+4/\ell_1)(1+4/\ell_2)\le1+8/\ell_1+16A
\tag{1}
\]
entries. It may include points outside \(\Omega\), which will be rejected. Clearing the rational basis denominator leaves integer input of polynomial bit length. The reduction and coefficient-box calculation are both polynomial in that length. [Galbraith, Lagrange–Gauss reduction, §17.1](https://www.math.auckland.ac.nz/~sgal018/crypto-book/ch17.pdf#page=3)

Call the section small if \(\ell_1\ge1/A\). For it (1) is at most \(C_0=\lceil128A\rceil\) since \(A\ge1\). For all other sections, the shortest vector is unique up to sign. Two independent shortest vectors would have determinant at least \(1/A\), but their determinant is at most \(\ell_1^2<1/A^2\le1/A\). It has \(q\ne0\), because a nonzero vector with \(q=0\) has length at least \(1/W=L/A\). Choose the sign with \(q>0\), giving a unique pair \((q,p)\). It satisfies
\[
             1\le q\le 1/W,\qquad |p-t_jq|\le1/L.
\tag{2}
\]
The coefficient box in this case has at most \(1+8L/q+16A\) sites by (1).

## 2. A uniform proposal with one slot per retained point

The first family of proposal slots consists of \(KC_0\) entries, one coefficient index in \([0,C_0)\) for each section. Reject this family's slots for any section that is not small. For the other sections use additional families. Set \(U=1/W=R/J\). For each dyadic integer \(Q=2^h\le U\), allocate slots indexed by
\[
 \begin{split}
   &Q\le q<2Q,\qquad -6Q\le p\le6Q,\\
   &0\le i<D_Q=2+\left\lceil\frac{8R}{L^2Q}\right\rceil,\qquad
   0\le b<E_Q=\lceil128(A+L/Q+1)\rceil.
 \end{split}
\]
This is a product of four integer ranges; its size is \(Q(12Q+1)D_QE_Q\). The bound \(-6Q\le p\le6Q\) includes all witnesses with this \(q\) by \(|t_j|<2\) and (2). For fixed \(q,p\), the sections with \(|p-t_j q|\le1/L\) form one contiguous interval of indices, possibly empty. Find both ends by binary search on the rounded slopes. Their separation implies that the number of indices is at most \(1+8R/(L^2q)\), so the padded rank \(i\) covers all of them. Reject a rank outside this interval, a padded \(q>U\), or a section that is small or whose sign-chosen shortest-vector pair differs from \((q,p)\). The coefficient bound \(E_Q\) covers all accepted sections, by (1)–(2) and \(q\ge Q\). If \(U<1\), these additional families are empty and (2) rules out any remaining section.

Draw one uniformly random integer below the sum of the family sizes. Use the cumulative sizes and mixed-radix decoding to determine its family and coordinates. Only \(O(1+\log V)\) family sizes need be computed. The base or additional-family coefficient index selects one site in the exact integer coefficient box, with rejection of padding and of an empty box. Map it back to the original integer coordinates. Accept only if the point lies in its assigned half-open section, satisfies \(1\le x\le m\), \(0<x<y\), \(V<x^2+y^2\le V+J\), \(\gcd(x,y)=1\), and \(x+y\) is odd. In particular the right boundary of an enclosing rectangle never adds a second accepted copy in an adjacent section.

Every eligible octant point has exactly one retained slot. Its section and coefficient pair are fixed. The small sections use exclusively the first family; any other section uses exclusively the dyadic family and index of its unique pair in (2). The accepted probability is therefore constant over the full primitive odd octant. An independent uniform rotation or reflection among the eight possibilities gives the exact law on \(\mathcal W\). There are no eligible axis points, as their only primitive norm is one; diagonal points have even norm.

## 3. Total proposal cost

The first family has size \(O(J)\) since \(KC_0=O(KA)\). For the remainder write \(B=R/L^2\). When \(U\ge1\), their total size is
\[
 \begin{split}
 \sum_{Q\le U\ \mathrm{dyadic}} O(Q^2D_QE_Q)
 &\ll \sum_{Q\le U\ \mathrm{dyadic}} (AQ^2+LQ+ABQ+BL)\\
 &\ll AU^2+LU+ABU+BL\log(2U)\\
 &\ll (R/L)(1+\log(2U)).
 \end{split}
\]
The last bound uses \(L^2\le J\), \(A=LJ/R\), and \(U=R/J\). Since \(A\gg V^{3\eta/2}\), the total from these families is \(o_\eta(J)\). Thus the whole proposal has \(O(J)\) slots, and the primitive odd census gives \(\gg_\eta J\) accepted slots. The acceptance probability is bounded below by a positive constant. Work per trial is polynomial in \(\log V\), including all early rejections, section searches, and a Gauss reduction on a reached section. The algorithm enumerates neither the sections nor the candidate pairs \((q,p)\).

## 4. Full square-completion law and scope

The earlier [orientation and multiplicity proof](gaussian-annular-square-completion-2026-12-04.md#completing-the-square-with-the-supplied-factor-fixed) now applies to the full annulus at width \(J\ge V^{1/3+\eta}\). For each rational prime \(p\mid s\), use the Gaussian gcd with \(\alpha_0\) to obtain the orientation \(\pi_p\) dividing \(\alpha_0\). Replace any full conjugate power in the sampled point by the chosen orientation, preserving the norm and yielding a primitive product \(\alpha_0 z^2\). For a compatible \(z\) of norm \(v\), all \(2^{j(v)}\) inverse orientation choices lie in the full annulus, where \(j(v)=\#\{p:p\mid s,\ p\mid v\}\). Therefore acceptance \(2^{-j(v)}\) equalizes the masses over the entire compatible set, with no inverse enumeration. Squaring is two-to-one there. The Shiu bound for \(\tau_4\) and the primitive census give \(\mathbb E 2^{j(\operatorname{Nm}w)}\ll_\eta(\log V)^3\) for uniform \(w\in\mathcal W\), since \(r_2(v)2^{\omega(v)}\le4\tau_4(v)\). By Cauchy–Schwarz the mean correction acceptance is at least the reciprocal of that bound. The resulting expected bit work is polynomial. [Divisor-sum cost bound](gaussian-annular-square-completion-2026-12-04.md#cost-of-the-multiplicity-correction)

For an ordinary interval \((X,X+H]\), take \(V=\lfloor\sqrt{X/s}\rfloor\) and \(V+J=\lfloor\sqrt{(X+H)/s}\rfloor\). As in the preceding width calculation, \(8X^{2/3+\eta/2}s^{1/3-\eta/2}\le H\le X\) is sufficient for the thin-annulus bounds for large \(V\). The output norm lies in \((X,X+H]\). The law on Gaussian elements is uniform, with norm-fiber sizes allowed to vary.

This supplies the full ordinary Gaussian element law and a written square generator. The factoring argument requires useful joint incidence with its matching and saved-root conditions, whose probability under the actual source law remains open. [Quarter-scale menu and its joint bound](variable-gap-positive-word-menu-2026-12-04/README.md)
