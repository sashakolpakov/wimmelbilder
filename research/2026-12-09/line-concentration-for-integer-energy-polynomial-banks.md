# Uniform line concentration for integer-energy polynomial banks

Let the rows on a bounded rational convex polygon in a written injective planar affine lattice be
\[
 F(z)=(P_i(z)2^{-Q_i(z)})_{i=1}^k,\qquad G=\sum_z F(z)^*F(z).
\]
Use integer lattice coordinates. The complex-rational polynomial marks may differ, the rational polynomials \(Q_i\) take integer values on all admitted sites, and each \(Q_i\) is quasiconvex on the real polygon. Numerical degrees and coefficient, coordinate and lattice bit lengths are charged. The site set can have fewer than two independent directions. A common squared polynomial measure is handled by multiplying its polynomial into the marks.

If every energy is a nonconstant polynomial in the two lattice parameters, then, for any integer \(b\ge1\), one can list rational lines whose union \(\mathcal L\) satisfies
\[
        \sum_{z\notin\mathcal L}F(z)^*F(z)\preceq 2^{-b}G.          \tag{1}
\]
Construction time and list size are polynomial in \(k!\), the written data, numerical degrees, and \(b\). Differences of energies may be constant, and independent marks may cancel on whole lines. In rank one use the entire support line. A support point can be listed directly. This construction uses integer support optimization and arithmetic on sparse dyadics. It does not require moments for pair energies.

## Extending the cap by a finite number of levels

Use the deterministic pivot search of [the independently marked integer-energy frame](fine-grams-with-independent-polynomial-marks-and-integer-energies.md). We recall the quantities needed for the stronger geometric output. It supplies \(r\le k\) normalized Newton residuals \(u_j=g_j/d_j\), each obtained by dividing a variable-row determinant by its value at an actual chosen site. Their span on the sites equals the original column span. Their pivot evaluation matrix \(T\) is unit lower triangular and the constructed bound \(|u_j|\le C\) gives a bound \(K\ge\|T^{-1}\|_2\), for instance \(K=r(1+r C)^r\) when \(r>0\). The bit lengths of these bounds are polynomial in the stated invoice. In particular, for any coefficients \(v\) of the residuals,
\[
         \sum_z |u(z)v|^2\ \ge\ \|Tv\|_2^2\ \ge\ \|v\|_2^2/K^2.  \tag{2}
\]
An empty or zero bank needs no lines. For a nonconvex rational polygon supplied as convex pieces, use disjoint lattice ownership and run the construction per piece. Summing their inequalities preserves (1), with the piece inventory charged.

Fix one nonzero residual \(u=g/d\) and use its planar expansion from the frame proof. Its at most \(s\le k!\) terms consist of integer polynomial marks of modulus at most \(U\) times powers \(2^{a-Q_i(z)}\), after clearing denominators. Group phases with constant differences and remove identically canceled clusters of binary offsets. Write \(m_i\) for the largest surviving offset of a group. Its unnormalized amplitude has modulus at most \(sU2^{m_i-Q_i(z)}\) everywhere, including at zeros of its top cluster. The sparse residual construction gives a nonzero ordinary polynomial \(D\) and a bound \(A_0\) such that
\[
    D(z)\ne0\quad\Longrightarrow\quad
    |g(z)|\ge A_0^{-1}\max_i 2^{m_i-Q_i(z)}.                       \tag{3}
\]
One can take \(A_0=2^{s\lceil\log_2(8sU)\rceil+2}\). The guard includes the top cluster polynomials and the finitely many integer near ties between distinct group energies. Neither \(D\) nor the actual minimizing sites below depend on the unknown coefficient direction in (1).

If no site has \(D\ne0\), the nonzero polynomial \(D\) vanishes throughout the lattice support. The planar thin-cap test then covers the whole support by \(O(\deg D+1)\) explicit lines. Otherwise acquire \(\mu_i=\min_{D\ne0} Q_i\) and an attaining site for every group. Applying (3) there gives
\[
                  2^{m_i-\mu_i}/|d|\le A_0 C.                       \tag{4}
\]
For each **nonconstant** group phase and integer \(B\ge0\), the polynomial
\[
         D(z)\prod_{h=0}^{B}\big(Q_i(z)-\mu_i-h\big)                \tag{5}
\]
is formally nonzero. It vanishes on every site of the convex cap \(Q_i\le\mu_i+B\). Sites below \(\mu_i\) have \(D=0\), and the remaining energies in the cap are consecutive integer levels. The cap test with degree \(\deg D+(B+1)\deg Q_i\) supplies a polynomial number of actual covering lines. In that test a sufficiently wide integer hull contains a complete square grid on which a nonzero polynomial of that degree cannot vanish. A narrow hull supplies the short integer coordinate used to enumerate the lines. For complex \(D\), use a nonzero real or imaginary component of (5), or its squared modulus. This operation uses the convex cap only for support and line discovery. [Planar cap test](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

Off these lines the normalized amplitude from this group is at most \(sU A_0 C 2^{-B}\), by (4). Take the union over all groups in all residuals. Bound the sum of the discarded group amplitudes in a residual by \(H2^{-B}\), with \(H\) the largest resulting \(s^2 U A_0 C\). For a binary site-count bound \(n\ge\max(1,|S|)\), choose \(B\) with
\[
                n r H^2 K^2 2^{-2B}\le 2^{-b}.                     \tag{6}
\]
All logarithms in this choice are bounded by the frame's charged precision. When all energies are nonconstant, summing \(|u(z)v|^2\) off the lines costs at most \(nr H^2 2^{-2B}\|v\|_2^2\). Equation (2) proves (1) for all residual coefficients and hence all original directions, including exact nulls. No maximum over unknown coefficients or factor pairs has entered the construction.

## Reading factors on the lines

Suppose the physical coordinates are positive operands \(x,y\) and the target is \(xy=N\), \(x,y>1\). If some nonzero direction has a proper-pair energy fraction at least \(\eta>0\), use \(b=\lceil\log_2(2/\eta)\rceil\). Equation (1) puts a proper pair on a listed physical line. Solve the linear equation together with \(xy=N\) by the quadratic formula with exact integer square tests, treating vertical or horizontal lines by division. Check the actual pair, domain and lattice membership. For \(N>1\) the positive hyperbola contains no affine line. Every failed line is included in the invoice. A complete unsuccessful scan certifies the simultaneous true-mass upper bound \(2^{-b}G\). In particular the list and scan have only logarithmic dependence on \(1/\eta\).

## Constant phases leave a polynomial contribution

The same construction covers the nonconstant groups when some original energies are constant. In finding witnesses for (4), retain all groups in \(D\), including the merged constant group. Apply (5) only to nonconstant groups. For each residual, the contribution of its constant group is an ordinary polynomial \(p_j(z)\) of degree at most the largest original mark degree \(d_0\). Its coefficients can be large. The estimates above show on the complement of the lines that, simultaneously for all \(v\),
\[
   \sum_{z\notin\mathcal L}|(u(z)-p(z))v|^2
           \le 2^{-b}\sum_z|u(z)v|^2.                               \tag{7}
\]
This is an amplitude-error estimate. A constant feature on a broad rectangle can itself have substantial mass off the listed lines.

If line tests have found no proper pair and the original visibility premise holds, choose \(2^{-b}\le\eta/16\). Write \(E=\sum|u v|^2\) for the positive global energy in a visible direction. All target sites lie in the complement, so the triangle inequality gives target norm of \(pv\) at least \(3\sqrt{\eta E}/4\), and complement norm at most \(\sqrt E+\sqrt{\eta E}/4\le5\sqrt E/4\). Thus on the complement an ordinary polynomial has proper-pair mass fraction at least \(9\eta/25\). The full monomial bank of degree \(d_0\) includes it without knowing its coefficients. On the physical operand bands and supplied lattice polygons in the [quasiconvex-cell facet receiver](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md), form a disjoint polygonal arrangement of the surviving cells and apply that receiver with constant weight. For \(J\) written facets and support lines its additional inventory is \(O(JL(1+(d_0+1)/\sqrt\eta))\) small-root windows, with \(L=\operatorname{bitlen}N\). The arrangement, its domain boundaries and its lower-dimensional faces are charged. This last dependence on visibility is numerical. Both receivers require a supplied family with the stated visibility on the actual input.
