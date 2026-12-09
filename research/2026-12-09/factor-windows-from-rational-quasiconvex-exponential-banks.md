# Factor windows from rational quasiconvex exponential banks

Let \(S\) be the sites of a bounded rational convex polygon on a supplied affine integer lattice in the physical operand plane. Use its injective integer parameters \(z\). Supply rational polynomials \(Q_i\) that are quasiconvex on the real polygon, with numerical degrees at most \(D\). Consider arbitrary complex polynomial amplitudes \(P_i\) of degree at most \(d\) and
\[
                f(z)=\sum_{i=1}^k P_i(z)e^{-Q_i(z)} .
\]
Phases differing by a formal constant in the actual parameters can be merged, absorbing the scalar into the unknown polynomial. Here \(k\) counts the resulting representatives. A constant representative is allowed. A fixed written rational scalar multiplying the energies can be incorporated before the quasiconvexity check. A common polynomial mark can instead be multiplied into the amplitudes, increasing \(d\). The search receives neither their coefficients nor bounds on them.

Suppose \(\sum_S|f|^2>0\) and proper sites \(xy=N,\ x,y>1\) have fraction at least a supplied rational \(0<\eta\le1\). On the physical domains of the [facet window receiver](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md) there is a deterministic verified search. Its catalogue preparation costs \(F(k,d,D)\operatorname{poly}(\text{written size},1+\log(1/\eta))\) bits of work for a computable function \(F\), with a separate numerical \(1/\sqrt\eta\) in the final window count. The proof applies to a written list of disjoint polygon/lattice pieces by charging every piece and searching each one. Positive visibility in their union gives the same visibility on at least one piece of positive energy.

The bounds below use no numerical energy-range parameter. Unlike the [integer-energy line cover](divisor-lines-with-unknown-polynomial-amplitudes.md), the search also uses full-dimensional cells with ordinary polynomial amplitudes. For example \(e^{-x/R}\) on an \(R\)-by-\(R\) grid is comparable to a constant. Covering a fixed fraction of its energy can take order \(R\) lines.

## Uniform local estimate on a grid

Empty support and \(k=0\) are immediate. Rank-zero and collinear sites are tested directly. In rank two take integers \(n\ge\max(1,|S|)\) and \(X\ge1\) bounding both absolute integer coordinates by \(X\). Their bit lengths come from a bounding box in the supplied parametrization. Increase \(D\) to at least one for the estimates. Write \(t_d=\binom{d+2}{2}\) and \(U=t_d X^d\), so \(|P(z)|\le U\|P\|_{\rm coef,\infty}\) on the sites. Write \(\ell(t)=1+\lfloor\log_2 t\rfloor\) for a positive integer, using an integer upper bound inside \(\ell\) when necessary.

Our patches are complete affine \(m\)-by-\(m\) grids of sites with two independent integer steps. Normalize the parallelogram through their corners to the unit square with nodes \(0,1/(m-1),\ldots,1\) in each direction. Its center is \(c\) in physical lattice parameters. In centered square coordinates the map back is \(z=c+Av\), with half-integral \(c\) and integral \(A\); each column is the difference of two corners. Thus its entries have magnitude at most \(2X\) and the map is invertible. The following constants are chosen before finding a patch.

**Rational jets.** In any nonempty subset of phases choose a representative \(g\) and define on this square
\[
 r_i(v)=(Q_i-Q_g)(c+Av)-(Q_i-Q_g)(c).
\]
The functions \(z^\alpha e^{-r_i(v)}\), \(|\alpha|\le d\), have a mixed Taylor coefficient matrix at \(v=0\), through order \(J\), with full column rank. One uniform choice, writing \(a=k(d+1)\), is
\[
               J=a d+(D-1)a(a-1)/2+a .
\]
Indeed, for any proposed nonzero polynomial tuple choose a real line through the center on which a nonzero amplitude stays nonzero and every pair of different phases still has nonconstant difference. A generic direction works by the homogeneous coefficient test on each polynomial. On a line the functions \(t^j e^{-r_i(t)}\) for \(0\le j\le d\) are independent. As \(t\to+\infty\), distinct real polynomial exponents order strictly with gaps growing at least linearly, so the largest exponential with a nonzero polynomial coefficient cannot cancel identically. Their Wronskian is nonzero: for independent analytic functions choose linear combinations of distinct finite vanishing orders at zero by Taylor elimination; the leading Wronskian coefficient contains the Vandermonde in these orders. On factoring out the exponentials, the Wronskian is a polynomial of degree at most \(ad+(D-1)a(a-1)/2\), by differentiating its columns. Replacing a column with a nonzero combination having a nonzero coefficient on that column preserves the Wronskian up to that coefficient. Vanishing of the combination to order \(u\ge a\) forces the determinant to vanish to order at least \(u-a+1\). This proves the asserted order bound. If all mixed jets of the bivariate combination through \(J\) vanished, its restriction to the chosen line would violate this bound. A single line need not have full rank for all bivariate monomials.

There is an explicit integer \(S_0\) such that some jet has modulus at least \(e^{-S_0}\) times the largest original coefficient modulus in any combination of these columns. For completeness let \(D_0\) clear all denominators of the input phases after lattice substitution and let \(C_Q\ge1\) bound their coefficient \(\ell_1\) norms. Use integers rounded upward in the following bounds. Put \(E_0=2^{d+D+1}D_0\), \(T_0=E_0^{J+1}J!\), and
\[
 V_0=(8X)^d(J+1)\bigl(1+4C_Q(8X)^D\bigr)^J,\qquad l=k t_d .
\]
Each jet entry is rational with denominator dividing \(T_0\) and modulus at most \(V_0\). Since \(r_i(0)=0\), use the finite sum through power \(J\) for its exponential and multiply by \((c+Av)^\alpha\); these coefficient and denominator bounds follow by polynomial multiplication. A nonsingular square minor in any subset has determinant modulus at least \(T_0^{-l}\). Its cofactor bound gives, for instance,
\[
                     S_0=\ell\!\left(2l!\,[T_0(1+\lceil V_0\rceil)]^{l+1}\right).
\]
This uniform bound uses corner heights, not the numerical extent of the \(Q_i\). It is at most a function of \(k,d,D\) times a polynomial of fixed degree in the written bit size. It also applies to complex amplitude coefficients.

**A discrete polynomial bound.** Use \(\theta=1/[32(k+1)^2]\) and \(L_0=\lceil64/\theta\rceil\). For a complex polynomial of degree \(p\), if at least \(\theta m^2\) grid values have modulus at most \(v_0\), then its supremum on the square is at most \(L_0^{2p}v_0\), provided \(m\ge16(p+1)/\theta\). At least \(\theta m/2\) rows contain at least \(\theta m/2\) such sites. In each of these choose \(p+1\) ordered nodes separated by at least \(\theta/(4p)\) in normalized coordinates. In the Lagrange interpolation formula the denominator at index \(j\) is at least \((\theta/(4p))^p j!(p-j)!\). Summing bounds the one-variable interpolation factor by \((8e/\theta)^p\). Apply the same argument in the other coordinate to the good rows, for every fixed value in the first coordinate. For \(p=0\) the assertion is immediate. The bound applies after any real or complex constant shift of the polynomial.

**Choices for a cluster of nearby phases.** Suppose \(|r_i|\le kH\) on the square in a group, with integer \(H\ge1\). Define
\[
 b_i=e^{-(Q_i-Q_g)(c)}P_i,\qquad B_g=\max_{i\ {\rm in\ group}}\|b_i\|_{\rm coef,\infty}.
\]
For an active group \(B_g>0\), consider the group amplitude divided by \(B_g e^{-Q_g(z)}\). Its absolute value on the square is at most \(kUe^{kH}\), since the square lies within the coordinate box. To bound it from below on most grid points, replace each \(e^{-r_i}\) by its Taylor polynomial through power \(s\), with \(s\ge J\). The resulting ordinary polynomial, of degree \(p=d+Ds\), has the same jets through \(J\). At least one jet has modulus at least \(e^{-S_0}\). Successive univariate Markov derivative bounds on the unit square, also valid for complex polynomials by rotation, bound every such Taylor coefficient by \([2(p+1)^2]^J\) times the supremum. Thus the polynomial's supremum is at least
\[
                         R=e^{-S_0}[2(p+1)^2]^{-J}.
\]
The uniform Taylor error in the normalized amplitude is at most
\[
                 kU e^{kH}\bigl(e kH/(s+1)\bigr)^{s+1}.
\]
Choose \(s=s(H)\) by doubling from \(\max(1,J)\) until both integer tests hold:
\[
 s\ge16k(H+1)L_0^{4(D+1)},\qquad
 s\ge8[S_0+\ell(8kU)+J(1+2\ell(p+2))+2d\ell(L_0)+1].
\]
The first makes the remainder at most \(kU e^{-s}L_0^{-2Ds}\), and the second makes this less than \(R/(8L_0^{2p})\). For fixed \(k,d,D\), the first passing \(s\) is at most a constant depending on these parameters times \(1+H+S_0+\ell(kU)\). Indeed \(J\log(s+2)\le s/32\) past a parameter-only threshold, and the doubling overshoot is at most a factor two.

Set
\[
                A(H)=S_0+J(1+2\ell(p+2))+2p\ell(L_0)+4 .
\]
If the normalized amplitude were below \(e^{-A(H)}\) on at least \(\theta m^2\) grid points, the discrete polynomial bound and Taylor error would imply polynomial supremum smaller than \(R\). Thus fewer than that many sites violate the lower bound. The integer \(A(H)\), like \(s(H)\), grows at most linearly in \(1+H+S_0+\ell(kU)\) with a parameter-only multiplier.

**Choosing a scale without a bound on global contrast.** Starting at \(H_0=1\), define \(k\) successive integer thresholds, for example
\[
 H_{j+1}=H_j+1+4 L_0^{2D}
                 [A(H_j)+kH_j+\ell(8k^2U)+1].
\]
Compute \(s(H_j),A(H_j)\) and take \(m\ge2\) to be the least integer at least \(16(1+\max_{j<k}(d+Ds(H_j)))/\theta\), enlarged to at least \(16(D+1)/\theta\). All these integers are bounded by \(F(k,d,D)\operatorname{poly}(\text{written size})\): each update is affine-bounded in the preceding threshold with additive dependence on the *same* \(S_0,\ell(kU)\).

At threshold \(H_j\), draw an edge between phases \(a,b\) if the oscillation (maximum minus minimum) of \(Q_a-Q_b\) over the real patch square is at most \(H_j\). Between successive thresholds the component partition can strictly merge at most \(k-1\) times. Hence some consecutive thresholds \(H,H'\) have identical component partitions. Within a component, differences along a path give \(|r_i|\le kH\). Across components the difference of any two representative phases has oscillation greater than \(H'\). The algorithm only uses the public list of thresholds; these components do not need to be found.

For any two active components with representatives \(g,h\), let
\[
          T=A(H)+kH+\ell(8k^2U)+1 .
\]
Fewer than \(\theta m^2\) sites can satisfy \(|Q_g-Q_h-\log(B_g/B_h)|\le T\). Otherwise the discrete bound for this shifted degree-\(D\) polynomial would give oscillation at most \(2L_0^{2D}T<H'\). This step is uniform in the unknown norm ratio. Fewer than \(\theta m^2\) sites per active component also fail its internal amplitude bound. A union bound leaves a grid site passing every test. At that site choose the component with largest envelope \(B_g e^{-Q_g}\). Its magnitude is at least \(e^{-A(H)}\) times its envelope, and every other envelope is at most \(e^{-T}\) times that of the largest. By the upper amplitude bound and the triangle inequality,
\[
             |f(z)|\ \ge\ \tfrac12e^{-A(H)}\max_g B_g e^{-Q_g(z)} .
\]
For every index \(i\), its component envelope is at least \(e^{-kH}\|P_i\|_{\rm coef,\infty}e^{-Q_i(z)}\). Thus on any such patch there is a word giving this last bound for every \(i\), up to the common factor \(e^{-A_*}\), where
\[
                     A_*=2+\max_{j<k}\bigl(A(H_j)+kH_j\bigr).
\]
This is an existence estimate on actual words. No coefficient, logarithmic ratio, or complex sample from the unknown direction has been requested.

## Locating the patches and retaining the correct scale

Take \(h_0=1024m\) and let \(\nu\) be the row of all monomials of degree at most \(h_0\) in the integer parameters. For each phase obtain successive independent evaluation rows of \(\nu\), minimizing \(Q_i\) at each step. For a rational basis \(a_j\) of the right kernel of the rows already obtained, the new site is sought on the nonzero support of the polynomial \(\sum_j(\nu a_j)^2\). Tested values are real and the kernel basis is computed anew from integer monomial evaluations. The planar marked-minimum algorithm finds the exact rational minimum and an attaining integer site, or certifies empty support. This includes ties, the initial empty row set and phases constant on the whole domain. [Exact supported minima and cap geometry](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

If the row search exhausts \(S\) at deficient rank, a nonzero polynomial of degree at most \(h_0\) from that kernel vanishes on the whole grid. The thin-cap construction then covers all sites by \(O(h_0+1)\) explicit lines. Test them all and finish. Otherwise write \(\mu_i\) for the final minimum, at which the cap first attains full degree-\(h_0\) rank. The kernel immediately before that insertion supplies a nonzero polynomial annihilating every site with \(Q_i<\mu_i\). Consequently that strict sublevel also admits an explicit \(O(h_0+1)\)-line cover. Its exact integer-site version is a closed cap, obtained by subtracting one unit of the energy's common rational denominator grid. An empty strict cap takes no lines; this handles the constant phase. [Polynomial-annihilator line construction](fine-grams-with-independent-polynomial-marks-and-integer-energies.md#a-sparse-residual)

Here are the size details for the patch in the full-rank cap \(Q_i\le\mu_i\). In the [extremal-triangle and Gauss-reduced coordinates](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap), the cap's integer hull contains the normalized triangle with vertices \(0,e_1,e_2\). One integer coordinate on the hull takes at most \(6\lceil s_0\rceil+1\) possible consecutive values, and the inverse map from the two reduced integer coordinates to triangle coordinates has norm at most \(2/s_0\). Here \(s_0\) is the shorter reduced row length. Full evaluation rank forces more than \(h_0\) distinct values of every nonconstant integer coordinate, since a product of at most \(h_0\) linear factors cannot vanish on the entire cap grid. In particular \(s_0\ge h_0/6-2\). Round the image of the triangle's \((1/3,1/3)\) to the nearest reduced integer vector and add every offset in \(\{0,\ldots,m-1\}^2\). In triangle coordinates the displacements from \((1/3,1/3)\) have norms at most \(4m/s_0<1/6\). All are inside the triangle and all corresponding sites are legal by convexity. This gives an exact affine grid, including the integer corners used in the uniform jet estimate. Each phase may have its own grid.

Apply the patch estimate to the cap for an index maximizing
\[
                  M_*=\max_i\|P_i\|_{\rm coef,\infty}e^{-\mu_i}.
\]
All points in that patch have \(Q_i\le\mu_i\) for this index. Thus for every tuple of amplitudes the full site norm satisfies
\[
                           \|f\|_{2,S}\ge e^{-A_*}M_* .                  \tag{1}
\]
The estimate remains useful if its witness lies on one of the earlier lines. Test all those lines first. Off their union every \(Q_i\ge\mu_i\). Only on this complementary set will we approximate the amplitude.

## From bounded errors to ordinary polynomial cells

Form the planar arrangement of these lines and the polygon boundary, with disjoint lattice ownership. Test boundary lines and isolated sites for the exact product. Rational strict linear inequalities can be closed after integer tightening in the actual lattice parameters, preserving their integer sites. Process each remaining full-dimensional rational polygon \(C\) separately; collinear site sets can again be tested directly. Compute \(\nu_i=\min_{C\cap S}Q_i\) on nonempty pieces; it satisfies \(\nu_i\ge\mu_i\). On this cell we need ordinary polynomial approximants, possibly on further subpieces, to the functions \(e^{-(Q_i-\nu_i)}\). The scalars \(e^{-\nu_i}\) will be coefficients of an unknown ordinary polynomial. There is no need to expand them as ordinary rationals.

For clarity, use the pointwise construction inside the [fine planar moment proof](fine-moments-of-quasiconvex-polynomial-energies.md#a-rational-polygon-for-polynomial-weighted-summation). For an integer accuracy \(b_1\ge1\), take the cap \(Q_i\le\nu_i+T_1\) within \(C\), for \(T_1=b_1+4\). Sites outside the cap have \(e^{-(Q_i-\nu_i)}\le2^{-b_1}\). If the cap is thin, the proof locates its sites on polynomially many actual lattice lines, with segment endpoints obtained by cap supports. Test all those lines. On the remaining sites of the cell the zero approximant suffices for this profile. If the cap is thick, the unmarked construction obtains a rational outer polygon containing all its lattice sites and satisfying \(|Q_i-\nu_i|\le16T_1\) throughout, after clipping to \(C\). It uses a mesh of integer support directions, Markov norming on the integer hull, and Chebyshev extrapolation to the outer polygon. The Taylor polynomial of \(e^{-t}\) through degree \(O(T_1+b_1)\) has absolute error \(2^{-b_1}\) on that interval with an appropriate absolute constant. Substitute \(Q_i-\nu_i\) inside the outer polygon, and use zero outside. A constant energy permits the exact approximant one. This procedure requires only the supplier's rational polygons, lines and segment tests; sublevel sets themselves are not treated as polygonal summation domains.

Use the overlay of all these written pieces, with the actual facet and line counts charged. After exact tests of all added boundary lines and sites, let \(O\) be the remaining lattice sites and \(f_{\rm pol}\) the resulting piecewise polynomial amplitude, formed conceptually by multiplying each approximant by \(P_i e^{-\nu_i}\) and adding. Its degree on each remaining cell is at most \(d+O(D(T_1+b_1))\). For every tuple of coefficients the same catalogue satisfies
\[
          \|f-f_{\rm pol}\|_{2,O}\le \sqrt n\,kU\,2^{-b_1}M_*
                                   \le \sqrt n\,kU\,2^{-b_1}e^{A_*}\|f\|_{2,S}.
\]
Choose \(b_1\) so the last factor is at most \(\sqrt\eta/4\); for instance \(b_1=2A_*+\ell(16nkU)+\lceil\log_2(1/\eta)\rceil+4\) suffices. A rational comparison with powers of two gives the last ceiling. This choice depends on no numerical coefficient norm of the unknown direction. The comparison uses (1) at the scale of the *first full-rank caps*. Using the unrestricted minimum instead would lose control if a direction canceled at low-energy sites on the removed lines.

If the exact tests have failed, every proper site belongs to \(O\). On the proper sites, the norm of \(f_{\rm pol}\) is at least \((3/4)\sqrt\eta\,\|f\|_{2,S}\). On \(O\) its norm is at most \((5/4)\|f\|_{2,S}\). Thus at least one remaining cell of positive polynomial energy has proper fraction at least \(\eta/4\). The polynomial may differ between cells. Search each cell individually with the full ordinary monomial bank of its stated degree and common weight one. Neither the coefficients of \(f_{\rm pol}\) nor an oracle for \(f\) enter the search.

## Search invoice and scope

The physical facet receiver tests the boundary and segment lines against \(xy=N\) by integer quadratics and verification, including properness. In a full-rank cell it uses a polynomial progression leverage bound on sections along the larger operand. A visible proper pair is near a facet in that direction, and curvature of \(x\mapsto N/x\) prices the resulting intervals over all smaller-operand bit lengths. For each supplied affine lattice the cited mixed-divisibility block construction accounts for its actual row spacing, including the transposed orientation, without requiring a factorization of the vertical period. Rank-zero pieces are tested as points. With \(K_{\rm fac}\) the actual number of facet/lattice incidences and supporting lines, \(L=\operatorname{bitlen}N\), and \(d_{\rm out}\) the maximum approximating degree, the final invoice is
\[
                   O\bigl(K_{\rm fac} L[1+(d_{\rm out}+1)/\sqrt\eta]\bigr)
\]
verified small-root window tests, plus the direct tests. This applies on the clipped physical digit rectangle and with the finite-domain conventions of that theorem, charging every failed window and all polygon and lattice data. [Geometric strips, integer intervals and lattice-period costs](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md#supplied-affine-lattices-with-unfactored-periods)

For fixed \(k,d,D\), the supported-rank searches use at most \(k\binom{h_0+2}{2}\) rank increments and at most one emptiness test per search. Exact kernel heights follow from the actual integer coordinate bounds and the rank of the monomial matrices. Minima and supports use fixed-dimensional convex polynomial inequalities. All polynomial products and overlays for physical sites use at most two variables. The thresholds, \(m,h_0,A_*\), approximation degree, all chart heights, and the actual number of faces are bounded by \(F(k,d,D)\operatorname{poly}(\text{written size},1+\log(1/\eta))\). The reason this dependence has a fixed polynomial exponent in the written size is that the oscillation recurrences are affine-bounded in their previous threshold, the jet bound is fixed before cap discovery, and the geometric constructions then have a fixed number of stages of planar polynomial complexity. The bit cost per final window is that of the cited finite search. This is a transfer from a visible rational-phase bank on a supplied domain. It gives neither an all-input visibility theorem nor a fine relative factorization of the full Gram.
