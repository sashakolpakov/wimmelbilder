# Fine Grams with independent polynomial marks and integer energies

On the sites \(S\) of a bounded convex rational polygon in an explicitly parametrized affine lattice of rank at most two, consider the row
\[
 F_i(z)=P_i(z)2^{-Q_i(z)},\qquad 1\le i\le k .
\]
The \(P_i\) are independently specified complex-rational polynomials. Each \(Q_i\) is a rational polynomial **integer-valued on the sites**. Assume the \(Q_i\) are convex on the polygon. Quasiconvexity of each \(Q_i\) and each \(Q_i+Q_j\) also suffices. Use actual integer lattice parameters and count each site once. There is a deterministic algorithm giving exact compact basis rows \(B\) and a dyadic Hermitian matrix \(\widehat A\) such that, for \(G=\sum_S F^*F\),
\[
 (1-2^{-b})G\preceq B^*\widehat A B\preceq(1+2^{-b})G
 \qquad (b\ge1).                                                     \tag{1}
\]
The bit cost is polynomial in \(k!\), \(b\), the numerical degrees and written input length. Each row of \(B\) is an original row specified at an actual site. Its entries are rational coefficients times powers of two with binary exponents. Exact column dependencies are preserved by (1). The factorial pays for explicit determinant expansions. No common scalar ordering of the different \(Q_i\) is assumed.

Two planar operations enter the argument. On the nonzero support of a polynomial, one can find an actual minimizer of a quasiconvex polynomial. One can also evaluate a polynomially marked exponential moment to absolute error at the scale of its supported minimum. These operations accept polygonal clips and integer segments. For base two and rational energy \(q\) with supported minimum \(\mu\), approximate the positive scalar \(\log 2\) by a positive rational in the energy \((\log 2)(q-\mu)\). On supported sites \(q-\mu\ge0\). The exponential error is at most the scalar error times \(\max_S|q-\mu|\) since \(e^{-x}\) is 1-Lipschitz on \(x\ge0\). Include logarithmic guards for the energy range, site count and mark height. Restore the compact scale \(2^{-\mu}\). [Marked energy minima and moments](fine-moments-of-quasiconvex-polynomial-energies.md) · [Pair moments in a common frame](fine-cardinal-grams-for-a-scalar-exponential-family.md)

For a bounded nonconvex rational polygon, triangulate it first and give its lattice sites disjoint ownership, including edges and vertices. Price every resulting convex piece. In each pivot search take the best witness across all pieces before normalizing the residual. This gives one global frame with the same peak-factor bound. Form the moment arrangements on individual pieces and add their contributions in that frame, with guard bits for the number of pieces. The shape conditions are needed on each piece.

## A sparse residual

The core query takes an explicitly expanded numerator
\[
             g(z)=\sum_{\ell=1}^s p_\ell(z)2^{n_\ell-Q_\ell(z)} .       \tag{2}
\]
Here \(n_\ell\) are binary integers, \(Q_\ell\) are original energies, and \(p_\ell\) have Gaussian integer coefficients. Bound their moduli on \(S\) by an integer \(U\ge1\) using coefficient and coordinate heights. Write \(G_0=\lceil\log_2(8sU)\rceil\). The query certifies zero on \(S\) or finds a nonzero witness within a factor \(C\) of \(\max_S|g|\), with \(\log C\) polynomial in the data. This logarithmic control suffices for the relative Gram.

Merge terms whose energies differ by constants as polynomials in the current integer parameters. Ignore empty domains. Each such difference is an integer by evaluation at one site. Use an original energy \(Q_i\) for each group and absorb the constant offsets into \(n_\ell\). Within a group, sort offsets and split at consecutive gaps greater than \(G_0\). For each resulting cluster with smallest offset \(a\), form
\[
                  H(z)=\sum_{\ell\ {\rm in\ cluster}}2^{n_\ell-a}p_\ell(z).
\]
Its shifts are at most \(sG_0\), and its coefficients have polynomial bit length. Discard identically zero clusters and empty groups. Retain the surviving raw terms for later restriction and moment evaluation. The cluster polynomials are used for identity tests and the support guard. Gaps between clusters remain binary integers. If all groups vanish, return zero.

For each surviving group let \(m_i\) be its largest remaining offset, \(H_i\) its top cluster polynomial, and \(v_i(z)=2^{m_i-Q_i(z)}\). The group's modulus is at most \(sU v_i\). Where \(H_i(z)\ne0\), its modulus is at least \(2^{-sG_0-1}v_i\). A nonzero Gaussian integer has modulus at least one. At the scale of the top cluster's smallest offset, all lower clusters together have modulus at most \(sU2^{-G_0}\).

Set \(J=sG_0+\lceil\log_2(16s^2U)\rceil+2\). Form the product \(D(z)\) of all \(H_i\) and all polynomials
\[
             Q_i-Q_j-(m_i-m_j)-u,\qquad i<j,\quad -J\le u\le J,\quad u\in\mathbb Z .
\]
It is formally nonzero since distinct groups have nonconstant differences. Its numerical degree and coefficient bit size are polynomial in the data of (2), including \(s\). At a site with \(D\ne0\), the integer exponents of any two \(v_i\) differ by more than \(J\). The largest group dominates the rest and
\[
       2^{-sG_0-2}\max_i v_i(z)\le |g(z)|\le s^2U\max_i v_i(z).       \tag{3}
\]
The upper bound holds everywhere. The lower bound uses the nonzero top polynomial of the largest group and the triangle inequality.

If any sites with \(D\ne0\) exist, compute \(\mu_i=\min_{D\ne0}Q_i\) for every group and an actual minimizing site. Put \(V=\max_i2^{m_i-\mu_i}\). One of these sites has response at least \(2^{-sG_0-2}V\). Every group cap \(Q_i<\mu_i\) has all its lattice sites on \(D=0\) and has the same sites as the closed cap \(Q_i\le\mu_i-1\). Find a polynomial-size cover of those sites by lattice lines. If no site has \(D\ne0\), cover all sites of the polygon by lines instead. Outside the pooled lines in the first case, all \(v_i\le V\). Crucially the bare scale \(2^{n_\ell-Q_i(z)}\) of each remaining term is at most \(V\), independently of the polynomial's value at \(z\).

For this cover, apply the planar thin-cap test to a nonzero polynomial of degree \(a\) vanishing on all lattice sites of a convex cap. Empty or collinear site sets take at most one line. Otherwise the test uses an extremal integer triangle and Gauss-reduced coordinates. Either one integer coordinate has \(O(a+1)\) consecutive values, supplying the lines, or the cap contains a complete \((a+1)\)-by-\((a+1)\) patch in unimodular grid coordinates. The patch contradicts vanishing. Computing the lines and the required convex-cap supports has polynomial bit cost. [Thin-cap construction](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

## Regrouping on a line

On each pooled line, take its clipped integer progression. In rank one use the input line itself. Recompute groups, offset clusters and the guard after substituting this parameter, so identities specific to the line are detected. Deleted cluster polynomials that were identically zero in the plane remain zero there. The new guard is a nonzero univariate polynomial whenever any group remains. Isolate and test its integer roots on the progression, numbering at most its degree. For a complex polynomial use a nonzero real or imaginary part and filter its roots. Evaluate the actual sparse expression at all exceptional sites. On the remaining sites apply (3) with the line's groups. For each group minimize its energy over those sites, testing the resulting witnesses. If all sites are exceptional, the root list suffices. Constant energies and constant nonzero guards are allowed.

On each nonexceptional line piece, the bare scale of every remaining term is at most \(2^{sG_0+2}\) times the modulus of one of the actual line witnesses, whenever nonexceptional sites exist. For a line on which every group is identically canceled the contribution is zero. In the planar complement the earlier witness for \(V\) may be outside the piece, which suffices. The original \(U\) still bounds raw polynomial values at the original grid sites after line substitution. Thus taking the largest actual witness across the initial search and the lines decides zero exactly, and otherwise gives the promised approximation with \(C=2^{sG_0+2}s^2U\). A rank-zero site is checked directly.

At a point, sparse dyadic sign and zero tests cost polynomial work even with enormous numerical gaps between exponents. For integer coefficients \(a_\ell\), cluster exponents at consecutive gaps exceeding \(\lceil\log_2(8\sum|a_\ell|)\rceil+p\) for \(p\) requested relative bits. Evaluate each short cluster exactly and skip zero clusters. The least unit in the leading nonzero cluster exceeds the entire lower tail by the prescribed factor. An empty list or an all-zero sum is recognized exactly. Real and imaginary parts can be evaluated separately. Compare squared moduli exactly by subtracting their two sparse expansions and testing the sign. The same calculation gives scientific approximations to ratios with nonzero sparse denominators, without expanding them as ordinary dyadics.

## Pivot rows and the fine Gram

Multiply all original columns by one common positive denominator \(D_P\), so the polynomial marks are Gaussian integral in the integer lattice parameters. Process the scaled columns in order. Given \(j\) independent selected columns and \(j\) actual selected rows forming an invertible minor, adjoin the candidate column and a variable bottom row \(z\). Its determinant \(g(z)\) has at most \((j+1)!\) literal terms of the form (2). Each coefficient polynomial is a last-row mark times a product of at most \(j\) mark values at selected sites, including a permutation sign. Each shift is a signed sum of at most \(j\) energy evaluations at those sites. Their heights are polynomial in \(k\) and the original written data. Rebuild the residuals directly from the actual rows at each step. With no selected columns the determinant is just the candidate column.

If \(g=0\) on \(S\), the candidate column is already spanned there, by the invertibility of the previous minor. Skip it. Otherwise append the largest-modulus witness returned by the residual search, append the column, and retain the residual \(u(z)=g(z)/d'\) normalized by its value \(d'\ne0\) at this new pivot. Index the resulting functions as \(u_1,\ldots,u_r\), and their denominators as \(d'_1,\ldots,d'_r\). Each vanishes at all earlier pivot rows and equals one at its own. For the largest witness factor \(C_*\ge1\) the matrix \(T_{ij}=u_j(z_i)\) is unit lower triangular and \(|u_j(z)|\le C_*\) on \(S\). The retained functions span the selected columns by triangular elimination, and these span all columns on the sites. Writing \(B\) for the matrix of original **unscaled** feature rows at the pivots gives
\[
 F(z)=u(z)T^{-1}B,\qquad A_{\rm N}=\sum_{z\in S}u(z)^*u(z),
 \qquad G=B^*T^{-*}A_{\rm N}T^{-1}B .                              \tag{4}
\]
The global scaling used during selection leaves this identity valid for the original rows. A zero-rank bank gives zero. The pivot rows contribute \(T^*T\) to \(A_{\rm N}\), hence \(A=T^{-*}A_{\rm N}T^{-1}\succeq I\).

For \(A_{\rm N}\), pool the exceptional lines from all retained residuals and partition the polygon into disjoint relatively open faces using its boundary and these lines. Rational strict linear inequalities can be closed on the integer grid after denominator clearing. Off the lines use the surviving planar expressions. On every line face regroup each residual on that line, and split at its finitely many exceptional integer sites. At these sites and at vertices evaluate normalized residuals directly. This costs polynomially many pieces. On a line introduced for a different residual its own line minimizations still give witnesses on the original grid, each bounded by \(C_*|d'_j|\) for residual \(j\).

On the remaining pieces use the local surviving expansions, dropping an identically canceled residual there. For a term in residual \(j\), its bare exponential scale divided by \(|d'_j|\) is at most \(2^{sG_0+2} C_*\) by the established bounds. Use the worst such bound \(V_*\) across the residuals. To compute a term pair in \(\overline{u_i}u_j\), obtain the signed moment of the polynomial \(\overline{p_\ell}p_{\ell'}\) at the supported minimum of the pair energy \(Q_\ell+Q_{\ell'}\). Restore the binary offsets and the two pivot denominators, with conjugation, using scientific arithmetic. At the minimizing site the product of the two normalized bare exponential scales is at most \(V_*^2\). Thus cancellation within a polynomial or between term pairs requires no uncharged absolute precision. If the paired mark has empty support, return zero for it. Segments use the same source in rank one. Bounds apply after cancellation of identically zero local clusters.

Let \(s_*\le k!\) bound the term count, \(n\ge\max(1,|S|)\) be a binary site-count bound, and \(U\) bound all raw mark moduli for the determinant terms. An individual scaled term pair contributes at most \(nU^2V_*^2\) in modulus. Obtain each normalized moment to sufficient absolute accuracy and each nonzero compact scale to sufficient relative accuracy. Summing with a given final entry tolerance needs additional \(O(\log(n+1)+\log(U+1)+\log(V_*+1)+\log(s_*+1)+\log(\#\mathrm{pieces}+1))\) guard bits. Exceptional sites use the direct sparse ratios. The fixed-dimensional polynomial expansions, cap-support calls, line arrangements and pointwise sparse calculations are all polynomial in the stated invoice.

Finally \(\|T^{-1}\|_\infty\le(1+r C_*)^r\) by the finite nilpotent expansion in \(T-I\), and \(A_{\rm N}\) has max entry at most \(n C_*^2\). Approximate the strict lower triangle of \(T\) by sparse ratios and keep its diagonal and upper zeros exact. The rounded triangular inverse obeys the same bound with \(C_*+1\). The identity \(\widehat T^{-1}-T^{-1}=\widehat T^{-1}(T-\widehat T)T^{-1}\) bounds the propagated error. Thus \(b+O(\log(n+1)+r\log(2+r C_*)+\log(r+1))\) absolute precision bits in the entries of \(T,A_{\rm N}\), including room for symmetrizing and rounding (4), suffice for spectral error \(2^{-b}\) in \(A\). Equation (1) follows from \(A\succeq I\). Both the logarithms of the condition bounds and the output size are polynomial in the charged data.

This construction uses integer-valued energies, a fixed planar physical dimension, and exact polynomial identities after restriction. Its work includes all terms in the expanded cofactors. The marks may be independent across columns and may vanish on entire low-energy pieces.
