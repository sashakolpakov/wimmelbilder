# Divisor lines with unknown polynomial amplitudes

Let \(S\) be the sites of a bounded rational convex polygon on a supplied injectively parametrized affine lattice of rank at most two. In its integer parameters \(z\), let \(Q_1,\ldots,Q_k\) be written rational quasiconvex polynomials taking integer values on \(S\). For a numerical degree \(d\ge0\), consider all amplitudes
\[
               f(z)=\sum_{g=1}^k P_g(z)e^{-\lambda Q_g(z)},
                 \qquad \deg P_g\le d,\quad \lambda\ge\lambda_0>0 .
\]
Only the positive rational lower bound \(\lambda_0\) is required for the common rate. The \(P_g\) may have arbitrary complex coefficients, with no height bounds or evaluations supplied. Merge any phases differing by a formal constant on the actual parameter chart. Their terms combine into one degree-\(d\) polynomial at each \(\lambda\), and the algorithm needs only one phase representative. Here \(k\) counts the remaining groups. First assume every representative is a nonconstant polynomial. The case with a constant group is treated at the end.

For every integer \(b\ge1\) the algorithm returns a union \(\mathcal L\) of explicit lattice lines such that, simultaneously for all the displayed amplitudes,
\[
            \sum_{z\in S\setminus\mathcal L}|f(z)|^2
                    \le 2^{-b}\sum_{z\in S}|f(z)|^2.                 \tag{1}
\]
Equivalently the Gram outside the lines is at most \(2^{-b}\) times the full Gram in Loewner order, for the bank of all degree-at-most-\(d\) monomials times each phase, at every allowed rate. This extends the [fixed-mark line cover](divisor-lines-from-separated-integer-exponential-profiles.md). Its additional cost comes from acquiring sets of interpolation sites for the unknown polynomials.

Empty inputs, including \(k=0\) or \(S=\varnothing\), are immediate. A point or collinear set is returned directly, using one line if a line cover is required. Collinearity of the sites in a planar polygon is detectable by extremal integer linear optimization. Henceforth there are two integer parameters. Use integer bounds \(n\ge\max(1,|S|)\) and \(X\ge\max(1,|z_1|,|z_2|:z\in S)\) from a rational bounding box.

## A simultaneous interpolation site

Write \(t_j=\binom{j+2}{2}\), \(h=kd\), and \(\nu_j(z)\) for the evaluation row of all monomials of total degree at most \(j\). Suppose a set \(W\) of sites has evaluation rank \(t_h\) at degree \(h\). Define
\[
          U=t_d X^d,\qquad J=2\,t_d!\,X^{d(t_d-1)}.
\]
For any collection of at most \(k\) nonzero degree-\(d\) polynomials there exists one \(w\in W\) where **each** satisfies
\[
       J^{-1}\|P\|_{\mathrm{coef},\infty}
          \le |P(w)|\le U\|P\|_{\mathrm{coef},\infty}.               \tag{2}
\]
The upper bound holds everywhere on \(S\). To prove the lower bound, normalize each coefficient norm to one. Its bad subset in \(W\), where \(|P(w)|<1/J\), has evaluation rank less than \(t_d\) at degree \(d\). Otherwise choose a square nonsingular integer evaluation matrix on that subset. Its determinant has modulus at least one, and the cofactor formula bounds its inverse infinity norm by \(t_d!\,X^{d(t_d-1)}\). Interpolation then gives coefficient norm at most \(1/2\), also for complex coefficients. On each bad subset there consequently vanishes a nonzero rational polynomial of degree at most \(d\), using the constant one for an empty subset. Their product is nonzero of degree at most \(h\) and cannot vanish on all of \(W\). A site where the product is nonzero gives (2). The bad sets and their annihilators are used only in this proof. When \(h=0\), \(t_0=1\) and a single site suffices.

## Building the list from written data

Put \(\ell(t)=1+\lfloor\log_2t\rfloor\) for positive integers and choose
\[
 K=\left\lceil\ell(4kUJ)/\lambda_0\right\rceil,\qquad
 B=\left\lceil[b+\ell(4n k^2 U^2 J^2)+2]/\lambda_0\right\rceil .
\]
Start with an empty-edge forest on the phase indices. An edge stores an oriented integer difference, with sign reversed in the opposite direction. For two vertices in the same component, let \(C_{st}\) be the sum along the path from \(s\) to \(t\), and \(l_{st}\) its length. The node guard \(D(z)\) is the product over such pairs \(s<t\) of the factors
\[
       Q_s-Q_t-C_{st}-v,\qquad v\in\mathbb Z,\quad |v|\le(l_{st}+1)K .
\]
An empty product is one. Every difference here is nonconstant, so the guard is formally nonzero.

For each group \(g\), start with no selected rows of \(\nu_h\). While their rank is below \(t_h\), compute a rational basis \(a_j\) of their right kernel. Minimize \(Q_g\) on sites where
\[
               D(z)\sum_j(\nu_h(z)a_j)^2\ne0.                        \tag{3}
\]
This is exactly the set of guard-nonzero sites whose row increases the rank. The marked-minimum algorithm tests emptiness, finds the exact minimum and returns an attaining integer site. Add that row. These calls are on nonzero polynomial support inside quasiconvex sublevels. Ties can be resolved arbitrarily. [Planar marked-minimum and witness algorithm](fine-moments-of-quasiconvex-polynomial-energies.md#testing-for-a-nonzero-mark-on-a-cap)

If (3) becomes empty at rank less than \(t_h\), choose any nonzero right-kernel vector \(a\). The nonzero polynomial \(D(z)\nu_h(z)a\) vanishes on all sites in the polygon. Use the thin-cap line construction on the entire polygon and terminate this node. In particular this handles \(D\) vanishing at every site. Otherwise let \(W_g\) be the \(t_h\) sites, \(\mu_g\) the energy of the final site, and \(V_g(z)=\nu_h(z)a\) from any nonzero kernel vector immediately *before* the last insertion. The minima are nondecreasing because the successive sets of eligible rows shrink. Every site in \(W_g\) is guard-nonzero and has \(Q_g\le\mu_g\). Every guard-nonzero row strictly below \(\mu_g\) was already in the span before the final insertion. Thus \(D V_g\) vanishes on those lower lattice sites and on all guard-zero sites. This remains valid if several of the selected energies equal \(\mu_g\).

For each \(g\) add lines covering the lattice sites of the convex cap \(Q_g\le\mu_g+B\). The polynomial
\[
            D(z)V_g(z)\prod_{v=0}^{B}(Q_g(z)-\mu_g-v)
\]
is formally nonzero and vanishes on the entire cap grid, by the preceding rank test for lower energies and integrality for the remaining energies. A convex planar cap whose sites annihilate a nonzero degree-\(a\) polynomial has a constructive \(O(a+1)\)-line cover. The extremal triangle and Gauss-reduced coordinates give either the lines or a complete \((a+1)\)-by-\((a+1)\) integer interpolation patch, which would contradict vanishing. Empty and collinear caps require at most one line. This also gives the whole-polygon cover in the deficient branch. [Thin-cap line construction](fine-grams-with-independent-polynomial-marks-and-integer-energies.md#a-sparse-residual)

For every \(w\) in the union of the \(W_g\), and every \(s<t\) in different components, visit a child with new edge label \(Q_s(w)-Q_t(w)\), oriented from \(s\) to \(t\). Keep the lines from the current node as well as all descendants. A node with no cross-component pair has no children. This prescription enumerates possibilities without receiving any coefficient information.

## Relative tail for every direction

Fix \(\lambda\) and the polynomials and call \(g\) active if \(A_g=\|P_g\|_{\mathrm{coef},\infty}>0\). The zero direction satisfies (1). A branch is consistent if its edges join active groups and each edge label differs from \(\lambda^{-1}\log(A_s/A_t)\) by at most \(K\). Start at the consistent empty-edge forest. A whole-grid cover finishes the proof on that branch. Otherwise choose \(i\) attaining
\[
                         M=\max_g A_g e^{-\lambda\mu_g}>0 .
\]
By (2) some \(w\in W_i\) satisfies both mark bounds for every active group. Its \(i\)-th summand has modulus at least \(M/J\), since \(Q_i(w)\le\mu_i\). If the largest summand has no competitor of at least \(1/(2k)\) its magnitude, then \(|f(w)|\ge M/(2J)\). Outside this node's lines every \(Q_g>\mu_g+B\), giving
\[
         \sum_{S\setminus\mathcal L}|f|^2
             \le n k^2 U^2 e^{-2\lambda B}M^2
             \le 2^{-b}\sum_S |f|^2 .                               \tag{4}
\]

In the competitor case choose a largest term and a competitor within that factor. For their indices \(s,t\), the simultaneous bounds on the two normalized marks imply
\[
     \bigl|\lambda^{-1}\log(A_s/A_t)-(Q_s(w)-Q_t(w))\bigr|
                        \le\lambda^{-1}\log(2kUJ)\le K .
\]
If \(s,t\) were already connected, consistency along their path would put the integer \(Q_s(w)-Q_t(w)-C_{st}\) within \((l_{st}+1)K\) of zero. This contradicts \(D(w)\ne0\). The appropriate child is therefore present and consistent. Each such step joins two components. Within \(k-1\) steps a whole-grid cover or (4) must occur. Inactive groups need no consistent incident edges. This proves (1) for the common catalogue, including ties, unknown cancellations, and every allowed value of the rate.

## Cost and physical line tests

There are at most \(k t_h\binom{k}{2}\) children per node. The total work is
\[
       (2+k(d+1))^{O(k)}
          \operatorname{poly}\bigl(b,\max(1,1/\lambda_0),
                   \text{numerical phase degrees},\text{written size}\bigr).
\]
The written size includes the bit length of \(\lambda_0\). The degree-\(h\) searches use one marked-minimum call for each rank increment, plus a possible emptiness test. The kernel bases are recomputed from the actual integer monomials at the selected sites, with determinant bit bounds polynomial in \(t_h\) and \(h\log(2X)\). Each guard has \(O(k^3K)\) factors with offsets and path sums of polynomial bit length from the written site and energy bounds. The extra \(B+1\) factors per cap and the degree-\(h\) annihilator are charged. Products in two variables, support queries, integer optimization and line descriptions have polynomial bit cost per node in these numerical degrees and bit bounds. No exponential values or roots of unknown polynomials are evaluated.

Suppose the supplied lattice is in physical operand coordinates, with a positive-energy direction having fraction at least \(0<\eta\le1\) on proper integer pairs \(xy=N,\ x,y>1\). Choose \(b=\lceil\log_2(2/\eta)\rceil\) using a supplied rational lower bound for the fraction. Equation (1) puts a proper pair on a reported line. On \(a x+c y=d_0\), test the integer roots of \(a x^2-d_0 x+cN=0\), with direct linear and singleton cases, exact square-root, division, properness and domain checks. For \(N>1\) this is a nonzero polynomial on every genuine line. Charge every test, including lines containing no proper pair. Dependence on the visibility promise is polynomial in \(1+\log(1/\eta)\) for this nonconstant-phase result. The construction assumes the stated visibility for recovery.

## A constant polynomial background

If one merged phase is constant, absorb its common exponential into its unknown polynomial \(P_c\). Use its full \(W_c\) search at each node with representative phase zero. Skip only its cap line cover, whose annihilating polynomial would have an identically zero factor. Differences between distinct groups are still nonconstant. All groups, including the constant group, take part in the maximizer, witness and forest argument. At a dominant witness \(|f(w)|\ge M/(2J)\) for the **full** amplitude even when the witness's largest term is the constant group. Off the output lines the upper bound from (4) applies to \(r=f-P_c\) alone. Consequently
\[
                    \sum_{S\setminus\mathcal L}|r|^2
                            \le 2^{-b}\sum_S |f|^2 .                 \tag{5}
\]
For the physical recovery application, first test these lines. After unsuccessful tests all proper pairs lie in their complement \(O\) within \(S\). Choose \(2^{-b}\le\eta/16\). By the triangle inequality the norm of \(P_c\) on the proper pairs is at least \((3/4)\sqrt{\eta}\,\|f\|_{2,S}\), and \(\|P_c\|_{2,O}\le(5/4)\|f\|_{2,S}\). Thus \(P_c\) alone has proper fraction at least \(\eta/4\) on \(O\). On the physical digit rectangle and supplied polygon/lattice clips of the facet theorem, partition \(O\) by the line arrangement, tighten strict rational inequalities on its integer grid and use the monomial bank with common weight one. Its verified facet search costs an additional \(O(K_{\rm fac} L(1+(d+1)/\sqrt{\eta}))\) small-root window tests, where \(K_{\rm fac}\) counts the actual facet and segment lines and \(L\) is the bit length of \(N\). Isolated sites and all arrangement costs are also charged. This last invoice has numerical dependence on \(1/\sqrt{\eta}\). [Physical facet receiver and supplied-lattice extension](semiprime-recovery-2026-12-01/factor-windows-from-quasiconvex-cell-facets.md)
