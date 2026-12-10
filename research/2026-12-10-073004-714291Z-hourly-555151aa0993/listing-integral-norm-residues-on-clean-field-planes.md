# Listing all bounded integral norm residues on a clean field plane

For a clean rank-two plane, the integral factors of all height-eligible rationally split pullbacks have only \(\exp(O(Q))\) possible remainders modulo \(S(\xi(\xi-1))\), and a complete list of the locally admissible remainders can be computed in that much bit work. Here \(L=\log(2N)\) and \(Q=(L(\log(2L))^3)^{1/4}\) at the native degree. The list includes remainders with a nonzero coefficient of \(\xi\) over the base algebra. For each remainder, the remaining quotient of a monic factor has degree four and satisfies explicit linear conditions. The construction uses the small absolute norm of the remainder. It requires neither generators of units nor a test for principal ideals. ROOT proposed applying archimedean norm packing to the full residue algebra; the independent quadratic reviewer checked the component and precision bounds. [Rank-two planes](clean-rank-two-planes-for-fixed-critical-norm-fields.md) · [Vertical perturbations](vertical-square-searches-and-a-fixed-trace-on-clean-norm-planes.md)

## A listing theorem for squarefree monic quotients

Let \(T\in\mathbb Z[X]\) be monic and squarefree of degree \(r\ge1\). In \(\mathcal O=\mathbb Z[X]/T\), represent \(\gamma\) by its unique integral polynomial \(g\) of degree \(<r\). Given integer bounds \(H,A\ge1\), list all
\[
          \|g\|_\infty\le H,\qquad
                  0<|\operatorname{Res}(T,g)|\le A.                         \tag{1}
\]
If \(s\) is the dense binary input length, the work, including the complete output, is \(A\,s^{O(r)}\). A prescribed signed norm, relative norm or congruence can be tested on the list at its actual per-candidate cost. The numerical \(A\) in this bound matters. The rational-polytope listing below adapts the two-irreducible norm algorithm to the whole squarefree quotient; the count uses the archimedean packing estimate separately in each field factor. [Earlier simultaneous norm listing](semiprime-recovery-2026-12-01/exact-norm-listing-in-coefficient-boxes-2026-12-05.md) · [Fieldwise packing at conjugate evaluations](counting-fixed-radix-global-splits-at-roots-of-unity.md)

Factor \(T=\prod_j T_j\) into monic rational irreducibles and isolate their roots. Use one real embedding per real root and one complex embedding per conjugate pair, with respective weights \(w_i=1,2\). Put \(R=2+\|T\|_\infty\) and choose \(b\ge1\) least with \(2^b\ge rHR^{r-1}\). Every evaluation in the coefficient box has modulus at most \(2^b\). On a solution of (1), the norm is nonzero in each field factor and is an integer there. Thus every individual modulus is at least \(2^{-rb}\). Choose an upper radius \(D_i=2^{a_i}\) at each embedding, with \(-rb\le a_i\le b\). For every solution some choice has \(|g(\beta_i)|\le D_i<2|g(\beta_i)|\) simultaneously. Keep only choices with
\[
          V_j=\prod_{i\ {\rm over}\ T_j} D_i^{w_i}\ge1\quad\text{for all }j,
             \qquad \prod_j V_j\le 2^r A .                                 \tag{2}
\]
These exact dyadic tests preserve at least one box for every solution, including points on shell boundaries. They use no allocation or factorization of the integer \(A\).

For each kept choice enumerate a rational outer polytope. Set \(\mu=2^{-rb}\) and approximate each \(\beta_i\) by a complex dyadic \(\widetilde\beta_i\) within \(\min(1,\mu/[8Hr^2(R+1)^{r-1}])\). The difference-of-powers identity gives \(|g(\widetilde\beta_i)-g(\beta_i)|\le\mu/8\) throughout the coefficient box. Impose the original coefficient cap and rational linear inequalities bounding each real and imaginary component of \(g(\widetilde\beta_i)\) in absolute value by \(D_i+\mu/8\). All points required in this box are retained; all points in its polytope satisfy \(|g(\beta_i)|\le2D_i\). Root isolation and this refinement use polynomial bit work. If only an archimedean cap \(2^b\) is initially supplied, the inverse Vandermonde matrix gives the sufficient coefficient bound \(H=\lceil r!R^{r^2}2^b\rceil\): its determinant in modulus is \(\sqrt{|\operatorname{disc}T|}\ge1\), and its cofactors have the indicated elementary upper bound. The original archimedean cap can be checked at output by algebraic-real comparison. [Certified complex root refinement](https://arxiv.org/abs/1301.4870)

Here a uniform count of all the integer candidates, including zero divisors in the outer polytopes, is needed. For a field factor \(j\) of degree \(r_j\) scale each embedding coordinate by \(V_j^{1/r_j}/D_i\). The product of these scale factors with their multiplicities is one. Distinct projected algebraic integers have difference of absolute norm at least one. In the scaled coordinates some real or imaginary component of the difference therefore has absolute value at least \(1/\sqrt2\). Every candidate lies in the cube of component radii \(2V_j^{1/r_j}\); partitioning its axes into intervals of length at most \(1/2\) gives at most \(10^{r_j}V_j\) distinct projected points since \(V_j\ge1\). The map from \(\mathcal O\) into the product of these fields is injective. Multiplying the bounds and using (2) gives at most \(20^r A\) candidates per kept polytope, irrespective of the index of the image order.

Use exact integer linear feasibility to bisect the bounded integer coefficient intervals, expanding only boxes that contain an integer point of the rational polytope. The depth is at most \(r\lceil\log_2(2H+1)\rceil\). Each feasible node at a fixed depth contains a different candidate, and only its two children need testing. This charges empty polytopes and failed children as well. Feasibility in dimension \(r\) costs \(r^{O(r)}\operatorname{poly}(s)\) here; there are at most \(((r+1)b+1)^r\) choices of radii. Test (1) by an exact resultant, apply any further requested predicates and sort the coefficient vectors to remove duplicates across overlapping boxes. These bounds prove the stated work. [Integer feasibility and recursive listing](semiprime-recovery-2026-12-01/exact-norm-listing-in-coefficient-boxes-2026-12-05.md#enumerating-the-faces-and-their-integer-points)

## The small norm and height on the whole plane

Use \(P(\xi)=\xi(\xi-1),\ Z=P(\xi),\ l=1+4Z,\ d=2k,\ h=k-2\ge7\) and the clean data \(q,S,E,z_0\). Make \(S\) squarefree by the published short perturbation if needed, reconstructing \(E,z_0\) with the same clean register. Either retain that \(E\) or use one of the verified cubic perturbations \(E'=E+2qZlJ\), \(\deg J\le3\). In the following \(E'\) includes the choice \(J=0\). For every field in the resulting plane,
\[
\begin{split}
 F_{u,H_1}&=F_*+2uSlE'+H_1 S^2lZ,\qquad
 F_*=E'^2+NS^2l-z_0^2S^2 lZ^2,\\
 F_{u,H_1}&\equiv a_*^2\pmod S,\qquad
 a_*=\operatorname{rem}_S E'=a+2qZlJ\ \in\mathbb Z[Z].                  \tag{3}
\end{split}
\]
Indeed \(E=a+S(Z^2+e_1 Z-a(0))\), with \(a\) the integral CRT remainder of height at most \(q\). The added term has degree at most five, below \(h\). The coefficients of \(S,a_*\) are polynomial in \(d,q\), including the bounded grids for \(S,J\). Moreover \(\gcd(S_q,a_*\bmod q)=1\). Otherwise a nonconstant common factor composed with \(P\) would divide the clean irreducible \(J_q(\xi)=A_q(P)+\xi B_q(P)\), since \(a_*\equiv A_q\bmod (S_q,q)\) and \(S_q\mid B_q\). Its degree would be below \(d\).

Take \(T(\xi)=S(P(\xi))\) of degree \(r=2h=d-4\) and the involution \(\iota(\xi)=1-\xi\). The ring \(\mathcal O\) is free of rank two over \(\mathbb Z[Z]/S\), with basis \(1,\xi\). The requirement on an oriented remainder is precisely the relative norm equation \(\gamma\gamma^\iota=a_*^2\) as a local test, together with any requested coefficient congruences. Its absolute norm is
\[
                  A=|\operatorname{Res}(S,a_*)|^2>0.                        \tag{4}
\]
This follows by taking the determinant norm in the tower, or by multiplying the two conjugate evaluations above each root of \(S\). The discriminant of \(T\) equals \(\operatorname{disc}(S)^2\prod_{S(\alpha)=0}(1+4\alpha)=\operatorname{disc}(S)^2\), because \(S(-1/4)=(-1/4)^h\). Thus all embeddings in the listing theorem are distinct. Hadamard's bound on the Sylvester determinant gives \(\log(2A)=O(d\log(2dq))\). In particular it uses the short representative \(a_*\), including when \(E'\) itself has much larger coefficients.

To include every global factor from fields of coefficient height at most \(H_F\ge1\), take the following explicit remainder cap. For a monic factor \(G\) of a split \(F(P)=G(\xi)G(1-\xi)\), let \(M(G)\) denote Mahler measure. Each reflected root gives \(M(G(1-\xi))\ge 2^{-d}M(G)\). Since \(\|F(P)\|_1\le2^d(d+1)H_F\), the coefficient bound \(\|G\|_\infty\le2^dM(G)\) gives \(\|G\|_\infty\le4^d\sqrt{(d+1)H_F}\). Reducing a degree-\(d\) polynomial by the monic degree-\((d-4)\) polynomial \(T\) needs at most five leading-term cancellations. Each increases its coefficient one-norm by at most the factor \(1+\|T\|_1\), and \(\|T\|_1\le2^h\|S\|_1\). A sufficient integer cap is therefore
\[
            H=\left\lceil(d+1)4^d\sqrt{(d+1)H_F}\,
                                (1+2^h\|S\|_1)^5\right\rceil .              \tag{5}
\]
Apply (1) with (4)–(5) and test the relative norm by multiplication and monic reduction in \(\mathcal O\). For an oriented list one may also impose \(\gamma\equiv J_2\bmod (2,T)\) and \(\gamma\equiv J_q\bmod(q,T)\) by the same reductions. The designated plants satisfy these two labels simultaneously. To retain every possible global split, omit the label tests or include both local choices at each prime, since the orientation matching the binary factor may match either clean factor. At the native \(d\asymp(L/\log(2L))^{1/4}\), \(q=\operatorname{poly}(L)\), and \(\log(2H_F)=\operatorname{poly}(L)\), the dense input to (1) has length \(\operatorname{poly}(L)\). Both \(\log A\) and \(r\log s\) are \(O(Q)\). Thus setting up and returning the entire local list costs \(\exp(O(Q))\) bit operations per retained chart, also for the polynomial-size clean bank after its original expected setup.

Each listed representative \(g\) leaves a monic quartic \(D(\xi)\) in a possible global extension \(G=g+TD\). For example put \(C_g=(F_*(P)-gg^\iota)/T\), an integral polynomial by (3) and the exact relative norm test. Before imposing any global quadratic equations, reduction of the proposed norm identity modulo \(T^2\) gives
\[
      g^\iota D+gD^\iota\equiv C_g+2u\,l(P)E'(P)\pmod T .
\]
This is a written linear system over \(\mathbb Q\) in the four lower coefficients of \(D\) and the horizontal coordinate \(u\). The signed midpoint \(G(1/2)=2^{-d}\) is one further linear equation for the designated orientation. A solution still has to satisfy the full norm identity, the integer endpoint product and the chart restrictions. The enumeration certifies the entire bounded list of local norm residues that must be examined, including those outside the prescribed planted remainder.
