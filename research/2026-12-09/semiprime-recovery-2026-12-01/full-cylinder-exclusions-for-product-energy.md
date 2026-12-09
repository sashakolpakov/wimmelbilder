# Full-cylinder certificates and discovery of affine exclusions

Supply a written binary affine chart \(w\in\mathbf F_2^n\), of written size \(S\), with ordinary binary operand readouts \(X,Y\) and target \(N>1\), all of widths at most \(L\). Put \(F=4(XY-N)\) and \(G=F^2\). Its integer Walsh expansion has \(O((L+1)^4)\) frequencies and coefficient bit lengths \(O(L+\log(L+2))\), and is constructible in polynomial bit work. Exact operand-length slices of at least two bits ensure that a product solution gives proper factors. No factor is assumed to exist.

Fix a written catalog \(D\subseteq\mathbf F_2^n\) containing every nonzero frequency of \(G\), and put \(M=|D|\). Additional labels are allowed. Retain the original catalog throughout restrictions, including labels whose coefficients cancel; project it under coordinate changes rather than replacing it by the new energy support. Related paid constructions are the [local frequency-group LP](/Users/sasha/rumor/semiprime-recovery-2026-12-01/local-frequency-groups-for-full-product.md) and the [original-catalog shared-mean and selector-discovery LP](/Users/sasha/rumor/discovering-affine-exclusions-from-full-product-energy.md). All operations here are exact rational or binary linear algebra, with bit costs charged. No arithmetic target runs or simulations are used.

## Full local cylinders

For \(h\ge1\), define
\[
 \mathcal W_h(D)=\{\operatorname{span}J:J\subseteq D,\ |J|\le h\},
 \qquad C=B_h(D)=\bigcup_{W\in\mathcal W_h(D)}W,
\]
where \(B_j(D)\) denotes sums of at most \(j\) catalog labels, including zero, and \(\chi_a(w)=(-1)^{a\cdot w}\). Include the empty generating set. For a linear functional \(\sigma:W\to\mathbf F_2\), use the cylinder
\[
 \delta_{W,\sigma}(w)=\mathbf1\{a\cdot w=\sigma(a)\ (a\in W)\}
   =2^{-\dim W}\sum_{a\in W}(-1)^{\sigma(a)}\chi_a(w).       \tag{1}
\]
The rank-zero cylinder is the constant 1. There are \((M+2)^{O(h)}\) groups, atoms and frequency columns, including enumeration and Gaussian elimination.

On any nonempty current affine chart \(A\), restrict these original atoms. Delete identically zero atoms; every remaining atom is a cylinder for a projected group of rank at most \(h\). Duplicates may be retained or combined. Solve
\[
 \beta_h(A)=\max B:\quad
 G|_A-B=\sum_{W,\sigma}\alpha_{W,\sigma}\delta_{W,\sigma}|_A,
 \qquad \alpha_{W,\sigma}\ge0.                            \tag{2}
\]
Match coefficients on **all** restricted frequency classes from \(C\), including absent target coefficients as zero, with the actual affine-origin phases. Distinct surviving characters are linearly independent. Thus this is exact functional equality; matching only nonzero target coefficients would be insufficient.

Write \(G|_A=c_0+\sum_{a\ne0}c_a\chi_a\) in normalized coordinates on \(A\). Singleton atoms provide the feasible floor \(B_0=c_0-\sum_{a\ne0}|c_a|\), since each \(|c_a|+c_a\chi_a\) is a nonnegative multiple of one such atom. Impose \(B\ge B_0\) without changing the optimum. Averaging (2) gives
\[
 c_0-B=\sum_{W,\sigma}\alpha_{W,\sigma}2^{-r_{W,A}},\qquad
 0\le\alpha_{W,\sigma}\le2^h(c_0-B_0),\quad r_{W,A}\le h.   \tag{3}
\]
Deleting zero atoms is needed for this boundedness. The explicit dyadic LP has polynomial rational solution heights and exact solution cost in its written size. Its total acquisition cost is
\[
                  (M+2)^{O(h)}\operatorname{poly}(S,L,n).   \tag{4}
\]
Constant targets and point charts are covered by the constant atom; empty charts are rejected before the LP. A positive bound excludes a true product. At a true product, any feasible certificate has \(\sum\alpha\delta=-B\), so an atom with \(\alpha>-B\) is forbidden. Proportional-cover certificates are included because
\[
 \theta_W(G_W-\ell_W)
 =\sum_\sigma\theta_W(G_W(\sigma)-\ell_W)\delta_{W,\sigma}
\]
has nonnegative coefficients. The added strength is a larger explicit LP, not an additional aggregate oracle.

## Restriction and discovery

For \(A'\subseteq A\), each atom restricts to zero or an allowed lower-rank cylinder. Its generators remain images of the fixed catalog. Hence
\[
                         \beta_h(A')\ge\beta_h(A).           \tag{5}
\]
Recomputing the feasible floor does not alter the optimum. Dropping canceled catalog labels is outside this monotonicity claim.

In intrinsic coordinates on a current chart, let a nonempty further fiber be \(w_0+H^\perp\), and set
\[
                H'=\operatorname{span}(H\cap B_{2h}(D)).    \tag{6}
\]
The larger fiber \(w_0+(H')^\perp\) has the **same LP**, after relabeling coefficient classes. Indeed, two labels \(a,b\in C\) collide precisely when \(a+b\in H\). Since \(C+C\subseteq B_{2h}(D)\), this is equivalent to \(a+b\in H'\). Their phases are fixed at the same origin. This includes collision with zero. Every group has the same kernel \(W\cap H=W\cap H'\), and the same projected atom coefficients. Consequently both the full coefficient matrix and the target vector agree. Further linear relations among distinct surviving characters do not impose additional coefficient-matching equations. Every group generated by at most \(h\) projected labels is the image of an original permitted group, so the argument also covers proper current charts with their projected fixed catalog.

If \(\dim H\le k\), a basis for \(H'\) can be selected from \(H\cap B_{2h}(D)\), with at most \(k\) members. Enumerate all independent lists of at most \(k\) labels from \(B_{2h}(D)\), all binary right-hand sides, and every consistent fiber's LP. Every codimension-at-most-\(k\) LP-refutable fiber is contained in an enumerated **larger** fiber with the same positive bound. The complete invoice is
\[
              (M+2)^{O(hk+h)}\operatorname{poly}(S,L,n).      \tag{7}
\]
This is a dominating inventory, not an enumeration of every original fiber. For \(k>1\), solving the complement of the excluded-cell union is additional work. For \(k=1\), unless the parent is already refuted, every refutable normal lies in \(B_{2h}(D)\setminus\{0\}\): any other normal leaves both sides' LP identical to the parent's. Thus all one-bit refutations are discovered within (4), without supplied selector names.

## Exhaustive affine closure

Test the whole chart and all one-bit refutations. A refuted side forces its complementary affine equation. Both sides refuted, a positive whole-chart bound, or inconsistent forced equations give the single empty outcome. Iterate until no equation is forced. This preserves every true product and requires at most \(n\) strict nonempty dimension decreases, followed possibly by emptiness. Rebuilding the energy from the original operand readouts retains polynomial support and heights. Total work remains \((M+2)^{O(h)}\operatorname{poly}(S,L,n)\).

This closure is independent of an exhaustive schedule. Let \(T(A)\) intersect \(A\) with all currently forced halves, with the empty conventions above. It is deflationary. By (5), a half forced on \(A\) is either already satisfied on \(A'\subseteq A\), or forced there too; hence \(T(A')\subseteq T(A)\). Iteration reaches the greatest fixed subchart. Every fixed subchart survives each step of any sequential schedule, while an exhaustive terminal chart is itself fixed. Therefore all such terminal outcomes agree. The claim concerns exactly this exhaustive one-bit rule with the fixed catalog, not capped testing, added inference rules, or changing dictionaries.

## Random hashes and short-frequency collisions

Fix the chart and catalog before drawing a uniformly random \(b\)-dimensional row space \(H\subseteq\mathbf F_2^d\), \(0\le b\le d\). For \(d\ge1\), every fixed nonzero \(a\) satisfies \(\Pr(a\in H)=(2^b-1)/(2^d-1)\). Thus
\[
 \Pr\bigl(H\cap B_{2h}(D)\ne\{0\}\bigr)
 \le\frac{(2^b-1)(|B_{2h}(D)|-1)}{2^d-1}.                 \tag{8}
\]
Off this event, (6) is zero and **all** right-hand-side fibers have the parent's LP optimum. Iid uniform hash rows conditioned on rank have the same row-space law. The catalog may not be fitted after observing the hash.

For propagation, suppose the pre-draw chart is already terminal for the one-bit rule. If \(H\cap B_{4h}(D)=\{0\}\), every hash fiber remains terminal. After any additional nonconstant pin \(q\), two distinct nonzero labels in \((H+\langle q\rangle)\cap B_{2h}(D)\) would lie in the same nonzero coset modulo \(H\), and their difference would violate the assumed separation. There is therefore at most one; (6) identifies the added fiber's LP with the parent's whole-chart or one-bit LP, neither positive. Use (8) with \(4h\) for this stronger event. Terminality does not assume that an actual zero exists.

More generally, if \(H\cap B_{2h(k+1)}(D)=\{0\}\) and \(K\) is any additional pin space of dimension at most \(k\) modulo \(H\), then \(\operatorname{span}((H+K)\cap B_{2h}(D))\) has rank at most \(k\). Otherwise \(k+1\) independent short generators have dependent images modulo \(H\), and a nonempty sum is a nonzero member of the forbidden intersection. Every resulting positive-bound fiber is consequently contained in a preexisting parent codimension-at-most-\(k\) positive-bound cell. This does not price the complement of their union.

For \(M=L^{O(1)}\), \(d=\Omega(L)\), and \(b+h\log(L+2)=O(Q_N)\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), both the \(2h\) and \(4h\) exception probabilities are at most \(\exp(-\Omega(L)+O(Q_N))\). Conditioning on any event of probability at least \(\exp(-O(Q_N))\) preserves that order by division by its probability, without independence. This limits the specified random-hash source for this fixed certificate family; it does not apply to targeted short-sum normals or different inference procedures.

## The \(2h\) radius is attained by a product square

Fix \(h\ge4\), and give each operand \(4h\) independent literal bits with positive even power-of-two increments on distinct positions:
\[
 X=A+U,\quad U=\sum_{i=1}^{4h}u_i x_i,\qquad
 Y=B+V,\quad V=\sum_{j=1}^{4h}v_j y_j,\qquad N=AB.
\]
The positive odd baselines have zeros in those positions and fixed higher leading bits. For example \(A=B=2^{4h+1}+1\), \(u_i=v_i=2^i\), give exact operand lengths \(4h+2\). The factors are explicit by construction; this is not a hard factoring family. Use the positively scaled energy
\[
                   E=(XY-N)^2=(BU+AV+UV)^2=G/16.
\]
After Boolean multilinear reduction, all coefficients are nonnegative. Monomials use at most two \(x\)-bits and two \(y\)-bits. Every singleton coefficient is positive, as is every quartet with two bits from each operand. A Boolean monomial on \(T\) contributes Walsh coefficients of sign \((-1)^{|a|}\) for \(a\subseteq T\), so contributions to a fixed label cannot cancel. The Walsh support catalog \(D\) therefore contains all singletons and these quartets, and every label has Hamming weight at most four.

The parity normal \(a_*\) on all \(8h\) bits has minimum catalog length exactly \(2h\): the weight bound proves the lower bound, and a partition into \(2h\) disjoint two-by-two quartets attains it. In particular it is outside \(B_{2h-1}(D)\).

Let \(c>0\) be the least singleton Boolean coefficient of \(E\), the minimum of \(B^2u_i^2\) and \(A^2v_j^2\). Then \(E-c(\sum_i x_i+\sum_j y_j)\) is a nonnegative sum of degree-at-most-four Boolean monomials, each a permitted rank-at-most-four cylinder. In the quartet partition let \(s_j\) be the integer bit sum and \(z_j\in\{0,1\}\) its parity. Each \(s_j-z_j\ge0\) is a permitted rank-four table. Split the quartet indices into two sets of \(h\), with aggregate parity bits \(p_L,p_R\); each \(\sum_{j\in L}z_j-p_L\) and \(\sum_{j\in R}z_j-p_R\) is a nonnegative table on \(h\) catalog characters. On the odd fiber \(a_*\cdot w=1\), \(p_L+p_R=1\), giving
\[
 \sum_i x_i+\sum_j y_j-1
 =\sum_{j=1}^{2h}(s_j-z_j)
   +\left(\sum_{j\in L}z_j-p_L\right)
   +\left(\sum_{j\in R}z_j-p_R\right).                     \tag{9}
\]
Expanding these explicit nonnegative tables into cylinders certifies \(E\ge c\) on that fiber. A cheapest singleton word attains \(c\), so the LP optimum is exactly \(c>0\). The unrestricted optimum is zero, since \(E\) is a nonnegative sum of permitted monomial atoms and vanishes at the zero word. The corresponding values for \(G\) are scaled by 16. Thus \(B_{2h-1}(D)\) cannot replace \(B_{2h}(D)\) in an inventory of **all** fixed-chart one-bit refutations.

The original-catalog shared-mean LP in the linked discovery note has a different result here. Its local scope incidences and sign tables can change only through relations involving at most \(h+1\) catalog labels: \(h\) generators and one further original label. Since \(a_*\) has length \(2h>h+1\), that LP is identical on the unrestricted cube and odd fiber. Its unrestricted objective has a feasible value zero from the zero word, so it cannot directly refute the odd fiber. The full-cylinder LP also matches intermediate frequencies from \(C\setminus D\), including the two half-parity labels which collide with opposite phase. This is a contrast between the stated LPs on the fixed chart. Simpler coordinate pins can already recover this example's zero word; no lower bound on terminal closure or factor recovery follows.

## Invoice and remaining quantifier

For a supplied chart and fixed polynomial-size catalog, all one-bit refutations and exhaustive affine closure cost \(\exp(O(h\log(L+2)))\operatorname{poly}(S,L,n)\). The codimension-\(k\) inventory costs \(\exp(O((hk+h)\log(L+2)))\operatorname{poly}(S,L,n)\), with chart acquisition, later branching, complement search and verification additionally charged. Choosing \(h\log(L+2)=O(Q_N)\) prices this closure at the requested scale. It does not prove that the closure leaves a small factor chart on every arithmetic input. No all-input classical \(L_N[1/4,O(1)]\) factoring theorem is claimed.
