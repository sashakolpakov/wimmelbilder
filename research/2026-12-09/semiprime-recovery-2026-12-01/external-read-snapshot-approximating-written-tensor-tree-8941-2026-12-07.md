# Certified approximation on another tensor tree

Let \(F\) be a rational scalar function on a product of finite, nonempty digit alphabets, supplied as one explicit binary tensor tree. Each digit occurs at one leaf. Write \(S_0=\sum_x F(x)^2\). The input also gives a finite list of permissible digit subsets and binary splits, including leaves and a root. All table entries, widths, bit lengths, alphabets and listed splits are charged. Take \(n\ge2\) leaves, \(k\ge1\), and rational \(t>0\); a single leaf is already an explicit table.

There is a deterministic algorithm to choose a permitted tree and write a rational tensor \(\widehat F\) on it. For a subset \(A\), write \(\tau_A\) for the squared Frobenius error of the best rank-\(k\) approximation of the matrix of \(F\) across \(A\) and its complement. With at least one permitted tree the guarantee is

\[
 \|F-\widehat F\|_F^2
 \le 2\min_{\mathcal T}\sum_{A\text{ nonroot in }\mathcal T}\tau_A+(2n-2)t .
\]

The algorithm supplies a directly computed rational upper bound on the actual squared error. It uses at most \(B=\lceil4k\log_2(S_0/t)\rceil\) basis vectors per edge when \(S_0>t\). To implement this bound with rational arithmetic, put \(q=S_0/t\), \(j=\lfloor\log_2 q\rfloor\), and \(x=q/2^j-1\). Then \(\ln q\le j+x\le\log_2 q\). A budget of \(\lceil4k(j+x)\rceil\) suffices for the geometric decrease below. At \(S_0\le t\), check the split list for a viable tree and return zero on that tree, or report that the list permits none. The bit cost is polynomial in the written inputs, \(B+1\), and the output size. The comparison is with a sum of errors of the original tensor on separate cuts. These errors can exceed the optimal squared error for a single rank-\(k\) tree representation.

## One arbitrary split

Write \(M(x,y)=F(x,y)\) with \(x,y\) on opposite sides of the proposed split; the digit order in the original tree stays fixed. Keep actual rows forming a basis of a selected row space. Let \(P\) denote its orthogonal projector, \(E=M(I-P)\), and \(S=\|E\|_F^2\). Initially \(E=M\). If \(S>0\), adding a row with nonzero residual \(e_x\) decreases \(S\) by exactly \(\sum_z\langle e_x,e_z\rangle^2/\|e_x\|^2\). This follows by projecting onto the single residual direction orthogonal to the old span.

For any prefix cell \(C\) of the row digits, compute

\[
 D_C=\sum_{x\in C}\|e_x\|^2,\qquad
 N_C=\sum_{x\in C,z}\langle e_x,e_z\rangle^2 .
\]

Cells partition both sums. A zero-denominator cell has zero numerator. Choose a positive-denominator child with \(N_C/D_C\) at least the parent ratio and continue to a full row. At the root the ratio is \(\sum_i\sigma_i(E)^4/S\); the leaf gives the exact drop from that actual row. The construction requires neither evaluating singular values nor examining all row addresses.

If \(\tau\) is the tail beyond rank \(k\) for \(M\), then the corresponding tail for \(E\) is at most \(\tau\): project a best rank-\(k\) competitor for \(M\) on the right by \(I-P\). Cauchy–Schwarz on the leading squared singular values gives a drop of at least \((S-\tau)_+^2/(kS)\). As long as \(S>2\tau\), the next energy is at most \(S(1-1/(4k))\). Stop at \(S\le t\) or after \(B\) steps. The achieved, exactly measured loss \(\delta\) is at most \(\max(t,2\tau)\): if neither threshold has been reached, geometric decay brings \(S\) to \(t\) within that budget. The newly selected row always has a nonzero residual, so its enlarged Gram matrix is nonsingular.

One can replace the factor two by \(1+\epsilon\), for rational \(0<\epsilon\le1\), with at most \(\lceil2k/\epsilon\rceil\) additional rows per cut. If \(\tau\le t/2\), the first budget already suffices. For \(\tau>t/2\), unless the algorithm already stopped at \(t\), the first budget gives \(S\le2\tau\). For \(z=(S-\tau)/\tau\) in \((0,1]\), the drop bound gives \(z'\le z-z^2/(2k)\). While \(z'>0\), its reciprocal grows by at least \(1/(2k)\). Hence the final loss is at most \(\max(t,(1+\epsilon)\tau)\), including the early-stop case. The bit cost for this refinement uses the enlarged budget \(B+\lceil2k/\epsilon\rceil\).

## Computing each reading on the original tree

For selected original row addresses \(r_1,\ldots,r_j\), compute the Gram matrix \(G_{ab}=\sum_y F(r_a,y)F(r_b,y)\). With \(g_a(x)=\sum_y F(x,y)F(r_a,y)\), the residual is

\[
 E(x,y)=F(x,y)-\sum_{a,b}g_a(x)(G^{-1})_{ab}F(r_b,y).
\]

Each \(g_a\) uses two copies of \(F\) on the original tree. A column digit is shared across these copies and summed at that leaf. The resulting vector is constant there as a function of the external column digit. Each restricted copy retains its pinned vectors. Pointwise products and direct sums therefore realize \(E\) on the original topology at polynomial width in \(j\) and the original width. At each step rebuild from the original rows and \(G^{-1}\).

For \(D_C\), contract two copies of \(E\) with both arguments shared. For \(N_C\), the four factors are

\[
 E(x,y)E(z,y)E(x,w)E(z,w).
\]

At a row leaf sum over a pair of digit values with the pattern \(x,z,x,z\), restricting only \(x\) to the requested prefix. At a column leaf sum the pattern \(y,y,w,w\). All identifications are local to the same physical leaf. Only a constant number of residual copies is used and no contraction between different trees is required. Ratios of the rational results can be compared by cross multiplication. Clearing denominators per written core bounds the bit heights of original contractions, including the logarithm of the number of summed words. Determinant bounds control each fresh Gram inverse. These are costs for an explicit tree; a circuit which repeatedly uses a succinctly stored subtree needs separate accounting.

## Assembling the approximation

For each permitted nonroot digit set \(A\), apply the selection procedure with the exterior word as the row address. The selected functions on \(A\) are columns of \(B_A(x_A,i)=F(x_A,r_i)\). Put \(L_A=(B_A^\top B_A)^{-1}B_A^\top\) and \(P_A=B_A L_A\), extended by the identity on exterior digits. Store the achieved loss \(\delta_A=\|(I-P_A)F\|_F^2\). Use the split list to minimize the sum of these rational losses. For a nonroot allowed set, add its loss to the minimum over compatible child sums. At leaves use just their loss; at the root include only the child sums. This charges every tested subset and returns the tree with the smallest certificate in the supplied menu, or detects an empty menu.

The root core for the selected children \(A,B\) is \((L_A\otimes L_B)F\). At an internal node \(S=A\sqcup B\), use \((L_A\otimes L_B)B_S\); at a leaf use \(B_S\). For example, the numerator of each internal core entry is a sum over \(x_S\) of \(B_A(x_A,i)B_B(x_B,j)B_S(x_S,h)\), before applying the two Gram inverses. Three copies of the original tensor suffice. Exterior digits are pinned to their individual contexts; unused external labels are not summed. The root uses \(F\) itself for the third factor. All output cores are rational.

These cores implement the projectors in ancestor-first order. Projecting onto both child spaces replaces \(B_S\) by \((B_A\otimes B_B)(L_A\otimes L_B)B_S\). The two child projectors on disjoint sets commute. When taking one step from tensor \(Y\) to \(P_A Y\), orthogonality gives

\[
 \|F-P_A Y\|_F^2
 =\|(I-P_A)F\|_F^2+\|P_A(F-Y)\|_F^2
 \le\delta_A+\|F-Y\|_F^2.
\]

Induction proves the checked error bound \(\sum_A\delta_A\) on the selected tree. Parent and child spaces can be chosen independently. Comparing that sum to the sum on a tree minimizing the stated tail benchmark proves the initial guarantee. If the zero approximation was selected at the outset its exact loss is \(S_0\).

## A full-rank example and the precision of the answer

For \(H=2^D\), set \(M(u,v)=1+H^{-1}\mathbf1_{\{u=v\}}\). This has a constant-width presentation in interleaved digit order. Across the split \(u\mid v\) its rank is exactly \(H\). After selecting any one row, every other row is within squared distance \(2/H^2\) of it, so its projection has total squared error less than \(2/H\). Even the constant tensor has squared error \(1/H\), yet its sum of all entries differs from the true sum by exactly one. For a requested linear statistic with weights \(g\), a squared-error certificate \(\Delta\) gives the explicit bound \(\left|\langle F-\widehat F,g\rangle\right|\le\sqrt{\Delta}\|g\|_2\). The statistic and the required accuracy determine what tolerance is useful.

This complements the exact off-tree rank test. The sibling workspace already prices prefix error contractions and orthogonal Gram projections in other settings. The calculation here constructs the approximating rows and the changed tree for the same supplied function. [Exact tree change](recompiling-a-written-tensor-on-a-different-tree.md) · [Prefix error contractions](../morerumor/PHYSICAL_TENSOR_ERROR_WINDOWS.md) · [Gram projection](../morerumor/RELATIVE_RESIDUAL_READOUT.md)
