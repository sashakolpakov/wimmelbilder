# Exact counting with fewer multipliers in a written Boolean system

For a list of \(m\) quadratic equations in \(n\) binary variables, one can compute the exact solution count using a mixture of two operations. Fix selected variable values, then sum over the independent quadratic parts of the remaining equations. **The choice of variables can itself be computed in polynomial time** with a factor-three bound on the exponent parameter. A connected family below gives a third-scale literal expansion and a quarter-scale counting algorithm on the same sparse input.

## The parameter and the count

Work over \(\mathbb F_2\). The equations \(f_i(x)=b_i\) are given explicitly, including constants, affine coefficients, and cross terms. Reduce squares by \(x_j^2=x_j\). For each pair of distinct variables \(e=\{j,k\}\), collect its cross-term coefficients across the equations into a label \(v_e\in\mathbb F_2^m\). Omit zero labels. For a set of variable positions \(S\), define

\[
 s(S)=\operatorname{rank}_{\mathbb F_2}\{v_e:e\cap S=\varnothing\},
 \qquad t_*=\min_S\bigl(|S|+s(S)\bigr).
\]

For a given \(S\), branch over its \(2^{|S|}\) binary assignments. In each branch, cross terms incident to \(S\) become affine, and every unhit cross term retains its label. Row-reduce the matrix of quadratic coefficients, carrying the **whole equations**, including their right-hand sides, through the same invertible row operations. There remain \(s(S)\) rows with quadratic parts and \(m-s(S)\) affine rows. An inconsistent affine system contributes zero. Otherwise solve it and substitute its injective affine parametrization into the quadratic rows. Every assignment in the branch is counted once.

With \(a\) free bits and \(s=s(S)\) remaining tests \(q_i(z)=0\), the branch count is

\[
 2^{-s}\sum_{\lambda\in\mathbb F_2^s}
       \sum_{z\in\mathbb F_2^a}(-1)^{\sum_i\lambda_i q_i(z)} .
\]

Each inner sum costs polynomial bit work. A phase \(xy+xL+yM+R\), with \(L,M\) affine in the other variables, sums over \(x,y\) to \(2(-1)^{R+LM}\). Multilinearize the product and repeat. A remaining affine phase contributes zero if its linear part is nonzero, and otherwise contributes the signed number of free assignments. The branch numerator needs at most \(a+s+2\) bits, and the division by \(2^s\) is exact. Affine substitution is linear on quadratic polynomials modulo affine polynomials, so any further genuine affine elimination can only reduce the residual rank. [Existing local quadratic-sum algorithm](wimmelbilder/notes/quadratic-phase-path.md)

For written input length \(L\), the count costs \(2^{|S|+s(S)}\operatorname{poly}(L,n,m)\) bit operations, including all branches. The final count has at most \(n+1\) bits. The numerical variable count is included in case a sparse encoding declares many free variables.

## Finding the variables to fix

Start with no selected edges. Repeatedly select an edge disjoint from the previously selected endpoints whose label is independent of the previously selected labels. Testing independence and scanning the edge list are polynomial in the written input. Let \(h\) be the number of selected edges at termination, and take \(S\) to be all their endpoints. Every edge disjoint from \(S\) has its label in the selected span. Thus \(|S|+s(S)\le3h\).

For any other \(S'\), at most \(|S'|\) selected edges meet \(S'\), because the selected edges are disjoint. The remaining selected labels are independent in the residual span for \(S'\). Consequently \(h\le |S'|+s(S')\), and the computed exponent parameter is at most \(3t_*\).

One can also find an exact minimizer in \(O(3^{t_*}\operatorname{poly}(L,n,m))\) bit work. Choose a budget and maintain a set \(S\) and a permitted label subspace \(W\), charging \(|S|+\dim W\). If an edge \(ij\) is disjoint from \(S\) and its label is outside \(W\), branch on adding \(i\) to \(S\), adding \(j\) to \(S\), or adjoining its label to \(W\). Every branch spends one unit. Any feasible completion either fixes an endpoint or includes the label in its permitted subspace, so at least one branch preserves that completion. Stop successfully when every edge is covered. Iterating budgets up through \(t_*\) gives the stated bound. Both procedures measure cost in the given variable coordinates.

## Reusing one choice for witnesses and intervals

After a positive count, add a literal prefix equation for one child. Its positivity determines which child can be retained. At most \(n\) additional counts recover a satisfying assignment. Every added affine row appends only zeros to the cross-term labels, so the originally selected \(S\) and its bound apply throughout.

The same statement works when the desired output address is a specified affine readout of a larger assignment. If address bits are written quadratic readouts instead, include all their quadratic rows in the initial label catalog for choosing \(S\). Any requested prefix uses only some of these rows. Deleting unused row coordinates projects the labels linearly and cannot increase their residual rank. An ordinary interval of \(D\)-bit addresses is the disjoint union of \(O(D)\) binary prefix ranges, so one computed choice suffices across its decisions as well.

For existence, an original address needs a satisfying auxiliary extension exactly when it is valid. To count distinct addresses by counting assignments, a unique extension or a known constant extension count suffices. Variable multiplicities require additional accounting. All auxiliary variables, equations, address readouts, and their construction costs belong to the input bound.

## A connected family with different exponents

Take \(r,g,J\ge1\). For block \(a=1,\ldots,r\) introduce variables \(c_a\), \(y_{ai}\) for \(1\le i\le g\), and \(u_{aj},v_{aj}\) for \(1\le j\le J\). Use these \(m=r(g+1)\) outputs and any specified right-hand side:

\[
 f_{ai}=c_a y_{ai}\ (1\le i\le g),\qquad
 f_{a0}=\sum_{j=1}^J (u_{aj}v_{aj}+c_a v_{aj})
                  +\mathbf1_{\{a<r\}}c_a y_{a+1,1}.
\]

The cross-term graph is connected. Monomials \(c_ay_{ai}\) and \(u_{a1}v_{a1}\) exhibit the \(m\) independent labels. A vertex cover must meet \(r(J+1)\) disjoint edges, obtained by taking one center edge and all the matching edges per block. All centers and all \(u\)'s attain this cover size. Fixing only the \(r\) centers leaves residual rank \(r\). The \(2r\) disjoint edges \(c_a y_{a1},u_{a1}v_{a1}\) have independent labels, proving \(t_*=2r\).

Every full multiplier mask gives a bilinear phase \(x^\top M_\lambda y\), using the \(c,u\) variables on the left and the \(y,v\) variables on the right. The inner sum is \(2^{n-\operatorname{rank}M_\lambda}>0\), by summing over one side. Every one of the \(2^m\) terms in the literal expansion is therefore positive at the zero right-hand side. Equivalently, the count as a function of the right-hand side has all \(2^m\) Walsh coefficients nonzero. Every output is attainable: set all centers to one, set the \(y\)'s to their prescribed values, and use one matching pair per block to set its final bit. A rank-deficient linear projection of these \(m\) output bits would admit incorrect outputs into an exact equality test.

To fix the scale in terms of actual written bits, put \(Q_\alpha(z)=z^\alpha(\log z)^{1-\alpha}\). For large \(z\) take

\[
 r=\lceil Q_{1/4}(z)\rceil,\qquad
 g=\lceil Q_{1/3}(z)/r\rceil,\qquad
 J=\lfloor z/(r\log z)\rfloor .
\]

In a sparse list with fixed-width binary variable indices, there are \(rg+2rJ+r-1\) cross-term occurrences with index width \(\Theta(\log z)\). Thus the written length \(L=\Theta(z)\), and all declared variables occur. The literal multiplier enumeration visits \(2^{\Theta(Q_{1/3}(L))}\) nonzero terms. The algorithm above constructs its map and computes the same exact count for one supplied right-hand side in \(2^{O(Q_{1/4}(L))}\) bit operations. Writing an entire table of counts for all right-hand sides would be a larger output task.

### A polynomial count for the connected example

The displayed family also admits a stronger bound. Only \(s_a=y_{a1}\) links the preceding block to block \(a\). Given \(s_a=s\) and \(s_{a+1}=t\), let \(Y_a(c)\) count the choices of the other \(g-1\) variables \(y_{ai}\) consistent with \(c=c_a\). Then \(Y_a(1)=1\) and \(Y_a(0)=2^{g-1}\mathbf1_{\{b_{ai}=0\ \forall i>1\}}\). The separate condition on the first bit is \(cs=b_{a1}\). Translating each \(u_{aj}\) by \(c\) leaves \(J\) independent pairs, each having three assignments of product zero and one of product one. The number of assignments of the pairs with total parity \(h\) is \(H_J(h)=(4^J+(-1)^h2^J)/2\).

With addition of bits modulo two, define a two-by-two matrix per block by

\[
 G_a(s,t)=\sum_{c=0}^1\mathbf1_{\{cs=b_{a1}\}}Y_a(c)H_J(b_{a0}+ct).
\]

The required count is \((1,1)G_1\cdots G_r(1,0)^\top\). The initial sum includes both values of \(y_{11}\), and the terminal zero implements the absent final bridge. After reading the indexed family, this takes \(O(rg)\) right-hand-side inspections and \(O(r)\) arithmetic operations on \(O(n+1)\)-bit integers. Thus one supplied count on this family has a polynomial-time algorithm. The quarter-scale bound comes from the general rank method. The two-state calculation uses the extra block structure and covers the original equations. Additional constraints linking distant blocks require a separate analysis.

The corresponding hypothesis for another problem would be an explicit encoding with small \(t_*\), a paid address readout, and the required relationship between assignments and original objects. Converting Boolean gates to quadratic equations by itself gives no such parameter bound.
