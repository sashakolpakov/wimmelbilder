# Counting bilinear equations from low-degree address data

Consider two binary arrays \(X,Y\) indexed by the \(D\)-bit strings, with \(H=2^D\) entries each. The input specifies \(m\) bilinear equations over \(\mathbb F_2\). It can evaluate their simultaneous coefficient label \(v(u,w)\in\mathbb F_2^m\) in \(E\) bit operations. Equation \(i\) asks for

\[
 \sum_{u,w} X_u\,v_i(u,w)\,Y_w=b_i .
\]

Assume each \(v_i\), as a function of the address bits, has multilinear degree at most \(k\) on each side. Joint total degree at most \(k\) is sufficient. This is a promise about the supplied functions, or a property witnessed by a supplied polynomial representation. The cost bound includes reading the representation and producing its labels. Checking a degree promise for an unrestricted black box is a separate task.

Let \(T=\sum_{j=0}^{\min(k,D)}\binom Dj\). A deterministic construction reads at most \(T^2\) coefficient labels and produces a written bilinear system on \(2T\) variables. Its counts give exact counts for the original equations, with a known power of two accounting for the free variables. In particular, for fixed \(k\) and \(m\), feasibility, an exact count in the compact format below, and a sparse witness all have polynomial bit cost in the stated input parameters.

## Recovering the smaller system

Index the columns of \(\Phi\) by subsets \(A\subseteq[D]\) of size at most \(k\). Its row for \(u\) is the vector of monomials \(\Phi_{u,A}=\mathbf 1_{\{A\subseteq \operatorname{supp}(u)\}}\). The rows with \(|\operatorname{supp}(u)|\le k\) form a square submatrix with ones on its diagonal and zeros above it when the subsets are ordered by size. Consequently \(\Phi^\top\) maps onto \(\mathbb F_2^T\).

There is a unique \(T\times T\) matrix \(C_i\) with \(v_i(u,w)=(\Phi C_i\Phi^\top)_{u,w}\). Evaluate the label on pairs of addresses from this square submatrix, then invert the submatrix on both sides by binary linear algebra. The degree promise makes the resulting expression valid on all addresses. This takes \(T^2 E+\operatorname{poly}(D,m,T)\) bit work after reading the supplied representation.

Put \(U=\Phi^\top X,\ V=\Phi^\top Y\). The written tests are \(U^\top C_i V=b_i\). Each solution in \(U,V\) lifts to \(2^{2(H-T)}\) solutions in the original arrays. A representative has support only on the low-weight addresses used in the square submatrix. Recovering it is another triangular solve. This completely accounts for both dense arrays without visiting their entries.

## Fixing original array entries

Suppose the caller supplies \(p\) distinct entry pins across the two arrays with their prescribed bits. Duplicate pins can first be consolidated and a conflict gives zero solutions. Consider one side. Let \(F\) be the free addresses, and let \(u_0\) be the sum of the rows \(\Phi_{x,*}\) for pinned entries with bit one. The possible moment vectors form the affine space

\[
 u_0+\operatorname{span}\{\Phi_{x,*}:x\in F\}.
\]

Actual basis addresses for this span are also cheap to find. Form the binary prefix tree of the pinned addresses. The free addresses are the disjoint union of at most \(1+pD\) subcubes, obtained by taking the missing children of that tree, or taking the whole cube if there are no pins. In each subcube, evaluate the rows at the points with at most \(k\) ones **among its free coordinates**. These rows span every evaluation row in the subcube. Indeed, a column vector annihilating them defines a degree-at-most-\(k\) polynomial in the free coordinates which vanishes on all supports of size at most \(k\). Triangular inversion on those supports makes every coefficient zero. This proves the span claim by taking annihilators. Each cube requires at most \(T\) row evaluations. Ordinary elimination on the collected rows gives a basis of actual free IDs.

Write \(\rho_X,\rho_Y\) for the free ranks. Append affine equations specifying these two affine spaces to the **same** written system in \(U,V\). If its exact solution count is \(c\), the original count is \(c\,2^s\), with

\[
 s=2H-p-\rho_X-\rho_Y .
\]

The formula also covers empty free sets. A satisfying moment uses at most \(\rho_X+\rho_Y\) additional nonzero entries beyond the pinned ones. To produce the sparse witness, subtract the pinned offsets and solve for the two sets of basis coefficients. All unspecified original entries are zero.

## Bit cost and output

One may count using at most \(2^m\) quadratic Gauss sums after solving the affine equations. A potentially stronger bound comes from applying the general rank method to the \(C_i\). Compute its coordinate set once in the \(2T\) moment variables. Each new original pin list supplies only affine equations in moment space, preserving the original bound. First condition those selected moment coordinates, then perform affine elimination in the branch. If \(t_*\) denotes the parameter of the written moment system, the total work for one pin list is \(2^{O(t_*)}\operatorname{poly}(D,m,T,E,p,\text{input bits})\), including map construction and reconstruction of one witness. If many pin lists are requested, each computation is charged. [Rank algorithm and prefix costs](counting-written-boolean-quadratics-by-rank-and-fixed-variables.md)

The pair of binary integers \((c,s)\) represents the exact original count. The first uses at most \(2T+1\) bits and the second at most \(D+2\) bits. The expanded integer can require \(2H+1\) bits. The sparse witness likewise lists addresses, while writing both complete arrays costs \(2H\) bits. The result covers explicitly supplied pins. Arbitrary new tests on address pairs, implicit long pin lists and requirements on the order of the nonzero entries need their own representations and cost analysis.
