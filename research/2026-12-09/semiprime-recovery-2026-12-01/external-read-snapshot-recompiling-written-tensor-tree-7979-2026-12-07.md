# Exact rank tests and a change of tensor tree

Suppose the input gives one scalar function \(F\) on a product of \(n\) finite, nonempty digit alphabets. It gives \(F\) as an explicit binary tensor tree over \(\mathbb F_2\) or \(\mathbb Q\). Each leaf supplies a vector for each digit. Each internal node applies a written bilinear map to its two child vectors, with scalar readout at the root. Every digit occurs at exactly one leaf. Charge all alphabet tables, core entries, bit lengths and their numerical dimensions.

**For any proposed split of the digits, one can test its exact rank up to a cap \(R\) on this original tree.** The split may cross arbitrarily many edges. The test takes polynomial bit work in the written input and \(R+1\). It either reconstructs the full row interpolation at rank at most \(R\), or exhibits an actual nonsingular minor of order \(R+1\). Consequently one can build an exact representation of \(F\) on a different supplied tree if all of its edge ranks are small. A finite list of permissible splits also allows the choice of tree to be computed.

The sibling workspace extracts pivot strings for an edge of a supplied tree by two sweeps. It also has an exact zero test and a procedure for choosing a tree from permissible splits. Here the operation connecting those results is testing an interpolation residual on the **original** tree for a split that need not be its edge. [Pivot extraction and interpolation](../morerumor/PIVOT_WINDOW_SQUARING.md) · [Reachable subspaces and zero testing](../morerumor/MIXED_TREE_RESOLVENT_STATE.md) · [Tree selection with counterexamples](../morerumor/HIDDEN_TREE_NATIVE_INVERSE.md)

## Testing any one split

Partition the leaves into \(S\) and its complement. Let \(M(x,y)=F(x,y)\), where \(x\) and \(y\) give the digits on the respective sides in their original positions. Maintain lists \(U,J\) of \(j\) actual row and column assignments with \(P=M[U,J]\) nonsingular. The empty lists start the procedure. Form the scalar function

\[
 E(x,y)=M(x,y)-M(x,J)P^{-1}M(U,y).
\]

At \(j=0\) use \(E=F\). Each of the at most \(j^2\) correction terms is a product of two restricted copies of \(F\), times an entry of \(P^{-1}\). To restrict a leaf, supply its pinned vector at every possible digit of that leaf. Keep its contribution to all the ancestor operations. Take tensor products of corresponding cores for pointwise multiplication. Direct sums with zero mixed blocks implement addition, with subtraction and the inverse entries in the scalar readout. **Every copy has the same original topology.** If the largest original bond width is \(w\), the resulting provisional width is at most \(w+j^2w^2\). Explicit binary cores of this width still have polynomial size.

Test whether \(E\) vanishes on every digit string. At a leaf retain a basis drawn from its actual digit vectors. At an internal vertex apply its bilinear map to every pair of retained child vectors. Keep independent original candidates, with backpointers to the two child assignments. Bilinearity proves that they span all reachable vectors. The disjoint child digit sets ensure that every candidate pair is jointly attainable. Thus a nonzero root readout supplies an actual full assignment \((x,y)\) at which \(E\ne0\). Retaining actual generators as well as the elimination data matters for extracting that assignment.

If \(E\equiv0\), then \(M=M[:,J]P^{-1}M[U,:]\), so its rank is exactly \(j\). If \(E(x,y)\ne0\), append that row and column. The determinant of the extended minor is \(\det(P)E(x,y)\) by the Schur complement identity, so its order increases by one. At the proposed cap, run the residual test once more, returning the larger minor if it succeeds. Rebuild each residual from the original tree and the current original-entry minor. This keeps the number of copies polynomial. Without a cap the runtime is polynomial in the actual discovered rank and the original input size.

## Constructing another tree

Handle \(F\equiv0\) directly by the reachable-space test. For a single digit, use its table. For a nonzero \(F\) and each nonroot node \(S\) in a proposed binary tree, perform the split test and retain its pivot lists \(U_S,J_S\), pivot matrix \(P_S\), and coordinates

\[
 h_S(x_S)=F(x_S,J_S)P_S^{-1}.
\]

For every exterior word \(y\), \(F(x_S,y)=h_S(x_S)F(U_S,y)\). At a leaf, tabulate \(h_S\) for its digits. At a nonroot internal node \(S=A\sqcup B\), install the core whose \((i,j)\) entry is the entire vector \(h_S(U_A^i,U_B^j)\). Indeed for each context in \(J_S\), first interpolate on \(A\) with the other digits held fixed, then on \(B\) with the chosen representative of \(A\) held fixed. Multiplying this row of context values by \(P_S^{-1}\) yields

\[
 h_S(x_A,x_B)=\sum_{i,j}h_A(x_A)_i h_B(x_B)_j h_S(U_A^i,U_B^j).
\]

The pivot lists at different nodes can be chosen independently. At the root use the scalar core \(F(U_A^i,U_B^j)\). The constructed tree computes the original scalar on every full word. At cap \(R\ge1\) its written size is \(O(nR^3+R\sum_i|\mathcal D_i|)\) field elements, where \(\mathcal D_i\) is the \(i\)-th alphabet.

For a finite explicit menu of sets and disjoint binary decompositions \(S=A\sqcup B\), test each possible nonroot set once up to the cap. A set with a nonsingular \((R+1)\)-minor is forbidden in any admissible tree. Process sets by increasing size. A permitted singleton is viable, and a larger permitted set is viable if it has a listed split into two viable sets. The root has no parent edge and needs only a viable split. If the root is viable, construct the selected tree using the retained pivots. Otherwise the forbidden-set minors and the split list certify that every tree in the menu exceeds the cap. This charges the entire split menu and every unsuccessful test.

## Arithmetic cost and limits

Over \(\mathbb F_2\) the rank calculations use ordinary binary linear algebra. Over \(\mathbb Q\), clear one common denominator per original core, including a leaf's alternative digit values. In an expanded contraction each term uses one entry per core in that subtree, and the number of terms is bounded by the product of its internal index widths. The numerator and denominator of every evaluated coordinate consequently have polynomial bit length in the written tree. Pivot inverses obey the corresponding determinant bounds. The residual's explicitly assembled cores likewise have polynomial bit length in the written input and \(R+1\). Keeping actual reachable vectors and using fraction-free linear algebra bounds all basis computations. Implicit repeated use of a subtree in a compressed circuit requires its own size and height analysis.

Small source width alone gives no bound on the ranks for a proposed split. For example, on the interleaved bit order \(u_1,v_1,\ldots,u_D,v_D\), width two suffices to compute \(\mathbf1_{\{u=v\}}\). A matching pair returns the state to the initial vector; a mismatch sends it to zero. Splitting all \(u\)'s from all \(v\)'s gives the identity matrix of order \(2^D\). Conversely, a guarantee of low rank without a written representation need not reveal any pivots. With individual entry queries, a single unknown nonzero entry has rank one and can be missed anywhere in the table.

The reconstruction applies to the function actually written on the original tree. A different function specified only by a pointwise transformation, even if cheap at one address, requires a way to represent or test its residual. In particular the separate inverse-function selection theorem in the sibling workspace has its own equivalence-test hypothesis. For Boolean bilinear counting, a rank factorization can feed a further moment calculation over \(\mathbb F_2\). The constant fiber argument in that calculation uses binary linear maps and does not carry over to rational linear maps on Boolean variables. [Finite bilinear model and output costs](counting-succinct-bilinear-tables-by-address-polynomials.md)
