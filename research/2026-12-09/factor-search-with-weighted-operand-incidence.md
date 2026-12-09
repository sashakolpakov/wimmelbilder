# Matching concentration and operand leverage scores

For a positive integer \(N\), the proper pairs \(xy=N\) form a matching in a Cartesian grid of distinct operand values. Each operand has at most one partner. This permits a deterministic search for a factor when a class of weighted functions concentrates on the true pairs, even if the class allows an arbitrary function of either operand. The search lists candidate values for the operands. It never needs the functions that give the concentration.

## An endpoint of a matching must have high leverage

Let \(\phi\) be a real matrix on finite operand sets \(\mathcal X,\mathcal Y\), with rank \(r>0\), column space \(U\) and row space \(V\). Write \(P_U,P_V\) for their orthogonal projectors and \(\ell_U(x),\ell_V(y)\) for the corresponding diagonal entries, called leverage scores. Let \(S\) be a nonempty matching of cells. For arbitrary real functions \(a,b\) consider the amplitude

\[
             G_{xy}=\phi_{xy}\big(a(x)-b(y)\big).
\]

In fact the following upper bound holds on the entire larger space \(T\) of matrices of the form \(G_1+G_2\), where the columns of \(G_1\) lie in \(U\) and the rows of \(G_2\) lie in \(V\). The displayed amplitudes lie there by writing \(G=\operatorname{diag}(a)\phi-\phi\operatorname{diag}(b)\). For every nonzero \(G\in T\),

\[
              \frac{\sum_{(x,y)\in S}|G_{xy}|^2}{\|G\|_F^2}
                  \ \le\ \max_{(x,y)\in S}\big(\ell_U(x)+\ell_V(y)\big).
\]

To see this, the Frobenius orthogonal projector onto \(T\) sends \(Z\) to \(P_U Z+ZP_V-P_U ZP_V\). Left and right projection commute. Restricting both indices of this operator to the matching gives diagonal contributions from its first two terms, since no two selected cells share a row or column. The last term being subtracted is positive semidefinite. More explicitly its restricted entries are \(P_U(x_i,x_j)P_V(y_i,y_j)\). The largest eigenvalue of the restricted projector equals the largest possible squared fraction on \(S\) over unit vectors in \(T\), by the equality of the two operator norms for a map and its adjoint. This proves the bound. The projection formula is standard in matrix completion. [Recht, Eq. (3)](https://www.jmlr.org/papers/volume12/recht11a/recht11a.pdf#page=4)

Consequently visibility at least \(\eta>0\) forces a true endpoint with leverage at least \(\eta/2\). The factor two is sharp for general matchings even within the displayed amplitude family. For an \(n\times n\) all-ones matrix take the diagonal matching, \(b=-a\) and a nonzero vector \(a\) of mean zero. Its matching fraction is \(2/n\), and every endpoint has leverage \(1/n\). For the entire \(T\) there is also a converse within this factor of two. At any selected cell one can choose a single column \(P_U e_x\) placed at \(y\), or a single row \(P_V e_y\) placed at \(x\). A nonzero choice attains the corresponding endpoint's leverage on that cell alone. This converse uses the full space \(T\).

## Acquiring the lists

For the bit-cost statements let \(L\) bound the bit lengths of the target and both operands, and charge the encoding of the supplied rational threshold \(0<\eta\le1\). Assume the rational amplitude \(\phi(x,y)\) is given by a written common-order tensor program on the operand digits. A joint guard can be incorporated as zeros in this matrix on a Cartesian completion. Use its rank and its row and column spaces *after* that operation. The fully written guard, digit order and operand decoding are charged. The squared weight for the displayed amplitude is then \(\phi_{xy}^2(a(x)-b(y))^2\). Use as \(S\) the actual nonzero, legal proper pairs with \(xy=N\).

Test the cut between the two operand registers by exact pivot discovery. At rank \(r\) it yields \(r\) actual rows and columns spanning \(V,U\) at bit cost polynomial in \(r\) and the written input, even when the registers were interleaved. For \(V\) let \(v(y)\) collect the values of the independent pivot rows at \(y\), and set \(B=\sum_y v(y)v(y)^\top\). It is positive definite. The mass of the leverage scores over a physical prefix \(u\) is exactly

\[
       \sum_{y\succeq u}\ell_V(y)
           =\operatorname{tr}\!\left(B^{-1}\sum_{y\succeq u}v(y)v(y)^\top\right).
\]

The prefix Gram uses two copies on the same remaining digits. All these quantities are rational and their bit heights are controlled by the input and pivot minors. Keep prefixes of mass at least \(\eta/2\). The total at every depth is \(r\), so at most \(2r/\eta\) prefixes survive per depth. Do this on both sides. There are at most \(4r/\eta\) candidate endpoints and \(O(1+Lr/\eta)\) prefix measurements for \(L\)-bit operands, with the two rank-zero sides handled by an empty list when \(\phi=0\). For each candidate test divisibility, properness, the partner's domain and the nonzero masked entry. If none passes, no displayed amplitude has the stated visibility on this bank. All target-dependent source and guard construction is part of the bit cost. [Acquiring actual pivot rows](recompiling-a-written-tensor-on-a-different-tree.md) · [Exact physical Gram measurements](product-gram-histograms-and-visible-factor-pairs.md)

For a supplied positive sum of squared amplitudes, visibility of the sum implies visibility at least as large in one component of positive total mass. The lists for those components can be combined, charging all ranks and searches. For a sum *inside* one square, take the joint spaces \(U=\sum_j\operatorname{col}(\phi_j)\) and \(V=\sum_j\operatorname{row}(\phi_j)\). Every sum of \(\operatorname{diag}(a_j)\phi_j-\phi_j\operatorname{diag}(b_j)\) lies in the same \(T(U,V)\), even when only the combined amplitude concentrates. The list size is then at most \(2(\dim U+\dim V)/\eta\). For a written family \(\phi(\theta,x,y)\), test the two cuts \(x\) versus \((\theta,y)\) and \(y\) versus \((\theta,x)\). They acquire the two joint spaces without listing the parameters. When extra legality depends on the parameter, incorporate it into these amplitude matrices. Pinning the reported operands and finding a nonzero masked amplitude on the parameter register certifies a legal realization. A positive concentration guarantee ensures such a realization at some listed pair. If only legality is requested, including parameters with zero amplitude, apply the zero test to the pinned legality indicator itself.

Acquiring the joint spaces is substantive. If an arbitrary unknown product of two arbitrary one-sided functions is allowed, one can select any single pair using its two point indicators. Existence of such a rank-one amplitude then says nothing about which endpoints to test.

For the narrower tensor-product space \(U\otimes V\) on a Cartesian domain the restricted projector is the entrywise product of the two matching-index projector submatrices \(A,B\). Both are positive semidefinite contractions. The Schur product theorem gives \(A\circ B\preceq A\circ I=\operatorname{diag}(A)\), and also the inequality with the sides exchanged. Either one affordable side's heavy-leverage list at threshold \(\eta\) suffices in this case.

## Target-dependent polynomial weights on broad operand intervals

On an \(n\)-site arithmetic progression the maximum leverage of the degree-\(d\) univariate polynomial evaluation space is at most \(\min(1,64(d+1)^2/n)\). Its leverage at a site is the supremum of the squared value there divided by the sum of squared site values over nonzero evaluation vectors. For \(d\ge1,n\ge2\) rescale the sites to \(0,\ldots,n-1\). If the continuous maximum magnitude of a polynomial there is \(K\), Markov's inequality bounds its derivative by \(2d^2K/(n-1)\). Choose a side of a maximizing point with at least half the interval available. A segment of length \(\lambda=(n-1)/(4d^2)\) on this side has magnitude at least \(K/2\) throughout. For \(\lambda\ge2\) it contains at least \(\lambda/2\) sites, bounding the leverage by \(8/\lambda\). For shorter segments the unit bound suffices. The constant-polynomial and one-site cases follow directly. [Markov bound and its use on physical progressions](refitting-product-moment-certificates-on-rectangles.md)

Therefore on a Cartesian product of two such progressions the squared fraction on any true matching is at most

\[
           \min\left(1,\ 64(d+1)^2(1/n_X+1/n_Y)\right)
\]

for *every* nonzero amplitude of the form \(\sum_{j=0}^d [a_j(x)y^j+b_j(y)x^j]\). The \(a_j,b_j\) may be arbitrary functions chosen after seeing \(N\). Each summand has rows in the polynomial space on \(Y\) or columns in the polynomial space on \(X\), so the proof uses the joint tangent-space bound and permits cancellations. In particular this covers \(\phi(x,y)=P_N(xy-N)\) times \(a(x)-b(y)\) for every degree-\(d\) polynomial \(P_N\). On two progressions of \(2^{\Omega(L)}\) sites and \(d=\exp(O(Q_N))\) with \(L\) of order \(\log N\), the bound is \(2^{-\Omega(L)}\). This concerns squared-mass concentration for these amplitudes on the specified domain. Joint clipping can change the evaluation spaces and their leverage scores.

## The actual modular residue graph

Take proper operand intervals and a positive modulus \(M\ge2\) coprime to \(N\). On the guard \(xy=N\bmod M\), every possible \(x\) is a unit modulo \(M\), and its permissible \(y\)'s lie in the class \(N/x\bmod M\). Each supported class pair is a complete bipartite graph, and the different pairs have disjoint vertex sets. Additional separate operand guards preserve this decomposition. On one component of sizes \(n,m\), let \(R\) count true integer product pairs. For the unweighted functions \(a(x)-b(y)\), the maximal true squared fraction is exactly

\[
 \begin{cases}
 0 & R=0,\\
 1/n+1/m-1/(nm) & R=1,\\
 1/n+1/m & R\ge2 .
 \end{cases}
\]

Here the projector on additive functions takes a row mean plus a column mean minus the grand mean. On the matching it restricts to \((1/n+1/m)I_R-\mathbf1\mathbf1^\top/(nm)\). The global visibility is the maximum over the nonempty components since the potentials on disjoint vertex sets can be chosen independently. Visibility at least \(\eta\) guarantees that at least one component containing a true pair has \(\min(n,m)\le2/\eta\). Scan the residue classes, enumerate the smaller side of every component meeting that bound, and verify its candidate partners by division. For ordinary intervals this takes \(O(M(1+1/\eta)\operatorname{poly}(L,\log M))\) bit work. Arbitrary operand guards require paid counts and prefix enumeration; a membership test by itself need not produce a sparse class efficiently. If both intervals contain \(2^{\Omega(L)}\) consecutive integers while \(M=\exp(O(Q_N))\), all their residue classes have \(2^{\Omega(L)}\) elements and the stated unweighted visibility is \(2^{-\Omega(L)}\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(L\) of order \(\log N\). For odd-only intervals the same assertion uses odd \(M\) so the step is invertible.

The integer separation test also has an exact interpretation here. Orient the feature of an edge as \(e_x-e_y\) on disjoint vertex sets. Integral edge combinations on any graph are precisely the integer vectors of sum zero on every connected component: tree paths generate all vertex differences there. Deleting the true matching shrinks the lattice exactly when a component disconnects, with isolated vertices retained. For a nonempty \(K_{n,m}\) this happens when \(\min(n,m)=1\) and \(R=1\), or when \(n=m=2\) and \(R=2\). Indeed for \(n\ge2,m\ge3\) any two left vertices retain a common neighbor, and every right vertex retains a neighbor. The transposed case and the smaller graphs finish the classification. These are precisely the cases of unit visibility above. [General false-word lattice criterion](finding-factor-pairs-by-the-integer-span-of-false-readings.md)

For positive separable edge weights on a component, apply the first theorem with \(\phi_{xy}=\sqrt{\mu_x\nu_y}\), where the endpoint masses on each side sum to one. The restricted projector for these amplitudes is \(\operatorname{diag}(\mu_x+\nu_y)-v v^\top\), \(v_{(x,y)}=\sqrt{\mu_x\nu_y}\). Thus the heavy endpoints can be listed directly from paid marginal prefix sums without computing square roots. This includes nonuniform target-dependent weights. For the general small-rank amplitude the pivot algorithm supplies the needed marginals as leverage scores even when the weights are nonseparable. No per-input construction of such a concentrated program for every composite has been established.
