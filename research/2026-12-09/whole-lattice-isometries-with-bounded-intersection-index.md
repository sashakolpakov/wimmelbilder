# Whole-lattice isometries through a bounded intersection index

Let the columns of two written integer matrices be bases of positive definite Euclidean lattices \(L_+,L_-\) of rank \(t\) and equal Gram determinant. The matrices may have different numbers of rows. Write \(s\) for their total input size. Represent a rational isometry of their spans by its matrix \(S\) in these two bases. Define its reduced denominator \(d(S)\) as the least positive \(d\) making \(dS\) integral. Its intersection index is
\[
 I_+(S)=L_+\cap S^{-1}L_-,\qquad I_-(S)=S I_+(S),\qquad
 m(S)=[L_+:I_+(S)]=[L_-:I_-(S)].
\]
Indeed \(I_-(S)=SL_+\cap L_-\), and the two full lattices have equal covolumes. The quotient \(L_+/I_+(S)\) has exponent \(d(S)\) and order \(m(S)\).

## Enumerating both intersections

For a numerical bound \(A\ge1\), enumerate the index-\(m\) sublattices of each side by column Hermite normal forms for \(1\le m\le A\). For each pair with the same index, feed the resulting embedded integer bases to the full lattice-isometry algorithm. It lists every isometry between them in \(t^{O(t)}\operatorname{poly}(s,t,\log(2A))\) bit work, including an empty list. [Haviv and Regev, Theorem 1.1](https://arxiv.org/pdf/1311.0366)

Let \(B_+,B_-\) be the HNF coordinate matrices and \(U\) the unimodular matrix of a listed map in those sublattice bases. Its unique rational extension in the original bases is \(S=B_-UB_+^{-1}\). Compute the least common multiple \(d\) of the reduced entry denominators. If \(c_1,\ldots,c_t\) are the positive Smith factors of \(dS\), the source quotient is the direct sum of cyclic groups of orders
\[
                      d/\gcd(d,c_i),\qquad 1\le i\le t .
\]
This follows by reducing \(dS\) modulo \(d\). The kernel in \(L_+\) is precisely \(I_+(S)\). Take the product of these orders for \(m(S)\). Retain the output if \(m(S)=m\), then apply any specified denominator, quotient-rank or local-sign test. Every retained map occurs once. In fact a tested domain is contained in \(I_+(S)\), and with equal indices they coincide. This also determines the target. Conversely the two actual intersections of any map in the index bound occur in this enumeration. Testing a single common index \(m_0\) before the equality filter gives exactly the maps with \(m(S)\mid m_0\), since a lattice of positive rank has sublattices of every positive index.

There are \(A^{O(t)}\) pairs of HNFs in these loops. More explicitly, for one list of all indices through \(A\) the HNF count is
\[
 \sum_{a_1\cdots a_t\le A}\prod_{i=1}^t a_i^{i-1}
 \le A^t\prod_{j=2}^{t}\zeta(j)=O(A^t).
\]
Here the diagonal entries are ordered in the HNF convention giving the displayed multiplicity. Sum the last entry using \(\sum_{n\le X}n^{t-1}\le X^t\) and extend all other sums to infinity. The implied constant is absolute because \(\prod_{j\ge2}\zeta(j)<\infty\). Enumeration by recursion on the diagonal entries and iteration over the allowed off-diagonals has polynomial overhead per candidate or recursion node. There are at most \(tA^t\) diagonal recursion nodes apart from the root. All HNF entries are at most \(A\). One may iterate each exact index separately by testing diagonal divisors. That alternative also has cost \(A^{O(t)}\). The two-sided bit cost is
\[
               t^{O(t)} A^{O(t)}\operatorname{poly}(s,\log(2A)).
\]
At \(A=1\) this gives the ordinary integral comparison. The positive-index search covers the whole lattice space and specifies no fixed plane.

## Denominator bounds and the cyclic-discriminant source

If at most \(k\) of the source Smith quotient orders exceed one, then \(m(S)\le d(S)^k\). Thus \(A=H^k\) exhausts every such map with \(d(S)\le H\), using the exact filters above. For a cyclic source quotient, \(m(S)=d(S)\).

There is also a uniform bound at cyclic discriminant. Locally at a prime \(p\mid d(S)\), choose a basis \(v_i\) of \(L_{-,p}\) in which \(SL_{+,p}=\bigoplus_i p^{a_i}\mathbb Z_p v_i\) for integers \(a_i\). Each \(v_i\) with \(a_i<0\) belongs to \(pSL_{+,p}\). Since \(SL_{+,p}\) is an integral lattice, the reductions of these independent vectors span a totally isotropic subspace for the bilinear form on \(L_-/pL_-\). If that form has radical dimension \(e_p\), the subspace has dimension at most \(\lfloor(t+e_p)/2\rfloor\), by passing to the nondegenerate quotient. The local contribution to \(v_p(m(S))\) is \(\sum_{a_i<0}(-a_i)\), with every summand at most \(v_p(d(S))\). Thus a cyclic target discriminant, so \(e_p\le1\), gives \(m(S)\le d(S)^{\lceil t/2\rceil}\). Coprimality of the denominator with the Gram determinant improves the exponent to \(\lfloor t/2\rfloor\). This argument also covers \(p=2\).

In the acquired variable-rank pair define \(L=\lceil\log_2(2N)\rceil\) and \(Q=L^{1/4}(\log(L+2))^{3/4}\). At permitted ranks with full perpendicular rank \(t=\Theta(Q/\log(L+2))\), the embedded kernel bases have polynomial written size. For fixed \(k\) and \(H=L^{O(1)}\), the whole-lattice search at \(A=H^k\) costs \(\exp(O(Q))\). It includes all cyclic-source quotient maps through this horizon. For a denominator coprime to \(N\), the cross map and its inverse are integral at every prime dividing \(N\), since the two full Gram determinants agree and \(\det S=\pm1\). It therefore acts on the source's specified cyclic order-\(N\) discriminant subgroup, and the source's tag congruence and gcd test apply. This prices one trial. Its probability of a mixed sign remains open. [High-rank short pairs and complete cyclic-discriminant tests](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md)

## A single HNF list for self-involutions

For a rational isometry \(S\) of one lattice space with \(S^2=I\), its intersection lattice \(J=L\cap SL\) satisfies \(SJ=J\). Enumerate one HNF list of index through \(A\), call the full isometry algorithm on each \((J,J)\), and keep exactly the extensions with \(S^2=I\) and \(m(S)=[L:J]\). The cumulative count above gives \(t^{O(t)}A^t\operatorname{poly}(s,\log(2A))\) work with the diagonal-product enumeration. A rational self-reflection satisfies \(\operatorname{rank}(S-I)=1\). The image of \(S-I\) modulo \(L\) is the image of a finitely generated subgroup of a rational line and is cyclic. Its kernel in \(L\) is the intersection lattice, so \(m(S)=d(S)\). Set \(A=H\) and filter by the rank-one test to list all such reflections through denominator \(H\). An integral lattice isometry supplied as cross reference transports this result to compositions with its source's self-reflections.

Equivalently, the number of candidate cyclic-quotient sublattices at index \(d\) is the number of surjections onto \(\mathbb Z/d\) divided by \(\varphi(d)\), at most \(d^t/\varphi(d)\). The cumulative count is \(O(H^t)\) because \(d^{t-1}\le H^{t-1}\) and \(\sum_{d\le H}d/\varphi(d)\le H\prod_p(1+1/(p(p-1)))\), obtained by expanding \(d/\varphi(d)=\sum_{j\mid d}\mu(j)^2/\varphi(j)\). The self-reflection hypothesis matters if the source and target lattices differ. For example, between \(2\mathbb Z^4\) and \(\operatorname{diag}(4,4,1,1)\mathbb Z^4\) the ambient sign flip of the first coordinate has reduced lattice-coordinate denominator two and intersection index four.
