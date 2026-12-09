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

## Sampling one cyclic neighbour at a supplied factored index

Let \(M=L_-\), with integral Gram matrix \(G\) in its given basis, and supply the complete factorization of an odd integer \(d>1\) coprime to \(\det G\). A cyclic \(d\)-neighbour is an integral lattice \(J\) in the rational span of \(M\) for which both \(M/(J\cap M)\) and \(J/(J\cap M)\) are cyclic of order \(d\). At rank \(t\ge3\), one can draw **one exactly uniform neighbour** in expected bit work polynomial in the written lattice size, \(t\), and \(\log d\). At rank two, the same holds if the form splits modulo every prime dividing \(d\). A nonsplit prime certifies that the set is empty. For \(d=1\) take \(J=M\).

### The finite law

For each \(p^e\parallel d\), diagonalize the nondegenerate Gram form over \(\mathbb F_p\) by congruence, with nonzero diagonal coefficients \(a_1,\ldots,a_t\). Draw the first \(t-1\) coordinates uniformly and solve the quadratic for the last. Put its zero, one or two distinct roots into two labelled slots in a fixed order, leaving unused slots empty. Choose a slot by a fair bit. Reject an empty slot or the zero vector. Every nonzero isotropic vector has the same proposal probability \(1/(2p^{t-1})\). Square roots can be found by Tonelli--Shanks with an independently drawn quadratic nonresidue, obtained by an expected two unit draws and Euler's criterion.

Writing \(\chi\) for the quadratic character, the number of zeros including the origin is
\[
 Z_p=
 \begin{cases}
 p^{t-1},&t\text{ odd},\\
 p^{t-1}+(p-1)p^{t/2-1}\chi((-1)^{t/2}\det G),&t\text{ even}.
 \end{cases}
\]
For example, average the product of the coordinate quadratic Gauss sums over all additive frequencies. Frequency zero gives \(p^{t-1}\). For a nonzero frequency \(b\) the unnormalized product is \(\chi(b)^t\chi(\det G)g^t\), where the quadratic Gauss sum satisfies \(g^2=\chi(-1)p\). Thus the acceptance probability is \((Z_p-1)/(2p^{t-1})\), at least \(1/3\) for \(t\ge3\). At rank two, \(\chi(-\det G)=1\) gives acceptance \(1-1/p\) and the other sign gives no nonzero zero.

Return the sampled vector to the original coordinates. Given a primitive zero \(x_j\) of the norm form modulo \(p^j\), lift by \(x_{j+1}=x_j+p^j z\), where
\[
              2x_j^{\mathsf T}Gz=-x_j^{\mathsf T}Gx_j/p^j\pmod p.
\]
Use any integer representative of \(x_j\) here. One gradient coefficient is a unit. Draw the other \(t-1\) digits uniformly and solve for that coordinate. Each input has exactly \(p^{t-1}\) distinct lifts, so iteration gives the uniform primitive zero modulo \(p^e\). Combine independent local vectors by CRT. This gives a uniform primitive isotropic vector modulo \(d\), where primitive means its coordinates and \(d\) have gcd one. Every free line it generates has exactly \(\varphi(d)\) generators, so its line is uniform. The total number of lines, computable in binary, is
\[
       C_d=\prod_{p^e\parallel d}
           \frac{Z_p-1}{p-1}\,p^{(e-1)(t-2)} .
\]
The number of lifting steps is bounded by \(\log_2 d\). Exact uniform finite choices, matrix arithmetic over the residue rings, and the modular square-root algorithm all have expected polynomial bit cost.

### From a line to an integral neighbour

Lift the CRT vector to \(x\in M\). Choose \(X=x+dz\) with
\[
                         X^2=0\pmod{d^2}.
\]
This requires only \(2x\cdot z=-x^2/d\bmod d\), a surjective linear congruence since \(d\) is odd and \(Gx\) is primitive modulo \(d\). Thereafter form
\[
 I_x=\{y\in M:x\cdot y=0\pmod d\},\qquad
 J_x=I_x+\mathbb Z X/d .
\]
The functional defining \(I_x\) is surjective. Its kernel contains \(X\), and \(X/d\) pairs integrally with the kernel and itself. Primitivity of \(X\) modulo \(d\) shows that a multiple \(kX/d\) belongs to \(M\) exactly when \(d\mid k\). Thus \(J_x\cap M=I_x\) and both quotients are cyclic of order \(d\). For another generator and valid lift \(X'=uX+dz\) of the same line, \(u\) is a unit modulo \(d\). The squared norm condition forces \(2uX\cdot z=0\bmod d\), hence \(z\in I_x\). This gives exactly the same neighbour.

Conversely, given an integral equal-covolume lattice \(J\) in this space with \(J/(J\cap M)\) cyclic of order \(d\), choose a generator represented by \(v\in J\). Then \(X=dv\in M\) is primitive modulo \(d\), since the coset of \(v\) in the ambient rational space modulo \(M\) has exact order \(d\). Integrality gives \(X^2=0\bmod d^2\) and \(J\cap M\subseteq I_X\). Both have index \(d\) in \(M\), hence equality, and \(J=I_X+\mathbb Z X/d\). The subgroup \((dJ+dM)/dM\) recovers the line. This proves the bijection for the supplied composite index. At odd prime index away from the determinant it recovers the classical line construction. [Chenevier, §1.3, equations (1.2)–(1.3)](https://arxiv.org/pdf/2104.06846)

### A full isometry test on the sampled neighbour

Compute an embedded integer basis of \(dJ_x\) by normal forms on \(d I_x+\mathbb Z X\). Apply Haviv–Regev to the integer bases of \(dL_+\) and \(dJ_x\). The common scale cancels, so the output comprises all rational isometries \(S\) with \(SL_+=J_x\). Their source intersection quotients are cyclic of order \(d\), with reduced denominator \(d\). Conversely every such cyclic-source map to the target space has exactly one of the sampled neighbours as image. Test all returned maps in the original lattice coordinates. One trial costs \(t^{O(t)}\operatorname{poly}(s,t,\log(2d))\) in expectation. Thus in the variable-rank regime above even \(\log d=L^{O(1)}\) is affordable per sample when its factorization is supplied. [Haviv and Regev, Theorem 1.1](https://arxiv.org/pdf/1311.0366)

For the native order-\(N\) tag and the stated unramified \(d\), each isometry is integral at primes dividing \(N\). Define \(g(J)\) to be the number of its mixed outputs and \(\mathcal N_d(M)\) the set of the \(C_d>0\) neighbours. The exact success probability of one trial is
\[
       \rho_d=\frac{1}{C_d}
             \sum_{J\in\mathcal N_d(M)} \mathbf1_{\{g(J)>0\}} .
\]
An independently chosen index with supplied law \(\pi(d)\) gives \(\sum_d\pi(d)\rho_d\) when only nonempty indices are used. Every neighbour isometric to \(L_+\) admits exactly \(|O(L_+)|\) maps. If every source automorphism has synchronized signs, then within each neighbour all isometries agree on mixedness, by composition. In that case \(\rho_d=\sum_J g(J)/(C_d|O(L_+)|)\). A mixed source automorphism can instead be detected directly at index one in the self-comparison.

For fixed rank greater than two, fixed lattice and specified target in its genus, Chenevier's Theorem A studies the fraction of prime neighbours isometric to that target as the prime tends to infinity, under its single-spinor-genus hypothesis. The finite probability here also imposes a discriminant-sign test. Its size for the changing input lattices, their determinants and the supplied composite indices remains open. [Chenevier, Theorem A](https://arxiv.org/pdf/2104.06846)
