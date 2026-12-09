# What random affine isolation can leave unresolved at degree two

For this finite Boolean example, a public affine hash isolates one witness with probability of order \(1/L\), where \(L\) is the number of input bits. Conditional on isolation, a specified degree-two simplification derives even one further affine equation with probability at most \(O(k\,2^{-\lfloor k/3\rfloor})\), where \(k\) is the number of six-bit blocks. The witness is easy to find directly from the written equations. The estimate measures what one particular simplification achieves.

Work over \(\mathbb F_2\), reducing \(z^2=z\). After solving the supplied affine constraints, use free coordinates for their entire solution space. Start with the span \(V\) of the restricted quadratic equations. A round replaces it by
\[
  (V+\textstyle\sum_j z_j V)\ \cap\ \{\text{polynomials of degree at most two}\}.
\]
This allows cubic terms from different multipliers to cancel. Linear algebra on monomials through degree three computes a round. Each strict round increases the dimension of \(V\), so saturation takes polynomial bit work. A further affine consequence means a nonzero polynomial of degree at most one in the free coordinates in the saturated space. This includes the constant one on an inconsistent target. [Written saturation algorithm](wimmelbilder/notes/incremental-quadratic-saturation.md)

## A six-bit system with one solution

For three pairs of bits \((x_i,y_i)\), with \(i\) modulo three, impose
\[
  f_i=x_i+y_i+Q_i=0,\qquad
  Q_i=x_i y_i+x_i y_{i+1}+x_{i+1}y_{i+1}.
\]
Any two ones among the \(x_i\) are adjacent and give \(f_i=1\) at the first. A single one at \(i\) forces both \(y_{i+1}=1\) and \(y_{i+1}=0\) from \(f_i,f_{i+1}\). Thus \(x=0\), which forces \(y=0\). The origin is the unique solution.

Each \(Q_i\) has a private term \(x_i y_{i+1}\). In addition, all 18 cubic parts of the variable multiples of the three equations are independent. To see this for the nine \(x\)-multiples, write arbitrary linear multipliers \(\ell_i=\sum_a m_{ia}x_a\). The coefficient at \(y_j\) in the cubic part of \(\sum_i\ell_i Q_i\) is the squarefree degree-two part of
\[
  (\ell_j+\ell_{j-1})x_j+\ell_{j-1}x_{j-1}.
\]
If it vanishes for every \(j\), the coefficients of \(x_{j-1}x_{j+1}\) first give all \(m_{i,i-1}=0\). Those of \(x_jx_{j+1}\) then give all \(m_{i,i+1}=0\), and those of \(x_{j-1}x_j\) give all \(m_{ii}=0\). Swapping \(x_i\) with \(y_{-i}\) permutes the \(Q_i\). Thus the nine \(y\)-multiples have independent cubic parts too. The two families have different numbers of \(x\) and \(y\) factors. Consequently a round adds nothing to the original span, and it contains no nonzero affine consequence.

In \(k\) disjoint copies, the same independence holds for the cubic parts of all \(6k\cdot3k\) multiples. Triples inside one block use the preceding proof. In a term involving two variables from one block and one variable from another, the block containing the pair identifies the source equations. The three \(Q_i\) in that block are independent for each fixed external variable.

One block alone reacts differently to a restriction. On all 63 nonzero homogeneous linear restrictions of that block, exact elimination gives all five remaining affine coordinate equations by the second round. On the other coset for each of the same 63 linear forms, the terminal space contains the constant one. These are exhaustive finite checks. To reproduce them, eliminate the last selected bit using the parity equation, index each squarefree monomial by its support, multiply by one variable by taking the union of supports, and combine coincident terms modulo two. In each round eliminate the cubic columns before reading off the rows of degree at most two.

## A checkable condition after imposing linear equations

Let \(H z=b\) be an \(r\)-row binary constraint on the \(6k\) block bits. Suppose there are three sets of pivot columns. Each set contains \(r\) columns forming an invertible minor, drawn from distinct blocks. No block supplies a column to two sets. Then on **every** right-hand side, in any affine coordinate chart for \(H z=b\), the restricted quadratic equations have independent quadratic parts and their coordinate multiples have independent cubic parts. The degree-two simplification therefore derives no further affine equation. The case \(r=0\) follows from disjoint copies directly.

For one pivot set \(A\), set the other five bits in each of its blocks to zero. Call the resulting affine subspace \(K_A\). All bits outside the pivot blocks are free, since the \(r\) pivot bits are determined by them and \(b\). On \(K_A\), every equation from a pivot block becomes affine. The equations in the other blocks keep their original form. Suppose a sum \(\sum_i\ell_i f_i\), with affine multipliers on the full constraint space, has degree at most two there. On \(K_A\), the outside blocks' independent cubic parts force each of their multipliers to be constant. Equivalently its linear part annihilates \(\operatorname{dir}K_A\).

For two disjoint pivot sets \(A,B\), the sum of \(\operatorname{dir}K_A\) and \(\operatorname{dir}K_B\) is \(\ker H\). Indeed any form annihilating both directions can be written \(cH+u_A=dH+u_B\), where \(u_A,u_B\) are supported on the respective five nonpivot bits per participating block. At the \(A\) pivots both corrections vanish, so invertibility gives \(c=d\). Disjoint supports give \(u_A=u_B=0\). The common annihilator is exactly the row space of \(H\). Every block is outside at least two of the three sets, so all its multipliers are constant on the full constraint space. This proves cubic independence. To check quadratic independence, restrict an alleged affine combination of the equations to a \(K_A\) excluding the block in question and inspect that block's quadratic terms.

For iid uniform entries of \(H\), divide the blocks into three groups of \(h=\lfloor k/3\rfloor\) and inspect one predetermined column from each block. A particular group fails to span \(\mathbb F_2^r\) only if a nonzero row vector annihilates its \(h\) independent columns. The probability that a pivot set fails to exist in at least one group is at most \(\min(1,3(2^r-1)2^{-h})\).

## Conditional on genuinely isolating a witness

Add \(t\ge1\) free bits \(y\) alongside \(z\), so there are \(2^t\) witnesses. Set \(L=6k+t\). Choose \(\ell\) uniformly in \(1,\ldots,L+1\), then independently choose uniform binary matrices and target for \(H_z z+H_y y=b\). Since every witness has \(z=0\), isolation is exactly the event \(I\) that \(H_y\) has full column rank and \(b\) lies in its image. For \(\ell=t+r\), write \(p_r=\prod_{j=0}^{t-1}(1-2^{j-t-r})\). Then
\[
  \Pr(I)=D/(L+1),\qquad D=\sum_{r=0}^{6k+1}p_r2^{-r}.
\]
The \(r=1\) term is at least \(1/4\), since a union bound over nonzero kernel vectors gives \(p_1\ge1/2\). Also \(D\le2\). Given isolation and \(H_y\), choose a linear surjection \(Q\) with kernel \(\operatorname{im}H_y\). Eliminating \(y\) leaves \(QH_z z=0\). The residual matrix still has iid uniform entries in its \(r\) rows, because \(I\) and \(Q\) are determined by \(\ell,H_y,b\), and the columns of \(H_z\) are independent. Its row rank may be smaller than \(r\).

On the entire hash solution space \(y\) is an affine function of \(z\) once \(H_y\) has full column rank. Projection onto \(z\) thus gives an affine coordinate isomorphism. The closure round already includes the original span and all coordinate multiples, so an affine change of chart preserves the operation. Any consequence obtained before eliminating the affine constraints restricts to a consequence on this chart, by restricting each successive linear combination and coordinate multiple.

Weight the pivot bound by the actual isolation probabilities. The conditional probability of any new affine consequence is at most
\[
  D^{-1}\sum_{r=0}^{6k+1}p_r2^{-r}\min(1,3\cdot2^{r-h})
     \ \le\ \min(1,4(3h+4)2^{-h}).
\]
For \(r\le h\) each term before division is at most \(3\cdot2^{-h}\), and the remaining geometric tail contributes at most \(2^{-h}\). The same bound covers the event that the three designated pivot sets fail to exist. On their success \(r\le h\), so at least \(6k-h\) free coordinates remain after the original affine equations have been solved. Every isolated draw nonetheless has a single solution. Sampling the uniform length by rejection and drawing the hash costs \(O(L^2)\) random bits in expectation. Alternatively, one fixed-length draw can abort on an out-of-range value, preserving the conditional law on accepted widths with acceptance probability at least one half. Ordinary affine elimination takes \(O(L^3)\) binary operations. The estimate concerns the cap at degree two and this explicit family. Its proof of uniqueness already solves the blocks in linear time.
