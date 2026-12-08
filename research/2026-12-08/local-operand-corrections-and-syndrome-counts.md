# Counting marked affine AND errors with shared linear forms

On a supplied affine chart with free coordinates \(w\in\mathbf F_2^n\), let the \(g\) errors be
\[
 f_i(w)=C_i(w)+(A_i(w)B_i(w))\quad\text{in }\mathbf F_2.
\]
The inputs and outputs of each gate are written affine forms. Read each error as the integer zero or one. The objective is the full polynomial \(P(X)=\sum_w X^{\sum_i f_i(w)}\) modulo \(2^\nu\), for \(\nu\ge1\). Let \(a_i,b_i,c_i\) denote the linear parts of the three forms. Define \(s\) to be the minimum dimension of a subspace meeting all the sets
\[
 D_i=c_i+\operatorname{span}\{a_i,b_i\}.
\]
A space meeting all these sets supplies \(s\) shared bits. Given their values, each gate output form \(C_i\) can be recovered from that gate’s own two operands.

**Theorem.** The space, polynomial and any specified evaluation can be obtained in
\[
 \big(4^s+2^{\max(0,2g-n)+2s+\nu}\big)\operatorname{poly}(g,n,\nu,\text{written size})
\]
bit work, with the additional arithmetic cost of the selected evaluation ring. This bound sums contributions of all gate patterns. When every output is an affine combination of its own operands, \(s=0\), including on charts with dense linear dependencies between different gates. [Termwise expansion and its distinct parameter bound](marked-affine-and-errors-at-separated-nodes.md)

## Finding the subspace

Start with the zero subspace. Test its intersection with each \(D_i\) by elimination. If a set misses the current subspace, branch on adjoining each distinct vector of that set. There are at most four choices, and each raises the dimension by one. Every feasible extension contains at least one choice. With depth limits tried in increasing order, the first success gives a space \(U\) of dimension \(s\) at total cost \(O(4^s\operatorname{poly}(g,n))\). For each gate record a vector \(u_i=c_i+\alpha_i a_i+\beta_i b_i\in U\) and coefficients giving that representation. One successful space suffices.

## Summing the marked assignments

Choose a basis for \(U\) and condition on its evaluations on \(w\). Each of the \(2^s\) assignments gives a nonempty affine chart of dimension \(n-s\). On that chart the gate’s weight is either \(1\) or \(X\) as an explicit function of its own operand pair. Its truth table includes the original affine constants and the conditioned value of \(u_i\).

Let \(r\) be the rank of the operand map \(w\mapsto (A_1,B_1,\dots,A_g,B_g)\) on the direction space of this chart. Every word in its affine image has \(2^\kappa\) preimages, with \(\kappa=n-s-r\). If \(\kappa\ge\nu\), the contribution vanishes coefficient by coefficient. Otherwise obtain an affine description \(Hy=t\) of the image with \(h=2g-r\) independent rows by Gaussian elimination. In particular,
\[
 h=2g-n+s+\kappa\le 2g-n+s+\nu-1 .
\]

Initialize a table indexed by \(\mathbf F_2^h\) with polynomial one at syndrome zero and zero elsewhere. For each gate and each of its four operand pairs, add the pair’s two-column contribution to the syndrome and multiply by its local weight. Sum contributions reaching the same entry modulo \(2^\nu\). After the last gate select the entry at the actual affine right-hand side \(t\), multiply by \(2^\kappa\), and add across the conditioned cases. Every attainable operand word is counted with its proper multiplicity. The table has \(2^h\) entries and degree at most \(g\). Additions and shifts suffice for the unevaluated polynomial. The procedure uses no division in the coefficient ring.

## Arithmetic scope and pinned outputs

An additional consistent affine address pin restricts the same space of linear forms. The image of \(U\) still meets all the restricted sets, and its dimension can only decrease. Recompute the rank, affine offset and fiber multiplicity on the new chart. An address pin can turn an even total accepting count into an odd count while retaining each included address’s entire fiber. Each independent pin decreases \(n\) by one, increasing \(2g-n\) by one. Thus the sparse literal isolation and independent bit marginals of the preceding receiver can use this algorithm, with their construction, all charts and verification charged. [Parity marginals and isolation](marked-affine-and-errors-at-separated-nodes.md#getting-a-witness-from-one-bit-marginals)

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a sufficient arithmetic hypothesis is a constructible qualifying divisor chart as in that receiver with \(\max(0,2g-n)+s=O(Q_N)\), at total construction cost \(\exp(O(Q_N))\). At parity precision the exponential factor in the theorem then fits that budget, even when the number of choices in the termwise expansion exceeds it. The existence of these charts on every required composite remains open.
