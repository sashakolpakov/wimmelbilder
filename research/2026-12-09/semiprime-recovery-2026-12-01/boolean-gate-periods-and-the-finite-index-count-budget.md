# Boolean gate periods and the finite-index count budget

Replacing schoolbook multiplication by a faster Boolean circuit does not, by itself, put its gate-multiplier phase inside the reviewed finite-index Gauss-sum budget. The argument below uses the number of gates and one nonlinear gate, rather than the full array of schoolbook partial products. It leaves open eliminating gate variables first, compressing the character aggregate, nonlinear encodings, and other scalar-count algorithms.

## Periods of an acyclic gate phase

Consider an acyclic Boolean circuit with \(k\) input bits and \(g\) gate-output bits. Each gate has at most two inputs, and its Boolean function is given in algebraic normal form. Write \(w\in\mathbb F_2^{k+g}\) for all wires. The gate equations, in topological order, are

\[
G_i(w)=w_{o_i}+f_i(w_{a_i},w_{b_i}),\qquad 1\le i\le g.
\]

Include any further quadratic equations as \(G_{g+1},\ldots,G_m\), where \(m\ge g\), and put

\[
F(w,\lambda)=\sum_{i=1}^m\lambda_iG_i(w),\qquad
\lambda\in\mathbb F_2^m.
\tag{1}
\]

The function \(F\) has Boolean degree at most three. Its translation-period space is the binary linear space

\[
\mathcal P=\{(v,\mu):F(w+v,\lambda+\mu)=F(w,\lambda)
\text{ for all }w,\lambda\}.
\]

It satisfies

\[
\operatorname{codim}\mathcal P\ge2g.
\tag{2}
\]

Indeed, the coefficient of each \(\lambda_i\) in a period identity forces \(G_i(w+v)=G_i(w)\). Evaluating the first \(g\) identities at \(w=0\) determines the gate coordinates of \(v\) uniquely from its input coordinates, in topological order:
\(v_{o_i}=f_i(v_{a_i},v_{b_i})+f_i(0,0)\).
Consequently the projection of \(\mathcal P\) onto the \(v\)-coordinates has dimension at most \(k\): the further projection onto the input coordinates is injective.

The first \(g\) functions \(G_i\) are linearly independent as Boolean functions. For every fixed assignment of input bits, the triangular map from gate-output bits to their error vector \((G_1,\ldots,G_g)\) is a bijection of \(\mathbb F_2^g\). A nonzero linear combination of its coordinates therefore cannot be identically zero. The kernel of the projection of \(\mathcal P\) onto \(v\) consists of vectors \((0,\mu)\) with \(\sum_i\mu_iG_i=0\); its dimension is at most \(m-g\). Rank-nullity gives \(\dim\mathcal P\le k+m-g\) in a domain of dimension \(k+g+m\), proving (2). Additional unused padding bits add equally to the domain and period dimensions.

## Sparse trace representatives

Pack the domain and any padding bits by an invertible binary affine map into \(\mathbb F_{2^h}^b\). Suppose a polynomial \(P\) has the trace function \(\operatorname{Tr}P=F\), and let \(s\) be its number of nonconstant monomials after combining identical terms. The ordinary degrees and exponent sizes are unrestricted here. Then

\[
3hs\ge2g.
\tag{3}
\]

To prove this, reduce coordinate exponents canonically using \(X_j^{2^h}=X_j\). The canonical polynomial of the cubic Boolean function has total binary exponent weight at most three in each monomial. Frobenius squaring rotates each positive exponent's \(h\) digits, including the all-ones exponent, and preserves total weight. Canonical uniqueness therefore permits dropping all terms of weight greater than three from the trace representative: their traces cancel as a separate group. This leaves at most \(s\) nonconstant monomials, each involving at most three field coordinates. Translation in all unused coordinates is a period. The period codimension is thus at most \(3hs\), and (2) gives (3). These canonical-representation facts are proved in the [earlier support calculation](affine-quadratic-conditioning-of-multiplication-phases.md#sparse-support-after-affine-packing).

Assume the circuit has a nonaffine gate with two distinct input-wire coordinates. Its gate function contains their product with coefficient one. Toggling that gate's multiplier in (1) gives the gate equation, whose polar bilinear form has binary rank two. Exactly the [rank-two derivative calculation](finite-index-toric-gauss-sums-at-binary-precision.md#sparsity-forced-by-one-rank-two-gate-derivative) therefore gives

\[
h\le12s,\qquad s\ge\sqrt{g/18}.
\tag{4}
\]

For completeness, after the preceding reduction, translating each monomial of binary weight at most three leaves at most three quadratic trace monomials. A nonzero block of the polar operator has rank at most two and at most \(6s\) Frobenius coefficients. Its Dickson matrix has the same rank as the binary-linear block. Every column is nonzero, and each row has support at most \(6s\); two basis rows must cover all columns, giving \(h\le12s\). Combining with (3) proves (4). For \(h=1,2\), the same bound also follows immediately from \(s\ge1\).

Let \(A\) be the exponent matrix of the \(s\) nonconstant monomials, let \(q=2^h\), and let \(\delta\) be the index of the monomial-map image in \((\mathbb F_q^\times)^s\). Cardinalities alone give

\[
\delta\ge(q-1)^{(s-b)_+}.
\]

The explicit finite-index evaluator charges the factor
\(E=\delta\,2^{\min(b,s)}\). If \(h\ge2\), then

\[
\log_2E\ge\min(b,s)+(s-b)_+\ge s
\ge\sqrt{g/18}.
\tag{5}
\]

If \(h=1\), the group index is one, while \(b\ge k+g+m\ge2g\) and (3) gives \(s\ge2g/3\). Hence \(\log_2E=\min(b,s)\ge2g/3\). Thus for all packings the explicit factor \(E\) is at least \(2^{\Omega(\sqrt g)}\). This is a lower bound on the displayed enumeration factor, not a lower bound on the running time of every algorithm evaluating (1). Vanishing-term pruning and algebraic aggregation need not enumerate that factor.

## Consequence for any two-input circuit for the product predicate

Let \(N>1\), \(n=\lceil\log_2(N+1)\rceil\), and take two unrestricted \(n\)-bit inputs \(x,y\). The Boolean predicate \(xy=N\) depends on every one of its \(2n\) input bits: start from the accepted input \((1,N)\) and toggle any one bit in either coordinate. The product changes. A circuit with one output depending on \(2n\) inputs has at least \(2n-1\) gates of fan-in at most two. If its output-ancestor graph has \(g_*\le g\) gates, connectivity requires at least \(2n+g_*-1\) edges and fan-in permits at most \(2g_*\). Hence \(g\ge g_*\ge2n-1\), including circuits with unused gates.

This predicate is nonaffine. It has at least one accepted input and at most \(2^n\), since each positive \(x\) allows at most one \(y\). For \(n\ge2\), this is strictly below the \(2^{2n-1}\) accepted inputs of a nonconstant affine Boolean function. Therefore an exact circuit must contain a nonaffine gate; a gate with a repeated input coordinate can be reduced to an affine one, so some nonaffine gate has two distinct input wires. Equations (2)--(5) apply to its standard gate-multiplier phase, including its required output equation.

Consequently the explicit finite-index budget is at least \(\exp(\Omega(\sqrt{\log N}))\), which exceeds \(\exp(O(Q_N))\) for \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Accelerating Boolean multiplication alone does not fix this budget. This includes circuits for the exact product predicate, rather than requiring the full product as output. An algorithm that first eliminates wires or changes the phase is not covered by the statement merely because it began with such a circuit. No all-input quarter-cost factorization algorithm is established here.
