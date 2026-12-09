# Recovering lists of operand bits from the full integer product

Let \(w\in\mathbf F_2^d\) parametrize a written affine chart. The bits of two positive integer operand readouts \(X,Y\) are affine functions of \(w\), with charged widths at most \(L\). A selected list of physical bits might contain every bit of one operand, or only the bits outside a contiguous window handled by a separately priced completion routine. The task here is to list sign patterns containing every one attained by a point with \(XY=N\). A short list can be useful even when its affine hull contains exponentially many words.

## Explicit relations and exact costs

Write \(\chi_a(w)=(-1)^{a\cdot w}\). Each bit with linear part \(a\) and constant \(t\) equals \((1-(-1)^t\chi_a)/2\). Thus \(X,Y\) each have at most \(L+1\) Walsh frequencies. The full residual \(F=4(XY-N)\) has integer coefficients of bit length \(O(L+\operatorname{bitlen}N+\log(L+2))\) on \(O((L+1)^2)\) frequencies. Multiplication adds frequency labels in \(\mathbf F_2^d\). In particular this construction uses the full integer equality on the one physical chart, with every column and carry accounted for by ordinary integer multiplication.

Supply explicit finite frequency lists \(D,T\), with \(0\in D\), and a list \(J\) of linear parts of requested bits. Build the rational coefficient vectors of the relations \(\chi_t F\) for \(t\in T\), and let \(I\) be their span. One may also include other written relations proved zero on every true point of the chart. Use the complete ambient frequency list
\[
 D\ \cup\ (D+J)\ \cup\ (T+\operatorname{supp}F)
\]
plus all frequencies of those extra rows. All these vectors are actual functions on the chart. Every evaluation at a true point vanishes on \(I\). For example, if \([1]=0\) modulo \(I\), the chart contains no true point. Equal or opposite projected vectors for a pair of written characters supply an affine bit equation on all true points.

Compute a rational projection with kernel \(I\) by ordinary elimination. Select representatives from \(D\) whose projected vectors form a basis \(B\) of its projected span, including the constant if its projection is nonzero. Extend those projected vectors to a basis of the projected ambient space. For each \(j\in J\), multiplication of each fixed original representative by \(\chi_j\), followed by projection, gives coordinates \(M_j\) in the \(B\) portion and \(R_j\) in its chosen complement. These maps act on columns of coefficients of representatives. This only uses the quotient as a vector space and fixes the lifts before multiplying.

## Discovering a space on which the requested bits act

Compute the largest subspace \(S\) of the coefficient space of \(B\) such that
\[
 R_jS=0,\qquad M_jS\subseteq S\quad(j\in J).
\]
Start with the span of all rows of \(R_j\) and close it under right multiplication by each \(M_j\). Its annihilator is exactly \(S\). Indeed its rows encode all residual tests after a word in the maps, and their common kernel is invariant. Conversely every subspace satisfying the displayed conditions annihilates every such row.

Keep independent rows that are literal products of an original residual row with a word of matrices. At each expansion retain an actual independent generating subset. Once a round adds no rank the space is closed, and there are at most \(|B|\) strict expansions. Exact elimination and the initial change of basis have polynomial coefficient heights by minor bounds. One shared denominator clears all the initial matrices and rows with polynomial total bit height in their explicit sizes. Each kept product has length at most \(|B|\), so its numerator and denominator bit lengths are polynomial in those same sizes. Compute the nullspace and the restricted matrices by fresh exact solves.

If the representative of \([1]\) lies in \(S\), evaluation on \(S\) at a true point gives a nonzero row functional \(e\). By construction
\[
 e\,(M_j|_S)=\chi_j(w)e .
\]
Starting with the dual of \(S\), branch on each requested sign by intersecting the current common left eigenspace with the corresponding positive or negative eigenspace of the next restricted matrix. Drop zero-dimensional children. The two children intersect trivially over the rationals. Their dimensions sum to at most the dimension of the parent, even if the matrices fail to commute. Hence at most \(\dim S\) patterns remain at every depth; all true sign patterns survive. One can also drop a subspace if every functional in it annihilates the representative of one. Add the known affine constants when converting signs to physical bits. To bound intermediate arithmetic, solve the stacked original sign equations afresh at each surviving prefix.

This procedure takes polynomial bit work in the complete explicit frequency universe, relation matrix, requested bits and coefficient heights. If the constant has nonzero class outside \(S\), the stated test is inconclusive. A returned list can contain spurious patterns. For a full operand, division and properness checks certify a factor. To certify that the pair occurs on the chart, also set the other operand to the integer quotient and test their joint affine bit equations by elimination. For a partial operand all required completions and failed patterns carry their own cost. A dictionary built from sums of at most \(k\) of \(O(L)\) specified frequencies can be written in \((1+L)^{O(k)}\) times polynomial input work; the shifted supports above must also be written. No dimension bound for the true solution set alone constructs a successful dictionary.

## Full-output inference on an explicit family

There is a polynomial way to acquire additional relations on the following family of actual integer product equations. For \(d\ge3\) put \(a_i=d+4i\), \(P_i=1+2^{a_i}\), \(N=\prod_{i=1}^d P_i\), and \(Y_i=N/P_i\). The bit length of \(N\) is \(\Theta(d^2)\). Use these affine bit readouts
\[
 X=1+\sum_i2^{a_i}w_i,\qquad
 Y=N\mathbin{\mathrm{XOR}}\bigoplus_{i:w_i=1}(N\mathbin{\mathrm{XOR}}Y_i).
\]
Their full written descriptions have polynomial size in \(d\). Every word satisfies \(XY\equiv N\pmod{2^{d+4}}\) since all \(P_i\) equal one and all \(Y_i\) equal \(N\) at that precision.

The empty support and each singleton satisfy \(XY=N\). For the remaining words, partition supports by their first and last indices \(i<j\) and by their parity. This makes \(O(d^2)\) affine cells. On even support the leading bit of \(N\) survives in \(Y\), since every \(Y_i<N/2\). Thus \(Y>N/2\), while \(X\ge2^{a_j}\). On odd support \(Y\) is the XOR of the selected \(Y_i\). Adjacent ratios \(P_{i+1}/P_i>8\) make their leading positions distinct; the selected \(Y_i\) with least index supplies the highest bit. Hence \(Y>Y_i/2=N/(2P_i)\), while \(X\ge2^{a_j}>2P_i\). Both cases certify \(XY>N\) throughout the cell. These checks can be implemented simply by computing each operand's minimum separately on each affine cell, greedily testing high bits by linear feasibility. One needs the written chart and the full target for that procedure. Simultaneous attainment of the two minima is unnecessary.

Thus the exact list consists of the empty word and the \(d\) singletons. The \(d\) input directions remain independent in each operand's affine hull: for \(X\) they change distinct physical bits, and for \(Y\) an odd selection of the difference vectors retains the leading bit of \(N\) while an even nonempty selection retains the highest selected \(Y_i\) bit. The exact solution list has affine dimension \(d\), or \(d-1\) after excluding the trivial empty support, for either operand. Even all valid affine equations on the original chart would leave exponentially many operand possibilities.

The range checks imply every pair exclusion \(w_iw_j=0\) for \(i\ne j\). After adjoining these established rows, the features \(1,\chi_{e_1},\ldots,\chi_{e_d}\) close for the \(w_i\) coordinate readings: \(\chi_{e_i}^2=1\) and \(\chi_{e_i}\chi_{e_j}=\chi_{e_i}+\chi_{e_j}-1\) on the admitted support. In the basis \(1-\sum_iw_i,w_1,\ldots,w_d\) the actions are diagonal and give exactly the stated list. Here the full integer range checks supply the exclusions. The example establishes a gain over retaining only affine consequences. It supplies no lower bound against algorithms that keep nonlinear Boolean constraints and no guarantee of a short list for general factoring inputs. Its factors are explicit in its construction.
