# Finding the residue cells with constant inverse XOR bits

Fix an odd input \(N\) and \(H=2^s\), with \(s\ge2\). For each canonical odd \(0<c<H\), consider every odd modular input \(c+Hu\) and its inverse partner \(N/(c+Hu)\), evaluated modulo powers of two. A cell qualifies at level \(k\) when the XOR of the two words is constant through their low \(s+k\) bits. The constant may depend on the cell. For \(2\le k\le s+1\) this note constructs the complete list of qualifying cells from \(N,s,k\). At level one every cell qualifies, and at higher levels \(k>s+1\) the list is empty by the fixed-cell hull theorem. It also gives the factor-search scope when the operands lie in these cells. [Fixed-cell hull and exact test](affine-hulls-of-inverse-xor-masks-on-residue-cells.md)

Let \(q_0=[N/c]_{2H^2}=r+HB\), with \(0<r<H\). Put \(D=-N/[c(c+H)]\bmod 2H\). Up to precision \(2H^2\), the high part of the inverse on the cell is \(B+Du\bmod 2H\). Relative to the input high part \(u\), the high XOR is constant modulo \(2^k\) exactly when
\[
 B+Du\equiv u\mathbin{\mathrm{XOR}} [B]_{2^k}\pmod{2^k}
\]
for every \(u\). For \(2\le k\le s+1\), testing the individual bits gives the two conditions
\[
 D\equiv\epsilon\pmod{2^k},\qquad
 B\equiv\begin{cases}0&\epsilon=+1,\\-1&\epsilon=-1\end{cases}
 \pmod{2^{k-1}}.
\]
Here \(\epsilon=(-1)^{B_0}\). Indeed toggling bit \(i\) at zero changes the right side by \((-1)^{B_i}2^i\). Bit zero determines the slope. Through bit \(k-2\), all the signs must agree since the two signs are distinct modulo four. At the last bit they coincide after multiplication modulo \(2^k\). Both sides are integer-affine expressions in the separate bits, proving sufficiency.

## Listing cells with a square-root test

For \(2\le k\le s\), the slope condition implies \(c^2\equiv-\epsilon N\pmod{2^k}\), since \(2^k\mid H\). Compute the odd square roots for both signs by successive bit lifting. At most four roots survive at each width for each odd right side. Enumerate the \(H/2^k\) representatives per surviving residue below \(H\) and test both conditions. This finds every qualifying cell in \(O((1+H/2^k)\operatorname{poly}(s,\operatorname{bitlen}N))\) bit work. It can return an empty list. For example, when \(k\ge3\) in this range the necessary square condition forces \(N\equiv1\) or \(7\pmod 8\).

At the maximum level \(k=s+1\), the complete description is particularly simple:
\[
 N\equiv \epsilon c(H-c)\pmod{H^2}.
\]
For necessity, the condition on \(B\) implies \(q_0\equiv r\pmod{H^2}\) for the plus sign and \(q_0\equiv r-H\pmod{H^2}\) for the minus sign. The slope condition modulo \(2H\) gives \(q_0\equiv -\epsilon(c+H)\pmod{2H}\). Substituting yields \(r=H-c\) for plus and \(r=c\) for minus, then the displayed condition follows from \(N\equiv cq_0\).

For sufficiency take the plus sign first. At input \(c+Hu\) its proposed partner \(H-c+Hu\) gives product \(c(H-c)+H^2u(u+1)\). For minus the proposed partner \(c-H-Hu\) gives \(-c(H-c)-H^2u(u+1)\). Both quadratic remainders vanish modulo \(2H^2\). If the target differs by \(H^2\) at this higher precision, add \(H^2\) to the partner for every input, which adds \(H^2\) to the product modulo \(2H^2\) since the input is odd. In each case the partner’s low word is fixed and its upper bits are either the input upper bits or their complement, with a possible fixed top-bit flip. This proves constancy at the full claimed precision.

There are at most two maximum-level cells. Only one of the two residues \([\pm N]_{H^2}\) can lie in \((0,H^2/4]\), the range of \(c(H-c)\). Solve the integer quadratic for that residue, if present, and check the range and parity. This lists every maximum-level cell in polynomial bit work, including when there is none.

## What the cells supply for integer factors

For positive odd operands \(x,y<2^n\) with \(xy=N\), take \(s+k\le n\). If the low part \(c=[x]_H\) is a listed cell, it gives
\[
 y-\epsilon x\equiv q_0-\epsilon c\pmod{H2^k}.
\]
The integer left side has magnitude below \(2^{n+1}\). Testing its \(O(1+2^n/(H2^k))\) possible values per cell is enough. Each value gives a single integer quadratic in \(x\), with its roots and divisibility checked explicitly.

The weaker property \(2^j\mid x+y\) or \(2^j\mid x-y\), for \(2\le j\le n\), already gives a direct difference-of-squares search. The listing argument implies this property with \(j=\min(k,s)\) on qualifying cells: reduce \(q_0\equiv-\epsilon(c+H)\pmod{2^j}\) and use \(2^j\mid H\). Write \(A=(x+y)/2\), \(E=|x-y|/2\), so \(A^2-E^2=N\). If \(2^{j-1}\mid E\), then \(A\) is odd and \(A^2\equiv N\pmod{2^{2j-2}}\). If \(2^{j-1}\mid A\), then \(E\) is odd and \(E^2\equiv-N\pmod{2^{2j-2}}\). Enumerate the at most four roots per sign, lift each as an ordinary residue to \([0,2^n)\), and test whether the complementary square is exact and the resulting factors proper. This costs \(O((1+2^{n-2j})\operatorname{poly}(n,\operatorname{bitlen}N))\) bit work. This last method also covers pairs whose entire modular cells fail the XOR test.

Thus the residue-cell list is an actual input-dependent object computable at the displayed cost. Obtaining a proper pair in one of the favorable classes on every input, or with a proved rate for a charged random transformation on each input, remains open. The listing and the difference-of-squares test make no such coverage assumption in their running times.
