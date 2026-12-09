# Rank at the middle digit cut of a dyadic inverse mask

Let \(N\) be odd, \(M=2^m<N<2M\), and \(S=2^{\lceil m/2\rceil}\), \(H=M/S\). Consider the indicator of the ordered proper domain
\[
 \Omega=\{(x,y): 2\le x<y<N,\quad xy\ge N,\quad xy\equiv N\pmod M\}.
\]
Use one register of \(m+1\) bits per operand, padding the table by zeros. Form a matrix with the low \(\log_2 S\) bits of **both** operands as its row index and all their remaining bits as its column index. For sufficiently large \(m\), this matrix has rank \(\Omega(\sqrt M/m)\), even after multiplying each allowed entry by an arbitrary nonzero field element. For the unweighted indicator over the reals or complexes, every approximation of rank at most \(c\sqrt M/m\) incurs a constant relative Frobenius error, for an absolute \(c>0\).

## Lines surviving the physical guards

Restrict the columns to \(x=x_0+Su,\ y=y_0+Sv\) with \(0\le u,v<H\), so both physical addresses are below \(M\). There are \(S/2\) valid low rows, indexed by odd \(0\le x_0<S\) and \(y_0=[Nx_0^{-1}]_S\). Since \(M\mid S^2\), the allowed full line before the order and product guards is
\[
 v\equiv A u+C\pmod H,\qquad
 A\equiv-Nx_0^{-2},\quad C\equiv x_0^{-1}(N-x_0y_0)/S\pmod H .
\]
Each line visits every \(u\) and every \(v\) once. In the canonical square there are \(M/2\) graph points. The involution \(x\mapsto[Nx^{-1}]_M\) has at most four fixed points. Indeed any two odd square roots of the same unit have ratio \(w\) with \(M\mid(w-1)(w+1)\). For \(m\ge3\), one even factor has valuation one, forcing \(w\equiv\pm1\bmod 2^{m-1}\). Thus at least \(M/4-2\) points satisfy \(x<y\). Removing \(u<2\) or \(v<2\) loses at most four points per low row. Every remaining point has \(xy\ge4S^2>N\).

Call a low row good if it retains at least \(H/4\) points. The total retained count is at least \(M/4-2-2S\). If \(G\) rows are good, the same count is at most \(GH+(S/2-G)H/4\). Hence \(G\ge S/8\) for all sufficiently large \(m\).

## Disjoint row groups and private columns

Let \(K\) be the largest power of two at most \(H/(8m)\). For large \(m\) this gives \(H/(16m)<K\le H/(8m)\). Each slope modulo \(K\) occurs in at most \(4S/K\) low rows, by the odd square-root bound applied modulo \(K\). Group the good rows by their position within each slope bucket, so there are at most \(g=4S/K=O(m)\) groups, each with distinct slopes modulo \(K\).

Fix one row in a group. At most \(K/2^{j+1}\) other slopes in the group differ from its slope by a number of valuation \(j\), for \(0\le j<\log_2 K\). Each corresponding full line meets its full line in at most \(2^j\) columns, by solving the linear congruence for \(u\bmod H\). Thus the total number of columns lost to intersections is at most \((K/2)\log_2 K\le H/16\). Each good row has at least \(H/8\) retained columns private to that row within its group. The largest group has at least \(G/g=\Omega(\sqrt M/m)\) rows. Taking one private column per row gives a diagonal minor with nonzero diagonal, proving the exact rank assertion over any field.

For the unweighted mask, restrict each group to its rows and the union of their private columns. Its rows have disjoint supports and squared norms at least \(H/8\). By the singular-value characterization of best rank-\(r\) approximation, a group of size \(g_i\) incurs squared error at least \((H/8)(g_i-r)_+\). The groups have disjoint rows, so these errors add even if different groups reuse columns. Total squared error is at least \((H/8)(G-gr)\), which is \(\Omega(M)\) for \(r\le c\sqrt M/m\) and sufficiently small absolute \(c>0\). Each canonical graph point has at most four lifts to \([0,N)^2\), so the whole indicator has squared Frobenius norm at most \(2M\). This proves the relative bound.

## Weighted contrast on the same cut

For a distinct odd semiprime \(N=pq,\ p<q\), the ordered proper domain has exactly one word with \(xy=N\). Use the written menu \(f_\delta=((y-x)/(4xy+\delta(y-x)^2))^E\), \(E\ge N\), and \(\delta=2^i\), \(2-L\le i\le L+2\), \(L=m+1\). All menu weights are positive on \(\Omega\), so every column of this menu, viewed as an operand table, satisfies the exact rank bound. Choose the dyadic node nearest to \(4N/(q-p)^2\) on the logarithmic scale. With \(A_\delta=(16N\delta)^{-E}\), the squared weight there is at least \(A_\delta\cosh^{-2E}((\log 2)/4)\). Each false site has \(xy\ge N+M>3N/2\) and squared weight at most \(A_\delta(2/3)^E\). Since \(\cosh^2((\log 2)/4)<25/24\), keeping only the true singleton gives a rank-one table with **squared relative** Frobenius error at most \(N^2(25/36)^E\). The proof uses the true singleton to exhibit the approximant. The cost of finding its address is a separate question. [Explicit bank and squared-weight identity](semiprime-recovery-2026-12-01/explicit-visible-profiles-on-a-dyadic-product-guard.md)

The bound concerns this synchronized middle cut in the actual masked table. Related local proofs treat separate endpoint carry tables and use valuation counts for their line intersections. The dyadic affine-coset result measures address coverage on the inverse graph. [Endpoint carry ranks](ranks-of-endpoint-conditioned-carry-messages.md) · [Carry-bit reordering](reordering-carry-bits-at-a-physical-address-cut.md) · [Affine-coset coverage](coverage-and-precision-of-affine-cosets-on-the-dyadic-inverse-graph.md)
