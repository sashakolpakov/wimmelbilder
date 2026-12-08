# Ranks of endpoint-conditioned carry messages

Consider the exact carry transfer for an odd \(L\)-bit integer \(N\), with odd multiplicand \(3\le a\le X=\lfloor\sqrt N\rfloor\). Split the public word \(N\) after its first \(k\) low bits. The low block has true initial carry zero and an open outgoing carry. The high block has an open incoming carry and true final carry zero. Each block defines a zero-one table on \(a\) and its open carry. Joining the tables at the same \(a\) and same carry imposes both original endpoints. The following bounds concern the tables **before** this last join. [Transfer equations](wimmelbilder/notes/carry-state-compiler-path.md#5-a-closed-carry-transfer-family-and-its-exact-limitation) · [Written short-block operator](list-decoding-marked-carry-sums.md#what-can-be-evaluated-on-a-short-block)

Use the order that reads one bit of \(a\) and the bit of its open carry at the same position together, starting at the least significant position. At a cut after \(d\) positions, the matrix rows contain the two low residues modulo \(2^d\), and the columns contain the two high parts. Any linear transfer with \(r\) states at the cut factors this matrix through \(r\) coordinates. Its rank is therefore at most \(r\).

For every sufficiently large \(N\), there is a common public split \(k=L/4+O(1)\) at which **each anchored block has a cut of rank \(\Theta(\sqrt N)\)** over every field. Over the reals or complexes, approximating either full unweighted table by rank \(o(\sqrt N)\) at its indicated cut also incurs a relative Frobenius error bounded below by a positive absolute constant.

## True initial carry

Put \(H=2^k\) for \(k\ge1\), \(w=N\bmod H\), and suppose \(2H^2\le X+1\). For each odd \(1\le a_0<H\), take
\[
 c=[w/a_0]_H,\qquad e_c=(a_0c-w)/H.
\]
As \(a_0\) varies, \(c\) permutes the odd residues modulo \(H\). The numerator for \(e_c\) is a multiple of \(H\) strictly greater than \(-H\) and smaller than \(H^2\), so \(0\le e_c<H\). When \(a=a_0+Ht\), the unique outgoing carry for the low block is
\[
 S=e_c+ct.
\]
Indeed \(HS+w=ac\) and \(0\le S<a\). Consider successive full windows \(jH\le t<(j+1)H\) for \(1\le j\le m=\lfloor(X+1)/H^2\rfloor-1\). The chosen addresses lie between \(H^2+1\) and \((m+1)H^2-1\le X\).

In one window, select the columns \((t,\lfloor S/H\rfloor)\) belonging to these solutions. At fixed \(t\), two odd selectors differing by at least two produce numerators \(e_c+ct\) separated by at least \(2t-(H-1)>H\). Their high carry parts are distinct. At fixed \(a_0\), multiplication by the odd \(c\) permutes the low carries \([e_c+ct]_H\) as \(t\) traverses the window. Thus the low rows \((a_0,[S]_H)\) give all \(H^2/2\) possible odd rows. To test a spliced entry, its low \(a_0\) fixes \(c\), and its high address fixes \(t\). Its low carry then forces the matching \(t\) within the window, and its high carry forces the matching \(c\) for that \(t\). The selected submatrix is a permuted identity.

Each window gives the same rows and disjoint columns. The full matrix has exactly \(H^2/2\) rank at this cut, because that many odd rows are possible. The unweighted restriction to the selected columns has \(H^2/2\) singular values equal to \(\sqrt m\). Restricting any rank-\(r\) competitor to those entries preserves its rank upper bound. For \(r\le H^2/4\), the squared Frobenius error is therefore at least \(mH^2/4\). The full squared norm is the number of odd addresses in \([3,X]\), at most \(X/2\). Since \(\lfloor y\rfloor-1\ge y/3\) for \(y=(X+1)/H^2\ge2\), the **squared relative error exceeds \(1/6\)**.

Now choose \(H\) to be the largest power of two with \(2H^2\le X+1\). Then \(H^2>(X+1)/8\), \(k=L/4+O(1)\), and the cut rank is of order \(X\).

## True final carry

At the same public split let \(T=\lfloor N/2^k\rfloor\) be the remaining word. With final carry zero, the unique admissible incoming carry at address \(a\) is \(A=[T]_a\). Its selector value \(\lfloor T/a\rfloor\) fits the remaining \(L-k\) bits. Let \(c_0=\lceil T/X\rceil\) and choose \(G=2^d\) the largest power of two at most
\[
 \min\!\left(c_0,\frac{T}{8c_0^2}\right).
\]
Here \(T=\Theta(X^{3/2})\), \(c_0=\Theta(X^{1/2})\), and \(G=\Theta(X^{1/2})\), so \(G\ge2\) for large inputs.

For each of the \(G\) successive quotients \(c=c_0,\ldots,c_0+G-1\), the interval \((T/(c+1),T/c]\) lies below or at \(X\) and above \(2\) for large inputs. Its real length is at least \(T/(4c_0^2)\ge2G\). Starting at the first multiple of \(G\) strictly above its left endpoint yields an entire aligned block \(a=G u_c+r\), \(0\le r<G\), inside the interval. The \(u_c\)'s are distinct.

Take every odd \(r\) in every block. At the cut after \(d\) positions the rows are \((r,[T-cr]_G)\) and the columns are \((u_c,\lfloor(T-ca)/G\rfloor)\). In a spliced entry the high address \(u_c\) and any chosen low \(r\) still give an address of quotient \(c\). Its required low carry determines \(c\bmod G\) because \(r\) is odd. This identifies the unique quotient in the selected range. Within that block its required high carry distinguishes \(r\) because successive odd residues decrease \(T-ca\) by \(2c\ge G\). The selected submatrix is an identity of size \(G^2/2=\Theta(X)\). There are at most \(G^2/2\) odd rows. The unweighted table again has one positive entry per eligible address, so the squared relative error of a rank-\(r\) competitor is at least \((G^2/2-r)_+\) divided by the number of addresses. For \(r=o(X)\) this is bounded away from zero.

The cuts can also be aligned. Since \(G/H\) is bounded above and below by positive absolute constants, \(|d-k|=O(1)\). Moving a cut by one physical column changes its rank by at most a factor of four in either direction: condition each rank-one term on the four values of the moved bit pair and sum the resulting terms. For any proposed approximating tensor, changing the cut preserves its Frobenius error. Thus **both anchored tables require rank \(\Omega(X)\) at the same cut \(k\)**, and both incur a constant relative error there for ranks \(o(X)\).

Nonzero factors applied independently to the physical digit values multiply selected rows and columns by nonzero scalars, preserving both rank bounds. The relative-error estimates use the **unweighted** tables and the stated all-address domain. Further range restrictions, including additional leading-bit restrictions on the selector, can change the submatrices.

## A different obstruction for sequential address recurrences

Consider the scalar mark \(z^{\operatorname{wt}(S(a))}\) for the initial-zero block and a fixed field element \(z\ne0,1\). On the subprogression \(a=w+2^k t\), the selector is \(c=1\) and \(S=t\). Take a power of two \(M\) with \(w+6\cdot2^kM\le X\). For \(t=4M+s\), \(0\le s\le2M\), the mark is \(f(s)=z^{1+\operatorname{wt}(s)}\). Thus
\[
 f(s+M)-z f(s)=0\quad(0\le s<M),\qquad
 f(2M)-z f(M)=z^2(1-z)\ne0 .
\]
A homogeneous scalar recurrence with constant field coefficients and order \(r\) on the entire consecutive sequence of odd addresses gives an order-at-most-\(r\) recurrence on this arithmetic subprogression. Extend the finite sequence forward using the same recurrence from its first \(r\) values, then power the companion matrix by the stride \(2^{k-1}\) and apply Cayley–Hamilton. The displayed difference inherits this recurrence. Its \(M\) consecutive initial zeros followed by a nonzero value force \(r>M\). When \(X/2^k\) is sufficiently large, \(M\) may be chosen of order \(X/2^k\). This proof treats a specified mark as a function of successive physical addresses. On the selected subprogression the marked value is itself a product of single-digit weights.

## Implication for the JL comparison

The sibling JL theorem acts on supplied tensor columns and gives a norm guarantee for their sparse combinations. Here the two explicit submatrices distinguish a separate demand that can arise when constructing those inputs: a low-rank approximation to a whole carry table in a prescribed binary order. Even the anchored tables individually can require order-\(\sqrt N\) cut rank for constant relative accuracy. Their **joined scalar**, a jointly represented product, and other bit orders have no such lower bound from these calculations. An all-input factoring result still needs a paid contraction or witness-producing operation on the joint arithmetic constraints. [Sparse tensor JL theorem](../morerumor/research-audits/global-unconditional-audit-2026-12-06/SPARSE_RECURSIVE_TENSOR_JL.md)
