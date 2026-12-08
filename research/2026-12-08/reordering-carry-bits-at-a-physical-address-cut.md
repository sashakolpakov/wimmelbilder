# Reordering the carry bits at a physical address cut

In the two endpoint-conditioned multiplication tables, changing the order of the open carry bits still leaves an exponential rank requirement whenever a cut separates the low address bits from the high ones. This holds for any interleaving with the carry bits and for either significance order of the address digits. The bounds below concern each full table before the final carry and address are identified in their joint scalar. [Carry tables and original synchronized-order bounds](ranks-of-endpoint-conditioned-carry-messages.md)

Write \(X=\lfloor\sqrt N\rfloor\) for odd \(N\), and take the largest \(H=2^k\) with \(2H^2\le X+1\). Then \(H^2>(X+1)/8\). At the cut put exactly the low \(k\) bits of the address \(a\) on the row side, all its high bits on the column side, and **any subset of the binary carry bits** on the row side. The address domain is every odd \(3\le a\le X\). Each table has one positive entry per address, so its full squared Frobenius norm is at most \(X/2\).

At this same cut, for sufficiently large \(N\), the true-initial-carry table has rank \(\Omega(H/(k+1))\) and the true-final-carry table has rank \(\Omega(H)\) over every field. Over the reals or complexes, ranks below sufficiently small constant multiples of the respective bounds incur relative Frobenius error bounded below by an absolute constant. Thus both widths grow exponentially in the bit length of \(N\) throughout this class of layouts.

## Degree bounds for a binary matrix

Suppose a zero-one submatrix has \(E\) ones, maximum row sum \(R\), and maximum column sum \(C\). Any row basis must cover every nonzero column. There are at least \(E/C\) such columns, so its rank over every field is at least \(E/(RC)\). Over the reals or complexes its squared operator norm is at most \(RC\), by the maximum row and column sum inequality. A rank-\(s\) approximation therefore has squared Frobenius error at least \(E-sRC\) by the singular-value bound. Restricting an approximant to rows and columns can only lower its rank and its error.

## True initial carry

Put \(w=N\bmod H\) and write \(a=a_0+Ht\). For odd \(a_0<H\), the selector \(c=[w/a_0]_H\) permutes the odd residues, and \(e_c=(a_0c-w)/H\) belongs to \([0,H)\). The open carry is \(S=e_c+ct\). Restrict the columns to \(H\le t<2H\). Every one of the \(H^2/2\) resulting addresses is in the domain.

Let \(\ell\) of the low \(k\) carry bits lie on the row side. At fixed \(a_0\), the residues \(S\bmod H\) are all distinct as \(t\) runs through the window, since \(c\) is odd. A row therefore has degree at most \(H/2^\ell\).

For \(0\le y<H\), let \(M_{t,y}\) count the odd selectors with \(e_c+ct\equiv y\pmod H\). For a fixed pair \(c,c'\), equality of these residues gives a linear congruence in \(t\) with at most \(\gcd(c-c',H)\) solutions. The diagonal contributes \(H\) for each \(c\). Among the other selectors, each valuation \(v=1,\ldots,k-1\) contributes \(2^{k-v-1}2^v=H/2\) to the sum of gcds at fixed \(c\). Consequently
\[
\sum_{t,y}M_{t,y}^2\le H^2(k+1)/4.
\]
Grouping \(y\) by the low carry bits visible to a column merges at most \(2^\ell\) residues per group. Cauchy–Schwarz increases the sum of squared degrees by at most that factor. Refining columns by their other carry bits only decreases it. If \(n_j\) are the column degrees, then \(\sum_j n_j^2\le2^\ell H^2(k+1)/4\). Columns of degree greater than \(2^\ell(k+1)\) account for at most \(H^2/4\) ones. Discard them. The remaining submatrix has at least \(H^2/4\) ones and \(RC\le H(k+1)\). This proves the field-independent rank bound. Rank at most \(H/[8(k+1)]\) loses at least \(H^2/8\) in squared Frobenius norm, a constant fraction of the full norm squared.

## True final carry

Let \(T=\lfloor N/H\rfloor\). The true-final-carry table has incoming carry \(A=[T]_a\). Set \(c_0=\lceil T/X\rceil\) and take \(G=2^d\) to be the largest power of two at most \(\min(c_0,T/(8c_0^2))\). Then \(G=\Theta(H)\). For every \(c_0\le c<c_0+G\) the quotient interval \((T/(c+1),T/c]\) has length at least \(2G\). It contains an aligned block \(a=G u_c+r\), \(0\le r<G\), wholly within the address domain apart from the even-address exclusion. The \(u_c\) are distinct. [Aligned blocks](ranks-of-endpoint-conditioned-carry-messages.md#true-final-carry)

First use the low \(d\) address bits on the row side, with the same prescribed subset of all carry bits. Restrict the columns to the \(u_c\) of odd quotients and the rows to odd \(r\). There are \(G^2/4\) positive entries. The low carry residue \([T-cr]_G\) determines \(c\bmod G\) at fixed \(r\), and determines \(r\bmod G\) at fixed \(c\), because both are odd. If \(\ell\) low carry bits are on the row side, row degree is at most \(G/2^\ell\), and column degree is at most \(2^\ell\). This gives exact rank at least \(G/4\) over every field and squared Frobenius error at least \(G^2/8\) for rank at most \(G/8\).

Move the \(|d-k|=O(1)\) differing **address bits only**, leaving the assigned carry subset fixed. Moving one binary index from one side to the other multiplies the rank upper bound for any tensor by at most two, by slicing each rank-one summand on that bit. Frobenius error stays the same for a fixed approximating tensor. The suffix bounds thus transfer to the actual \(k\)-address-bit cut at constant cost. This argument uses an abstract intermediate partition and works even when many carry bits are interleaved between successive address positions.

A stream reading address bits in significance order always has the required address partition, or its transpose. For a cut differing from this partition in \(b\) address bits, the same reasoning divides the rank thresholds by at most \(2^b\), with arbitrary carry placement. A layout mixing many low and high address bits, a nonlinear change of coordinates, and a direct contraction imposing both true endpoints require their own analyses. The arithmetic objective is to obtain a verified factor at quarter-exponent cost. The lower bounds here apply to a procedure that needs faithful full intermediate tables in the stated layouts.
