# Inverse-arm transfer for quadratic unit counts

The logarithmic-dimensional linear lift also has a path encoding with constant-size transition bags. Its inverse arm contracts at polynomial bit cost for any fixed terminal square, even when a literal residual table on that arm has numerical support. The resulting divisor profiles identify the remaining operation in the total contraction. [Linear lift and its unique witnesses](linear-lifts-and-zero-filters-for-quadratic-unit-counts.md)

Let \(N>1\) be odd, take \(1\le a<N\) with \(\gcd(a,N)=1\), and put \(n=\lceil\log_2 N\rceil\). The desired count is
\[
                  K_a(N)=\#\{0\le x<N:\gcd(x^2-a,N)=1\}.
\]
In the first arm, read the bits of \(x\) from the most significant end. Its transition uses \((r_i,s_i,b_i,w_i,r_{i+1},s_{i+1})\) with the linear constraints of the lift, so \(s_i=r_i^2\); keep \(t=s_n\) at the interface.

In the inverse arm, read the bits \(e_j\) of \(y\) from the most significant end. With \(h_0=0\) and \(h_j\in[0,N-1]\), use
\[
                    h_{j+1}=[2h_j+(t-a)e_j]_N.
\]
A three-valued comparator \(q_j\) tracks the relation of the length-\(j\) prefix of \(y\) to that of \(N\). The relation persists after a strict inequality; after equality it becomes the comparison of the next two bits. Start at equality and require \(q_n\) to be strictly less, and \(h_n=1\). The inverse bags \((t,h_j,q_j,e_j,h_{j+1},q_{j+1})\) link in a path to the square arm. All variables occur in consecutive bags. Each local relation is evaluable in polynomial bit time, with all numerical attributes using \(O(n)\) bits. An accepted path determines the integer quotient of \(y(t-a)-1\) by \(N\) uniquely, so the count is unchanged.

For fixed \(t\) with \(\gcd(t-a,N)=1\), the \(2^j\) unrestricted leading inverse prefixes at depth \(j<n\) reach distinct \(h_j\). Indeed their integer values lie in \([0,2^j-1]\subset[0,N-1]\), and multiplication by \(t-a\) permutes residues. Even keeping only prefixes extendible to some \(y<N\) leaves \(1+\lfloor(N-1)/2^{n-j}\rfloor\) such values before imposing the final residue. Constant bag size alone therefore gives no bound polynomial in the written length for these explicit forward tables.

## Exact contraction of the inverse arm

For any integer interval \([L,U]\) and any target residue \(h\), define
\[
 J_{L,U}(t;h)=\#\{L\le y\le U:(t-a)y\equiv h\pmod N\},\qquad
 d=\gcd(t-a,N),\quad m=N/d.
\]
If \(d\nmid h\) the count is zero. Otherwise, for \(m>1\), compute the representative
\[
       \rho=\left[\frac{h}{d}\left(\frac{t-a}{d}\right)^{-1}\right]_m .
\]
Use \(\rho=0\) if \(m=1\). Every solution is \(\rho\bmod m\), and hence
\[
            J_{L,U}(t;h)=
               \left\lfloor\frac{U-\rho}{m}\right\rfloor-
               \left\lfloor\frac{L-1-\rho}{m}\right\rfloor.
\]
One extended gcd, a modular multiplication and a constant number of divisions give this exact count, including arbitrary inverse prefix intervals with endpoints of \(O(n)\) bits. The same formula applies to an inverse suffix of length \(\ell\) entered at residue \(u\), by replacing \(h\) with \(h-2^\ell u\bmod N\) and using the admissible suffix interval. Work and written size are polynomial in the input bit lengths, with no inverse-state table.

On the full interval the response at every residue has the single descriptor \(d\):
\[
                 J_{0,N-1}(t;h)=d\,\mathbf1_{d\mid h}.
\]
For the needed residue \(h=1\) this is the unit indicator of \(t-a\). The total contraction is the sum of that indicator over \(t=x^2\), \(0\le x<N\). A literal table indexed by exact \(t\) retains at least \(K_a(N)\ge N/(2\omega(N)+1)\) distinct entries after restricting to accepted paths, since the squares of these nonnegative \(x\) are distinct. For squarefree \(N\) a table indexed instead by \(t\bmod N\) retains at least \(K_a(N)/2^{\omega(N)}\), since each local square has at most two roots. These counts concern explicit tables. The inverse response with its one gcd descriptor avoids that enumeration at any specified \(t\). [Density bound](linear-lifts-and-zero-filters-for-quadratic-unit-counts.md#a-dimensionpiece-tradeoff-when-the-square-coordinate-is-retained)

## Exact divisor profiles for all terminal residues

Write \(D=\prod_{p^e\parallel N,\,(a/p)=1}p^e\), and let \(W_d\) count square-arm inputs \(x\) yielding \(\gcd(x^2-a,N)=d\). Its support is exactly the divisors of \(D\). At an unselected prime the valuation is zero. At a selected prime, the two nonzero roots modulo \(p\) lift uniquely to every power, since \(2x\) is a unit at each root. The counts of local addresses at valuation \(j=\min(e,v_p(x^2-a))\) are
\[
 \begin{array}{c|ccc}
 j & 0 & 1\le j<e & e\\ \hline
 \text{count} & p^{e-1}(p-2) & 2(p-1)p^{e-j-1} & 2 .
 \end{array}
\]
All entries of the applicable columns are positive. The Chinese remainder theorem yields every combination of local valuations and multiplies their counts, with an unselected prime contributing \(p^e\). In particular the aggregate response is
\[
                         C(h)=\sum_{d\mid\gcd(D,h)} dW_d .
\]
The all-residue profiles \(h\mapsto d\mathbf1_{d\mid h}\), \(d\mid D\), are linearly independent over any field in which \(N\) is nonzero. Evaluate at \(h=d'\) for divisors \(d'\mid D\), using \(h=0\) in place of \(d'=N\). Ordered by increasing divisor, the resulting square minor is triangular with diagonal entries \(d\). The same minor is invertible modulo \(2^k\). The dimension \(\tau(D)\) refers to the simultaneous response to all target residues. At the single target \(h=1\) all profiles except \(d=1\) evaluate to zero.

For fixed \(k\ge1\), the full aggregate response modulo \(2^k\) has a short symbolic divisor expansion. Each prime dividing \(d\) supplies an even local multiplier of \(W_d\), so terms with \(\omega(d)\ge k\) vanish. If \(E=\sum_{p^e\parallel D}e\), the remaining label count is at most \(1+\sum_{j=1}^{\min(k-1,\omega(D))}E^j\), counting at most \(E^j\) choices of \(j\) prime powers. This size bound supplies a representation from known local data. Acquiring the mass \(W_1\) or its informative residues from unfactored \(N\) at quarter cost remains the unresolved operation. [Literal address-state rank and its separate scope](quadratic-address-masks-and-binary-state-size.md)
