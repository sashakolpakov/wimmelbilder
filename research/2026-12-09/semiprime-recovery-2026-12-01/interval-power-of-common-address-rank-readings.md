# Interval power of common-address rank readings

Let \(Y\le p<q\le2Y\) be primes, \(N=pq\), \(X=\lceil\sqrt N\rceil\), \(s=p+q\), and \(g=q-p\). Write \(F_N(k)\) for the normalized Fourier coefficient of the mean of the two-row lag experiment. It is the nonnegative power obtained by choosing independent uniform rank pivots for the two rows and reusing both pivots and both native labels at the two tested addresses. Put \(F_N(J)=\sum_{k\in J}F_N(k)\). [Original experiment](two-labeled-thresholds-for-the-factor-sum.md) · [Single-bin theorem and reference](common-address-threshold-spectrum-across-balanced-inputs.md)

Fix \(C_0>0\), put \(Q_Y=(\log Y)^{1/4}(\log\log Y)^{3/4}\), and allow a width multiplier \(1\le A\le A_{\max}=\exp(C_0 Q_Y)\). It can vary by input. Each input may choose any interval \(J_N\) of integer bins inside either window
\[
 [p-A\sqrt X,p+A\sqrt X],\qquad
 [s-A(1+g/\sqrt X),s+A(1+g/\sqrt X)].
\]
The mean of \(F_N(J_N)\) over these prime pairs is at most \(Y^{-1/2+o(1)}\), also with \(q\) in place of \(p\). For fixed \(c>0\) the fraction with mass at least \(\exp(-c(\log Y)^{1/4}(\log\log Y)^{3/4})\) is therefore at most \(Y^{-1/2+o(1)}\). This holds on the original grid for the specified deterministic implementation and separately for the ideal exact rows. The prime window has the scale of the balanced approximate-divisor search. We derive the corresponding trace window below. [Coarse factor intervals and their verification cost](correlation-in-coarse-factor-addresses.md) · [Canonical implementation](implementing-common-address-rank-comparisons.md)

## Interference at a fixed lag

The native moduli are \(T,C\asymp X\), the original address count is \(U\asymp X^2\), and the fine grid \(M=UC\) is divisible by \(T,C\). For fixed \(X\), let \(f_\sigma,g_\tau\) be independent uniform-rank prefixes of the common native orderings, the second reflected. Each indicator has at most \(H=O(X(1+\log U))\) cyclic transitions. The bound \(H=O(X)\) suffices for the ideal rows. On the fine grid first use the translated native prefixes \(f_\sigma(a+cM/C),g_\tau(a-tM/T)\), where \(\sigma=Nt\bmod T,\ \tau=Nc\bmod C\). Both transported labels are independent uniform. Write \(R_N(h)\) for their intersection's mean lag product. Define \(R_X^0(h)\) by independently rotating the two prefixes before taking the lag product, and \(D_X(k)\) by its fine-grid transform. This reference has \(D_X(k)\ge0\) and \(\sum_k D_X(k)\le1\).

At each fine-grid lag \(h\) form the actual indicators
\[
 u_\sigma(a)=f_\sigma(a)f_\sigma(a+h),\qquad
 v_\tau(a)=g_\tau(a)g_\tau(a+h).
\]
With normalized transforms \(\hat u(d)=M^{-1}\sum_a u(a)e_M(-da)\), \(e_m(w)=\exp(2\pi i w/m)\), define
\[
 A_d(j)=\mathbb E_{\sigma,\mathrm{rank}}\hat u_\sigma(d)e_T(j\sigma),
 \qquad B_d(l)=\mathbb E_{\tau,\mathrm{rank}}\hat v_\tau(d)e_C(l\tau).
\]
The average over \(a\) pairs frequencies \(d,-d\), with remaining phase \(e_C(dc)e_T(dt)\). Independent rotation retains exactly the \(d=0\) term. Therefore
\[
 R_N(h)-R_X^0(h)=
 \sum_{d\ne0} A_d(dN^{-1}\bmod T) B_{-d}(dN^{-1}\bmod C).
 \tag{1}
\]

Use centered representatives with \(|d|\le M/2\). On a dyadic band \(R\le |d|<2R\), each lag-product indicator \(u\) satisfies
\[
 \sum_{\rm band}|\hat u(d)|^2\ll\min(1,H/R).
\]
It has \(O(H)\) transitions, so \(\|u(\cdot+j)-u\|_2^2\ll Hj/M\) with normalized norm. Average over \(1\le j\le\lceil M/R\rceil\). The geometric sum gives \(\left|\mathbb E_j e_M(dj)\right|\le M/(2|d|\lceil M/R\rceil)\le1/2\), so the Parseval multiplier \(\mathbb E_j|e_M(dj)-1|^2\) is at least one. The full norm gives the bound by one. By Parseval in the native label and Jensen over the rank, \(\sum_{d\ {\rm in\ band},j}|A_d(j)|^2\) obeys the same bound, as does \(B\).

At fixed \(X\) sum over any subset of distinct \(N\) coprime to six in \(((X-1)^2,X^2]\). A value of \(dN^{-1}\bmod T\) determines \(N\bmod T/g_2\), with \(g_2=(d,T)\), and so occurs at most \(O(g_2)\) times. For \(C\) the multiplicity is \(O(g_3)\), \(g_3=(d,C)\). Apply Cauchy–Schwarz over \(N,d\) after dividing \(A_d,B_{-d}\) by \(\sqrt{g_2},\sqrt{g_3}\) respectively. Since \(g_2g_3\mid |d|\), one band's absolute sum costs \(O(\sqrt R\min(1,H/R))\). Summing geometrically on either side of \(R=H\) proves at every fixed lag
\[
                    \sum_N |R_N(h)-R_X^0(h)|\ll\sqrt H .        \tag{2}
\]

## Projecting an interval on the original grid

For \(J=\{k_0,\ldots,k_0+W-1\}\) write \(K_J(v)=\sum_{k\in J}e^{-2\pi i kv}\). At \(h/M\) its magnitude is at most \(\min(W,M/(2|h|_M))\) away from zero and at most \(W\) at zero. This has normalized grid sum \(O(\log(2M))\), even using the common envelope with \(W=M\). Pair (2) with that envelope. For a different interval on every input, the total absolute difference between the fine translated-prefix interval power and \(D_X(J_N)=\sum_{k\in J_N}D_X(k)\) is \(O(\sqrt H\log(2M))\) per \(X\).

For literal lexicographic comparisons at either grid size \(G=U,M\), use independent uniform pivot addresses. At a physical lag angle \(v\) on the grid, the grid mean differs from its continuous-circle counterpart \(R_N^*(v)\) by \(O(H/G)\). In the base address and each of the two pivot coordinates the product of four comparisons has variation \(O(H)\) with the other coordinates fixed. Ties can add at most \(O(H)\) isolated points per given level. Successive one-coordinate quadratures give the error. In the implementation the piecewise rational row and its final dyadic output give identical rank comparisons at all queried addresses. For the ideal experiment use the true trigonometric rows on both grids. [Crossings, pivots, and ties](implementing-common-address-rank-comparisons.md#comparing-the-powers-on-two-address-grids)

The continuous lag mean is \(O(H)\)-Lipschitz because, at fixed pivots, a translation through angle \(\delta\) changes the tested indicator on measure \(O(H|\delta|)\). The continuous norm \(\|K_J\|_1\) is \(O(\log(2W))\), and the variation of \(K_J\) is \(O((|k_0|+W)\log(2W))\). Indeed for a length-\(W\) interval starting at zero the derivative is \(O(W^2)\) within circle distance \(1/W\) of zero. Outside it the geometric formula bounds the derivative by \(O(W/\|v\|+1/\|v\|^2)\). Modulation adds at most \(2\pi |k_0|\|K_J\|_1\). The variation of \(R_N^*K_J\) is consequently \(O((H+|k_0|+W)\log(2W))\), by integrating its product derivative. Divide by \(G\) for the lag quadrature error. The preceding fixed-lag discrepancy, multiplied by the grid mean of \(|K_J|\), costs \(O(H\log(2G)/G)\).

At the same fine-grid rank, changing the tie order under a native translation or reflection modifies only the cutoff tie, on \(O(H)\) sites. Averaging both tested addresses costs \(O(H/M)\) per lag. In all stated windows \(|k_0|+W=O(X)\) uniformly, since \(A_{\max}=Y^{o(1)}\), \(X\asymp Y\), and \(g=O(X)\). Combining the comparisons and using \(O(X)\) possible input integers per \(X\) yields
\[
 \sum_{N\ {\rm at}\ X}|F_N(J_N)-D_X(J_N)|
 \ll \sqrt H\log(2M)+X(H+X)\log(2M)/U
 =X^{1/2+o(1)} .                                                 \tag{3}
\]

## The fixed-input windows

For the prime window a fixed reference bin \(k\) permits \(O(A_{\max}\sqrt X)\) choices of \(p\). Each has \(O(1)\) possible complementary integers \(q\), since \(p\asymp X\) and the product interval has length \(O(X)\). This also holds with the roles reversed.

In the trace window, \(k\in J_N\) and \(s^2-g^2=4N\) imply
\[
             |g^2-(k^2-4X^2)|\ll A(X+\sqrt X\,g) .
\]
Indeed \(s+k=O(X)\) uniformly and \(X^2-N=O(X)\). It follows that \(|g-\sqrt{\max(0,k^2-4X^2)}|\ll A\sqrt X\). For \(g\le\sqrt X\) both quantities in the difference are \(O(\sqrt{AX})\). Otherwise taking the positive part can only reduce the squared discrepancy, and division by the sum of the resulting roots gives the claim. For each of the \(O(A_{\max}\sqrt X)\) possible gaps, \(s^2=g^2+4N\) ranges over an interval of length \(O(X)\) at height \(\asymp X^2\), giving \(O(1)\) possible sums and pairs. Using \(4N\) in place of \(4X^2\) in the same calculation shows that a reported bin in this window locates \(p=(s-g)/2\) to \(O(A\sqrt X)\).

Since the reference has total mass at most one, \(\sum_N D_X(J_N)=O(A_{\max}\sqrt X)\) per \(X\). Apply (3), sum over \(O(Y)\) possible \(X\), and divide by the \(\asymp Y^2/\log^2Y\) prime pairs from the prime number theorem. The multiplier \(A_{\max}=Y^{o(1)}\) is absorbed in the stated exponent. Markov's inequality then gives the asserted fraction. For a literal \(A\sqrt X\)-wide trace window irrespective of \(g\), the squared discrepancy can be \(O(A X^{3/2})\), giving \(O(\sqrt{A_{\max}}X^{3/4})\) possible gaps per \(k\). The resulting mean and fraction upper bounds are \(Y^{-1/4+o(1)}\).

## Label-dependent threshold choices

On the original grid fix an input, an interval \(J\), and a native label pair \(\lambda\). Let \(m_\lambda=\max_{r,t}\|\Pi_J I_{r,t}\|_2\), where \(\Pi_J\) is orthogonal Fourier projection and \(I_{r,t}\) is the intersection at the indicated prefix ranks. Suppose \(m_\lambda>0\). Moving each rank by at most \(m_\lambda^2 U/8\) changes the intersection on at most \(m_\lambda^2U/4\) sites. Its normalized \(L^2\) change is at most \(m_\lambda/2\), and projection is a contraction. Starting at maximizing ranks, an independent uniform pivot for each row lands in this neighborhood with probability at least \(m_\lambda^4/64\), including at the end ranks. Indeed the maximizing ranks are positive, and at least \(\lfloor m_\lambda^2U/8\rfloor+1\) ranks qualify on each axis. The projected power throughout the neighborhood is at least \(m_\lambda^2/4\). Therefore
\[
    F_N(J)\ \ge\ \tfrac1{256}\mathbb E_\lambda m_\lambda^6 .
\]
For a prefix intersection chosen separately for each \(N,\lambda\) and held fixed across addresses, the expected selected power is at most \(\mathbb E_\lambda m_\lambda^2\). The power of its mean is bounded by the same quantity by Jensen. If either reaches \(\eta\), then \(F_N(J)\ge\eta^3/256\). This comparison extends the inverse-quarter exceptional-fraction bounds to those choices. The interval masses throughout are Fourier coefficients summed over a block. Their bounds concern the actual lag-bit mean and require no procedure for drawing a frequency from that power.
