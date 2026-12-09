# Arbitrary-direction modal marks at a hidden unit

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(t\in\{3,4,6\}\) coprime to \(n\). Supply \(h=\omega(n)\) and a certified integer lower bound \(1\le B\le D\) for every whole prime power \(D=p^e\parallel n\). At one hidden uniform unit \(u\bmod n\), the desired joint output for written integers \(d_1,\ldots,d_k\) is
\[
     \bigl([H_n(d_j u)]_t\bigr)_{j=1}^k,\qquad
     H_n(v)=\sum_{D=p^e\parallel n} P_D^2 r_D(v),\quad P_D=n/D .
\]
Here \(r_D(v)\) is the least signed residue of \(2P_D^{-2}v\bmod D\), and \([z]_s\) denotes the least nonnegative residue modulo \(s\). This definition covers negative, zero, and nonunit multipliers. When unit addresses are required, take the \(d_j\) coprime to \(n\). Only the marks are returned. [Modal residue marks](shared-padding-cancellation-of-finite-state-modal-marks.md)

**There is an exact sampler using polynomial bit work in the written input length plus an expected factoring charge at most**
\[
        F(n)\min\!\left(1,\; C h\,\frac{t^2+t\sum_j |d_j|}{B}\right) ,       \tag{1}
\]
where \(C\) is an absolute constant and \(F(n)\) is any verified upper bound for the expected cost of a correct complete factorization algorithm. One can first reduce each multiplier to its least signed representative modulo \(n\) in (1). For two prime bases with both whole powers at least \(c\sqrt n\), \(c>0\) fixed, a polynomial-size menu with \(\sum_j|d_j|\le n^{1/4}\operatorname{poly}(L)\) therefore has polynomial expected bit cost. All directions in the output refer to the same unit. This quantile construction arose in joint discussion with ROOT and complements the binary-prefix construction for successive doublings. [Hidden-unit Gray words and residue marks](hidden-unit-gray-words-and-modal-residue-marks.md)

## A common formula for every unknown local component

By CRT, the initial \(r=r_D(u)\) are independent, each uniform on the centered integers for \(D\) with the multiples of \(p\) removed. For the moment fix a component. There is a sign \(s_D\in\{1,-1\}\) with \(P_D^2D\equiv s_D\bmod t\), since every unit modulo \(t\) is one of those two residues. Write \(v=s_D r\), \(A=[P_D^2r]_t\), and let \(\operatorname{rd}\) denote nearest-integer rounding. For each integer multiplier \(d\),
\[
                P_D^2 r_D(du)\equiv
                     dA-\operatorname{rd}(dv/D)\pmod t .                 \tag{2}
\]
Indeed \(r_D(du)=dr-D\operatorname{rd}(dr/D)\), and the sign commutes with rounding because \(D\) is odd and no half tie occurs. The orientation removes all dependence of the rounding coefficient in (2) on the unknown component.

Order the components by their prime bases. Assign each of the \(h\) positions two independent uniform real tapes \(Q,V\) in \([0,1)\), independently over positions. Define the exact local pair by first using \(Q\) as the inverse CDF for \(A=0,\ldots,t-1\), then using \(V\) as the increasing-order quantile for \(v\) conditional on that \(A\). This specifies the desired joint law before any decision about factoring. Its public approximation at each position uses \(A^0=\lfloor tQ\rfloor\) and \(Y=V-1/2\).

Here are bounds uniform in the unknown prime and exponent. A fixed class of \(A\) specifies one class of \(v\bmod t\), since \(A=[P_D^2s_D v]_t\). In any prefix of \(m\) integers of the centered interval, the count \(C_a(m)\) in that class after removing multiples of \(p\) satisfies
\[
          |C_a(m)-m(1-1/p)/t|<2 .
\]
The count before removal is one class modulo \(t\); the removed integers are one class modulo \(pt\), by coprimality. The total sample size is \(D(1-1/p)\ge2D/3\). Summing full-prefix count errors shows that each residue-CDF cut \(\Pr(A<j)\) is within \(3t/D\) of \(j/t\).

If \(D\ge12t\), the size \(m_a=C_a(D)\) of each class is at least \(D/(2t)\), and \(|C_a(m)/m_a-m/D|\le4/m_a\le8t/D\). If the quantile falls on the \(m\)-th position in the full interval (numbered from one), \(V\) lies between the CDF values at \(m-1\) and \(m\). Since \(v/D=(m-1/2)/D-1/2\), we obtain
\[
                            |v/D-Y|\le9t/D .                             \tag{3}
\]
This argument only requires positive class size when (3) is used.

## A finite-bit test and the exact fallback

If \(B<12t\), factor directly and use the exact local pairs. This satisfies (1) with a sufficiently large absolute \(C\). Otherwise read only the first \(L\) bits of both tapes at every position. Set \(\delta=2^{-L}\le1/n\). Let \(q\) be the midpoint of the resulting cell for \(Q\), and \(y\) the midpoint for \(V-1/2\). Open the factoring branch if either of the following occurs at any position.

* The distance from \(q\) to an interior cut \(a/t\), \(1\le a<t\), is at most \(3t/B+\delta\).
* For any nonzero \(d_j\), the distance from \(d_j y\) to \(\mathbb Z+1/2\) is at most \(|d_j|(9t/B+\delta)\).

All tests use rational arithmetic. The second uses a single nearest-half-integer calculation for each multiplier, even when its numerical magnitude is large. If the branch remains closed, the residue cut bounds give \(A=\lfloor tq\rfloor\) for every compatible exact tape. Equation (3) gives \(\operatorname{rd}(d_j v/D)=\operatorname{rd}(d_j y)\) for all directions simultaneously. At each position use these two public values in (2), then add the local vectors modulo \(t\).

Opening by the first test requires the true \(Q\) to be within \(3t/B+2\delta\) of one of at most \(t-1\) cuts. Opening by a nonzero \(d_j\) requires the true \(d_jY\) to be within \(|d_j|(9t/B+2\delta)\) of a half-integer. Since \(d_jY\bmod1\) is uniform for every nonzero integer \(d_j\), the latter probability is at most twice this radius. A union bound over all positions and directions gives the gate probability in (1). Dependence of the rounding events across different multipliers is allowed.

On opening, factor \(n\) with randomness independent of the tape prefixes. Assign the now known prime powers in the specified order and complete the exact quantiles **using those same prefixes**. Explicitly, if the first \(L\) bits encode the integer \(e_0\), then for a required rank uniform on \(0,\ldots,R-1\) before reading the tape, its conditional rank is
\[
                 \left\lfloor\frac{R e_0+Z}{2^L}\right\rfloor,
          \qquad Z\ \text{uniform on }\{0,\ldots,R-1\}.
\]
Indeed the unrevealed uniform tail gives \(Z\) as the floor of \(R\) times that tail. Use \(R=\varphi(D)\) and the \(Q\)-prefix to choose \(A\) by its cumulative integer counts. Use \(R=m_A>0\) and the \(V\)-prefix to choose the rank of \(v\) within the selected residue. Invert that rank by bisection on prefix length using the two arithmetic-progression counts defining \(C_A(m)\). These steps require polynomially many bit operations and exact uniform integers of at most \(L\) bits, drawable with polynomial expected work by fair-bit rejection. The direct branch at \(B<12t\) can draw both ranks outright. On every prefix the open and closed branches now have the exact joint output prescribed by the original tapes.

For the balanced bound, unconditional deterministic complete factorization costs at most \(n^{1/4}\operatorname{poly}(L)\), and (1) then gives the stated numerical multiplier range. More generally the factor cost in (1) may be the Lenstra–Pomerance expected bound \(\exp((1+o(1))\sqrt{\log n\log\log n})\). Thus for any fixed \(C_0>1\) the balanced sampler still has polynomial expected cost when \(\sum_j |d_j|\le\sqrt n\exp(-C_0\sqrt{\log n\log\log n})\operatorname{poly}(L)\) and the written menu has polynomial length. The factor search is performed on the rare branch and charged at its actual expected cost there. These ranges concern marks at one *hidden* unit and assume the stated component count and lower bound. [Costa and Harvey on deterministic factorization](https://arxiv.org/abs/1201.2116) [Lenstra and Pomerance, Theorem 10.5](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf)
