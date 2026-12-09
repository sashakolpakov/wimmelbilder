# Joint residue marks along a hidden doubling orbit

Let \(b>1\) be odd, \(L=\lceil\log_2(2b)\rceil\), and suppose \(h=\omega(b)\), the number of distinct prime bases, is supplied. In particular a promise that \(b\) has exactly two prime bases suffices for arbitrary exponents. Fix \(t\in\{3,4,6\}\) coprime to \(b\) and \(K\ge0\). For each whole prime power \(D=p^e\parallel b\) put \(P_D=b/D\), and write \(r_D(u)\) for the least signed residue of \(2P_D^{-2}u\bmod D\). Define the ordinary integer
\[
                            H_b(u)=\sum_{D\parallel b}P_D^2 r_D(u).
\]
For one hidden uniform unit \(u\bmod b\), the entire vector
\[
                      (H_b(2^j u)\bmod t)_{0\le j\le K}                         \tag{1}
\]
has an exact sampler on unfactored \(b\). Elementary searches cost \((1+2^Kt)\operatorname{poly}(K+1,L)\) expected bit operations. The prime-range factorial method gives the sharper bound \((1+\min(\sqrt{2^Kt},b^{1/4}))\operatorname{poly}(K+1,L)\). The output includes the residue at every step of this same orbit. An earlier sampler handles the parities along the orbit together with one mark at its start. [Hidden-unit Gray words and the initial residue mark](hidden-unit-gray-words-and-modal-residue-marks.md)

## A box determines a whole local trajectory

The initial signed residues \(r=r_D(u)\) are independent by CRT, each uniform over the integer units in \([-D/2,D/2)\). Put \(y=r/D\) and \(r_j=r_D(2^ju)\). Then
\[
 r_{j+1}=2r_j-Dc_j,\qquad
 c_j=\lfloor2^{j+1}y+1/2\rfloor-2\lfloor2^j y+1/2\rfloor
         \in\{-1,0,1\}.
\]
Indeed \(r_j/D=2^jy-\lfloor2^jy+1/2\rfloor\). Put \(Q=2^{K+1}\) and divide \([-1/2,1/2)\) into \(Q\) equal half-open bins. Each of the floors for \(0\le j<K\) changes only at boundaries of these bins. Each signed unit lies in the interior of its bin: its reduced denominator is odd and greater than one. Thus its bin midpoint gives the exact entire list of carries by integer rational arithmetic. Negating that midpoint gives the midpoint of the reflected bin and changes the sign of every carry. There are no half-integer ties along a midpoint's first \(K\) steps.

A box is a bin index \(i\) and one residue \(a=r\bmod t\). The local contribution \(z_j=P_D^2 r_j\bmod t\) is recovered from this box by
\[
                   z_0=P_D^2a,\qquad z_{j+1}=2z_j-P_D^2D c_j\pmod t.          \tag{2}
\]
Under the **uniform box law**, \(z_0\) is uniform on \(\mathbb Z/t\) independently of the whole carry list. The coefficient \(P_D^2D\) is a unit modulo \(t\), and hence equals \(1\) or \(-1\) for these three moduli. The sign reflection just proved makes the resulting path law the same for either coefficient. Denote this common reference law by \(U\). Draw it using one uniform starting residue and one uniform bin midpoint in (2) with coefficient one. Sampling the carries separately would lose their dependence.

## Exact common mass and the residual

Put \(B=Qt\) and \(D'=D/p\). Every box has at least
\[
                   m_D=\max(0,\lfloor D/B\rfloor-\lceil D'/B\rceil)
\]
unit representatives. The signed integer interval for a bin has length \(D/Q\), so contains at least \(\lfloor D/B\rfloor\) integers in each class modulo \(t\). Multiples of \(p\) in that class, after division by \(p\), lie in the corresponding interval scaled to \(D'\) and in class \(p^{-1}a\bmod t\). Their count is at most \(\lceil D'/B\rceil\). The half-open interval conventions apply also to the integer zero in the subtracted counts.

Remove \(m_D\) copies from every box. Its total remaining weight over all boxes is \(s_D=\varphi(D)-Bm_D\), satisfying \(0\le s_D\le 2B\) by the floor and ceiling errors. The local law of (1) is exactly
\[
                      (1-\xi_D)U+\xi_D V_D,\qquad
              \xi_D=s_D/\varphi(D)\le\min(1,3B/D).
\]
Here \(V_D\) maps the nonnegative residual box weights through (2), and \(\varphi(D)\ge2D/3\). A zero residual never needs a draw.

When \(D\) is known and \(s_D>0\), draw a uniform integer rank from \(0\) through \(s_D-1\). For \(0\le i\le Q\) define
\[
 C_d(i)=\left\lceil d(-1/2+i/Q)\right\rceil-\lceil-d/2\rceil .
\]
The residual weight in bins of index less than \(i\) is \(C_D(i)-C_{D'}(i)-it m_D\). Bisect this cumulative count to obtain the bin containing the rank and its rank inside that bin. For each of the at most six classes count the integers in the bin with that residue by two floors or ceilings, subtract the corresponding count at \(D'\) with residue \(p^{-1}a\), and subtract \(m_D\). These counts locate the required class, including when some weights are zero or \(D'=1\). Formula (2), with \(P_D=b/D\) from the original modulus, now gives all \(K+1\) output coordinates in polynomial work in \(K+1,L\). There is no loop through the \(Q\) bins.

## Opening only the required prime ranges

The mixture description may be realized by independent flags, one for each prime base, selecting the residual law with probability \(\xi_D\). For every dyadic band \([X,2X)\), \(X=2,4,\ldots\) up to \(b\), activate the search with independent probability
\[
                               \eta_X=\min(1,3BL/X).
\]
A closed band selects no residuals. On an open band find every prime dividing \(b\) in this range and its full power. The desired probability of any selected component there is
\[
              w_X=1-\prod_{D=p^e\parallel b:\,X\le p<2X}(1-\xi_D)
                     \le\min\!\left(1,\sum_{X\le p<2X,\,p\mid b}3B/p\right)\le\eta_X .
\]
With probability \(w_X/\eta_X\) draw independent flags conditional on at least one. At \(w_X=0\) return the empty selection. Otherwise choose the first success in increasing prime order with weights \(\xi_i\prod_{j<i}(1-\xi_j)\), normalized by \(w_X\), then take the later flags independently. This gives the correct unconditional joint flag law on every band. Integer numerators and denominators of the products need at most polynomially many bits, since the product of the \(\varphi(D)\) denominators in a band is at most \(b\).

For each selected component sample its own \(V_D\). If \(q\) components were selected in total, add to those paths \(h-q\) independent draws of the common law \(U\), coordinatewise modulo \(t\). This reconstructs (1) by independence and CRT. The unselected prime names are immaterial. Their *count* can matter: for \(K\ge1\), the first carry of a uniform midpoint is zero with probability \(1/2\) and is each sign with probability \(1/4\). The first Fourier coefficient of the sum of \(k\) independent such carries is \(((1+\cos(2\pi/t))/2)^k\).

An open band can be searched by sieving or trial division through \(2X\) in \(O(X\operatorname{poly}(L))\) work. Since \(X\eta_X\le3BL\), the sum over bands gives the elementary cost. Alternatively the factorial method finds all prime divisors through \(2X\) in \(O(\sqrt X\operatorname{poly}(L))\) work. The expected sum of those charges is bounded by \(\operatorname{poly}(L)\sum_X\sqrt X\min(1,3BL/X)=O(\sqrt{BL}\operatorname{poly}(L))\), by splitting the geometric sums at \(3BL\). Full factorization through \(\sqrt b\) supplies a separate \(b^{1/4}\operatorname{poly}(L)\) bound, after which a single uniform unit gives the trajectory directly. Choose the smaller public cost bound. The work includes activated searches with empty selections. [Prime-range selection and the factorial search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## A single gate for balanced inputs

Suppose the least prime factor satisfies \(p_{\min}\ge c\sqrt b\) for a fixed known rational \(c>0\), as on balanced semiprimes. The probability of any exceptional component is now
\[
                 w=1-\prod_{D\parallel b}(1-\xi_D)
                     \le\min(1,3hB/(c\sqrt b)).
\]
Open one gate with rational probability \(\eta=\min(1,3hB/(c\lfloor\sqrt b\rfloor))\). On failure draw the sum of \(h\) reference paths. On opening, factor \(b\) completely by the factorial search through \(\sqrt b\), and thin by \(w/\eta\). When no exception is selected use the same reference law. Otherwise draw the flags conditional on at least one and sample their residuals by the preceding bisections. All work after factorization is polynomial in \(K+1,L\), including on the exceptional branch. This gives expected cost
\[
                     (1+B/b^{1/4})\operatorname{poly}_{c}(K+1,L),
\]
using \(h\le L\). In particular fixed \(t\) permits \(K\le(\log_2 b)/4+O(\log L)\) at polynomial expected cost. Coupling to the sum of \(h\) independent reference paths by sharing their draws on the no-exception event bounds the total variation distance by \(w=O_c(B/\sqrt b)\). Indeed \(h\ge3\) under this promise implies \((c\sqrt b)^3\le b\), leaving only bounded \(b\), and balanced semiprimes have \(h\le2\) directly.

For a fixed general \(t\) coprime to \(b\), the same constructions apply if supplied with the counts of whole powers \(D\) in each residue class modulo \(t\) up to sign. Indeed \(P_D^2D=b^2D^{-1}\bmod t\), so each such class determines a reference law using (2) and midpoint reflection. Subtract selected counts in each class and draw the remaining references with their respective coefficients. In each version the output is the residue trajectory at a hidden uniform unit, with its correlations intact. Conditional draws at a prescribed low require a different source.
