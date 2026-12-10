# A full modular residue followed by an interval containing the second residue

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\beta=n/(L+1)\le B\). In a first-minimum record on \(n\) independent positive geometric waits of mean \(B\), choose a reported minimum next to a survivor by a rule using only the layer. Return a null record if all sites tie. Subtracting the known raw minimum offsets from the centered survivor and two-site interval gives respectively \(X=G-B\) and \(X-B\), with \(G\) a fresh positive geometric wait of mean \(B\). The following source may return the actual minimum layer as well. [The pair of physical intervals](two-modulus-minimum-intervals-and-totient-recovery.md#what-the-two-readings-measure)

Given written coprime \(a,b\ge2\), **first return the entire \(u=[X]_a\). After seeing \(u\), the caller can choose a partition of \(\mathbb Z/b\) into \(K\) cyclic intervals, and receive the cell containing \(e(X-B)\) for a public unit \(e\bmod b\).** In particular offsets may be chosen using \(u\), the layer, and \(e\). For a fresh uniform unit slope, with \(F(n)\) the expected cost of verified complete factorization, the expected bit work is
\[
       \operatorname{poly}(K,L,\log(2ab))\,
              [1+\min(1,a/\beta)F(n)].                                  \tag{1}
\]
Thus at \(a\le\sqrt n\) even elementary trial division gives polynomial expected cost for every binary \(b\). Complete factorization in \(O(n^{1/4}\operatorname{poly}(L))\) extends this to \(a\le n^{3/4}\). For prescribed slopes a separate bound includes a fixed family with \(e=1\), both moduli of order \(\sqrt n\), and \(ab\asymp n\). If a partition is chosen after \(u\) or \(e\), use a declared cap on its size in these invoices.

## Conditional distribution of the survivor

Draw an exact centered geometric \(X\), return its least nonnegative residue \(u\), and discard the other information about this draw. The centered geometric sampler works in expected polynomial bit time without supplied factors. Conditional on \(u\), the first possible positive wait is \(G_0=1+[u+B-1]_a=u+B-aq_u\), where \(q_u=\lfloor(u+B-1)/a\rfloor\). Writing \(\rho=1-1/B\), the memoryless ratio of successive masses in this class is \(\rho^a\), so
\[
 X-B=u-B-aq_u+aT,\qquad
       \Pr(T=k\mid u)=(1-\rho^a)(\rho^a)^k,\quad k\ge0.                \tag{2}
\]
The conditional law of \(T\) is the same at every \(u\). A fresh draw from (2) following the first marginal gives the joint law of one physical survivor. Conditioning uses only the public layer and residue; it does not use the private branches or the discarded quotient of the first sampler. With the factors known, one implementation takes \(T=\lfloor(G''-1)/a\rfloor\) for an independent known-parameter positive geometric \(G''\). [Exact centered geometric sampler](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint)

For \(e_b(x)=\exp(2\pi i x/b)\) and a centered Fourier index \(\ell\), put \(r=ae\ell\bmod b\), using the positive representative at an even Nyquist endpoint. Equation (2) gives the full conditional characteristic
\[
 \Psi(\ell\mid u)=e_b\!\left(\ell e(u-B-aq_u)\right)
                \frac{1-\rho^a}{1-\rho^a e_b(r)}.                      \tag{3}
\]
For \(\ell\ne0\), also \(r\ne0\) by coprimality. When \(a\le B\), \(\rho^a\ge(1-1/B)^B\ge1/4\) and \(1-\rho^a\le a/B\). The squared denominator is \((1-\rho^a)^2+4\rho^a\sin^2(\pi r/b)\). Consequently for all \(a\)
\[
     |\Psi(\ell\mid u)|\le\gamma_r
          =\min\left(1,\frac{ab}{\beta |r|_b}\right),                 \tag{4}
\]
since at \(a>B\) the right side is one. This bound is independent of the revealed residue, including a residue of very small prior probability.

## Counting the correction and returning the cell

For the normalized Fourier coefficient \(H_j(\ell)=b^{-1}\sum_{x\in I_j}e_b(-\ell x)\) of a partition interval, geometric summation gives \(|H_j(\ell)|\le1/(2|\ell|_b)\) off zero. Use the weights \(w(0)=1,\ w(\ell)=2^{-\lfloor\log_2|\ell|_b\rfloor}\) elsewhere. Put \(D=\sum_\ell w(\ell)=O(1+\log b)\), \(P(\ell)=w(\ell)/D\), and let \(\widehat\gamma_r\) replace \(|r|_b\) in (4) by \(2^{\lfloor\log_2|r|_b\rfloor}\), giving a cap between \(\gamma_r\) and \(2\gamma_r\). Define
\[
           \Gamma=\sum_{\ell\ne0}P(\ell)\widehat\gamma_r,\qquad
           \alpha=D\Gamma.
\]
These are public rationals. To compute \(\Gamma\) exactly, split \(\ell,r\) into their signed dyadic ranges truncated to the centered representative sets, omitting zero. For an index band \(I\) and residue band \([v,w]\), both inclusive, its number of pairs is
\[
       \sum_{\ell\in I}
       \left(\left\lfloor\frac{ae\ell-v}{b}\right\rfloor
           -\left\lfloor\frac{ae\ell-w-1}{b}\right\rfloor\right).
\]
Indeed each admitted \(\ell\) has a unique integer \(k\) making \(ae\ell-bk\in[v,w]\). The Euclidean floor-sum algorithm evaluates the displayed count with signed endpoints in polynomial bit work. Each of the \(O((1+\log b)^2)\) band pairs has constant weight. Summing the weighted counts gives \(\Gamma\), and choosing a band pair with probability proportional to its weighted count, then unranking by prefix counts on \(\ell\), draws an index with law \(P(\ell)\widehat\gamma_r/\Gamma\) when \(\Gamma>0\). The computation uses the binary length of the moduli and has no search over \(u\) or \(q_u\). [Euclidean floor sums for modular intervals](two-unit-strides-of-a-nonzero-product-of-uniform-residues.md#exact-cell-selection-and-completion)

For such an index, once \(B\) is known the score
\[
         S_j=\frac{\Gamma\,\Re(H_j(\ell)\Psi(\ell\mid u))}
                        {P(\ell)\widehat\gamma_r}
\]
has absolute value at most \(\alpha\) and expectation \(p_j-v_j\), where \(p_j\) is the actual conditional probability of cell \(I_j\) and \(v_j=|I_j|/b\). The zero mode is already included in \(v_j\). The denominator in (3) has magnitude at least \(1-\rho^a\ge1/B\). The rational factors including \(\alpha\) have polynomial bit length from their band representation. Thus named scores, also after division by \(\alpha>0\), admit guarded comparisons in polynomial expected bit work using one uniform tape. The integer \(q_u\) is evaluated using the known \(B\) on this branch.

For clarity, the small-cell procedure keeps masses \((v_j-2\alpha)_+\) on their public cells and opens a factorization gate with the remaining mass \(\Theta\le2K\alpha\) when \(0<\alpha<1/8\). On opening, propose a uniformly random cell until accepted. A cell with \(v_j\ge2\alpha\) is accepted using the coin of conditional bias \((2\alpha+S_j)/(4\alpha)\). For a smaller cell, the linear factory for multiplier \(1/(4\alpha)\) applied to actual known-parameter indicators from (2) gives acceptance \(p_j/(4\alpha)\le3/4\). Thus the accepted mass is proportional to \(p_j-(v_j-2\alpha)_+\). Each attempt succeeds with probability \(\Theta/(4K\alpha)\); its \(O(1+1/\alpha)\) expected score or indicator cost is paid on averaging by the opening mass \(\Theta\). If \(\alpha=0\), draw from \(v\). If \(\alpha\ge1/8\), factor and sample (2) directly. Including all auxiliary bit operations, the result at any prescribed \(u,e\) has additional expected cost
\[
  \operatorname{poly}(K,L,\log(2ab))
    +\min(1,8KD\Gamma)F(n).                                            \tag{5}
\]
This uses the fixed-gap linear factory even when the selected cell is a singleton. The mean cost of obtaining the first residue precedes (5) and is averaged over that residue. [Finite partition residual sampler and bit cost](finite-partition-labels-on-two-modular-intervals.md#drawing-the-residual-on-small-cells)

## Random and prescribed slopes

One can draw \(e\) uniformly conditional on each reported \(u\), using gcd rejection. For each fixed \(\ell\ne0\), put \(g=\gcd(\ell,b)\), \(b'=b/g\). Then \(r/g\) is a uniform unit modulo \(b'\). Summing (4) over the reduced units gives
\[
      \mathbb E_e\gamma_r
       \le \frac{ab'}{\beta\varphi(b')}
                  \sum_{j\in(\mathbb Z/b')^\times}\frac1{|j|_{b'}}
       \le \frac{2a}{\beta}(1+\log b)(1+\log_2 b).
\]
This estimate also holds at imprimitive frequencies. Since \(\widehat\gamma_r\le2\gamma_r\), averaging (5) proves (1) uniformly in the selected cut locations. For a slope or modulus selected as a function of \(u\), (5) always applies with the resulting parameters. The uniform-slope guarantee applies before drawing that fresh slope. Arbitrary later choices among a bank of cuts compiled after \(u\) can be answered from its occupied refined cell.

For a public test at a prescribed slope let \(\Delta\) be the shortest nonzero max-norm in the two-dimensional integer lattice \(r'\equiv ae\ell\pmod b\). If \(|r|_b\ge\Delta/2\), then \(\gamma_r\le2ab/(\beta\Delta)\). If \(0<|r|_b<\Delta/2\), the corresponding centered \(\ell\) has magnitude at least \(\Delta\) and \(P(\ell)\le2/\Delta\). As residues and indices correspond bijectively, summing \(1/|r|_b\) in the latter range gives
\[
             \Gamma=O\left(\min\left(1,\frac{ab(1+\log b)}
                                             {\beta\Delta}\right)\right).
\]
For an explicit unscaled choice, take \(H=\lfloor n^{1/4}\rfloor,\ a=H^2+1,\ b=a+H,\ e=1\). We have \(\gcd(a,b)=1\), \(ab\asymp n\), and \(a\equiv-H\bmod b\). For \(0<|\ell|<H/8\), the ordinary integer \(-H\ell\) has magnitude at least \(H\) and less than \(b/2\). For \(\ell=0\), a nonzero lattice ordinate has magnitude at least \(b\). Hence \(\Delta\ge H/8\), and the verified \(O(n^{1/4}\operatorname{poly}(L))\) factorization bound pays the gate in (5), for every \(u\). The attainable outputs here include the full first residue and the cell of any written second partition of polynomial size, chosen after seeing that residue. Binary search by unrestricted new cuts after observing the second label would instead reveal the entire second residue; that further interactive contract is outside the stated sampler. [Verified block-product factorization bound](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches) · [Two partial observations at prescribed slopes](critical-product-rectangle-bits-at-two-modular-intervals.md#a-test-for-prescribed-slopes-and-an-unscaled-family)

## A prescribed first residue and a limited menu of second slopes

If \(u\in[0,a)\) is supplied in advance, start directly at (2). This produces the true conditional second label for that particular \(u\), with the same bound (5), even if the first-residue event is extremely rare. One may also draw a slope from an efficiently sampled distribution specified after observing \(u\). Suppose its maximum conditional atom is at most \(1/W\). Charge the cost of generating that slope separately. For any fixed \(u\), this law on units is dominated by \(\varphi(b)/W\) times uniform on units. Applying this comparison to \(\Gamma\) in (5) gives the conditional expected bit bound
\[
    \operatorname{poly}(K,L,\log(2ab))
           \left[1+\min\left(1,\frac{ab}{\beta W}\right)F(n)\right].
\]
Here \(W\) can be the number of distinct choices in a uniform written menu. Their selection may depend on \(u\), but it must be independent of the remaining \(T\) given \(u\).

For example, draw uniformly among unit slopes in a cyclic interval of \(w\le b\) consecutive residues containing \(e_0=a^{-1}\bmod b\). For prime-power \(b\), at least \(w/3\) of those residues are units: for \(w\ge2\) at least \(\lfloor w/2\rfloor\) survive, and for \(w=1\) the named center survives. Ordinary gcd rejection thus has constant mean cost, and the displayed bound applies with \(W\ge w/3\). For composite \(b\) the same comparison uses the actual number of unit choices. A simple sufficient large-width guarantee is \(w\ge\exp(C_0\log^2(2+\log b))\). To see it, let \(l=\lceil\log_2(2b)\rceil\); there are at most \(l\) distinct prime divisors and their reciprocal sum is at most \(\log(1+l)\). Truncate inclusion–exclusion for coprimality after an odd \(k=O(\log(2+l))\) chosen sufficiently large. Compared with the corresponding independent prime events, the truncation changes by at most \((1+l)^{k+1}/w\), since each subset divisibility frequency has error at most \(1/w\). The lower Bonferroni sum for the independent events is at least \(\varphi(b)/b-(\log(1+l))^{k+1}/(k+1)!\). For large enough absolute constants, these two errors total at most \(1/[2(1+l)]\). Thus the interval contains at least \(w/[2(1+l)]\) units, paying gcd rejection and the same width bound up to factors polynomial in \(l\). This estimate uses the primes only in its proof.

There is a corresponding signal at the aligned slope. Take a fixed neighborhood of width \(w\) containing \(e_0\), choose uniformly among its unit slopes independently of \(u\), and give the receiver that slope. On \(e=e_0\) use an independent public shift \(z\bmod b\) and return \(h_b(e_0(X-B)+z)\) for \(h_b={\bf1}_{[0,\lfloor b/2\rfloor)}\) on the residue grid. Multiply this bit by \(e_a(hu)e_b(-z)\), where \(bh+ae_0\equiv1\pmod{ab}\) and \(e_a(y)=\exp(2\pi i y/a)\). Averaging the shift and the actual first residue gives \(H_b(1)e_b(-e_0B)\mathbb E e_{ab}(X)\), with \(|H_b(1)|\ge1/\pi\). For \(ab\asymp n\) this has magnitude bounded below by a constant. The comparison law retaining the true \(u\) and using an independent uniform second residue has mean zero for the same score. Since \(e_0\) occurs with probability at least \(1/w\), the joint laws with public slope differ by \(\Omega(1/w)\) in total variation, and filtering to \(e_0\) costs at most \(w\) usable records in expectation per retained record. This gives the aligned observation from fresh records when the longer menu is imposed. The prescribed-\(u\) sampler and the restricted-slope comparison arose in discussion with the full-residue and interval-partition authors. [Aligned half-interval coefficient](critical-product-rectangle-bits-at-two-modular-intervals.md#a-test-for-prescribed-slopes-and-an-unscaled-family)
