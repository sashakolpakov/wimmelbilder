# Common-carrier prime slates at arbitrary binary depth

The common-carrier construction extends to every binary integer \(T\ge0\), without a numerical \(T/A\) factor. Geometrically growing weights in one residue class permit exact binomial aggregation. The algorithm acquires an actual prime slate, its complete orientation count, every pair marginal, and exact uniform conditional samples in expected polynomial bit time. Its exponentially many possible tail masks carry only polynomially many raw two-torsion marks. No useful-factor probability or inherited discrete-logarithm predicate is asserted.

The input is the same odd \(A>1\) and optional norm-one representative of a probe \(h\) as in [Common-carrier prime slates with exact orientation laws](common-carrier-prime-slates-with-exact-orientation-laws.md). The restriction \(T<A\) is removed. The binary-core/geometric-tail direction arose in the paired discussion; the following construction and counting proof were developed independently in this audit. The published source supplies the actual favorable-class prime acquisition, not a hypothetical orientation oracle.

## 1. Statement and fixed class convention

Put \(n=A^2\), \(O_n=\mathbb Z+n\mathbb Zi\), and
\[
 G=\operatorname{Pic}(O_n)=T_n/\{\pm1\},\quad
 T_n=\{z\in(\mathbb Z[i]/n)^\times:z\bar z=1\},\quad
                         g=[1+iA].                           \tag{1}
\]
The representative in (1) is already a norm-one torus element. Its class has order \(A\), as does \(2g\).

For any written \(T\ge0\), construct \(m=O(\log(2+T))\) nonnegative weights with odd positive \(m\), total \(T\), and subset sums covering \([0,T]\). Acquire a carrier \(a\), and when requested a reported shift \(h'=h+\varepsilon a\), \(\varepsilon\in\{0,1\}\). The distinct split prime slots have oriented classes
\[
 a+w_1g,\ldots,a+w_mg,\quad -ma-Tg,
                     \quad h',-h'\ \text{if requested}.       \tag{2}
\]
Their product \(M\) is squarefree. The algorithm returns a baseline in \(O_n\) of norm \(M\), the exact number of feasible orientation words, all pair probabilities, and a procedure for exact uniform sampling from those words. A final fair sign then samples uniformly among the elements of \(O_n\) of norm \(M\).

All output and expected work are polynomial in
\(\log(2A)+\log(2+T)\) and the written probe length. The count is output in binary. A compact disjoint-fiber description is returned, rather than an explicit list of exponentially many words. No factorization of \(A\) is used.

## 2. A complete weight list with one residue-class tail

Choose the least \(b\) for which
\[
                  B=2^b-1\ge4A.
\]
Then \(4A\le B<8A\). If \(T<B\), use the published binary/remainder compiler and its \(T<8A\) extension. Each congruence has at most eight representatives in \([0,T]\), and each representative has at most four masks. This branch is already polynomial, includes \(T=0\), and needs no new aggregation.

Suppose now that \(T\ge B\). Begin with the \(b\) core weights
\[
                           1,2,\ldots,2^{b-1},              \tag{3}
\]
whose sum is \(B\); every \(y\in[0,B]\) has a unique core mask. Keep a running total \(S\), initially \(B\). At each step define
\[
                         w=1+A\lfloor S/A\rfloor.           \tag{4}
\]
If \(w\le T-S\), append \(w\) as a tail weight, replace \(S\) by \(S+w\), and repeat. Otherwise stop. Write the resulting tail weights as \(t_1,\ldots,t_q\). Every one is \(1\bmod A\).

If \(R=T-S>0\), append a single filler of weight \(R\). Finally, if the number of weights is even, append one zero filler. Thus there are \(f\le2\) fillers, with written weights \(F_1,\ldots,F_f\), and the final number \(m=b+q+f\) is positive and odd.

This algorithm has no scan of \(T/A\). While (4) is appended,
\[
 S-A+2\le w\le S+1,\qquad S+w\ge\tfrac74S,
                                                               \tag{5}
\]
because \(S\ge4A\). Hence \(q=O(\log(2+T))\), and each step is arithmetic on \(O(\log(2+T))\)-bit integers. At stopping, \(0\le R<w\le S+1\). Starting from the full core interval, adjoining a weight at most the previous sum plus one preserves complete interval coverage. The remainder has the same property; a zero filler preserves it. Consequently the weights have total \(T\) and cover every integer of \([0,T]\).

The exact sizes of the tail weights need not be binary powers. Their two relevant properties are the geometric growth that prices their construction and the common residue that permits the following aggregation.

## 3. Disjoint binomial fibers of the exact orientation law

Let a positive-slot mask have core value \(y\), core popcount \(u\), tail popcount \(t\), and filler bits \(z=(z_1,\ldots,z_f)\). Define
\[
 f_0(z)=\sum_{j=1}^f z_j,\qquad
 f_1(z)=\sum_{j=1}^f F_jz_j.
\]
Its total positive popcount and weight satisfy
\[
                  s=u+t+f_0(z),\qquad
                  x\equiv y+t+f_1(z)\pmod A.              \tag{6}
\]
Every actual mask automatically has \(0\le x\le T\); no large interval list is required.

Let \(c\) be the closing bit, and \(d,e\) the optional probe bits. The sum of the baseline classes (2) is zero. Therefore a word is feasible exactly when
\[
       2\{(s-mc)a+(x-cT)g+(d-e)h'\}=0\quad\text{in }G.       \tag{7}
\]
Without probes, omit their bits and term. For each
\[
 u\in\{0,\ldots,b\},\quad t\in\{0,\ldots,q\},\quad
 z\in\{0,1\}^f,\quad(c,d,e)\in\{0,1\}^3,                 \tag{8}
\]
compute \(s\) from (6), and put \(Y=(s-mc)a+(d-e)h'\). The published doubled-axis test decides whether \(2Y\in\langle g\rangle\): for a raw representative \(Y_{\rm raw}\), test
\(Y_{\rm raw}^2\equiv\pm1\bmod A\) with a **global** sign. If successful, normalize that sign and read
\[
                Y_{\rm raw}^2=1+iA\rho\pmod {A^2},
                              \qquad2Y=\rho g.              \tag{9}
\]
Norm one forces the real correction to vanish, so \(\rho\) is acquired by coefficient division. The sign-normalized representative is intended in (9).

Combining (6)--(9), the core value must satisfy
\[
              y\equiv cT-2^{-1}\rho-t-f_1(z)\pmod A.       \tag{10}
\]
There are at most nine representatives \(y\in[0,B]\), since \(B<8A\). List these by integer arithmetic, and keep those whose unique \(b\)-bit expansion has popcount \(u\).

Each retained tuple \((u,t,z,c,d,e,y)\) is a fiber. Its core, fillers, closing slot, and probes are fixed. Its tail can be **any** \(t\)-element subset of the \(q\) physical tail slots. All such subsets have the same class contribution and popcount, so every one is feasible. The exact fiber size is
\[
                               W_t=\binom qt.               \tag{11}
\]
Conversely, every feasible word determines a unique tuple in (8), a unique core value, and a tail subset of this size. Thus the fibers are disjoint and complete. Coincident target classes or weights do not identify physical slots.

There are at most \(288(b+1)(q+1)\) fibers with probes; fewer without them. Their binary weights have at most \(q+1\) bits. The empty and full words lie in the list, since the baseline total is zero. Consequently
\[
                         Z=\sum_{\text{retained fibers}}W_t>0
                                                               \tag{12}
\]
is the exact orientation count. It has at most \(m+4\) bits. This is an acquired count, not a normalized moment with an unknown denominator.

## 4. Pair probabilities and exact samples

For a fiber of tail popcount \(t\), every nontail bit is fixed. Put \(\binom ab=0\) when \(b<0\) or \(b>a\), using the following expressions only when the named tail slots exist.

For two nontail positions, the number of disagreements in the fiber is \(W_t\) if their bits differ and zero otherwise. For one tail position and a fixed bit \(v\), it is
\[
 \begin{cases}
   \binom{q-1}{t-1},&v=0,\\
   \binom{q-1}{t},&v=1.
 \end{cases}                                                 \tag{13}
\]
For two distinct tail positions, it is
\[
                              2\binom{q-2}{t-1}.             \tag{14}
\]
The latter is used only for \(q\ge2\); the former only for \(q\ge1\). Summing these integer counts across all fibers and dividing by (12) gives every exact pair disagreement probability. Agreement is its complement. These formulas also handle \(t=0,q\), zero fillers, and all physical multiplicities.

For a full sample, choose an integer uniformly from \(\{0,\ldots,Z-1\}\). Cumulative fiber weights select a fiber and a uniform rank in its \(\binom qt\) tail subsets. Standard binomial unranking then acquires the physical tail bits: at each position, compare the rank with the number of subsets having first bit zero, and continue in the appropriate branch. This takes polynomial work in \(q\), with \(O(q)\)-bit binomial coefficients. Appending the fixed bits produces an exact uniform feasible word. No rejection proportional to \(Z\), \(T\), or \(T/A\) occurs.

The case \(q=0\) is valid: the only tail group has \(t=0\) and weight one. A missing remainder filler and the optional zero parity filler require no separate probability convention. The short branch \(T<B\) instead uses the explicit polynomial list already described in Section 2.

## 5. Actual prime acquisition and bit cost

All positive targets in (2) remain \(a+w_i g\), with odd \(m\); large weights can be reduced modulo \(A\) before class arithmetic. The existing common-carrier prime theorem therefore applies without modification. To recall the key scope: the carrier is sampled uniformly in the explicit Gaussian residue quotient. Every nontrivial exceptional real ring-class character is trivial on \(g\), whose order is odd. On the event \(\chi(a)=-1\), of probability one half, all positive targets and the closing target are favorable. Exactly one of the shifts \(h,h+a\) makes both opposite probe targets favorable. Capped prime requests and outer restarts acquire a complete slate in a constant expected number of attempts; no exceptional-character classification is required.

The annulus and caps in that theorem depend on the number of slots through \(\log(m+5)\). Distinct-prime exclusions cost only \(O(m+1)\) raw points per attempt. Here \(m=O(\log(2+T))\), so the written primes, their squarefree product, and the baseline Gaussian element all have polynomial size in the input. Computing (8)--(14), all pair totals, and each requested sample also takes polynomial bit work. A binomial table and the count (12) use binary integers of \(O(m)\) bits, despite potentially exponential numerical count.

For every completed slate separately, unique Gaussian factorization and the two eligible unit associates give the exact conditional norm law, just as in the cited prime source. The carrier and prime law may be biased by capped acquisition; no uniformity of that outer law is used here. Correctness has zero error. If the written data have size at most \(\exp(O(Q_N))\), polynomial dependence on that size stays within \(\exp(O(Q_N))\). The result alone supplies no useful-factor event for the original input.

## 6. What aggregation does to mixed-sign information

For every retained fiber, the raw residue
\[
 \Gamma=a_{\rm raw}^{\,s-mc}(h'_{\rm raw})^{d-e}
                         (1+iA)^{x-cT}\pmod {A^2}            \tag{15}
\]
is already determined before prime acquisition. Indeed \(s\) is fixed within the fiber and the axis power depends only on \(x\bmod A\), which is fixed by (6). Thus **all** \(\binom qt\) tail words in the fiber have exactly the same \(\Gamma\), not merely the same class.

Feasibility gives \(\Gamma^2=(-1)^\eta\) globally for some bit \(\eta\). Dividing by \(i^\eta\) yields a scalar residue \(r\) with \(r^2=1\bmod A^2\). A mixed local sign supplies a proper \(\gcd(A,r-1)\), which can be tested for every fiber before acquiring any primes. Prime generators realizing the stated classes alter the raw ratios only by global signs. They therefore add no further hidden local two-torsion signatures to this readout.

There is an even smaller candidate list. For fixed \(j=s-mc\in[-m,m]\) and \(v=d-e\in\{-1,0,1\}\), the doubled-axis test fixes \(\rho(j,v)\), and every feasible fiber with those coordinates has
\[
 \Gamma=a_{\rm raw}^{\,j}(h'_{\rm raw})^v
                 (1+iA)^{-\rho(j,v)/2}\pmod {A^2},         \tag{16}
\]
where division by two is modulo \(A\). Thus at most \(3(2m+1)\) raw marks need be considered before the fiber feasibility filters. No binomial coefficient enters (16).

The aggregation preserves the exact multiplicity and sampling probability of each such mark, so it could change the description and efficient sampling of a law with very many words. It does not turn those multiplicities into additional available marks. Increasing \(T\) can change the slate and extend the coefficient range \(|s-mc|\le m=O(\log(2+T))\); this note does **not** identify that new finite mark set with the one at a smaller depth. The substantive bound is that its whole two-torsion readout still has only polynomially many explicitly computable candidates, namely the fibers above. No positive probability of a mixed candidate, and no implication from this constructed law to an original interval-DLOG law, is supplied.
