# Verified search with overlapping dyadic totient windows

Fix an integer \(n\ge3\), put \(L=\lceil\log_2(2n)\rceil\), and write \(B=\varphi(n)\). At level \(1\le j\le L\) a call returns the full label
\[
       Y=B+G_1-G_2\pmod {2^j},\qquad
       \Pr(G_i=s)=(1-\rho)\rho^s\quad(s\ge0),\qquad \rho=1-2^{-j}.
\]
The two geometric variables are independent and fresh conditional on all past calls. The receiver can choose levels, stop, or postprocess each label using its prior transcript and ordinary random bits. The arithmetic supplier and the nonvanishing first harmonic of this label are given in the [mixed-clock cost comparison](unconditional-costs-for-critical-mixed-clock-residues.md#two-phase-comparisons). Here a public simulator guesses bits of one word across the entire run and needs only the probability of producing a verified answer. A related search comparison for one shared Bernoulli parameter uses a universal coin rule. [Verified search with fresh critical Menon queries](verified-search-with-fresh-critical-menon-queries.md)

Number bits of an \(L\)-bit nonnegative word from \(0\) (least significant) to \(L-1\), allowing leading zeros. For a positive integer \(w\), define
\[
 I_w(j)=\{\max(0,j-w),\ldots,j-1\},\qquad
 U_w(z)=\bigcup_{i=1}^{\tau(z)} I_w(j_i)
\]
on a stopped transcript \(z\) with \(\tau(z)\) calls. Repetitions and overlaps are counted once. The empty union has size zero.

**Search comparison.** Fix a call cap \(T\ge1\) and \(0<\alpha\le1\). Take
\[
           w=\min\{L,\ \lceil\tfrac12\log_2(T\log(2/\alpha))\rceil+3\},
\]
where the unmarked logarithm is natural. Suppose that with true labels the probability of a verified answer by the cap, on a transcript satisfying \(|U_w|\le u\), is at least \(\alpha\). A public trial has success probability at least \(c\alpha 2^{-u}\) for an absolute \(c>0\). The simulator needs neither \(u\) nor the successful addresses. With a written receiver-work cap \(S\), counting its own operations and unit-cost calls, an independent-restart algorithm has expected work
\[
                  O\!\left(2^u\alpha^{-1}(S+T\operatorname{poly}(L))\right)
\]
when the same true event meets both caps. Polylogarithmic counter costs can be included in \(S\). The result also applies to several output labels obtained by a public randomized function of each fresh \(Y\), by retaining the full labels on the proof tape.

## Matching a stopped path

For \(m=2^j\) let \(K_m(s)\) denote the noise mass at residue \(s\). It is the periodization of a positive constant times \(\rho^{|s|}\) on the integers. Translating a residue one step changes every summand by a factor between \(\rho\) and \(1/\rho\), also across the circular boundary by reindexing the sum. Consequently for circular distance \(d_m\),
\[
       |\log K_m(s)-\log K_m(t)|
          \le -\log(1-1/m)\,d_m(s,t)\le 2d_m(s,t)/m .
\]
For any centre \(b\), define its truncated centre by
\[
 c_j(b)=2^{\max(0,j-w)}
      \left\lfloor\frac{[b]_{2^j}}{2^{\max(0,j-w)}}\right\rfloor,
       \qquad [b]_m\in\{0,\ldots,m-1\}.
\]
If \(j\le w\) the centre is exact. Otherwise \(0\le [b]_m-c_j(b)<m2^{-w}\).

The public trial chooses one uniform \(L\)-bit word \(b'\) and uses centre \(c_j(b')\) at every requested level. Each label takes expected \(\operatorname{poly}(L)\) bit work even at the largest binary modulus. For example propose a uniform residue and thin by the bounded wrapped mass \(mK_m/C\), evaluating the powers to the precision demanded by a uniform threshold. The proposal and exact acceptance calculation are in the [geometric label construction](unconditional-costs-for-critical-mixed-clock-residues.md#two-phase-comparisons). The hidden word is shared, and noise and proposal tapes are renewed at each call.

Write \(P\) for the genuine transcript law, \(P_0\) for that with centre \(c_j(B)\), and \(Q\) for the public law. Fix the receiver's other random tape. On a terminal path \(z\), every master word agreeing with \(B\) on \(U_w(z)\) gives the *same* conditional label probabilities as \(P_0\) all the way down that path. Exactly a \(2^{-|U_w(z)|}\) fraction of master words agree, including when later levels are functions of earlier labels. Therefore
\[
                     Q(z)\ge 2^{-|U_w(z)|}P_0(z).
\]
Terminal paths are disjoint. The inequality can be summed, then integrated over all fixed tapes. In particular there is no charge for specifying which of the possible address sets occurred. Using a truncated centre on the public side is what makes the equality on each matched path exact.

## Accuracy after adaptive choices

Under \(P\), at call \(i\) let \(Z_i\) be the logarithm of the genuine conditional label probability divided by its \(P_0\) probability at the reached level. Set \(Z_i=0\) after stopping. If \(w=L\) these increments all vanish. Otherwise put \(a=2^{1-w}\). Conditional on the entire past (and the receiver's tape), \(|Z_i|\le a\) and \(\mathbb E_P[e^{-Z_i}\mid\text{past}]=1\). Taylor's formula gives
\[
       0\le \mathbb E_P[Z_i\mid\text{past}]\le e^a a^2/2.
\]
The lower bound follows from Jensen's inequality. The centered increments form a martingale difference sequence and have absolute value at most \(2a\). Thus, outside an event of \(P\)-probability at most \(\alpha/2\), the stopped log likelihood ratio is at most
\[
   D_T= T e^a a^2/2 + 2a\sqrt{2T\log(2/\alpha)}.
\]
This is the bounded-increment martingale inequality with zero padding to \(T\); it holds uniformly in the receiver's tape. Our choice of \(w\) gives an absolute bound on \(D_T\). Set \(D_T=0\) in the exact case. On the true event of probability at least \(\alpha\), discard the exceptional part. The remaining paths have total \(P_0\)-mass at least \(e^{-D_T}\alpha/2\). The matching bound proves the stated public success estimate.

A pathwise alternative uses the *untruncated* public centre \([b']_{2^j}\). If it matches the window bits of \(B\), the two residues in that call lie in the same interval of length \(m2^{-w}\), or agree exactly when \(j\le w\). On stopped paths of length at most \(T\), public mass is at least \(2^{-|U_w|}e^{-2T2^{-w}}\) times genuine mass. This version needs \(w=\lceil\log_2 T\rceil+O(1)\) for a constant likelihood factor. It can also handle an unbounded finite stopping time *pathwise* by using width \(w_i=\lceil2\log_2(i+1)\rceil+2\) at call \(i\) for the matching test. Then \(\sum_i 2^{1-w_i}<1\); the price counts positions in the resulting terminal union. Runtime still requires a budget or a tail bound.

## Work and coverage

On every restart reset the master word, receiver and noise tapes. Keep the two caps even on guessed words that cause unusual behaviour. Public simulation of a reached call has uniformly bounded expected work conditional on its history, so summing over at most \(T\) calls gives the per-trial cost regardless of any dependence on success. Verify every proposed divisor by integer division before returning it. If the receiver has genuine mean work \(C\) including unit-cost calls and a qualifying true event of probability \(\alpha_0\), taking a joint work and call cap \(\lceil 2C/\alpha_0\rceil\) loses at most \(\alpha_0/2\) by Markov's inequality. The coverage condition is assessed at the width used for that capped trial.

For example, if the levels on every qualifying path lie in integer intervals \([a_i,b_i]\subseteq[1,L]\), then \(|U_w|\le\sum_i(b_i-a_i+w)\), also capped by \(L\); overlaps can improve it. At constant true success and polynomial true work, a covered union of \(O(\log L)\) bits gives polynomial expected public work. More generally \(u+\log(1/\alpha)+\log(S+T)=O((\log n)^{1/4}(\log\log n)^{3/4})\) gives the corresponding quarter-scale bound. A sweep of all dyadic levels covers all \(L\) positions. The comparison prices the successful receiver's coverage and does not on its own give a sparse-level factor receiver.
