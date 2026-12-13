## Exact samples from the projection of an arithmetic interval

Assume \(n=pq\) with distinct odd primes. The input is \(n\) together with an interval \(I=\{a+vt\bmod n:0\le t<H\}\), where \(v\) is a unit and \(0<H<n\). We give a classical sampler for
\[
 \Pr(X=x)=\frac{|F(x)|^2}{n\|F\|_2^2},\qquad F=\Pi{\bf1}_I,
 \qquad \|F\|_2^2=n^{-1}\sum_x|F(x)|^2 .
\]
It takes expected \(\operatorname{poly}(\log n)\) bit operations, for a binary \(H\) of any size. The vector \(nF\) is an integer divisor relation. Affine unit changes permute the rows and columns, and complementing the interval negates \(F\). Work first in the index coordinate with \(I=[0,H)\), replacing it by its complement and translating when necessary to have \(H\le n/2\). Return to the original coordinate after drawing a site. At \(H=0,n\) the projection is zero and a squared-amplitude law is undefined.

Let \(A_p\) average a function over the \(q\) sites in a fixed residue class modulo \(p\), and define \(A_q\) conversely. Put \(\alpha=H/n\), \(S={\bf1}_I-\alpha\), \(V=\alpha(1-\alpha)\). Then \(F={\bf1}_I-A_p{\bf1}_I-A_q{\bf1}_I+\alpha\), and \(\|F\|_2^2\le V\). Each row count is either \(\lfloor H/p\rfloor\) or \(\lceil H/p\rceil\). Hence \(|F(x)-S(x)|\le1/p+1/q\) at every site. If \(r=H\bmod p,\ s=H\bmod q\), summing the squares of the two row-count levels in each component gives
\[
 E=\|F\|_2^2=V-\frac{r(p-r)+s(q-s)}{n^2}.
\]
In particular \(E\ge\alpha/5\). For \(H\le n/4\) the subtracted term is at most \(\alpha(1/p+1/q)\le8\alpha/15\). For \(n/4\le H\le n/2\), use \(V\ge3/16\) and subtract at most \((p^{-2}+q^{-2})/4\le(3^{-2}+5^{-2})/4\).

**The public draw.** Sample \(x\) from \(Q(x)=S(x)^2/(nV)\): with probability \(1-\alpha\) draw uniformly inside \(I\), and otherwise draw uniformly outside. Retain this \(x\) and one independent uniform binary ticket \(U\) throughout the following stages. At radii \(R=2,4,8,\ldots\), trial-divide through \(R\), testing each new integer once. If no divisor is found, define
\[
 L_R(x)=\frac{(|S(x)|-2/R)_+^2}{nV}.
\]
Return \(x\) if \(UQ(x)\le L_R(x)\); otherwise advance. Each \(L_R\) is pointwise bounded by both \(Q\) and the target law \(P(x)=F(x)^2/(nE)\), and increases with the cleared radius. The unconditional mass already delivered at each cleared radius is exactly \(L_R\). On a delivered site \(|S(x)|>2/R\) except on a ticket event of probability zero, so the true sign of \(F(x)\) can be supplied too. Undo the sign if the interval was complemented.

The chance \(\rho_R\) of continuing after a cleared stage satisfies
\[
 \rho_R=1-\sum_xL_R(x)
 \le \frac{4}{RV}\mathbb E_{\mathrm{unif}}|S(x)|=\frac8R .
\]
This uses \(\mathbb E|S|=2V\); the estimate also covers intervals of length one. There are \(O(\log n)\) possible stages, and the next stage costs \(O(R)\) divisions of \(O(\log n)\)-bit integers. Thus their total expected cost is polynomial in \(\log n\). To compare a reused uniform ticket with the rational threshold \(L_R(x)/Q(x)\), refine binary prefixes and compare by integer cross-multiplication. For each fixed site and cutoff the probability of needing more than \(b\) bits is at most \(2^{1-b}\). Summing over all cutoffs bounds the unconditional bit cost even though the cutoffs use the same ticket. A dyadic threshold and the cases zero and one are handled directly.

**The correction when a divisor is found.** The first divisor gives \(p,q\). The last cleared cutoff \(R_0\) is determined by \(n\); write \(L=L_{R_0}\), or \(L=0\) if no cutoff cleared. Conditional on this branch, sample the residual probability proportional to \(P-L\). The preliminary draw and ticket are discarded here. It would give an incorrect mass in general simply to take a fresh unconditional draw from \(P\).

With known components, put \(f={\bf1}_I\). One proposal uses the envelope
\[
 F(x)^2\le4\{f(x)^2+(A_pf(x))^2+(A_qf(x))^2+\alpha^2\}.
\]
Its uniform mean is at most \(16\alpha\) by contraction of each averaging operator. Choose among the four positive terms in proportion to their known masses. The indicator and constant give uniform sites on the interval and circle. For the \(A_p\) term, choose a row with weight equal to its squared count, then choose a uniform member of that row. The two groups of row counts are consecutive in the index coordinate; their sizes are \(r,p-r\). The column term is identical with the primes exchanged. All weights are rational and have polynomial bit length. Rejection using \(F^2\) yields \(P\) with probability at least \(E/(16\alpha)\ge1/80\) per proposal. Reject a draw from \(P\) with probability \(L(x)/P(x)\) and otherwise return it. Equivalently, combine the two tests into one rational comparison. This second acceptance probability averages to \(\rho=1-\sum_xL(x)\). Its expected \(1/\rho\) cost is paid by the probability \(\rho\) of entering this branch. The returned site has law \(P\) on the whole experiment. The true amplitude sign is also directly computable here. None of the comparisons requires a numerical tolerance.

**Precision of a prescribed projector value.** One can encode the prime bits in centered step vectors that vanish at the requested site. For \(b\ge1\) define \(\beta_b(t)=\lfloor t/2^b\rfloor-2\lfloor t/2^{b+1}\rfloor\), \(h=\lfloor n/2^{b+1}\rfloor\), and \(k=\lfloor n/2^b\rfloor\). In canonical coordinates take
\[
 g_b=2{\bf1}_{[1,h]}-{\bf1}_{[1,k]}+\beta_b(n){\bf1}_{\{n-1\}} .
\]
Intervals here are inclusive, with an empty interval if its upper endpoint is zero. One has \(|g_b|\le1,\ g_b(0)=0\), and \(\sum g_b=0\). Among the multiples of \(p\) its sum is \(2\lfloor q/2^{b+1}\rfloor-\lfloor q/2^b\rfloor=-\beta_b(q)\); the correcting site \(n-1\) is a unit. Consequently
\[
 n(\Pi g_b)(0)=p\beta_b(q)+q\beta_b(p).
\]
At a bit where the primes differ this gives a prime. Since both are odd, some such bit is nonleast. With additive error strictly below \(1/(2n)\), rounding and testing the \(O(\log n)\) predetermined answers factors \(n\). The exact sampler above returns a site; this high-precision value is a different observable.

**Finite checks.** A registered standard-library implementation on \(n=15,35,77,143,323\) checked every proper interval length. For 588 lengths it compared all 131,564 projected sites with direct native row averages, checked 491,236 cutoff-site minorization inequalities, and checked the exact residual identity on every site. All 29 centered dyadic readings matched the bit formula. Across small and larger \(n=1009\cdot1013\) fixtures the operational sampler made 1,328 fixed-seed draws, of which 839 used the positive residual. On the larger fixture 127 of 128 draws cleared without discovering a divisor. The longest observed residual took 1,368 envelope proposals. These operational counts describe the registered streams; the preceding mass identity proves exactness of the law.
