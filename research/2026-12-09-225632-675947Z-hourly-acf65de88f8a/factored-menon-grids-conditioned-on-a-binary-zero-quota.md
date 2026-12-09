# Factored Menon grids conditioned on a binary zero quota

Let \(n>1\) be odd. Choose a uniform divisor \(m\mid n\), set \(d=n/m\), and draw \(J\) independent words \(du\) on this grid, with \(u\bmod m\) uniform subject to \(\gcd(du-1,n)=1\). Write \(K\) for the number of zero words. Given binary integers \(1\le k\le J\), one can sample the factored divisor \(m\) and the full count \(K\) **conditional on \(K\ge k\)** in expected bit work
\[
 {\cal E}(t+2)\operatorname{poly}(L,\log(J+1)),\qquad
 T=J/k,\quad t=\lceil T\rceil,\quad L=\lceil\log_2(2n)\rceil.
\]
Here \({\cal E}(x)=\exp(c(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3})\) for a sufficiently large absolute constant \(c\). The only supplied arithmetic inputs are \(n,J,k\). In particular, every fixed upper bound on \(J/k\) yields polynomial expected work, even when the quota is large.

## A joint rejection test for the grid and the count

For \(p^e\parallel n\), the local grid-size factors are \(b_{p,0}=1\), \(b_{p,j}=p^j\) for \(1\le j<e\), and \(b_{p,e}=p^{e-1}(p-1)\). Thus \(B_m=\prod_{p^e\parallel n}b_{p,v_p(m)}\) is the size of the grid, and \(K\mid m\sim\operatorname{Bin}(J,1/B_m)\). Write \(f_m(x)\) for this binomial mass, \(P_m=\Pr(K\ge k\mid m)\) and \(Z=\sum_{m\mid n}P_m\).

Use the [positive-count grid proposal](sampling-a-factored-menon-grid-after-a-positive-zero-count.md#constructing-the-two-proposals) with integer parameter \(t\). Take a verified list of prime factors, let \(F\) be the product of their full powers in \(n\), and put \(R=n/F\). For \(m=sr\) with \(s\mid F\), \(r\mid R\), the proposal returns both pieces factored, with joint mass proportional to
\[
 W_{sr}=A_s\frac{t^{\omega(r)}}{B_r},\qquad
 \min(1,t/B_s)\le A_s\le4\min(1,t/B_s).
\]
Here \(\omega(r)\) is the number of distinct prime bases. The rounded-log integer table gives \(A_s\) and samples the first piece. Independent residual marks have probabilities \(t/(p-1+t)\) for \(p\mid R\), followed by exponent probabilities \((p-1)/b_{p,j}\) on \(1\le j\le e\). The latter sum to one. The residual weight sum is \(Z_R=\prod_{p\mid R}(1+t/(p-1))\).

Freeze the verified list before drawing any proposals. Searching through \(\min(n,2tL)\) with \(2+L\lceil\log_2(1+t)\rceil\) independent small-prime finder runs gives \(\mathbb E Z_R\le e^{1/2}+1\). Both the list construction and each proposal at a fixed list use at most \({\cal E}(t+2)\operatorname{poly}(L,\log(t+1))\) expected work. These are the bounds for this same proposal at integer parameter \(t\). In particular they include missed small factors at all prime exponents. [Verified-list bound](sampling-a-factored-menon-grid-after-a-positive-zero-count.md#bounding-the-cost-of-missed-primes)

Put \(H_m=\min(1,T/B_m)\). First retain a candidate with probability \(H_m/W_{sr}\). At \(r=1\) the inequality \(W_{sr}\ge H_m\) follows from \(t\ge T\). For \(r>1\) it follows from \(t^{\omega(r)}\ge T\), \(A_s\ge1/B_s\) and \(B_m=B_s B_r\). Both weights are written rationals of polynomial bit length. Upon retention, put \(\mu=J/B_m\) and use one of two draws.

* If \(B_m\le T\), then \(H_m=1\). Draw \(x\sim\operatorname{Bin}(J,1/B_m)\) and accept it exactly when \(x\ge k\).
* If \(B_m>T\), draw \(x=1+\operatorname{Bin}(J-1,1/B_m)\). At \(x\ge k\) accept with probability \(k/x\), and at \(x<k\) reject. The draw has mass \(x f_m(x)/\mu\) at \(x\ge1\). Since \(H_m=\mu/k\), the product of the retention weight and these count terms is \(f_m(x)\) at every \(x\ge k\) after cancelling the proposed grid weight.

On any rejection propose afresh with the same list. In one trial the joint mass of each accepted \((m,x)\) is \(f_m(x)\mathbf1_{x\ge k}/(Z_R\sum_{s\mid F}A_s)\). Repetition therefore yields the exact target for every fixed list. The tests use rational coins and [binary-sized binomial draws](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count), including the deterministic case \(B_m=1\).

## Bounding the proposal sum by grid counts

If \(1\le T<2\), then \(t\le2\) and
\[
 \sum_{s\mid F}\min(1,t/B_s)\le 2\sum_{s\mid F} B_s^{-1}
       =2\prod_{p\mid F}\frac p{p-1}\le2(L+1).
\]
The product bound follows by ordering the distinct primes and using \(p_i\ge i+1\). The term \(m=1\) has \(K=J\), so \(Z\ge1\).

Now suppose \(T\ge2\) and let \(\mathcal D=\{d'\mid F:B_{d'}\le T/2\}\). For a divisor \(s\notin\mathcal D\), traverse its nonzero prime-power blocks in increasing prime order. Immediately before its grid size first exceeds \(T/2\) the prefix is some \(d'\in\mathcal D\). Denote the crossing block by \(p^j\) and the remaining product by \(v\). There are at most \(\sum_{p\mid F}v_p(F)\le L\) choices for the crossing block at any prefix. Since \(B_{d'p^j}>T/2\),
\[
 \min(1,t/B_s)\le \frac{t}{B_{d'p^j}B_v}\le\frac3{B_v}.
\]
For each prefix and block, summing \(1/B_v\) over all possible suffixes costs at most \(\prod_{p\mid F}p/(p-1)\le L+1\). The divisors already in \(\mathcal D\) contribute at most one each. Consequently the sum of \(\min(1,t/B_s)\) over \(s\mid F\) is at most \((1+3L(L+1))|\mathcal D|\).

For every \(d'\in\mathcal D\) the binomial mean \(\mu\) is at least \(2k\). By the second moment inequality, \(\Pr(K\ge k\mid d')\ge\mu^2/(4\mathbb E[K^2\mid d'])\ge1/6\), since \(\mathbb E[K^2\mid d']\le\mu^2+\mu\) and \(\mu\ge2\). Thus \(Z\ge|\mathcal D|/6\). In both ranges of \(T\) we have \(\sum_{s\mid F}A_s=O((L+1)^2 Z)\). The expected number of trials at a fixed list is consequently \(O((L+1)^2 Z_R)\). Charging each fresh trial its expected work and averaging over the initial list proves the stated bound.

Conditional on the returned \(m,K\), successful positions are a uniform \(K\)-subset of the \(J\) slots. Retained hypergeometric splits therefore give the first zero time, the time of the \(k\)-th zero, and consistent prefix counts in arbitrary query order with additional polynomial expected bit work in the written lengths and query count. The unconditional quota probability is \(Z/\tau(n)\). [Prefix completion from a sampled grid and count](sampling-a-factored-menon-grid-after-a-positive-zero-count.md#the-count-the-first-zero-and-prefix-observations)
