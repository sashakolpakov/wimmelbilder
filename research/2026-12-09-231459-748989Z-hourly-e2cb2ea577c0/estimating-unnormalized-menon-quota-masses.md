# Estimating unnormalized Menon quota masses

Let \(n>1\) be odd, \(1\le k\le J\) binary integers, and \(m\mid n\). On grid \(m\), a word \((n/m)u\) is chosen by taking \(u\bmod m\) uniformly subject to \(\gcd((n/m)u-1,n)=1\). Let \(K\) count the zeros among \(J\) independent words on this grid. Its conditional law is \(\operatorname{Bin}(J,1/B_m)\), where \(B_m=m\prod_{p\mid m,\,p\nmid n/m}(1-1/p)\). We estimate the sum over divisors
\[
            Z_k=\sum_{m\mid n}\Pr(K\ge k\mid m).
\]
A nonnegative exactly unbiased estimator has relative variance \(O(L^2)\), where \(L=\lceil\log_2(2n)\rceil\). Its expected bit cost is \({\cal E}(t+2)\operatorname{poly}(L,\log(J+1))\) for \(t=\lceil J/k\rceil\) and \({\cal E}(x)=\exp(c(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3})\) with a sufficiently large absolute constant \(c\). The algorithm takes only \(n,J,k\). The unconditional quota probability for a uniform divisor is \(Z_k/\tau(n)\).

## An independent geometric multiplier

Use the binary-quota grid proposal, including its amplified verified search for prime factors. Write \(F\) for the product of the named full prime powers and \(R=n/F\). At this fixed list, a proposal \(m=sr\) with \(s\mid F, r\mid R\) has weight \(A_s t^{\omega(r)}/B_r\), where \(\omega\) counts distinct prime bases. Its normalizer is the product of the two sums
\[
 S_F=\sum_{s\mid F}A_s,\qquad
 Z_R=\sum_{r\mid R} t^{\omega(r)}/B_r
      =\prod_{p\mid R}\left(1+\frac{t}{p-1}\right).
\]
The binary-quota construction supplies both pieces of the proposal. [Grid proposal and one-trial acceptance](factored-menon-grids-conditioned-on-a-binary-zero-quota.md)

The integer dynamic program for the named primes gives \(S_F\) exactly as a dyadic rational of polynomial bit length. It sums the table entry for each final rounded logarithm times the weight attached to that entry. An independent residual proposal takes \(r=1\) with probability \(1/Z_R\). The [list and residual-proposal bounds](sampling-a-factored-menon-grid-after-a-positive-zero-count.md#bounding-the-cost-of-missed-primes), applied at \(t\), give \(\mathbb E Z_R\le e^{1/2}+1\). The quota proposal's [crossing-prefix bound](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts) gives \(S_F/Z_k=O(L^2)\) on every list.

Make **one** full proposal and quota-acceptance test. Its indicator \(I\) has conditional mean \(p_F=Z_k/(S_F Z_R)\). Independently at the same fixed list, draw residual proposals until the first \(r=1\). Write \(G\) for the number of draws, including that success. The estimator is \(X=S_F I G\). Since \(G\) is geometric of mean \(Z_R\), including at \(R=1\), it satisfies
\[
 \mathbb E[X\mid F]=Z_k,\qquad
 \frac{\mathbb E[X^2\mid F]}{Z_k^2}
      =\frac{2-1/Z_R}{p_F}
      \le 2Z_R\frac{S_F}{Z_k}.
\]
Averaging proves the relative variance bound. Conditional on the list, the expected total work of the residual loop is \(Z_R\) times the expected work of one fresh residual proposal, by charging each call when reached. The latter is bounded uniformly in the list by the claimed single-estimate cost. The expected number of iterations also pays for the counter's bit length, since even bit-by-bit binary increments have linear total cost in the number of increments. Use a fresh independent list for each estimate.

For \(0<\varepsilon,\delta<1/2\), average \(O(L^2/\varepsilon^2)\) independent estimates per group and take the median of \(O(\log(1/\delta))\) independent groups. Chebyshev's inequality and the binomial bound for the median give relative error at most \(\varepsilon\) with probability at least \(1-\delta\).

## Signed differences on one trajectory

Let \(\pi\) denote the joint law of the grid and the trajectory of zero indicators conditional on the quota, under the uniform divisor prior. On acceptance the proposal gives exactly this posterior after completing any requested positions from its retained count. If \(f\in[-1,1]\) is an exactly sampled rational score on that trajectory, use \(X_f=S_F I G f\) with value zero on rejection. Conditional on acceptance and the list, the trajectory has law \(\pi\), and the geometric multiplier is independent of both. Hence
\[
 \mathbb E X_f= Z_k\mathbb E_\pi f,\qquad
 \mathbb E X_f^2\le C L^2 Z_k^2\mathbb E_\pi f^2
\]
Here \(C\) is an absolute constant. The additional cost is that of computing the score on an accepted trajectory. For \(f=1_A-1_B\) the second moment uses the disagreement \(d=\pi(A\mathbin\triangle B)\). A known upper bound \(d_0\ge d\) therefore suffices for additive error \(\varepsilon Z_k\) with \(O(1+L^2 d_0/\varepsilon^2)\) estimates per constant-confidence group. This is an additive guarantee for the signed mass, including at exact cancellation.

For example, take the position \(T_h\) of the \(h\)-th zero, \(1\le h\le k\), and compare its memberships in \([u,u+w-1]\) and \([u+1,u+w]\), with \(h\le u<u+w\le J\). Only \(T_h=u\) and \(T_h=u+w\) contribute to the difference. Given \(K\), the successful positions are a uniform subset, so
\[
 \Pr(T_h=j\mid K)=\frac{h}{j}\Pr(\operatorname{Hyp}(J,K,j)=h\mid K),\quad j\ge h.
\]
Here the hypergeometric variable counts successes in the first \(j\) slots. Given exactly \(h\) successes there, the last position is one of them with probability \(h/j\). This gives \(d\le h/u+h/(u+w)\). Alternatively an exact randomized score bounded by \(h/u\) has the same signed mean. On a fair first branch let \(D\) test the displayed hypergeometric event at \(u\). On the other branch set \(D=1-C_0 C_1\), where \(C_0\) tests the event at \(u+w\) and \(C_1\) is an independent Bernoulli bit of mean \(u/(u+w)\). Return \((h/u)(2D-1)\). This replaces \(d_0\) by \((h/u)^2\) in the second-moment invoice when that is smaller. The signed conditional expectation can take both signs. At \(h=k=2,\ u\ge3\), the mass at \(j\) for \(K=2\) is \((j-1)/\binom J2\), which increases, whereas \(K=J-u+2\) allows \(T_2=u\) but prevents \(T_2=u+w\). Both counts have positive posterior probability on any grid of size greater than one. [Exact conditional position draws](sampling-a-factored-menon-grid-after-a-positive-zero-count.md#the-count-the-first-zero-and-prefix-observations)

## A relative reading of a two-sided count window

Consider an unknown \(n=pq\) with distinct odd primes \(p<q\). Choose \(J=64\lceil\sqrt n\rceil\) and use just the window \(K=J-1\). A factor-two estimate of its unnormalized mass, in binary scientific notation, recovers \(p\) in polynomial bit work. The four grid sizes are \(1,p-1,q-1,(p-1)(q-1)\). Grid size one contributes zero here. Writing \(a=p-1\), the mass is exactly
\[
 W=J\sum_{B\in\{a,\ q-1,\ a(q-1)\}}B^{-(J-1)}(1-1/B).
\]
The smaller-prime grid gives the lower bound \((J/2)a^{-(J-1)}\), since \(a\ge2\). Every term is at most \(Ja^{-(J-1)}\), giving upper bound \(3Ja^{-(J-1)}\). If \(W/2\le\widehat W\le2W\) and \(y=(J/\widehat W)^{1/(J-1)}\), these inequalities yield
\[
            |\log(y/a)|\le\frac{\log6}{J-1},\qquad
            |y-a|\le\frac{2a\log6}{J-1}<\tfrac18.
\]
The last estimate uses \(J\ge64p\) and \(e^z-1\le2z\) at the stated argument. Compute \(y\) to absolute error at most \(1/8\), round to recover \(a\), and verify \(a+1\) by division. In a reading \(\widehat W=c2^e\), \(1\le c<2\), the signed integer \(e\) has \(O(\log J+\log\log(2n))\) bits since \(|e|=O(J\log n)\). Logarithms and exponentiation for \(y\) thus use polynomial bit work in \(\log n\) and the written size of the reading. The quota just below the upper endpoint has \(J/(J-1)\le2\). Relative approximation of this isolated count at the same cost as the upper tail would therefore give polynomial-time semiprime factorization.
