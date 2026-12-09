# Sampling a factored Menon grid after a positive zero count

Let \(n>1\) be odd and \(J\ge1\) be written in binary. Choose a uniform divisor \(m\mid n\), put \(d=n/m\), and draw \(J\) independent words on that grid. A word is \(du\), where \(u\bmod m\) is uniform subject to \(\gcd(du-1,n)=1\). Write \(K\) for the count of zero words. There is an exact sampler for the **factored divisor \(m\) and the full integer \(K\), conditional on \(K>0\)**. The same draw supplies the first zero time and consistent prefix counts at caller-selected times.

No divisor-count value or coin is required. With \(L=\lceil\log_2(2n)\rceil\), the expected initial bit work is \({\cal E}(J+2)\operatorname{poly}(L,\log(J+1))\), where
\[
 {\cal E}(x)=\exp\!\left(c(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3}\right)
\]
for a sufficiently large absolute constant \(c\). The conditioning event need not first occur in an unconditioned simulation. Its probability, which includes the unknown divisor-count normalizer, is a separate observable.

## Local weights and a proposal on two coprime factors

For \(p^e\parallel n\), define \(b_{p,0}=1\), \(b_{p,j}=p^j\) for \(1\le j<e\), and \(b_{p,e}=p^{e-1}(p-1)\). The grid size is \(B_m=\prod_{p^e\parallel n} b_{p,v_p(m)}\). Indeed only the full exponent excludes one residue class modulo \(p\). Zero is one allowed site. Two consequences are
\[
 q_m:=\Pr(K>0\mid m)=1-(1-1/B_m)^J,\qquad
 \sum_{j=1}^{e}\frac1{b_{p,j}}=\frac1{p-1}.
\]
Our target on \(m\) is proportional to \(q_m\), with \(Z=\sum_{m\mid n}q_m\). For \(H_m=\min(1,J/B_m)\) one has \((1-e^{-1})H_m\le q_m\le H_m\), by the union bound and \((1-x)^J\le e^{-Jx}\). The event that *all* words are zero instead gives the product weight \(B_m^{-J}\). [Local factors and the all-zero endpoint](all-zero-endpoints-and-conditioned-menon-grids.md)

Take any verified partial factorization. Let \(F\) be the product of the full powers of its distinct named primes in \(n\), and \(R=n/F\). These factors are coprime. Write \(m=sr\) with \(s\mid F\), \(r\mid R\), so \(B_m=B_sB_r\), using the local weights just defined. Keep this choice of \(F\) fixed during rejection. We use a computable weight \(A_s\) satisfying \(H_s\le A_s\le4H_s\). Independently propose \(s\) with mass proportional to \(A_s\) and a factored \(r\) with mass proportional to \(J^{\omega(r)}/B_r\), where \(\omega\) counts distinct prime bases. The two implementations are given below.

Their product weight
\[
              W_{sr}=A_s\frac{J^{\omega(r)}}{B_r}
\]
dominates \(q_{sr}\). At \(r=1\), this follows from \(A_s\ge H_s\). For \(r>1\), one has \(A_s\ge1/B_s\) and \(J^{\omega(r)}\ge J\). Accept the candidate with probability \(q_{sr}/W_{sr}\); on failure use fresh proposals with the same \(F\). Both factors of the candidate are known, making this test arithmetic on written integers. At every choice of the verified list the accepted law is exactly \(q_m/Z\). In particular the distribution of the list needs no probability correction.

Let \(Z_R=\prod_{p\mid R}(1+J/(p-1))\). By the local sum above this is the total residual proposal weight. The number of trials conditional on \(F\) has mean
\[
 \frac{Z_R\sum_{s\mid F} A_s}{Z}
 \le \frac{4Z_R}{1-e^{-1}},
\]
because \(Z\ge\sum_{s\mid F}q_s\). None of these normalizers is used for the arithmetic acceptance test.

## Constructing the two proposals

For each \(p^e\parallel F\) and each \(0\le j\le e\) form the integer \(h_{p,j}=\lfloor L\log_2 b_{p,j}\rfloor\) exactly, as the binary length of \(b_{p,j}^{L}\) minus one. At \(s\mid F\) let \(u(s)=\sum h_{p,v_p(s)}\). The sum takes values in \([0,L^2]\). Since there are at most \(L\) local factors and each rounding loss is less than one,
\[
       2^{\lfloor u(s)/L\rfloor}\le B_s
                    <4\cdot2^{\lfloor u(s)/L\rfloor}.
\]
Use \(A_s=\min(1,J\,2^{-\lfloor u(s)/L\rfloor})\). To sample, tabulate the number of exponent choices giving each sum for each prefix of the named prime list. Start with one choice of sum zero and at each prime add one shifted copy for each allowed exponent, retaining multiplicities when shifts agree. The counts are integers at most \(n\). Draw a final sum with weights equal to its count times its \(A_s\), then backtrack the exponents with probabilities proportional to their prefix counts. Clearing the common denominator \(2^L\) gives exact integer arithmetic of polynomial bit size. This also covers an empty list.

For each \(p^e\parallel R\), the residual proposal selects the prime independently with probability
\[
                  a_p=\frac{J}{p-1+J}.
\]
Given a selected prime, choose its positive exponent \(j\) with the rational weights \((p-1)/b_{p,j}\). This yields the specified product law by the local sum identity. Use the [exact prime-selector theorem for all input sizes](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#two-envelopes) at \(R\), taking \(r=1\) if \(R=1\). Its hypotheses hold even if a small prime was omitted from \(F\): \(a_p\le 2J/p\), \(1-a_p\ge1/(1+J)\), and each probability is computable from a named prime with polynomial bit work. The output lists every selected prime and repeated division recovers its exponent in \(n\). Each trial therefore has expected cost at most \({\cal E}(J+2)\operatorname{poly}(L,\log(J+1))\), uniformly in \(F\).

For the rejection test, \(W_{sr}\ge 1/(B_sB_r)\ge1/n\), and its exact rational bit length is polynomial in \(L,\log(J+1)\), including the factor \(J^{\omega(r)}\). Approximating \(q_{sr}\) uses rounded binary powering; \(h+O(L+\log(J+1))\) fractional bits suffice for certified error \(O(2^{-h})\) in the ratio. A fresh uniform tape and successively refined enclosures implement the exact coin with polynomial expected precision cost. At \(B_m=1\), \(q_m=1\) exactly.

## Bounding the cost of missed primes

Use cutoff \(Y=\min(n,2JL)\). Run independent copies of the Lenstra–Pila–Pomerance small-prime finder through \(Y+1\), retaining the verified prime divisors at most \(Y\) and stripping their entire powers. Its bounded-time guarantee discovers every prime through \(Y\) together with probability at least \(1/2\) per run. Take \(2+L\lceil\log_2(1+J)\rceil\) runs and combine the lists before starting any proposals. The initial cost is \({\cal E}(J+2)\operatorname{poly}(L,\log(J+1))\). Indeed \(Y\le2JL\), and applying the logarithmic exponent defining \({\cal E}\) at \(2JL+3\) costs at most a polynomial factor in \(L\) and an absolute increase in the constant for \({\cal E}(J+2)\). This follows by bounding the larger of \(\log(J+2),\log(2L)\) and using \({\cal E}(L^2+3)\ll L+1\). Bounded small cutoffs may use trial division. [Lenstra, Pila and Pomerance, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

On complete discovery, either \(Y=n\) or \(p-1\ge2JL\) for all \(p\mid R\). Hence \(Z_R\le\exp(\sum_{p\mid R}J/(p-1))\le e^{1/2}\). On a miss, always \(Z_R\le(1+J)^L\), and the probability of any miss is at most \((1+J)^{-L}\). Thus \(\mathbb E Z_R\le e^{1/2}+1\). Conditional on the list, each retry is independent. The expected total trial cost equals the single-trial expected cost divided by its success probability, even when runtime and acceptance in one trial are correlated. Averaging proves the stated bound, including when \(J\ge n\).

## The count, the first zero, and prefix observations

Given an accepted grid, draw \(K\sim\operatorname{Bin}(J,1/B_m)\) conditioned on \(1\le K\le J\). For \(B_m=1\) set \(K=J\). Otherwise use the [dyadic-shell binomial sampler](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) on the restricted integer support. Its mode is the ordinary mode clipped to \([1,J]\), and its normalized probabilities are the ordinary point probabilities divided by \(q_m\). Since \(q_m\ge1/B_m\ge1/n\), the division costs only \(O(L)\) additional precision bits. The same unimodality bound gives \(O(1+\log(J+1))\) expected proposals. This step avoids retrying an unconditioned binomial until a positive count occurs.

The \(K\) successful positions are a uniform \(K\)-subset of the \(J\) slots, conditional on \(m,K\). To split a retained interval of length \(t\) with \(h\) successes into parts of lengths \(u,t-u\), the left success count has weights \(\binom{u}{k}\binom{t-u}{h-k}/\binom{t}{h}\). Sample this normalized unimodal distribution using the same dyadic shells and log-factorial evaluation, reducing singleton support directly. Store the counts in both parts. Bisecting toward the first nonempty part gives the first zero time in \(O(\log(J+1))\) splits. At any newly queried horizon \(0\le j\le J\), splitting the one retained interval that contains the cut gives its prefix count, consistently for queries in arbitrary order. These operations cost polynomial expected bit work in the written lengths and the number of queries. The resulting labels describe the trajectory under the positive-count conditioning; they do not require generating the individual grid words.
