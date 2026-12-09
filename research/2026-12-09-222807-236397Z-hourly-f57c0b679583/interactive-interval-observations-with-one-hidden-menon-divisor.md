# Interactive interval observations with one hidden Menon divisor

Let \(n>1\) be odd. Choose one uniform divisor \(m\mid n\) and put \(d=n/m\). Conditional on \(m\), draw a fresh independent word \(r_i=d u_i\) in each round, where \(u_i\) is uniform modulo \(m\) subject to \(\gcd(d u_i-1,n)=1\). Before the draw, the caller supplies a unit \(s_i\bmod n\), an offset \(b_i\bmod n\), and a written partition of the residue circle into intervals with integer endpoints. The reply is the label of the cell containing \([s_i r_i+b_i]_n\), where brackets give the canonical residue. The caller may choose each query and when to stop from its private randomness and previous replies.

**Theorem.** Independent source bits of mean \(1/\tau(n)\) at the original modulus suffice to reproduce this transcript exactly. For at most \(J\) rounds of bounded written query size, the expected bit work and the expected number of source calls are polynomial in \(J\), the query-size bound and \(L=\lceil\log_2(2n)\rceil\). The caller receives one interval label per round. At each fixed index of the underlying word sequence, averaging over the common divisor gives the stationary Menon marginal. The one-round grid mixture, enumeration bound and fixed-gap coin factory are proved in [Stationary Menon intervals from a reciprocal divisor-count coin](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md).

## Which divisors can change one reply

Split wrapped intervals at zero, sort the endpoints and retain the original labels. Write \(K\) for the resulting number of cells. Fix a query \((s,b)\) and an interior endpoint \(h\). On grid \(m\), writing \(w=[su]_m\) gives the physical coordinate \([b+dw]_n\). The primes in \(S=\prod_{p\mid m,\,p\nmid d}p\) exclude one residue of \(w\) modulo each \(p\), namely \(s d^{-1}\bmod p\). There are \(B_m=m\prod_{p\mid S}(1-1/p)\ge\varphi(m)\) allowed grid sites. In inclusion-exclusion each \(\ell\mid S\) gives a single physical residue class modulo \(d\ell\). Its count in \([0,h)\) differs from \(h/(d\ell)\) by at most one. Thus the grid cumulative probability \(F_m(h)\) satisfies
\[
 |F_m(h)-h/n|\le \Delta_m=2^{\omega(m)}/\varphi(m),\qquad \Delta_1=1.
\]
It can be evaluated exactly from the factors of \(m\) in \(2^{\omega(m)}\operatorname{poly}(L)\) bit work. The offset merely shifts each physical residue class.

Draw a fresh uniform probability tape \(V\). Let \(i_0\) be the original label selected by the uniform-residue cumulative probabilities \(h/n\). Let \(i_m\) be the label selected at that same tape by \(F_m\). For \(K=1\) simply return the sole label. Otherwise let \(\eta\) be the distance from \(V\) to the nearest interior \(h/n\). A change \(i_m\ne i_0\) requires \(\Delta_m\ge\eta\). Since every prime-power factor of \(\Delta_m\) is at most one, such \(m\) uses only prime bases \(p\le1+2/\eta\).

Trial-divide in dyadic stages through this bound, capped at \(n\), retaining the full prime powers discovered across all rounds. Generate candidate divisors in increasing prime order and stop extending a branch once \(\Delta_m<\eta\). For each retained candidate compute its original label. The expected cost is polynomial in \(K,L\) conditional on the history before this tape. Indeed \(\Pr(\eta\le t)\le2Kt\) pays for the next dyadic stage, and the expected number of inclusion-exclusion terms per endpoint is at most
\[
  2K\sum_{m\mid n}\frac{4^{\omega(m)}}{\varphi(m)}
  \le 2K\prod_{p\mid n}\left(1+\frac{4p}{(p-1)^2}\right)
  \le 2K e^6(L+1)^6 .
\]
The same bound pays a polynomial overhead for testing children of retained divisors. The rational thresholds for the tape comparisons have \(O(L)\) bits. The finite-precision cost bound from the one-round proof applies after fixing the query. Cached primes above the current cutoff can be omitted from the enumeration.

## Updating the hidden divisor

Until a changed label is selected, keep a set \(E\) of eliminated divisors, initially empty. Conditional on the tapes used so far and all previous baseline choices, the hidden divisor is uniform on the divisors outside \(E\). At the new tape collect the set \(C\) of divisors outside \(E\) with \(i_m\ne i_0\), recording their labels. A baseline choice eliminates \(C\). A changed choice specifies a uniform member of \(C\). The required probability of the latter choice is
\[
                    \frac{|C|}{\tau(n)-|E|}.
\]
If \(C\) is empty, return the baseline label. If all prime powers of \(n\) are known, the displayed probability is a written rational. The denominator is positive on every history of positive probability.

Otherwise let \(N\) be the product of all full prime powers named in this or earlier rounds. Every divisor in \(E\cup C\) divides \(N\), since all changes were enumerated on their respective tapes. Because \(n/N>1\) and \(\gcd(N,n/N)=1\), we have \(A=|E|+|C|\le\tau(N)\le\tau(n)/2\). Use the fixed-gap linear coin factory to draw a bit with success probability \(A/\tau(n)\) in \(O(1+A)\) expected original-modulus calls and \(O((1+A)\operatorname{poly}(L))\) expected bit work. On failure output \(i_0\) and adjoin \(C\) to \(E\). On success choose a uniform member of \(E\cup C\). Retry this lottery on a member of \(E\). On a member of \(C\) store the divisor and output its label. Each trial retries with probability \(|E|/\tau(n)\le1/2\), giving the displayed probability and a uniform divisor on the changed branch. The rational branch uses the same two updates.

Once a divisor is stored, draw each subsequent word directly on its grid. A uniform proposal for \(u\bmod m\) satisfies the gcd test with probability \(B_m/m\ge\varphi(m)/m\ge1/(L+1)\), by multiplying \(1-1/p_j\ge j/(j+1)\) over the ordered prime bases. This includes the one-site grid. No further source calls are needed on that branch.

For exactness, condition on the caller's private coins. In the defining experiment one can use independent probability tapes to select the queried labels from their grid cumulative probabilities. Given a fresh tape, the baseline event removes exactly \(C\) from the current uniform posterior. On its complement the stored divisor has exactly the posterior required for subsequent independent draws. Induction proves equality of transcripts for adaptive queries, with all tapes and stored divisors internal to the sampler.

For the cost, let \(K_*\) bound the refined cell count over the allowed queries. The one-round estimate bounds \(\mathbb E(|C|\mid\text{past})\) by \(2K_* e^6(L+1)^6\) at each fresh tape. The size of \(E\) is at most the sum of earlier list sizes, taking later lists to be empty after a divisor is stored. Summing \(1+|E|+|C|\) over the first \(J\) rounds therefore costs \(O(J+J^2K_*(L+1)^6)\) in expectation, before polynomial bit overhead. Lists can be kept sorted so membership tests use \(O(L)\) comparisons, since they contain at most \(n\) written divisors. Merging each new list costs linear work in the two list sizes up to polynomial bit factors. Fresh independent tapes pay these bounds at the actual queries made by the caller.
