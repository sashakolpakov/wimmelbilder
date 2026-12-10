# Reciprocal-totient grids for size-biased deterministic increments

Let \(n\ge1\). In the original experiment, choose a divisor \(d\mid n\) uniformly and put \(B=\varphi(d)\), with \(\varphi(1)=1\). Conditional on this grid, use one Bernoulli counting process \(C_t\) of rate \(B^{-2}\) and one independent waiting path \(V_j\), where \(V_j\) is the time through \(j\) successes of rate \(B^{-1}\). For written integers \(T\ge0\), \(\Delta\ge1\) and \(K\ge1\), set
\[
 j_0=K+1+C_T,\qquad j_1=K+1+C_{T+\Delta},\qquad
                         S=V_{j_1}-V_{j_0}.
\]
The target in this note is the globally size-biased law
\[
                         \mathbb P^*(E)=\frac{\mathbb E[S\mathbf1_E]}{\mathbb E S}.       \tag{1}
\]
This changes the grid prior. It differs from preserving a uniform grid and applying a separately normalized tilt within each grid.

**Theorem.** Without a factor list, (1) has an exact sampler in polynomial expected bit work in the written lengths. The sampler can return the factored divisor \(d\), the two count values, the two waiting timestamps and hence any written half-period/deadline observations of those timestamps. The full process arrays are not enumerated. The statement holds for every integer input, including even numbers and prime powers. It is an acquired tilted source; it does not supply the original uniform-grid deterministic-offset experiment or an all-input quarter-exponent factoring algorithm.

## The grid law and its factor-free sampler

Conditional on \(d\), the future count is \(J\sim\operatorname{Bin}(\Delta,B^{-2})\), and \(S\) is the sum of \(J\) positive geometric waits of mean \(B\). Thus
\[
 \mathbb E[S\mid d]=\Delta/B,\qquad
 Z_n=\sum_{d\mid n}\frac1{\varphi(d)},\qquad
 \mathbb E S=\frac{\Delta Z_n}{\tau(n)},\qquad
                  \mathbb P^*(d)=\frac1{Z_n\varphi(d)}.                  \tag{2}
\]
Neither \(\tau(n)\) nor \(Z_n\) is required as an input or computed by the algorithm.

For \(p^a\parallel n\), the local weights in (2) are one at exponent zero and \(1/\varphi(p^j)\) at \(1\le j\le a\). Their nonzero sum and occupancy probability are
\[
 A_p=\sum_{j=1}^a\frac1{\varphi(p^j)}
       =\frac{p(1-p^{-a})}{(p-1)^2},\qquad
                   \theta_p=\frac{A_p}{1+A_p}<\frac2p.                  \tag{3}
\]
Indeed \(\theta_p\le p/(p^2-p+1)<2/p\), including \(p=2\). Given occupancy, the exponent has weights proportional to \(p^{-j}\), \(1\le j\le a\).

Draw \(U\) uniformly modulo \(n\), and factor
\[
                             g=\gcd(U(U-1),n).
\]
For each prime \(p\mid n\), its support occurs in \(g\) with probability \(2/p\): the two residues are zero and one modulo \(p\). These events are independent across the primes by the Chinese remainder theorem. At \(p=2\) the probability is one, as required. Factoring this random ticket has polynomial expected bit work even by elementary trial division. Test primality of the current remainder and otherwise trial divide, removing full powers. The number of numerical trial positions is bounded by
\[
                   1+\sum_{p\mid g}p,
 \qquad \mathbb E\left[1+\sum_{p\mid g}p\right]
                     \le1+2\omega(n).
\]
Each trial and primality check has polynomial bit cost. This is an expected-work bound; occasional tickets require much more work than a polynomial worst-case cap.

For every named \(p\mid g\), obtain its full exponent \(a=v_p(n)\) by exact division. Independently retain this prime with probability \(p\theta_p/2\), a rational number at most one. If retained, choose \(j\in\{1,\ldots,a\}\) with weights proportional to \(p^{-j}\). Output the product of these retained prime powers, together with its factorization. All local coins and finite choices involve polynomial-bit rational numbers. Across primes, the resulting exponents are independent and have exactly the local weights of (2). Unnamed primes receive exponent zero; their contribution has already been integrated by the ticket and thinning probabilities. This proves the exact divisor law without a global normalizer or an unlisted-prime loop.

For squarefree \(n\), \(A_p=1/(p-1)\) and \(\theta_p=1/p\). In that case the simpler draw \(d=\gcd(U,n)\), followed by factoring that ticket, already has law (2).

## The conditional deterministic-offset spine

Once the factored \(d\) is available, compute \(B=\varphi(d)\). Conditional on this grid, the desired density relative to the original future increment is \(BS/\Delta\). Choose one of the \(\Delta\) future pilot slots uniformly and force its paired-success indicator to be one. The remaining indicators stay independent of rate \(B^{-2}\). At the forced success use a size-biased geometric waiting length
\[
                        L^*=G_1+G_2-1,
\]
where \(G_1,G_2\) are independent positive rate-\(1/B\) geometrics. All other successful slots retain their ordinary independent waiting lengths.

For a specified forced slot with ordinary waiting length \(w\), the change of density is
\[
                        \frac1\Delta\,B^2\,\frac wB
                                 =\frac{Bw}{\Delta}.
\]
Summing over the possible forced slot gives \(BS/\Delta\). This is the exact conditional size bias, with no acceptance step. The unchanged earlier count and waiting prefix remain independent of the biased future increment.

For the finite outputs, no slot array is needed. Draw
\[
 C_T\sim\operatorname{Bin}(T,B^{-2}),\qquad
 J^*=1+\operatorname{Bin}(\Delta-1,B^{-2}).
\]
Draw \(V_{j_0}\) as the waiting time through \(j_0=K+1+C_T\) successes. Independently draw \(L^*\) and a sum of \(J^*-1\) ordinary rate-\(1/B\) geometric waits; their total is \(S^*\). Return
\[
               C_{T+\Delta}=C_T+J^*,\qquad
               j_1=j_0+J^*,\qquad V_{j_1}=V_{j_0}+S^*.
\]
This retains the actual second quota, not a quota inferred from the displacement alone. The timestamps therefore give the original deadline indicators \(\mathbf1_{\{V_{j_i}\le j_i s,\ [V_{j_i}]_M<M/2\}}\) for any written integer \(s\ge1\) and even \(M\ge2\). At \(B=1\), the same formulas are deterministic and valid. For \(n=1\), use \(d=B=1\) directly.

Binary-sized binomial draws and negative-binomial waiting totals have polynomial expected bit algorithms. Doubling the waiting horizon and locating the last success by hypergeometric bisection avoids enumerating their trials. Their excess bit lengths have bounded polynomial moments, also when the success count is the random \(J^*\). The ticket factoring bound, local rational coins, and these constant-many count draws prove the theorem. [Count generation and precision](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws) · [Related joint spine completion for elapsed-success offsets](palm-weighted-half-bits-of-a-shared-pair-count-increment.md#the-joint-spine-law-and-the-normalization)

## The deterministic drift survives, but its grid mass changes

For a fixed grid the unweighted displacement has mean \(\Delta/B\). The tilted construction has
\[
                 \mathbb E^*[S\mid d]=\frac{\Delta}{B}+2B-1-B^{-1}.
\]
The first term retains the deterministic drift. For the balanced smaller grid \(B=p-1\asymp\sqrt n\) and a period \(M\asymp n^{3/4}\), the additional mean displacement divided by \(M\) is only \(O(n^{-1/4})\). No public replacement for \(\Delta/B\) was made.

However, on squarefree \(n=pq\) the grid prior is now exactly the gcd-ticket law. In particular
\[
 \mathbb P^*(d=p)=\frac1p\left(1-\frac1q\right),\qquad
 \mathbb P^*(d=q)=\frac1q\left(1-\frac1p\right),\qquad
 \mathbb P^*(d=pq)=\frac1{pq}.
\]
The factor-bearing grids consequently have total proper-divisor probability \(1/p+1/q-2/(pq)\). They no longer enter with constant weight in the physical mixture. Returning the factored divisor makes their rare visibility explicit. The constant-accuracy deterministic-offset receiver for a uniform divisor prior cannot be applied to this tilted mixture without a further operation. Preserving that prior would require the conditional tilt \(BS/\Delta\) on an already uniformly selected hidden grid; the present reciprocal-totient construction changes the prior instead. [Uniform-grid deterministic-offset receiver](factor-recovery-from-deterministic-offsets-on-a-shared-pair-count-process.md)
