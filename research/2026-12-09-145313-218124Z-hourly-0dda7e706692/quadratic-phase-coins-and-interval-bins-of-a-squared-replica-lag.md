# Quadratic phase coins and interval bins of a squared replica lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(m\ge1\) given in binary, and \(e_n(t)=\exp(2\pi i t/n)\). Write \(F(z)=\sum_{s^2=1\bmod n^2}e_{n^2}(sz)\). On triples consisting of a shared unit \(u\bmod n\) and two high digits \(J_1,J_2\bmod n\), use the globally normalized weight \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\), with \(u\in[0,n)\). Put \(W=2(J_1-J_2)\bmod n\) and \(A=W^2\bmod n\). The physical lag is \(uW\). Squaring the scalar lag retains information that multiplying it by a fresh uniform unit can erase. [Global replica law](heavy-cofactors-in-globally-normalized-same-low-replicas.md) and [physical lag sampler and local Fourier coefficients](warm-sampling-of-physical-lags-at-a-common-square-low.md)

**Exact measurements.** Supply a unit stride \(s\bmod n\) and an offset \(\beta\bmod n\). For \(1\le B\le n\), one can sample the bin of \([sA+\beta]_n\) with endpoints \(\lfloor jn/B\rfloor\), \(0\le j\le B\). One can also sample a sign whose conditional mean at \(A\) is \(\operatorname{Re}(e^{2\pi i\phi}e_n(sA))\), for a supplied rational phase \(\phi\). Each sampler returns the indicated marginal from a fresh pair. Without the factorization, the expected bit cost on every odd input is polynomial in \(m,B,L\) and the phase input length. The phase sampler has no bin parameter. The dependence here is on *numerical* \(m,B\).

There is a shorter invoice when all \(p\mid n\) exceed \(2m\) and \(\omega(n)\le r\) for a supplied fixed \(r\ge2\). Set \(V=(1+\lceil2\sqrt m\rceil)^r\). Up to factors polynomial in the written input lengths, the bin cost is
\[
           1+\min\{1,\,O_r(BLV/\sqrt n)\}(n^{1/4}+m).                 \tag{1}
\]
For the sign replace \(O_r(BLV/\sqrt n)\) by \(O(V/\sqrt n)\). Thus for \(m\le n^{1/(2r)}\) and \(B=\operatorname{poly}(L)\), both cost polynomial expected bit time in the written inputs. These are measurements of a nonlinear function of both stationary digits at their common low.

## Quadratic Fourier coefficients on the rough components

First use an odd modulus \(N\) with every prime base \(p>2m\). Write \(D=p^e\parallel N\) for a whole prime power and \(P=N/D\). Conditional on the low, let \(r_D\) denote the signed residue of \(2P^{-2}u\bmod D\) and let \(k_i\bmod D\) satisfy \(2P^{-2}(u+nJ_i)=r_D+Dk_i\bmod D^2\) here with \(n=N\). The local high digits have independent cosine-power weights \(\cos^{2m}(\pi(k_i+r_D/D)/D)\). Their normalized Fourier amplitudes at labels \(|j|\le m\) are \(h_j e_{D^2}(jr_D)\), where \(h_j=\binom{2m}{m+j}/\binom{2m}{m}\). Distinct labels remain distinct modulo \(D\). The difference \(\delta_D=k_1-k_2\) therefore has density \(\sum_{|j|\le m}h_j^2 e_D(jx)\) relative to uniform at \(x\), independent of the low. CRT gives independent components. The total coefficient mass satisfies
\[
                C_m=\sum_j h_j^2\le1+\sqrt{\pi m}.
\]
Indeed the recurrence for \(h_j\) gives \(h_j\le e^{-j^2/(2m)}\) for \(j\ge0\), and the Gaussian integral bounds the tail. [Local difference law and binomial bound](warm-sampling-of-physical-lags-at-a-common-square-low.md#exact-local-promotion-when-p2m)

We have \(W=\sum_D P\delta_D\bmod N\). Products of two distinct cofactors are divisible by \(N\), so \(A=\sum_D P^2\delta_D^2\bmod N\). Write \(\Phi_N(a)=\mathbb E e_N(aA)\). Its local factor at \(D\) is
\[
   \sum_{|j|\le m} h_j^2\,D^{-1}\sum_{x\bmod D} e_D(aP x^2+jx).
\]
Put \(g_D=(a,D)\), \(Q=D/g_D\). The normalized inner sum vanishes unless \(g_D\mid j\), by summing over lifts from \(Q\). Otherwise it is one when \(Q=1\). For \(Q>1\), put \(c=aP/g_D\), \(v=j/g_D\). Completing the square gives
\[
   Q^{-1/2}\epsilon_Q\left(\frac{c}{Q}\right)e_Q(-v^2(4c)^{-1}),
   \qquad \epsilon_Q=1\ (Q\equiv1\bmod4),\quad i\ (Q\equiv3\bmod4).
\]
This uses the ordinary odd-modulus quadratic Gauss sum with positive exponential. It follows in particular for *all* frequencies that
\[
      |\Phi_N(a)|\le C_m^{\omega(N)}\sqrt{(a,N)/N}.                  \tag{2}
\]
With known factors each coefficient to absolute error \(2^{-v_0}\) costs \(O((1+m)\operatorname{poly}(L,\log(2m),v_0))\). Generate the \(h_j\) by the successive ratios \((m-j+1)/(m+j)\) for \(1\le j\le m\), all at most one. Absolute errors grow by at most a polynomial in \(m\) in the recurrence and local sum. Exact local characteristic factors have modulus at most one, so their products need only logarithmic further guard bits in the number of factors. [Quadratic Gauss sum evaluation, §5](https://www.math.ucsd.edu/sites/math.ucsd.edu/files/undergrad/honors-program/honors-theses/2009-2010/Konstantin_Dragomiretskiy_Honors_Thesis.pdf#page=16)

For the phase coin choose a public \(0<\rho\le1\) bounding \(|\Phi_N(s)|\) and open a gate with probability \(\rho\). On a closed gate return a fair sign. On opening, factor \(N\), evaluate the rotated mean divided by \(\rho\), and draw a sign of this mean by lazy comparison with uniform random bits. In the fixed-\(r\) case one may take \(\rho=\min(1,V/\lfloor\sqrt N\rfloor)\). When the gate has probability one it is also possible to sample the word after factoring. The prime-range factorial method gives complete factorization in \(N^{1/4}\operatorname{poly}(L)\) bit work. [Factorial search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## A bounded unbiased score for an interval correction

Let \(I\) be an interval of residues modulo \(N\), possibly wrapping, and \(Y=c+sA\) with \(s\) a unit. Its baseline mass under uniform \(Y\) is \(q_I=|I|/N\). For \(a\ne0\) represented in \([-(N-1)/2,(N-1)/2]\), set \(K_I(a)=N^{-1}\sum_{x\in I}e_N(-ax)\). A geometric sum gives \(|K_I(a)|\le1/(2|a|)\). Fourier inversion gives
\[
           \Pr(Y\in I)-q_I=\sum_{a\ne0}K_I(a)e_N(ac)\Phi_N(as).       \tag{3}
\]
With the factors available the following proposal realizes the entire right side in expectation, using at most one nonzero frequency per draw. Put \(Z=\sum_{d\mid N}d^{-1/2}\). Choose \(d\mid N\) with probability \(d^{-1/2}/Z\) by independent truncated geometric exponents at the known primes. Choose \(l\) uniformly in \(0,\ldots,L-1\), choose \(j\) uniformly in \([2^l,2^{l+1})\cap\mathbb Z\), and retain it with probability \(2^l/j\). Return a null proposal on rejection or if \(dj>N/2\). Otherwise choose a fair sign and propose \(a=\pm dj\). For each nonzero signed \(a\), its *unconditional* proposal probability is
\[
        q(a)=\frac{\sum_{d\mid(a,N)}\sqrt d}{2L|a|Z}.
\]
The expression sums all possible divisor choices. Both divisor sums are products of known finite geometric sums. Return score zero at null. Otherwise return \(T_I=\operatorname{Re}(K_I(a)e_N(ac)\Phi_N(as))/q(a)\). The score has mean (3), and since \((as,N)=(a,N)\) it obeys
\[
           |T_I|\le \kappa_0= L Z C_m^{\omega(N)}/\sqrt N.            \tag{4}
\]
The proposal and score require no divisor list. Finite geometric weights, square roots and phases can be evaluated by interval arithmetic. For example \(Z\le N\), \(q(a)\ge1/(2L N^2)\), and the denominator of the geometric character sum has size at least \(4/N\). These bounds give polynomial precision guards in \(L,\log(2m)\) and the requested bits. Independent comparisons against uniform tapes implement the proposals and acceptance coins exactly in expected work polynomial in these guards, times \(1+m\) when evaluating (2).

Take a partition into intervals with \(q_I\ge1/(2B)\) and a public rational \(\kappa\ge\kappa_0\). Put \(\theta=\min(1,2B\kappa)\). On a closed gate return the bin of a uniform word. If \(\theta<1\) and the gate opens, factor \(N\), propose bins with probabilities \(q_I\), draw fresh scores, and accept a proposed bin with probability
\[
                         \frac{1+T_I/(\theta q_I)}2 .
\]
This is in \([0,1]\), and \(\theta q_I\ge\kappa_0\ge1/\sqrt N\) costs only \(O(L)\) additional bits in the division. The mean acceptance in an attempt is \(1/2\) because the interval corrections add to zero. Repeating gives bin probabilities \(q_I+(\Pr(Y\in I)-q_I)/\theta\) on the open gate. Mixing with the closed gate gives the exact target law. When \(\theta=1\), factor \(N\) and sample directly by the known-component procedure. For \(\omega(N)\le r\), \(Z\le\prod_{p\mid N}(1-p^{-1/2})^{-1}\le3^r\), so \(\kappa=L3^rV/\lfloor\sqrt N\rfloor\) works. The equal bins on \(N\) have the required lower mass. These gates prove (1), including the numerical work on the genuinely opened branches.

## All odd inputs

Remove the whole powers of all primes through \((4(m+1))^8\) by trial division. Let their product be \(n_0\), and put \(N=n/n_0\). On the known components draw the actual local pair and hence \(A_0=A\bmod n_0\). This uses the normalized global sampler on a supplied prime power, which samples the row with its squared row-sum weight even if labels coincide modulo that power. Components across these two factors of \(n\) are independent. In the original scalar formula each rough cofactor is \(n_0(N/D)\), so the remaining residue of \(A\bmod N\) is distributed as \(n_0^2 A_N\), where \(A_N\) denotes the squared lag on \(N\) above. For \(N=1\) the sampled known components suffice. [Global row and two-digit sampling on supplied components](warm-sampling-of-physical-lags-at-a-common-square-low.md#exact-draws-at-supplied-components)

For \(Y=[\beta+sA]_n\), let \(y_0=[\beta+s A_0]_{n_0}\) and write \(Y=y_0+n_0j\) with \(0\le j<N\). On the rough part
\[
                   j=n_0^{-1}(\beta-y_0)+s n_0 A_N\pmod N.
\]
This is a known offset and a unit stride. A bin in \(Y\) cuts out an ordinary interval in \(j\). For \(N\ge4B\) each such interval contains at least \(N/B-2\ge N/(2B)\) sites. For \(N<4B\) simply factor the small remainder and sample directly. For the phase with \(N>1\), \(e_n(Y)=e_n(y_0)e_N(j)\), with the deterministic rotation absorbed into the phase coin.

For each remaining prime, \(C_m\le p^{1/8}\) and \((1-p^{-1/2})^{-1}\le p^{1/8}\). Consequently \(Z C_m^{\omega(N)}\le N^{1/4}\). Use the rational upper bound \(L/\lfloor N^{1/4}\rfloor\) in (4), and \(1/\lfloor N^{1/4}\rfloor\) in the unit-frequency phase gate. In both cases the opening probability times the \(N^{1/4}\) factorization charge is \(O(1+BL)\). The trial cutoff has polynomial numerical cost in \(m\); the remaining arithmetic costs polynomial work in \(m,B,L\) and the input of the phase. In particular this result requires neither the count of prime bases nor a squarefree modulus.

## One interval of arbitrary length on balanced semiprimes

Suppose \(n=pq\), \(p<q\le Rp\) for known fixed \(R\), and \(p>2m\). For any single cyclic interval \(I\), even a singleton, (3)–(4) put its probability within \(\kappa=O(Lm/\sqrt n)\) of \(q_I\); the fixed-rank bound above supplies an explicit rational \(\kappa\). Draw one uniform fraction \(U\in[0,1]\). Its comparison with \(q_I\) decides membership unless \(|U-q_I|\le\kappa\). On that event factor \(n\) and refine the comparison against the true interval probability using the same \(U\).

With factors, \(Y/n\) modulo one equals \(\beta/n+s q\delta_p^2/p+s p\delta_q^2/q\). Tabulate the two local difference distributions at all \(p+q\) sites using the at most \(2m+1\) harmonics per site. Group the \(q\)-side weights by \(s p\delta_q^2\bmod q\) and take prefix sums. For each of the \(p\) sites, the condition on the \(q\)-side now consists of at most two ranges with endpoints found by integer arithmetic. Sum the corresponding weights. This evaluates the actual interval probability to absolute error \(2^{-v}\) in \(O_R((1+m)\sqrt n\operatorname{poly}(L,v))\) bit work, allowing \(O(L+\log(2m))\) extra bits for the tabulated sums. Start at \(v=4L\) on the ambiguity event, whose probability is at most \(2\kappa\). The unconditional chance of requiring a refinement past precision \(v\) is at most \(2^{1-v}\). These bounds pay for the rare tabulations and factorization in \(O_R((1+m)^2\operatorname{poly}(L))\) expected bit work. This comparison returns one exact hard decision at its original offset and length.
