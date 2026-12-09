# Exact sampling of one Poisson-marked difference without the factor list

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and \(1\le k\le n\). In the three-projection experiment take \(b\) common-triple replicas and write \(\lambda=(1+1/k)^b-1\). Suppose \(0\le\lambda\le Ck\) for a fixed positive integer \(C\). Only the marked difference \(d=w_3-w_1\bmod n\) is requested. Integrating over the first word and the other difference gives its weight
\[
 f(d)G(d),\qquad G(d)=\prod_{\substack{p\mid n,\ p>k\\p\mid d}}(1+g_p),
 \qquad g_p={\lambda\over p}(1-k/p).
\]
Every prime base occurs once, including when \(n\) has repeated prime factors. Take \(f(d)=P_r(d/n)^m\), where \(P_r(u)=(1-r^2)/((1-r)^2+4r\sin^2(\pi u))\), \(0\le r<1\) is rational, and \(m\ge1\) is binary. The factor readout in the single-mark parent experiment uses the other difference. [Derivation of the marginal and the parent experiment](factoring-from-poisson-marked-differences-of-three-projections.md#one-centered-mark-and-a-gcd-of-the-other-difference)

**Theorem.** At every such width and power, the normalized \(d\) has an exact sampler on unfactored \(n\), of expected bit cost
\[
   {\cal L}_{k+2}[2/3,O(1)]\,\operatorname{poly}_C(L,\log(2b),\log(2m),\operatorname{bits}(r)),
 \qquad {\cal L}_v[\alpha,c]=\exp\!\big(c(\log v)^\alpha(\log\log v)^{1-\alpha}\big).
\]
An alternative using deterministic prime-range searches has \(1+\sqrt k\) in place of the displayed subexponential factor. The algorithms require neither the number of prime bases nor the value of the normalizer. In particular \(k\le {\cal L}_n[3/8,O(1)]\) gives a \({\cal L}_n[1/4,O(1)]\) factor in the expected cost. One may choose a random threshold first and sample its individually normalized law.

## An exact coin from a verified partial prime list

Use the bounded-time smoothness test of Lenstra, Pila and Pomerance, Corollary 1.2. On \(n\) and \(v\ge3\), it returns all prime factors through \(v\) with probability at least \(1/2\) in \({\cal L}_v[2/3,O(1)]\operatorname{poly}(L)\) bit operations for \(v\le2n\). Retain only distinct prime divisors certified by division and polynomial-time primality testing. The union of \(a\) independent verified lists thus misses a relevant prime with probability at most \(2^{-a}\). Bounded small arguments can be treated by trial division. We use this one-sided list guarantee throughout. [Lenstra, Pila and Pomerance, *A hyperelliptic smoothness test I*, Corollary 1.2, p. 397](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1) [Distribution estimate in Part II](https://people.maths.ox.ac.uk/pila/HyperII.pdf)

For a band \(P<p\le2P\), \(k\le P\le n\), allow a written subinterval or other test on its prime factors. For each qualifying \(p\mid n\) let \(0\le a_p\le Ck/p\) and \(1-a_p\ge2^{-H}\), with a known bit bound \(H\ge1\). Assume the test is decidable and each \(a_p\) has certified absolute enclosures in polynomial time in the written data and requested bits. Put
\[
 q=1-\prod_p(1-a_p),\qquad \theta=\min(1,2CLk/P).
\]
One can flip a coin of mean \(t=q/\theta\) in expected \({\cal L}_{2P+2}[2/3,O(1)]\) times a polynomial in \(L,H\) and the test's bit costs. An independent public \(\theta\)-coin followed on success by this coin simulates \(q\). The construction also works when the qualifying set is empty.

Since \(q\le CLk/P\), one has \(1-t\ge F_0=\min(1/2,2^{-HL})\), using the product bound if \(\theta=1\). Set \(\delta=1/(2P)\). Compute the same scaled complement of a product on a verified partial list to obtain a random \(t_0\in[0,t]\). Amplify the list finder through \(2P\) until the miss probability is at most \(\delta F_0/16\), using \(O(HL+\log(2P))\) independent runs fixed in advance. Thus \(\eta=\mathbb E(t-t_0)\le\delta F_0/16\).

With probability \(1-\delta\) return a \(t_0\)-coin using a fresh list. On the remaining branch find the whole band by trial division up to \(2P\) and cache its prime list. Return success with probability \(t\). Following a failure, of probability \(F=1-t\), return success with probability
\[
                     x={(1-\delta)\eta\over\delta F}\le1/16 .
\]
The combined mean is \((1-\delta)\mathbb E t_0+\delta(t+F x)=t\). To generate the last coin without knowing \(\eta\), make independent race rounds. With probability \(1-\delta\) test \(t-t_0\) using a fresh partial list and the cached complete list. On success return one. With probability \(\delta\) test \(F\) and on success return zero. Repeat after either unsuccessful test. This gives a coin of mean \(z=x/(1+x)\) in at most \(1/(\delta F)\) expected rounds.

Here is an elementary bounded-cost conversion of these odds to an \(x\)-coin. Start with exponent \(i=1\) at stage \(j=0\). Set \(C_0=1\), \(\alpha_j=1+2^{-j-2}\), \(C_{j+1}=\alpha_jC_j<2\), \(K_j=64\cdot2^j\). The maintained target is \((C_jx)^i\), with exponent zero assigned value one. Walk down by one with probability \(C_jx/(1+C_jx)\) and up otherwise. To generate a step, a head from the \(z\)-coin moves down. On tails move up with probability \(1/C_j\), retrying the step otherwise. This uses at most two expected \(z\)-coins. The walk preserves the target in expectation. At zero return one. Upon reaching \(K_j\), advance to the next stage at the same exponent with probability \(\alpha_j^{-K_j}\) and otherwise return zero, preserving the expectation again.

The upward drift is greater than \(1/2\), so the conditional mean time until zero or \(K_j\) is at most \(2K_j\) by summing the drift up to a bounded stopping time and taking its limit. The probability of continuing at a stage is at most \(\exp(-64/5)\) since \(K_j\log\alpha_j\ge64/5\). Thus the walk terminates almost surely, and its bounded martingale gives mean \(x\), also at \(x=0\). Stage \(j\) uses \(O(K_j)\) expected steps and the rational parameters have \(O((j+1)^2)\) bits. Its continuation coin can be generated by testing at most \(K_j\) independent \(1/\alpha_j\)-coins. Summing the geometrically decreasing stage costs gives constant expected auxiliary bit work and constant expected \(z\)-coin count. This is a fixed-gap Bernoulli factory with all parameter dependence confined to the initial race. [Related martingale factories for linear functions](https://arxiv.org/pdf/1308.1562)

The race conversion is entered with probability \(\delta F\), canceling its inverse cost. The exhaustive search costs \(O(P\operatorname{poly}(L))\) only with probability \(\delta\). Products involve at most \(L\) terms and \(\theta^{-1}\le2P\), giving polynomial absolute-precision guards. Even the difference \(t-t_0\) is used only for an absolute comparison. Compare certified enclosures with fresh uniform binary tapes, increasing precision until the outcome is fixed. The geometric precision tail covers probabilities zero and one. A fresh partial list has its full stated cost only when its race round is reached.

## Sampling with the primes exposed before rejection

Let \(Y=\min(n,\lceil CkL\rceil)\). Once per output obtain a verified list \(F\) of active prime bases through \(Y\), repeating the bounded finder sufficiently often that the probability of any omission is at most \((1+C)^{-2L}\). Write \(G_F\) for the product defining \(G\) restricted to \(F\), and set
\[
 Z_1=G_F(0)=\prod_{p\in F}(1+g_p),\qquad Z_0=\prod_{p\in F}(1+g_p/p).
\]
We have \(Z_1\le(1+C)^L\) and \(Z_0\le(1+L)^C\), since \(g_p\le C\) and the sum of the reciprocals of at most \(L\) distinct primes is at most \(\log(1+L)\).

For this fixed list there is a polynomial-cost proposal exactly proportional to \(f(d)G_F(d)\). Give zero the proposal weight \(f(0)Z_1\). On the positive distances \(1,\ldots,\lfloor n/2\rfloor\) and the negative distances \(1,\ldots,\lfloor(n-1)/2\rfloor\), use dyadic buckets \([2^i,2^{i+1}-1]\) clipped at the end. Give each signed bucket of length \(\ell\) and left distance \(a\) proposal weight \(Z_0\ell f(a)\). A zero proposal is accepted. At a nonzero bucket draw a uniform distance \(h\) and thin by \(f(h)/f(a)\). Independently choose \(S\) by selecting each \(p\in F\) with probability \(g_p/(p+g_p)\), then multiplying the selected bases. Its probability at \(S\) is \(g_S/(S Z_0)\), \(g_S=\prod_{p\mid S}g_p\). On the same signed half round \(h\) up to \(u=S\lceil h/S\rceil\). Reject if \(u\) exceeds that half, and otherwise accept with probability \(f(u)/f(h)\), returning its signed residue. Restart on rejection.

For every eligible \(u\), each of its \(S\) antecedents contributes the same final weight. Summing over supported \(S\mid u\) leaves \(f(u)\sum_{S\mid u}g_S=f(u)G_F(u)\), with the same proposal denominator as at zero. The first bucket is exact and the envelope of each following bucket is at most twice the mass of its full predecessor by monotonicity. The total acceptance probability is therefore at least \(1/(3Z_0)\). Scaling the initial bucket weights by \(f(0)\) leaves total at least one. The Poisson ratios use denominators bounded below by \((1-r)^2\), and clipped powering of ratios in \([0,1]\) costs \(O(\log(2m))\) guard bits beyond the desired precision. Likewise compute \((k/(k+1))^b\) before inversion, using \(1+\lambda\le1+Ck\). These guards and the bit bounds for \(Z_0,Z_1\) cover all widths and binary powers. [Punctured block rounding and Poisson precision bounds](centered-poisson-marks-of-shared-coordinate-projections.md#the-divisor-and-difference-in-one-rejection-step)

## Removing the unknown residual normalization

Given a proposal \(d\), independently test the dyadic bands with \(P=k,2k,4k,\ldots<n\). In each band qualify just the \(p\mid n\) with \(p\notin F\) and \(p\nmid d\), and set \(a_p=g_p/(1+g_p)\). These parameters satisfy the band hypotheses with \(H=\lceil\log_2(1+C)\rceil\). Restart the proposal on the first band success. If all survive return \(d\). The survival probability is precisely \(G_{\rm rest}(d)/G_{\rm rest}(0)\), where \(G_{\rm rest}=G/G_F\). Consequently *every* possible initial list \(F\) gives the same normalized output law. Conditional on \(F\), the mean number of proposals is at most \(G_{\rm rest}(0)\). If \(F\) is complete through \(Y<n\), the latter is at most \(\exp(CkL/Y)\le e\). At \(Y=n\) a complete list leaves it equal to one. On a miss it is at most \((1+C)^L\), so its unconditional mean is at most \(e+1\). Independent trials and a uniform bound on the cost of a prospective trial suffice even when its work is correlated with acceptance.

To sum the expected band work, let \(U(v)={\cal L}_{v+2}[2/3,c]\) with a sufficiently large absolute \(c\). For \(P\ge k\) one has \(U(2P)\ll_c U(k)(P/k)^{1/2}\), since the derivative of \(\log U(e^s)\) tends to zero. Summing \(\min(1,2CLk/P)U(2P)\) on dyadic bands costs \(O_C(\sqrt L\,U(k))\). The same growth bound pays the initial finder at \(Y\). Alternatively list every base through \(Y\) deterministically and use a deterministic list on each opened band to simulate \(q/\theta\). Pollard–Strassen range searches cost \(O((1+\sqrt P)\operatorname{poly}(L))\) there, giving the stated square-root alternative. [Deterministic prime-range search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

The all-width proposal, the incomplete-list correction, and the fixed-gap odds conversion were developed in discussion and independent review.
