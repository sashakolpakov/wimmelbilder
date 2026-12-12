# Conditioning a monic quadratic on repeated unit observations

Let \(N>1\) be odd. Choose independent uniform coefficients \(A,B\bmod N\) and put \(f(t)=t^2+At+B\). Each observation uses a fresh uniform address \(t\bmod N\) and two fresh uniform units \(U,V\). At each \(p^e\parallel N\) the observation returns \(f(t)U^2\) if \(p\nmid f(t)\), and \(V\) otherwise. Condition on \(k\ge1\) independent observations of this same polynomial all returning a prescribed unit \(b\). We give the exact posterior of the two coefficients. It is available in polynomial expected bit work for fixed \(k\) on every input. For balanced semiprimes it remains available up to any fixed fraction below \(\log_2\sqrt N\). At logarithmically many observations on every odd input, sampling these two coefficients suffices for complete factorization.

All addresses here are independent and uniform on the entire residue ring before conditioning. The companion *Conditioning polynomial observations at hidden addresses* considers a degree growing with the observation count, and separately an address restricted to two sites. The shared-cubic construction uses the same forward observation kernel. The quadratic has an exceptional discriminant class where its character sum is of order \(p\).

## Discriminant law

Put \(L=\lceil\log_2(N+1)\rceil\), \(\Delta=A^2-4B\bmod N\), and \(\epsilon_p=(b/p)\). The forward map is available without the factorization. Put \(g=\gcd(f(t)^L,N)\), using modular exponentiation, and combine \(V\bmod g\) and \(f(t)U^2\bmod N/g\) by CRT. Given a field value \(z\), the likelihood of a named unit, relative to the uniform unit law modulo \(p^e\), equals \(1+\epsilon_p(z/p)\). This includes the zero branch. For odd \(p\), independent square scrambling fills the entire sign coset at every prime power.

For fixed coefficients, the one-observation relative likelihood is \(1+\epsilon_p S/p\), where
\[
 S=\sum_{t\bmod p}(f(t)/p)=
 \begin{cases}p-1,&p\mid\Delta,\\-1,&p\nmid\Delta.\end{cases}                 \tag{1}
\]
In fact \(p+S\) counts solutions of \(y^2=f(t)\). The two factors \(2t+A\pm2y\) have product \(\Delta\), giving \(2p-1\) solutions for zero and \(p-1\) for nonzero discriminant. The change of variables from \((A,B)\) to \((A,\Delta)\) is invertible, and the prior probability of \(p\mid\Delta\) is \(1/p\). Consequently the posterior indicators \(p\mid\Delta\) are independent. Their respective probabilities \(\theta_p\) satisfy
\[
 \frac{\theta_p}{1-\theta_p}
 =\begin{cases}
 (2+1/(p-1))^k/(p-1),&\epsilon_p=+1,\\
 (p+1)^{-k}/(p-1),&\epsilon_p=-1 .
 \end{cases}                                                        \tag{2}
\]
Given these indicators, \(\Delta\bmod p^e\) is uniform among multiples of \(p\) on the positive divisibility event and among units otherwise. Uniform higher digits are retained. Independently draw \(A\bmod N\) uniformly, then set \(B=(A^2-\Delta)/4\bmod N\). This specifies the whole coefficient marginal, with addresses and scramblers integrated out.

## Price of drawing the coefficient pair

The rational probabilities in (2) have \(O(kL)\) bits. For a factored modulus they give an exact polynomial expected-bit sampler. For an unfactored modulus, trial-divide through \(4(k+L+1)^2\) and handle these primes directly. Partition the remaining possible primes into dyadic ranges \([R,2R)\), retaining only candidates above the trial cutoff. Uniformly in \(b\), each remaining prime has \(\theta_p\le 4\,2^k/R\) since \((1+1/(2(p-1)))^k\le \exp(k/(2(p-1)))\). Open each range independently with probability
\[
 H_R=\min(1,4L2^k/R).
\]
On opening it find its prime divisors of \(N\). Compute \(\lambda_R=1-\prod(1-\theta_p)\) over these divisors. Opened ranges produce a nonempty set with probability \(\lambda_R/H_R\), and all other cases produce the empty set. On a nonempty selection, choose the first included prime in a fixed ordering with probabilities proportional to \(\theta_i\prod_{j<i}(1-\theta_j)\), then use independent coins at the later primes. This produces the exact independent Bernoulli law, including its empty atom. Each random choice between rational weights can use uniform integer rejection with polynomial expected bit cost.

Listing all prime divisors through \(2R\) costs \(\sqrt R\,\mathrm{poly}(L)\) bit operations. Evaluate a factorial polynomial of degree \(\lceil\sqrt{2R}\rceil\) on consecutive block starts modulo the current cofactor by product and remainder trees. Scan the first block with nonunit product to obtain the least prime divisor up to the cutoff, remove its full power, and restart at most \(L\) times. Retain the primes of the requested range. This is the prime-range search in [Exact joint sampling for product congruences](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-09/sampling-product-congruences-by-prime-size.md).

Once all included primes are known, remove their full powers from \(N\) by division. Draw \(\Delta\) as a uniform multiple of each selected prime modulo its full power, and as a uniform unit modulo the remaining cofactor by gcd rejection. CRT finishes the draw. The latter rejection takes polynomial expected work even if no remaining prime is known, since \(N/\varphi(N)\le1+\omega(N)\) by ordering the primes increasingly. Summing \(\sqrt R\min(1,4L2^k/R)\) over dyadic \(R\) gives \(O(\sqrt{L2^k})\). Thus the entire expected bit cost is
\[
 (1+2^{k/2})\,\mathrm{poly}(k,L).                                 \tag{3}
\]
If all remaining primes have a certified public lower bound \(P\), restrict to \(R>P/2\). The same sum is also \(O(L2^k/\sqrt P)\). These bounds count the work of the occasional long search.

For a sharper cost on balanced semiprimes suppose \(N=pq\) with \(p<q\) and both primes in \([P,cP]\) for a known \(P\) and a fixed \(c\). The chance of any positive divisibility indicator is at most \(h=\min(1,C2^k/P)\) for an absolute computable \(C\). Where the bound is nontrivial, \(k<\log_2 P\) and (2) gives it directly. Open just one coin of probability \(h\). On success factor \(N\), calculate the true nonempty probability, and use the preceding exact correction and conditional choice. On the empty branch sample \(\Delta\) as a unit. Consequently any verified factoring algorithm of expected cost \(F(N)\) gives an exact coefficient draw in
\[
 \mathrm{poly}(k,L)+O(hF(N))                                      \tag{4}
\]
expected bit operations. Lenstra and Pomerance give an unconditional \(F(N)=N^{o(1)}\). For each fixed \(\eta>0\), (4) is polynomial in \(L\) throughout \(k\le(1-\eta)\log_2 P\). This is an expected cost; a single opened coin can invoke the complete factorization algorithm. [Lenstra and Pomerance, *A rigorous time bound for factoring integers*, Theorem 10.5](https://doi.org/10.1090/S0894-0347-1992-1137100-0)

## When a draw yields a factor

Return \(\gcd(\Delta,N)\) if proper. For a balanced semiprime with \((b/N)=-1\), the two local signs are opposite. Formula (2) gives a proper gcd with probability
\[
                     \asymp_c \min(1,2^k/P).                       \tag{5}
\]
Indeed the positive-sign incidence has these upper and lower bounds by (2), using \(k\le\log_2 P\) for the only nonconstant upper bound. The negative-sign incidence is at most \((p_{-}-1)^{-1}(p_{-}+1)^{-k}\), where \(p_-\) is the negative-sign prime. The chance of exactly one incidence has the claimed order. A unit of Jacobi sign \(-1\) is found by ordinary rejection. An exact sampler of mean cost \(S\), uniformly over these targets or on their uniform distribution with fresh targets per trial, thus factors this family in \(O_c(\max(1,P/2^k)(S+\mathrm{poly}(k,L)))\) expected work. Cost per trial may depend on its outcome.

For arbitrary odd \(N\) with at least two distinct prime divisors, draw a uniform target unit. Its prime signs are independent fair bits and are mixed with probability at least \(1/2\). Take \(k=3L\). At each positive-sign prime the chance of absence is at most \(N/2^k\), and at each negative-sign prime the chance of presence is at most \(4^{-k}/2\). A union bound over at most \(L\) primes shows that with constant probability there are both an included and an excluded prime. Their exponents can be arbitrary. Recurse on verified proper gcds after primality and perfect-power tests, using each current cofactor as the modulus. Thus an all-input sampler for these conditional coefficients in expected classical \(L_N[1/4,O(1)]\) time implies complete factorization at that cost. Given the factorization, (2) gives the reverse implication in polynomial overhead. This result uses one repeated unit output and two unknown coefficients on independent full-ring addresses.

## A scalar from three observations

Let \(Z_N(b)\) be the probability that all observations return \(b\), divided by \(\varphi(N)^{-k}\). CRT gives
\[
 Z_N(b)=\prod_{p\mid N}\left[(1-1/p)(1-\epsilon_p/p)^k
                  +p^{-1}(1+\epsilon_p(1-1/p))^k\right].
\]
At \(k=3\) each factor is exactly
\[
 z_{p,\epsilon}=1+3(p-1)/p^2+\epsilon (p-1)(p-2)/p^3.           \tag{6}
\]
Indeed \(E(S/p)=0\), \(E[(S/p)^2]=(p-1)/p^2\) and the third moment is \((p-1)(p-2)/p^3\). In particular \(\log Z_N(b)\) is a constant plus \(\sum_{p\mid N} a_p(b/p)\), with
\[
      \tanh(a_p)=\frac{(p-1)(p-2)}{p(p^2+3p-3)}.                  \tag{7}
\]

For clarity, an all-input estimate of this log scalar with mean absolute error \(O(m^{-\delta})\) on uniform units, for any fixed \(\delta>0\), permits complete factorization with polynomially many calls on moduli of \(O_\delta(L)\) bits. Query \(m=N^j\) for a constant integer \(j>20/\delta\). Equation (6) is unchanged under lifts of the target. Pick \(t=\lceil2\log_2(L+1)\rceil+3\) independent uniform units \(u_i\) and a uniform base unit \(v\). For each of the \(2^t\) products \(v\prod_{i\in I}u_i\bmod N\), query at a uniform lift modulo \(m\). Each marginal query is uniform. Markov and the union bound give errors at most \(N^{-10}\) at every point with probability tending to one. On an event of probability at least \(3/4\) before taking this union bound, the at most \(L\) sign columns \(((u_i/p))_i\) are nonconstant as Walsh labels (some entry is negative) and pairwise distinct, by CRT and the birthday bound. The normalized Walsh transform then recovers the nonzero magnitudes \(a_p\) to that accuracy. Each \(a_p\gg1/N\) by (7). Threshold at \(N^{-2}\), apply \(\tanh\), and reconstruct the rational (7) by continued fractions, since its denominator is at most \(3N^3\). Solve the resulting fixed cubic for its integer roots, retain only verified prime divisors, and accept only a complete factorization. Small inputs can be trial-divided. No statistical independence of errors and separated columns is required. The same nonconstant coefficients result from the log of the raw probability because its extra term is constant in the target. Formula (3) prices an exact three-observation coefficient draw; the scalar reduction requires fine numerical access to a normalizer on every amplified input.

## Finite verification

The frozen design enumerated 14,608 local coefficient-and-target combinations, including every pair of coefficients and every unit target at moduli 9 and 25. It counted the physical scrambler outputs at every address. On the six composite moduli 9, 15, 25, 35, 45 and 77, the resulting field laws reproduced all 568 target-and-count comparisons covering 28,856 discriminant entries. The counts were 1, 2, 3 and three times the bit length. All local normalizers in the three-observation test agreed with (6). At the long count the smallest exact split probability among the 58 mixed-sign targets exceeded 0.9997. The public data include the rational endpoints for each modulus.
