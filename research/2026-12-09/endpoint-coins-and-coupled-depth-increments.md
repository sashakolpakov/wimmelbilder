# Projective endpoint coins and coupled depth increments on powers of an odd modulus

Let \(b\ge3\) be odd, \(L=\operatorname{bitlen}(b)\), and let \(j\) be a binary nonnegative integer. At modulus \(b^j\), give each primitive row \((u,v)\) of canonical residues weight \(\gcd(v,b^j)^{t+1}\). Write \(E=b^j/\gcd(v,b^j)\) for the complementary depth. The endpoint \(E=1\) is \(v=0\). At every other depth, exactly half the canonical \(v\)'s are odd, by pairing the unit representatives \(z,E-z\) in \(v=(b^j/E)z\). Put \(P_j(t)=1/\Pr_t(E=1)\), so the expectation of \(4{\bf1}_{v\ {\rm odd}}\) equals \(2(1-1/P_j(t))\). For \(j=0\) take \(E=1\) and \(P_0(t)=1\). The constructions below use the projective depth count and reflection from the companion discussion. [Logarithmic parity readings](logarithmic-parity-readings-of-weighted-projective-rows.md) · [Cyclic ideal coordinates and prescribed depths](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md)

For \(j\ge1\), the count gives
\[
 P_j(t)=\prod_{p^a\parallel b}
 \left(1+(1-1/p)\sum_{i=1}^{aj-1}p^{-ti}+p^{-taj}\right).
\]
Indeed the primitive row counts at complementary local exponents \(i=0,\ 0<i<aj,\ i=aj\), relative to the endpoint count, are \(1,(1-1/p)p^i,p^{aj}\). Multiplying by the relative depth weight \(p^{-(t+1)i}\) gives the displayed factors and local independence.

## An exact endpoint coin at \(t=0\)

Suppose the multiset of exponents \(\{a:p^a\parallel b\}\) is supplied, with repeats and without prime labels. Squarefree integers with a known number of distinct primes are one case. At \(j\ge1\),
\[
 P_j(0)=\prod_{p^a\parallel b}\left(1+aj-\frac{aj-1}{p}\right),\qquad
 T=\prod_a(1+aj).
\]
The product defining \(T\) uses the supplied multiset. Its bit length is \(O(L(\log(2+j)+\log(2L)))\). The polynomial in \(j\) on the right for \(P_j(0)\) is used at positive \(j\); modulus one has the separate endpoint convention above.

Draw \(U\) uniformly modulo \(b\) and obtain the primes of \(g=\gcd(U,b)\) by ascending trial division. Independently draw one slot uniformly in \(\{0,\ldots,aj\}\) for each supplied exponent \(a\). For each prime found in \(g\), compute its full exponent in \(b\), and assign it a distinct slot of this type, in any order depending only on \(g\). Reject the entire trial if an assigned slot is at least two. Otherwise return the endpoint precisely when **all** slots, assigned or unassigned, are zero.

Conditional on the encountered primes, the assigned slots are independent with the same laws as if all primes had fixed labels from the start. The events \(p\mid U\) are independent with probabilities \(1/p\) by the Chinese remainder theorem. Thus the acceptance probability is
\[
 \gamma=\prod_{p^a\parallel b}
 \left(1-\frac{aj-1}{(aj+1)p}\right)=P_j(0)/T
 \ \ge\ \prod_{p\mid b}(1-1/p)\ \ge\ 1/(L+1).
\]
For the last inequality, the \(i\)-th smallest prime is at least \(i+1\), so the lower product telescopes. All-zero slots have probability \(1/T\) and always pass. Their conditional probability on acceptance is exactly \(1/P_j(0)\). An additional fair bit on the complementary event gives the exact canonical parity coin. These are scalar coins. Generating a specific row at a nonendpoint depth requires more information.

For this and the next algorithm, trial division against the decreasing cofactor removes each discovered prime with its full power. One may test primality on the remaining cofactor to finish with its last prime. The number of trial candidates is at most \(1+\max_{p\mid g}p\) for \(g>1\), since the least prime of every remaining composite is in the original list. The bit work is bounded by \(\operatorname{poly}(L)(1+\sum_{p\mid g}p)\), including divisions to read exponents from \(b\). Here the expectation of the sum is \(\omega(b)\), the number of distinct prime divisors of \(b\). Uniform slots use expected polynomially many bits in \(L,\log(2+j)\), and restarting an entire trial multiplies its mean cost by \(1/\gamma\).

The same construction gives relative estimates even for a very small endpoint probability. Estimate \(\gamma\) by \(O((L+1)\epsilon^{-2}\log(2/\rho))\) independent acceptance tests, then invert \(T\widehat\gamma\). For \(0<\epsilon\le1/2\), a multiplicative Chernoff bound gives relative endpoint error at most \(\epsilon\) with probability at least \(1-\rho\), after an absolute constant adjustment. A zero estimate can be reported as a failed estimate. The cost depends on numerical \(1/\epsilon\); the rare endpoint itself need never occur in these tests.

## Direct integration of the acceptance probability

Write \(\gamma_j=P_j(0)/\prod_a(1+aj)\) for \(j\ge1\). The acceptance coin for \(\gamma_j\) can itself be generated on every odd input without an exponent list. Given the sampled \(g=\gcd(U,b)\), integrating over the assigned slots gives
\[
        W_g(j)=\prod_{p\mid g}\frac{2}{1+jv_p(b)},\qquad
        \mathbb E_U W_g(j)=\gamma_j.
\]
The empty product is one. Factor this single \(g\) as above, compute the rational \(W_g(j)\), and draw its exact Bernoulli coin by uniform integer sampling below the denominator. The numerator and denominator have \(O(L(\log(2+j)+\log(2L)))\) bits. The trial has polynomial expected bit cost. The same sampled prime list evaluates \(W_g(j)\) at any written list of positive indices. For the endpoint probability the additional scale \(\prod_a(1+aj)\) is provided by the exponent multiset.

There is also a deterministic approximation uniform over positive \(j\). For \(0<\epsilon\le1/2\), set \(Y=\lceil 2L/\epsilon\rceil\), find and strip all primes of \(b\) through \(Y\), and retain each full exponent. Cap the search at \(\lfloor\sqrt b\rfloor\), retaining the remaining prime as well when the cap is reached. Compare with the cap before constructing an oversized cutoff. Let \(G_j\) be the product of the corresponding factors \(1-(aj-1)/((aj+1)p)\). The omitted product obeys
\[
       0\le 1-\gamma_j/G_j\le
       \sum_{p\mid b,\ p>Y}\frac{1}{p}\le L/Y\le\epsilon/2.
\]
Thus \(G_j\) has relative error at most \(\epsilon\) for \(\gamma_j\), and, when the multiset is supplied, \(1/(T G_j)\) has relative error at most \(\epsilon/2\) for the endpoint. The search costs \((1+\min\{\sqrt{L/\epsilon},b^{1/4}\})\operatorname{poly}(L,\log(1/\epsilon))\) bit operations by the factorial-block small-prime search with stripping. It is shared across all \(j\). Forming each requested rational costs a further \(\operatorname{poly}(L,\log(2+j))\). [Small-prime search](sampling-product-congruences-by-prime-size.md)

At finer precision, a single direct integral determines the totient. For \(J\ge1\) each factor of \(\gamma_J\) equals
\[
       1-\frac1p+\frac{2}{p(1+aJ)}\le1 .
\]
Telescoping the difference between products of factors in \([0,1]\) gives
\[
       0\le\gamma_J-\frac{\varphi(b)}b
       \le\sum_{p\mid b}\frac{2}{p(1+aJ)}
       \le\frac{2L}{J+1}.
\]
Set \(J=16b(L+1)\). This has \(O(L)\) bits and the last bound is less than \(1/(8b)\). An absolute \(1/(8b)\) reading of \(\gamma_J\) therefore recovers \(\varphi(b)\) by multiplying by \(b\) and rounding. For odd \(b\), \(|\varphi(b)/b-1/2|\ge1/(2b)\). In particular the strict majority comparison \(\gamma_J>1/2\) is exactly the comparison \(2\varphi(b)>b\), and the same comparison survives the stated reading error.

For completeness, knowing \(E=\varphi(b)\) gives randomized complete factorization in expected polynomial bit work. At a composite node \(n\mid b\), handle perfect powers by exact integer roots. Otherwise \(n\) has two distinct odd prime divisors. Draw a uniform residue modulo \(n\) and test its gcd with \(n\). A proper gcd splits the node, and gcd \(n\) calls for a retry. Conditional on a unit, write \(E=2^s e\) with \(e\) odd. Modulo each of two distinct prime divisors \(p\), raising the unit to \(e\) gives an independent uniform element of the cyclic 2-primary subgroup because \(p-1\mid E\). In each such group the exponent of two in the random order has largest point mass at most \(1/2\). The two exponents therefore differ with conditional probability at least \(1/2\). In that case some gcd of \(n\) with the original unit to the power \(2^i e\) minus one, \(0\le i\le s\), is proper. Since the retry residue has probability \(1/n\), each split costs polynomial work in expectation. Reuse \(E\) on the resulting divisors, verify the prime leaves and the product. Conversely, the factorization gives \(\gamma_J\) by its rational product. The fine reading uses \(O(L)\) precision bits. The sampling and truncation algorithms above charge numerical inverse accuracy.

## A coupled draw at \(t=1\), with binary powers and no exponent list

There are independent nonnegative integer random variables \(K_p\), one for each \(p^a\parallel b\), with tails
\[
 \Pr(K_p\ge h)=\frac{p^{-h}}{1+1/p},\qquad h\ge1.
\]
On one common draw let \(E_j=\prod_{p^a\parallel b}p^{\min(K_p,aj)}\), including \(E_0=1\). These have the required complementary-depth marginals at \(t=1\). For \(j\ge1\) the normalizer at \(p\) telescopes to \(1+1/p\). For \(1\le h\le aj\) the unnormalized mass on exponents at least \(h\) is
\[
     (1-1/p)\sum_{i=h}^{aj-1}p^{-i}+p^{-aj}=p^{-h}.
\]

The algorithm draws two uniform residues \(u,v\bmod b\) until \(\gcd(u,v,b)=1\). The acceptance probability \(\prod_{p\mid b}(1-p^{-2})\) exceeds \(1/2\), as \(\sum_{n\ge3}n^{-2}<1/2\). For each \(p^a\parallel b\) and \(1\le h\le a\), the conditional probability of \(p^h\mid v\) is \(p^{-h}(1-1/p)/(1-p^{-2})\), as this event requires \(u\) to be a unit at \(p\). Chinese remaindering preserves independence over primes after the primitive-pair test. Factor \(g=\gcd(v,b)\) by the ascending procedure above. Its expected cost is polynomial since \(\Pr(p\mid g)=1/(p+1)\). Set \(K_p=0\) implicitly outside \(g\). For every \(p\mid g\), find \(a=v_p(b)\). If \(v_p(g)<a\), take \(K_p=v_p(g)\). If \(v_p(g)=a\), start with \(K_p=a\) and increment it on successive independent \(1/p\)-coins until the first failure. This gives precisely the stated tails beyond \(a\).

The resulting list produces \(E_j\) and the integer \(R_j=E_{j+1}/E_j\) for any written list of binary indices \(j\). The construction uses only modulus \(b\). Since \(\Pr(\max_{p\mid b}K_p\ge h)\le L3^{-h}\), and \(\log_2 E_j\le L\max K_p\), the bit lengths of the outputs and the arithmetic for forming them after factorization have polynomial moments of every fixed order in \(L\) and the written input length. For trial division the argument gives a first-moment bound. The expected work of the entire construction is polynomial in \(L\) and the input list length in bits.

For the natural logarithm, put \(\mu_j=-(\log P_j)'(1)=\mathbb E\log E_j\), differentiating in \(t\). Using the tail sums above gives
\[
 \mu_j=\sum_{p^a\parallel b}\frac{p\log p}{p^2-1}(1-p^{-aj}),\qquad
 \Delta_j=\mu_{j+1}-\mu_j
 =\sum_{p^a\parallel b}\frac{p\log p}{p^2-1}(1-p^{-a})p^{-aj}.
\]
These formulas also give \(\mu_0=0\). The sampled integer \(R_j\mid b\) represents a nonnegative, unbiased reading \(\log R_j\) of \(\Delta_j\). Its logarithm can be enclosed to \(z\) fractional bits in \(\operatorname{poly}(L,z)\) work. Since \(0\le\log R_j\le\log b\), its variance is at most \((\log b)\Delta_j\). Independent draws therefore give additive error \(\eta>0\) with failure probability \(\rho\) in \(O(1+(\log b)^2\eta^{-2}\log(2/\rho))\) draws, allowing also a rounding margin of \(\eta/2\). The probability of a positive reading is at most \(\sum_{p^a\parallel b}p^{-(aj+1)}/(1+1/p)\), because a positive reading requires some \(K_p\ge aj+1\). For example it decreases exponentially in numerical \(j\) even at a fixed odd prime modulus. Efficient generation of the exact coupled depths permits very small mean increments, while relative estimation from sample averages depends on their scale.
