# Recovering binomial divisibility from an adjacent change

Write \(C_x=\binom{2x}{x}\), \(B_m(x)=[m\mid C_x]\), and \(L_m=\lceil\log_2(m+1)\rceil\). On a dyadic prefix define the bit
\[
 J_M(h,v)=B_M(v)\mathbin{\rm XOR}B_M((v+1)\bmod 2^h),
 \qquad 0\le v<2^h .
\]
A query for one such bit at a related odd modulus suffices to evaluate \(B_m(x)\) or obtain a verified proper factor of \(m\), after stripping 2 and 3. All moduli and indices have \(O(L_m+\log(x+2))\) bits. This simulation also preserves inverse-polynomial mean accuracy and polynomial mean work under the dyadic distribution used for factor recovery.

## A marker at 3

For \(3\nmid m\) and \(z\equiv2\bmod3\), \(z\ge2\), set \(v=z-1\) and compute
\[
 a=1+v_3(C_v)
   =1+\sum_{j\ge1}\left(\left\lfloor\frac{2v}{3^j}\right\rfloor-
                     2\left\lfloor\frac v{3^j}\right\rfloor\right),
 \qquad M=3^a m .
\]
The recurrence \(C_z/C_v=2(2z-1)/z\) has numerator divisible by 3 and denominator prime to 3. Hence \(3^a\nmid C_v\) and \(3^a\mid C_z\). For the canonical order \(h=\lceil\log_2(z+1)\rceil\), the adjacent step from \(v\) ends at \(z<2^h\) and gives exactly
\[
                          J_M(h,v)=B_m(z).
\tag{1}
\]
Both the valuation and \(M\) take polynomial bit work. Every summand in the valuation is zero or one and vanishes when \(3^j>2v\), so \(3^a\le6v\). The marked-input interface must return the bit in (1). Returning the known divisor 3 of \(M\) gives no value for that bit.

## Moving an arbitrary index to a marker

In a factorization algorithm first divide out 2 and 3, handle primes and perfect powers by standard primality and integer-root tests, and handle residuals below 13 by direct division. It suffices to split a composite odd \(m\ge13\) prime to 3. The next argument applies to such \(m\) with any prime multiplicities. For \(x\le2\) use \(C_0=1,C_1=2,C_2=6\) directly.

For \(x\ge3\), call the step \(w\to w+1\) a cut if \(m\mid w+1\) or \(m\mid 2w+1\). These two public edge classes have residues \(m-1\) and \((m-1)/2\) modulo \(m\). Consecutive cuts have spacings \((m-1)/2\) and \((m+1)/2\). Choose \(z\equiv2\bmod3\) within two steps of \(x\), in the same component after deleting the cuts. Indeed the bracketing indices of residue 2 either equal \(x\) or differ from each other by three. There is at most one cut between them, so at least one bracketing index is accessible. Both candidates are at least two. Choose the smaller accessible candidate to fix the rule independently of the original prefix.

On the path take the two gcds \((m,w+1)\) and \((m,2w+1)\) separately at each step. A nonunit yields a proper divisor since the chosen path avoids cuts. If the two integers are units at every step, the same recurrence and oddness of \(m\) give \(B_m(x)=B_m(z)\). Use (1) once. This proves the exact decision-or-split claim without a bound on \(x\) relative to \(m\).

## Mean work and accuracy on the marked queries

At each marked modulus \(M\), sample \(h\) uniformly from \(0,\ldots,300L_M\), then \(v\) uniformly from \([0,2^h)\). Suppose the adjacent-answer interface has error probability at most \((L_M+2)^{-D}\) and mean work at most \(\mu_M\) on this distribution. It may be a repeatable bit interface, or may draw independent fresh coins on every invocation. Both assumptions concern the returned adjacent bit itself.

At the native modulus take \(s\in\{0,\ldots,300L_m\}\) and write \(W=2^s\). For \(x<W\) on a marked-query branch we have \(z\le x+2\le W+1\), \(h\le s+1\), and \(L_m+1\le L_M\le L_m+s+5\). The smallest prefixes use the direct answers where appropriate. In particular \(h\le300L_M\), including at the largest native scale. The distinct exponents \(a\) used on a fixed prefix belong to an explicitly bounded set of \(O(1+s)\) integers by \(3^a\le6v\). Every integer \(v=z-1\) has at most five possible preimages \(x\).

For a nonnegative function of a marked query let \(\bar e_{M,h}\) denote its uniform mean over \(v<2^h\), including internal randomness. Define the native contribution to be zero on the direct-answer and early-split branches. Discarding restrictions inside each group of queries gives
\[
 \frac1W\sum_{x<W}\mathbb E\, e_{M(x),h(x)}(v(x))
 \ \le\ 5\sum_{a}\sum_{h=0}^{s+1}\frac{2^h}{W}\,\bar e_{3^a m,h}.
\tag{2}
\]
Here the sum over \(a\) can be restricted to exponents actually used. The weights in the inner sum total less than four. Each marked prefix mean is at most \(300L_M+1\) times the corresponding marked mixture mean. Thus the native mean error on every prefix is \(O((L_m+2)^{2-D})\), and the corresponding mean evaluation cost, including arithmetic, is bounded by \(\operatorname{poly}(L_m)(1+\max_M\mu_M)\). For this cost bound the maximum need only range over moduli \(M=3^a m\) with \(1\le3^a\le6(2^{300L_m}+1)\).

Choose \(D\) larger by an absolute constant than the exponent required by the dyadic-prefix factorization theorem. This absorbs the factor in (2), including its absolute constant. Because \(z,a,h\) depend on \(m,x\) alone, repeated native addresses have the same answer law across all prefixes. In the fresh-coin case use independent invocations even for repeated addresses in one estimator. For the analysis assign the exact native bit on each early-split branch. An actual pass that reaches such a branch can immediately return its verified divisor. Up to that time its answers coincide with this simulated native interface.

The dyadic-prefix theorem uses banks of query pairs with marginally uniform native addresses at each scale. Inequality (2) bounds the expected work of each bank by linearity. Early termination only shortens a pass. Fresh passes retain the theorem's constant lower success bound. Verified recursion therefore gives complete factorization with polynomial overhead. A uniform marked-input mean-time bound \(L_M[1/4,O(1)]\) gives the corresponding factorization bound since \(\log M=O(\log m)\) at each split. Equation (1) requires a chosen, labeled adjacent pair. A sampler that returns only a lag hides that label. [Dyadic-prefix reduction, accuracy, and mean-work theorem](noisy-central-binomial-decisions-on-random-dyadic-prefixes.md)
