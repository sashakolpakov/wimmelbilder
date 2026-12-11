# Powers of the input in random-shift norm tests on balanced prime pairs

Fix a large real \(X\). Set \(L=\log X\) and \(Q=L^{1/4}(\log L)^{3/4}\). Let \(N=pq\) range over distinct primes \(p,q\in(X,2X]\). Given \(N\), choose any finite free commutative unital algebra over \(\mathbb Z/N\), a pair \(u,v\) in it, and an exponent \(E=N^j\). The dimension is at most \(R\) and \(1\le j\le J\). Make all these choices before drawing a fresh uniform scalar \(c\). Suppose \(R,J,1/\eta\le e^{C_0Q}\) for a common constant \(C_0\).

The fraction of such prime pairs for which some choice can satisfy
\[
 \Pr_c\big[\det m_{(c+u)^E-(c+v)}\ \text{is a nonunit}\big]\ge\eta
\]
is at most \(\exp(-c_0 L\log L/Q)\) for all sufficiently large \(X\), with \(c_0>0\) depending only on \(C_0\). The choice may vary arbitrarily across inputs. This estimate applies to the final multiplication determinant. The leading coefficients encountered during polynomial division have a separate success event.

**Proof.** The local estimate in the [finite-algebra shift theorem](https://github.com/sashakolpakov/wimmelbilder/blob/ddd8c67c68707501c72b22c56c0140d5ca008cb8/research/2026-12-11-195115-685053Z-hourly-16213bab0720/random-scalar-shifts-in-finite-algebra-power-tests.md) is
\[
 \Pr[\text{nonunit at }p]\le
 R\frac{\gcd(E-1,p-1)}{p-1}+5R/\sqrt p.
\]
For large \(X\), the error is below \(\eta/4\). At one witnessing prime the left side is at least \(\eta/2\). Orient the pair so that this prime is \(p\). Then \(p-1=ad\) with \(a\le A=\lceil4R/\eta\rceil\) and \(d\mid E-1\). Since \(p\equiv1\bmod d\), we have \(d\mid q^j-1\).

For each fixed partner \(q\) put \(D_q=\prod_{1\le i\le J}(q^i-1)\). This positive integer contains all possible divisors \(d\) regardless of how \(j\) was selected. Its logarithm is \(O(J^2L)\). For an upper bound allow every positive integer \(d\le2X\) supported on the primes of \(D_q\), even at higher multiplicities. For \(0<\rho<1/2\) their number is at most
\[
  (2X)^{1-\rho}\prod_{\ell\mid D_q\atop \ell\text{ prime}}
       (1-\ell^{-1+\rho})^{-1}.
\]
There are at most \(s=\lfloor\log_2 D_q\rfloor\) contributing primes. Bound them from below by the integers \(2,\ldots,s+1\) in increasing order. The logarithm of the product is \(O((s+1)^\rho/\rho)\) by summing \(k^{-1+\rho}\). Choose \(\rho=\log L/(C Q)\) with \(C\) large enough in terms of \(C_0\) that \((s+1)^\rho\le L^{1/8}\). The logarithm of the product is then \(o(\rho L)\). Allowing all \(a\le A\) increases the logarithm by only \(O(Q)\). Thus the number of possible integer partners \(p\) witnessing the event is at most \(X\exp(-\Omega(\rho L))\) for each fixed \(q\). Sum these directed bounds over prime \(q\), allow both orientations, and divide by the prime-pair population. The prime number theorem gives \(\asymp X/\log X\) primes in the interval, and the logarithmic factor is absorbed in the bound. This proves the claim. A witness at a specified fixed \(q\) is counted by reversing the roles, rather than by using its bound for witnesses at \(p\).

**The AKS exponent.** For \(E=N\) specifically, \(\gcd(E-1,p-1)=g=\gcd(p-1,q-1)\) at either prime. In the quotient by \(X^r-1\) the native linear component \(X=1\) alone contributes exactly \((g+1)/p\) to the local probability via \((c+1)^N=c+1\). The direction of this implication gives a lower bound for the entire algebra, whose upper bound was used above. In this special case one can count the pairs directly. A high-density pair has \(g\ge X/O(A)\) for large \(X\). The union over possible common divisors \(k\ge X/O(A)\) costs \(O(AX)\) ordered integer pairs, by summing \((2X/k)^2\) up to \(2X\). Thus the exceptional prime-pair fraction in this case is \(O(A(\log X)^2/X)\).

**Other short periods.** The same counting argument gives a separate consequence for an event that forces a relation
\[
  p-1\mid hN^j-e,\qquad 1\le h\le U,\quad |e|\le U,\quad 1\le j\le J
\]
at one prime, where \(U\le\exp(C_0 Q)\). Replace the product used in the proof by \(\prod_{i=1}^J\prod_{h=1}^{\lfloor U\rfloor}\prod_{|e|\le U}(h q^i-e)\), with integer indices. Its factors are positive for large \(X\) because \(q>U\); its logarithm is \(O(U^2 J(\log(2U)+JL))\). The relation puts the entire integer \(p-1\) among the supported divisors. The proof now gives the same exceptional fraction with \(a=1\). This extension applies to formats for which that short period has separately been proved. Even divisibility by a product of candidate periods suffices here. At every prime dividing \(p-1\), replacing \(N=pq\) by \(q\) preserves each candidate modulo that prime. Hence the prime support is still contained in the displayed product, which is all that the count uses.

The estimate is unconditional for the stated uniform-shift test. Its proof supplies neither a restriction on arbitrary adaptive exponents outside the family \(N^j\) nor a success estimate for a short list of prescribed shifts.
