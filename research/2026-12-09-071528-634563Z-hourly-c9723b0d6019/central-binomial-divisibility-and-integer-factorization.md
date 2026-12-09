# Central binomial divisibility and integer factorization

Given binary integers \(m\ge2\) and \(u\ge0\), consider the bit
\[
                  A(m,u)={\bf1}\{m\mid C_u\},\qquad C_u=\binom{2u}{u}.
\]
Complete factorization reduces to this bit by a Las Vegas algorithm with expected polynomial work outside the queries. Their bit lengths are at most an absolute constant times the original bit length. Conversely the factors of \(m\) suffice to compute \(A(m,u)\) in deterministic polynomial time at every \(u\). This preserves an expected bit bound of \(\exp(O(L^{1/4}(\log L)^{3/4}))\) on inputs of \(L\) bits.

For \(u>0\), symmetry gives \(\sum_{j=0}^{u}\binom{2u}{j}=2^{2u-1}+C_u/2\). For odd \(m\), the bit equivalently asks whether the inclusive midpoint sum equals \(2^{2u-1}\) modulo \(m\). At \(u=0\) we use \(C_0=1\).

## Finding a factor at a change of bit

Remove powers of 2, finish prime inputs and handle perfect powers by factoring the base and restoring multiplicities. Let \(n\) be an odd residual with at least two distinct prime factors. For any integer \(d\ge2\) put
\[
 c_d(v)=\sum_{j\ge1}\left(\left\lfloor {2v}/{d^j}\right\rfloor
                               -2\left\lfloor {v}/{d^j}\right\rfloor\right).
\]
Each summand records whether doubling the lowest \(j\) base-\(d\) digits produces a carry out of that block. For a prime \(p\), the factorial valuation formula gives \(v_p(C_v)=c_p(v)\). For the composite base \(n\), the same floor sum is directly computable. Define \(W(v)= A(n^{1+c_n(v)},v)\).

Given an index \(u\) with \(W(u)=1\), bisect from \(W(0)=0\), retaining endpoints with opposite bits. This takes \(O(1+\log(1+u))\) queries and ends at consecutive \(v,v+1\) with different bits regardless of the intervening pattern.

For \(x>0\), let \(s_n(x)\) be the largest \(t\) with \(n^t\mid x\). Summing the floor increments at \(2v+1,2v+2,v+1\) and using oddness of \(n\) gives
\[
             c_n(v+1)-c_n(v)=s_n(2v+1)-s_n(v+1).
\]
Strip all powers of \(n\) from \(2v+1\) and \(v+1\), then take the gcd of each remainder with \(n\). A nonunit gives a proper divisor. If both remainders were units, the recurrence \(C_{v+1}/C_v=2(2v+1)/(v+1)\) would give
\[
               v_p(C_{v+1})-v_p(C_v)=a[c_n(v+1)-c_n(v)]
\]
for each \(p^a\parallel n\). All the inequalities \(v_p(C_v)\ge a(1+c_n(v))\) would keep their truth values at \(v+1\), contradicting the change in \(W\). The test thus covers steps at which the numerator or denominator contains \(n\) itself.

## A positive endpoint for every residual

Fix \(H=1024\) and \(D=6\cdot256\). Draw \(D\) independent uniform integers \(t_i\) in \([0,(n-1)/2]\) and set \(u=\sum_{i=0}^{D-1}t_i n^i\). Doubling \(u\) creates no base-\(n\) carry, so \(W(u)=A(n,u)\). We prove \(n\mid C_u\) with probability at least \(1/2\). For each \(p^a\parallel n\) it suffices that at least \(a\) digits of \(u\) in base \(p\) are strictly larger than \((p-1)/2\). Each such digit forces a separate carry. The sampler needs only \(n\).

**Prime powers \(p^a\le n^{1/H}\).** Put \(x=\log n/\log p\) and \(k=\lfloor\log_p(n/2)\rfloor\). Then \(x\ge Ha\), \(k\ge x-2\), and \(a\le k/6\). Conditional on all \(t_i\) for \(i>0\), the lowest \(k\) base-\(p\) digits represent a translate of \(t_0\bmod p^k\). Each residue has probability at most \(2/p^k\), since the length \((n+1)/2\) of the sampling interval is at least \(p^k\). Under the uniform law modulo \(p^k\), the high-digit count is binomial with \(k\) trials and success probability \((p-1)/(2p)\ge1/3\). A Chernoff bound at half the mean gives actual failure probability at most \(2e^{-k/24}\). Since \(\sum_{p\mid n}1/x\le1\), all these failure probabilities sum to at most \(2e^{2/24}\sup_{x\ge H}x e^{-x/24}<1/8\).

**Prime powers \(P=p^a>n^{1/H}\).** There are at most \(H\) of these. Write \(n=Ps\), with \(s\ge3\) and \(p\nmid s\). Conditional on \(t_0,\ldots,t_{i-1}\), block \(i\) of \(a\) base-\(p\) digits, numbered from zero, represents
\[
 \left\lfloor \frac{\sum_{j<i}t_j n^j}{P^i}\right\rfloor+s^i t_i \pmod P.
\]
All later terms are multiples of \(P^{i+1}\). Each residue of \(t_i\bmod P\) has probability at least \(1/(2P)\), since \((n+1)/2\ge P\). Translation and multiplication by \(s^i\) preserve this bound. In a uniform block the count \(Y\) of high digits is at most \(a\) and has mean at least \(a/3\). Bounding the mean on the two events gives \(\Pr(Y\ge a/6)\ge1/5\). For the actual block the conditional probability of at least \(a/6\) high digits is at least \(1/10\).

Split the \(D\) blocks into six groups of 256. The probability that a group contains no successful block is at most \((9/10)^{256}\) by successive conditioning. A success in each group forces at least \(a\) carries. The union bound over groups and large prime powers gives failure probability at most \(6H(9/10)^{256}<1/8\). Together the two estimates prove the endpoint guarantee for every residual, without an independence assumption across primes.

## Bit work and the reverse computation

Try fresh endpoints until one succeeds, then use bisection and verify the factor by division. The expected number of endpoint trials is less than two. Each takes polynomial bit work outside the query, including unbiased sampling by rejection. Throughout, \(v\le u<n^D\) and \(2u<n^D\), so \(c_n(v)\le D\). The modulus \(n^{1+c_n(v)}\) and the index both have \(O(D\log n)\) bits. Each split costs \(O(D\log n)\) expected queries, and recursion produces the full prime factorization with polynomial overhead. Conversely, given the factors of \(m\), check \(c_p(u)\ge a\) for every \(p^a\parallel m\) using integer divisions. This works for arbitrary binary \(u\).

Ford and Konyagin study the density over \(n\) for which \(n^\ell\mid C_n\). Here the endpoint argument fixes any residual \(n\) and samples an auxiliary index \(u\), and the bisection queries related moduli. The open computational step is evaluating this divisibility bit on an unfactored modulus within the target time. [Ford and Konyagin, *Divisibility of the central binomial coefficient*](https://arxiv.org/abs/1909.03903)

For \(C_u\) specifically, a different argument keeps the modulus equal to \(n\) during each split and uses only \(u<n\). [Fixed-modulus midpoint proof](fixed-modulus-midpoint-divisibility.md)

## Other integral factorial ratios

Fix lists of positive integers with \(\sum_i a_i=\sum_j b_j\), and set
\[
 F(v)=\frac{\prod_i(a_iv)!}{\prod_j(b_jv)!},\qquad
 f(z)=\sum_i\lfloor a_i z\rfloor-\sum_j\lfloor b_j z\rfloor .
\]
Suppose \(f\ge0\) on \([0,1)\) and \(f\) is not identically zero. Then complete factoring and the bit \([m\mid F(v)]\) reduce to each other with the same asymptotic guarantees. The constants may depend on the fixed lists. This includes \((hv)!/(v!)^h\) for every fixed \(h\ge2\).

Balance makes \(f\) periodic of period one. Define \(\gamma_d(v)=\sum_{j\ge1} f(v/d^j)\). The factorial valuation formula gives \(v_p(F(v))=\gamma_p(v)\). Nonnegativity gives integral values of \(F\), and factored moduli give polynomial-time decisions. These floor sums appear in Landau's integrality criterion. [Bober, Theorem 3.1 and the valuation calculation in Section 3](https://arxiv.org/pdf/0709.1977#page=7)

Use the query \([n^{1+\gamma_n(v)}\mid F(v)]\). Write \(B\) for the largest list entry. The recurrence \(F(v+1)/F(v)\) has numerator factors \(a_i v+t\) for \(1\le t\le a_i\) and the corresponding denominator factors \(b_j v+t\). Summing floor increments shows that \(\gamma_n(v+1)-\gamma_n(v)\) is the sum of \(s_n\) on these numerator factors minus its sum on the denominator factors. Strip full powers of \(n\) and take gcds. If all remainders are units, every valuation at \(p\mid n\) changes by \(v_p(n)\) times this difference. A change of bit therefore gives a proper factor.

Choose a closed interval \(I\subset(0,1)\) of length \(\lambda>0\) on which \(f\ge1\). Such an interval exists since \(f\) is a right-continuous step function with finitely many jumps per period. Strip primes through \(\max(4B,4/\lambda)\) before the reduction and put \(\rho=\lambda/2\). For each remaining prime \(p\), at least a fraction \(\rho\) of its digits \(r\) have \([r/p,(r+1)/p]\subset I\). Each such digit contributes at least one to \(\gamma_p\) at its position, regardless of the less significant digits.

Draw each base-\(n\) digit from \(0,\ldots,\lfloor(n-1)/(2B)\rfloor\) uniformly and independently. The fractional part of \(u/n^j\) is at most \(1/(2B)\) for every \(j\), so \(\gamma_n(u)=0\). For \(p^a\le n^{1/H}\), let \(x=\log_p n\) and \(k=\lfloor\log_p(n/(2B))\rfloor\ge x-2\). The lowest \(k\) digits have the same pointwise upper bound \(2/p^k\). Choose \(H\) sufficiently large that \(a\le\rho k/2\) throughout this case. The probability of fewer than \(a\) contributing digits is at most \(2e^{-\rho k/8}\). Increasing \(H\) further makes \(2e^{\rho/4}\sup_{x\ge H}x e^{-\rho x/8}<1/8\), bounding the sum over small prime powers.

For each of the at most \(H\) larger blocks \(P=p^a\), the cofactor \(n/P\) has a prime factor exceeding \(4B\). The digit interval has at least \(P\) sites, so each conditional block law still assigns at least \(1/(2P)\) to each residue. A uniform block has at least \(\rho a/2\) contributing digits with probability at least \(\rho/2\), by its mean. Each actual block succeeds conditionally with probability at least \(\rho/4\). Use \(G=\lceil2/\rho\rceil\) groups of \(J\) blocks with \(HG(1-\rho/4)^J<1/8\). One success per group suffices for the exponent \(a\) as before. The resulting \(D=GJ\) is fixed. Start bisection at \(F(0)=1\) and a positive endpoint. Since \(f\) is bounded and vanishes on \([0,1/B)\), \(\gamma_n(v)=O(1)\) for \(v\le n^D\), with the constant depending only on the lists. All indices and moduli retain linear bit length.
