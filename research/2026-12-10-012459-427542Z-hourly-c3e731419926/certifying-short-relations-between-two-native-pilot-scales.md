# Certifying short relations between two native pilot scales

Let \(n\ge2\), let \(m_1,m_2\) be written integers, and let \(R\ge0\) be an integer. The arithmetic question is whether
\[
             0\ne d=h_1m_1+h_2m_2,\qquad |h_1|,|h_2|\le R,\qquad
             C\varphi(n)\mid d
\]
for a supplied positive integer \(C\). In the native unit-trial experiment the waiting grid has size \(\varphi(n)\); \(C=JP\) tests the full discrete pilot period for mesh parameter \(J\) and clock period \(P\). Setting \(C=1\) tests the grid size alone. [Native unit trials and pilot dilations](native-unit-trials-and-finite-pilot-factor-recovery.md)

**Theorem.** An exact randomized algorithm returns a verified complete factorization of \(n\) or certifies the absence of every such relation. Its expected bit work is
\[
       (1+R)\log(2+R)\,\operatorname{poly}\!\left(
        \log(2n)+\log(2C)+\log(2+R)+\sum_i\log(2+|m_i|)\right).
\]
One can also decide the stated question exactly and return a witnessing pair whenever one exists within the same bound. All operations use the written integers and the modulus \(n\).

## Two lists of powers

In one attempt choose four independent uniform units \(a_1,\ldots,a_4\bmod n\). Gcd rejection realizes this in expected polynomial bit work: ordering the \(r\) distinct primes as \(p_i\ge i+1\) gives \(n/\varphi(n)\le r+1\). Put
\[
 K(u)=\left([u]_C,\ a_1^{\lfloor u/C\rfloor},\ldots,
                        a_4^{\lfloor u/C\rfloor}\pmod n\right),
\]
where brackets denote least nonnegative residue, and negative powers use modular inverses. Make the two sorted lists of these keys at \(u=h_1m_1\) and \(v=-h_2m_2\), for the full signed coefficient interval. Keep each written integer and its coefficient along with the key.

A common key satisfies \(u\equiv v\bmod C\), and all four units raised to the integer \(E=(u-v)/C\) give one. Conversely, these conditions imply that the keys match. In particular every actual relation in the theorem gives a match, even if \(C\) shares factors with \(\varphi(n)\). For each common key compare the extremes of the written integers on each side. A nonzero difference exists in this bucket precisely when some pair of its extremes differs. This examines at most four pairs per common key, including with repeated powers, zero scales, or a short exact integer relation \(h_1m_1+h_2m_2=0\).

If all matches have zero difference, return the four units as the absence certificate. A verifier checks that they are units and repeats the sorted comparison. Any \(C\varphi(n)\)-multiple difference would have survived the key test, so this certificate is conclusive on every attempt. If a nonzero difference is found, retain any one signed pair and set \(E=|u-v|/C>0\).

For general \(C\), one can compute every key by division and binary modular powering. The exponents have bit length \(O(\log(2+R)+\sum_i\log(2+|m_i|))\). At \(C=1\) each side can instead be traversed by modular multiplication after computing its initial powers and step. Each list has \(2R+1\) entries, sorting uses \(O((1+R)\log(2+R))\) comparisons, and scanning all shared buckets is linear.

## Turning a match into complete factors

Let \(\lambda(n)\) be the exponent of the finite abelian group of units. With probability at least \(1-\sum_{j=2}^\infty j^{-4}>0.89\), the least common multiple of the orders of the four selected units equals \(\lambda(n)\). Indeed, for each prime \(\ell\mid\lambda(n)\) the homomorphism \(a\mapsto a^{\lambda(n)/\ell}\) has nontrivial image of exponent \(\ell\). Missing the full \(\ell\)-part requires all four units to lie in its kernel, an event of probability at most \(\ell^{-4}\). Sum over the primes and use \(2^{-4}+\int_2^\infty x^{-4}\,dx<0.11\). No group orders are needed to run the test.

On this event every nonzero match provides a positive multiple \(E\) of \(\lambda(n)\), independently of how the match is chosen. Use the following capped completion test for every candidate \(E\). Extract the known power of two and handle certified primes or perfect powers by ordinary integer algorithms. If an unresolved odd divisor \(c\mid n\) has at least two distinct bases \(p,q\), write \(E=2^t v\) with \(v\) odd. Choose a fresh uniform \(a\in[1,c-1]\). A nonunit yields a proper gcd immediately. For a unit, test all \(\gcd(c,a^{2^iv}-1)\), \(0\le i\le t\), by repeated squaring. When \(\lambda(n)\mid E\), \(p-1\mid E\) by surjectivity of reduction onto the units modulo \(p\). At \(i=v_2(p-1)-1\) the equality to one modulo \(p\) is a fair bit, by cyclicity. The reduction at \(q\) is independent; differing equality bits yield a proper divisor of \(c\). This argument also applies when \(p^2\) or \(q^2\) divides \(c\). [Local order multiples and the gcd ladder](local-order-multiples-and-polynomial-exponent-coverage.md#converting-a-hit-probability-into-a-divisibility-guarantee)

Put \(L=\lceil\log_2(2n)\rceil\). Allow \(\lceil\log_2(16L)\rceil\) fresh ladder trials per unresolved node before ending the attempt. Run recursively after finding a proper split and verify primality of all resulting leaves and their product. There are at most \(L\) nodes needing a split, so a true exponent multiple completes the factorization with probability at least \(15/16\). A failed capped completion starts a fresh attempt with new units. Correctness is unconditional on every exit; the probability of exit per attempt exceeds \(0.8\). The work at completion, including on failed candidates, is polynomial in \(L\) and the bit length of \(E\). This proves the expected bound.

If factors are returned and the caller wants the actual relation decision, repeat the two lists with keys \([u]_{C\varphi(n)}\) and the same extreme-pair check. This gives a witness or an exact negative decision.

In a dyadic use of this certificate, an attempt at \(R=2^j\) reached with probability \(O(2^{-j})\) costs only a polynomial in the written lengths and \(j+1\) in expectation, using fresh randomness at that level. With at least one nonzero scale, the radius \(R=Cn\) already includes a genuine relation, since a single coefficient \(C\varphi(n)\) suffices. Thus at most \(O(\log(2Cn))\) dyadic levels are needed for that application. The certificate treats exact integer relations separately from nonzero differences divisible by the hidden period.
