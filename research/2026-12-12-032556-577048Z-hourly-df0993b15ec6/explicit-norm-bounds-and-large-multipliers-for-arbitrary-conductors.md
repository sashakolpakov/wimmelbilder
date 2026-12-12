# Explicit norm bounds and large multipliers for arbitrary conductors

Alexander Kolpakov — Thanksgiving 2026

For any positive nonsquare integer \(Z\), odd \(N>1\) coprime to \(Z\), and given square root \(t^2=Z\bmod N\), one can deterministically return a proper factor of \(N\) or explicit coprime integers \(m,n\), with \(n\) a native unit, such that
\[
       m/n=t\bmod N,\qquad m^2-Zn^2=kN,\qquad 0<|k|\le 2\sqrt Z+1.
\]
The bit complexity and the written output size are polynomial in \(\log(2NZ)\). In particular, for any supplied \(f\) coprime to \(N\) and fixed squarefree \(D>1\), this gives \(|k|=O_D(f)\) on a prescribed root of \(Z=Df^2\). The proof requires no field or conductor factorization.

Use the ordinary continued fraction of \(\theta=(\sqrt Z-t)/N\) with \(0\le t<N\). Let \(r_i/n_i\) be its reduced convergents, with positive denominators. At the first \(n_i\ge\sqrt N\) check \((n_i,N)\). A proper gcd ends the computation. If the gcd is \(N\), take the next denominator, which is coprime to \(N\). Set \(m=tn_i+Nr_i\) at a unit denominator. Then \((m,n_i)=1\). Writing \(e=m-n_i\sqrt Z\), the convergent error bound gives \(|e|<N/n_{i+1}\). Thus
\[
 \frac{|m^2-Zn_i^2|}{N}
   \le 2\sqrt Z\frac{n_i}{n_{i+1}}+\frac{N}{n_{i+1}^2}
   \le 2\sqrt Z+1 .
\]
The numerator is a nonzero multiple of \(N\). This last divisibility also bounds the overshoot at every convergent with \(n_i\ge1\). Comparison with \(N\le |e|(2n_i\sqrt Z+|e|)\) gives \(n_{i+1}<2n_i\sqrt Z+N\). It applies before and after the first crossing, so the two required denominators have polynomial bit length. There are \(O(\log N)\) partial quotients up to the first crossing because every two denominators at least double after the initial step. Exact quadratic-surd arithmetic may compute each partial quotient by an integer square root and divisions, or using the fixed expression for \(\theta\) and the two most recent convergents. Their numerators, denominators, conjugates and squared comparison operands all have polynomial bit length.

## A fixed field and many primes in the conductor

Let \(p,q\) be distinct primes drawn uniformly from the primes \(1\bmod8\) in \([X,2X]\), and put \(N=pq\). Both primes split in \(\mathbb Q(\sqrt2)\). Choose \(f\) as the product of the first \(m\) odd primes with \(f\le X^{1-\delta}\), where \(0<\delta<1\) is fixed. For sufficiently large \(X\), the single public integer \(Z=2f^2<N\) is a native unit square on every such input. With probability at least
\[
       1-O_\delta\bigl(K(1+\log(2K))2^{-m}\bigr)
\]
there is no solution in integers, at any height, to \(m_0^2-Zn^2=kN\) for any \(0<|k|\le K\). The conclusion remains true when a native root is supplied.

Indeed, at every prime \(\ell\mid f\) not dividing \(k\), the local equality forces \((N/\ell)=(k/\ell)\) in Legendre symbols. A fixed \(k\) can accommodate at most \(2^{\omega((k,f))}\) vectors of the \(m\) conductor signs. The sum over both signs of \(1\le |k|\le K\) is at most \(2K(1+\log K)\), by summing the positive divisor count. For fixed \(p\), a given target vector for the remaining prime, with \(q=1\bmod8\), selects exactly \(\varphi(f)/2^m\) unit classes modulo \(8f\). The prime number theorem in the fixed class modulo 8 gives \(\asymp X/\log X\) choices of \(q\), even with \(p\) excluded. Brun–Titchmarsh gives \(O_\delta(X/(\varphi(8f)\log X))\) primes in each selected class. This proves the estimate. It specializes the conductor-sign count to a predeclared radicand that splits everywhere in the chosen population. [Ramified signatures and their incidence](https://github.com/sashakolpakov/wimmelbilder/blob/dd891502a28a84ce4e54d2151baa22e028651a34/research/2026-12-12-030248-388329Z-hourly-7712ac283519/ramified-obstructions-to-small-pell-multipliers-on-native-squares.md) · [Montgomery and Vaughan, *The large sieve*, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)

For example, take \(m=\lfloor c\log X/\log\log X\rfloor\) with sufficiently small fixed \(c>0\), and \(K=\lfloor2^{m/2}\rfloor\). The prime number theorem gives \(\log f=(1+o(1))m\log m\). The chance of a solution with such a multiplier tends to zero, and this \(K\) exceeds \(\exp(C(\log N)^{1/4}(\log\log N)^{3/4})\) for every fixed \(C\). The sampled pairs belong to a fixed positive-density residue condition among all distinct balanced prime pairs. This is an estimate for the fixed choice of \(Z\), not for radicands drawn uniformly from the native squares. Binary encoding of a large multiplier can still be short. The estimate concerns its numerical size.

The verifier exercises 1,052 exact continued-fraction inputs, including nontrivial lifts of the canonical radicand and nonsquarefree moduli. It returns 824 primitive witnesses and 228 proper factors. A separate check uses \(f=4{,}849{,}845\), the product of the seven odd primes through 19. Of the 276 distinct pairs from the first 24 primes \(1\bmod8\) above \(2f\), 258 have local obstructions for all six signed multipliers through 3. Every pair has \(2f^2<N\). The finite count uses only the stated congruence obstructions. [Verifier](check_arbitrary_conductor_pell_windows.py) · [Recorded output](check_arbitrary_conductor_pell_windows.json)
