# Factoring with abundance queries of linear bit length

Let \(N\) have \(L=\operatorname{bitlen}(N)\) bits. Fix either the ordinary divisor sum \(F=\sigma\) or the Dedekind function \(F=\psi\), where \(\psi(n)=n\prod_{p\mid n}(1+1/p)\). Suppose a decision oracle on odd \(z\) says whether \(F(z)>2z\). Complete factorization of \(N\) uses \(O(L)\) adaptive oracle calls at integers of **\(O(L)\) bits**, with expected polynomial additional bit work. The padding is squarefree, coprime to the queried cofactor, and comes with its prime factorization. All random choices in constructing it are verified. For \(\psi\), the predicate is also the comparison \(H_1(z)>1\) for the parity expectation on weighted primitive rows. [Projective parity identity](logarithmic-parity-readings-of-weighted-projective-rows.md)

Shunia established the reduction from ordinary abundance decisions using coprime multipliers and a threshold between consecutive integers. His Corollary 5.3 combines deterministic query construction with randomized factor extraction and bounds the query lengths by \(O(L^2)\). We use his comparison principle. The linear length bound here comes from randomized construction of a prime in each of a sequence of shrinking relative intervals. The randomized running time concerns the construction itself as well as factor extraction. [Shunia, Theorem 1.2, Lemma 2.1 and Corollary 5.3](https://arxiv.org/html/2611.34242v1)

## Calibrating one bit

Initially strip primes through \(1000(L+1)^2\) by trial division, keeping the known part \(f\) and residual \(b\) coprime. Maintain their prime powers if further primes of \(b\) are discovered. For a comparison \(F(N)\ge n\), form \(k=\lceil n/F(f)\rceil\). If \(b=1\) the comparison is known. If \(b\) is prime, use \(F(b)=b+1\). Otherwise the comparison is \(F(b)\ge k\). For either choice of \(F\),
\[
       1<I(b):=F(b)/b\le\prod_{p\mid b}(1-1/p)^{-1}<1.01,
\]
since \(\sum_{p\mid b}2/p\le 2L/[1000(L+1)^2]\). Handle \(k\le b\) and \(k>1.01b\) directly. In the remaining case put
\[
       T=2b/(k-1/2),\qquad 2/1.01<T<2 .
\]
We construct \(m\) with \(P_m=\prod_{p\mid m}(1+1/p)\le T\) and \(0\le T/P_m-1\le1/(8b)\). Then \(F(bm)=mP_m F(b)\) and
\[
       k-\tfrac12\ \le\ 2b/P_m
          \ \le\ (k-\tfrac12)(1+1/(8b))\ <\ k-\tfrac14.
\]
Consequently one decision at \(z=bm\) resolves the comparison, with \(|F(z)-2z|\ge m/4\). Either convention at equality gives the same comparison.

Start with \(m=3\cdot5\cdot7\), for which \(P_m=64/35<T\). While \(P_m<T\), write \(u=(T/P_m-1)^{-1}\). Initially \(u>10\). If \(u\ge8b\), stop. Otherwise select a prime \(p\) with \(u\le p\le2u\) by the procedure below. Upon finding \(p\mid b\), strip its full power into \(f\) and begin the same comparison again with the updated residual. This uses no decision call. Across the entire computation there are at most \(L\) such discoveries. For \(p\nmid b\), multiply \(m\) by \(p\). Equality \(p=u\) finishes the construction exactly. Otherwise
\[
           u_{\rm next}=\frac{u(p+1)}{p-u}\ \ge 2u+1>p.
\]
Thus every selected prime is new, all later correction primes are greater, and \(P_m\) always stays below \(T\) until equality. The input and updates for \(u\) are exact rationals.

Run two searches in alternation. Sample uniform integers in
\([\,\lceil u\rceil,\ \lceil u\rceil+\lceil u^{3/4}\rceil\,]\) and test primality, and in the other search test consecutive integers starting at \(\lceil u\rceil\). Accept a verified prime at most \(2u\). Bertrand's postulate gives a candidate for the ascending search. For every sufficiently large \(u\), the short interval contains \(\gg u^{3/4}/\log u\) primes. The random search then costs \(O(\log u)\) primality tests in expectation, and even the ascending search can only return a prime with \(p-u\le 2u^{3/4}\). The bounded initial range has finite worst-case cost. The ceiling of a rational to the power \(3/4\) can be computed by integer power comparisons. [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=3)

The last tested \(u\) is below \(8b\), even if its update is much larger. On all paths, once \(u\) exceeds a fixed constant, \(u_{\rm next}\ge u^{9/8}\). Summing backwards over the logarithms of the tested values bounds \(\sum\log p=O(\log(2b))\). Smaller \(u\)'s cost only a fixed initial total by the doubling inequality. This proves the **per-query** length bound, including on paths with unusually many unsuccessful prime tests. Intermediate rational numerators and denominators also have \(O(L)\) bits, since \(P_m\) is a ratio of products of these primes and their successors. There are \(O(L)\) thresholds in integer binary search on \([1,N^2]\). Stored answers still apply to \(F(N)\) after any update of the known part \(f\).

## Using the resulting integer once

For \(F=\sigma\), one exact \(\sigma(N)\) suffices for randomized polynomial-time complete factorization by the algorithm of Bach, Miller and Shallit. Its computations use integer exponents and do not require factoring the supplied divisor sum. A time cap with constant success probability and exact verification can be used for a noisy decision source. [Bach, Miller and Shallit, *Sums of Divisors, Perfect Numbers and Factoring*](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf)

For \(F=\psi\), use the same \(E=\psi(N)=\prod_{p^a\parallel N}p^{a-1}(p+1)\) at every node of the factoring tree. It is a multiple of \(p+1\) for every prime divisor of \(N\). After handling 2, primality and perfect powers, let \(n\mid N\) have at least two distinct odd prime divisors \(p,r\). Draw \(d,A,B\) independently and uniformly modulo \(n\), and put \(w=A+BX\) in \((\mathbb Z/n)[X]/(X^2-d)\), with \(\bar w=A-BX\). If the gcd of its norm with \(n\) is proper, return that divisor. If it is \(n\), retry. Otherwise form \(y=w/\bar w\). Write \(E=2^s e\) with \(e\) odd. For \(0\le i\le s\), test the gcd of \(n\) with both coefficients of \(y^{2^i e}-1\). Keep a proper divisor if one occurs.

At the designated primes, \(d\) is a nonsquare with independent probabilities at least \(1/3\). On this event each local ring modulo the prime is a quadratic field. The two local \(w\)'s are nonzero with independent probabilities at least \(8/9\). In each field, \(w/\bar w\) is then uniform on the cyclic norm-one group, since the map from nonzero field elements has kernel the nonzero base-field elements. Its order divides \(p+1\) or \(r+1\). After raising to \(e\), the local elements are uniform on the respective 2-primary subgroups, both nontrivial. The exponent of two in the order of a uniform element of either such cyclic group has maximum point probability \(1/2\). The two exponents therefore differ with probability at least \(1/2\). In that event the gcd is divisible by one designated prime and coprime to the other at some step. A nonunit norm at a different prime already gives a proper gcd, and unit tests elsewhere leave the designated CRT components independent. This proves constant split probability and polynomial expected work. The two resulting factors can share primes. The same exponent \(E\) remains valid on both.

Verify primality and the final product. An exact decision source with uniform cost \(\exp(O((\log z)^{1/4}(\log\log z)^{3/4}))\) would thus imply all-input complete factorization at that cost in expectation. For independent randomized decisions with at least \(3/4\) success per call, use medians of \(O(\log(2L))\) decisions per comparison and a verified restart with polynomially capped factor extraction as above. This adds a logarithmic repetition factor to the number of calls. The comparison oracle remains the missing operation.
