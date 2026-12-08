# A quotient recurrence for the normalized Gauss determinant

The logarithm of the Gauss determinant has a Dirichlet convolution with a public summatory input. At dyadic precision the input is paid by the odd-factorial evaluator. The quotient recurrence below costs \(\widetilde O(N^{2/3}\operatorname{poly}(k+\log N))\) bit work and does not reach the quarter-exponential target. There is also an explicit discontinuity of the determinant's first informative digit as a function of the dyadic modulus class. [Determinant product and dyadic factorials](dyadic-gcd-products-and-factorial-batching.md)

## Normalization and precision

For odd \(n\), let \(h(n)=\ell_2(n)/\ell_2(5)\), where \(\ell_2\) is the odd-unit logarithm with \(\ell_2(-1)=0\). It is completely additive and integral, with \(v_2(\ell_2(5))=2\). Use Dirichlet convolution on the odd positive integers and put \(\Lambda_h=\mu*h\). The identity \(h=\mathbf1*\Lambda_h\) says that \(\Lambda_h(p^j)=h(p)\) for every odd prime power \(p^j\), and the other values vanish. Define
\[
A(n)=\sum_{d\mid n}(n/d)\Lambda_h(d).
\]
The [exact gcd-product exponents](dyadic-gcd-products-and-factorial-batching.md#exact-exponents-and-the-factorial-gcd-operation) give
\[
2h(D_0(N))=N h(N)+A(N).
\tag{1}
\]
In fact, \(h(G_N)=\frac12\sum_{p^a\Vert N}h(p)\sum_{j=1}^a(N/p^j-1)\) and \(D_0(N)=N^{(N+1)/2}G_N\). The numerator in (1) is even, either by this identity or by reducing the divisor sum modulo two. The normalized quantity \(A(N)/N=\sum_{d\mid N}\Lambda_h(d)/d\) is additive on coprime moduli; its contribution at \(p^a\) is \(h(p)\sum_{j=1}^a p^{-j}\).

To compute \(D_0(N)\bmod 2^k\) for \(k\ge3\), use \(A(N)\) and \(h(N)\) modulo \(2^{k-1}\), divide the even numerator of (1) by two, then take the power of five with exponent modulo \(2^{k-2}\). The order of five modulo \(2^k\) is \(2^{k-2}\), since \(v_2(5^{2^t}-1)=2+t\) by repeated squaring. Restore the sign from \(D_0(N)\bmod4\). The odd-unit logarithm in (1) determines the principal unit part.

## A fully paid summatory evaluator

Set \(w=k-1\), and perform the arithmetic below modulo \(2^w\). Let
\[
L(x)=\sum_{\substack{d\le x\\d\text{ odd}}}\Lambda_h(d),\qquad
\Phi(x)=\sum_{\substack{n\le x\\n\text{ odd}}}h(n)=h(U(x)),
\]
where \(U(x)\) is the ordinary odd factorial. To compute \(\Phi(x)\), the dyadic factorial evaluator gives \(U(x)\bmod2^{w+2}\) in polynomial bit work in \(w+\log(x+2)\). The odd logarithm at that precision and division by \(\ell_2(5)\) retain exactly the required \(w\) bits. Sum \(h=\mathbf1*\Lambda_h\) to obtain
\[
L(x)=\Phi(x)-\sum_{\substack{3\le a\le x\\a\ {\rm odd}}}L(\lfloor x/a\rfloor).
\tag{2}
\]
Group the sum over constant quotients of \(\lfloor x/a\rfloor\). An interval uses one smaller state and the number of odd indices in the interval. No auxiliary unknown coefficient is used.

For the final summatory output,
\[
C(X):=\sum_{\substack{n\le X\\n\ {\rm odd}}}A(n)
       =\sum_{\substack{d\le X\\d\ {\rm odd}}}
          \Lambda_h(d)\left\lceil \frac{\lfloor X/d\rfloor}{2}\right\rceil^2.
\tag{3}
\]
The weight is the sum of the odd positive integers through \(\lfloor X/d\rfloor\). Grouping again, each interval uses the difference of two \(L\) prefixes and one public weight. Then \(A(N)=C(N)-C(N-1)\).

Sieve the odd primes through a cutoff \(Y\), evaluate their \(h(p)\bmod2^w\), mark their powers through \(Y\), and take prefix sums. This costs \(\widetilde O(Y\operatorname{poly}(w+\log N))\) bits of work, including the logarithms. Large states for either \(X=N\) or \(X=N-1\) are \(\lfloor X/i\rfloor>Y\). The set is closed under further floor quotients above \(Y\), and contains the right endpoints of the grouped intervals in (3) above \(Y\). With memoization or increasing-state order, the number of intervals processed by (2) is at most
\[
O\left(\sum_{i\le X/Y}\sqrt{X/i}\right)=O(X/\sqrt Y).
\]
The two final sums cost \(O(\sqrt N)\) additional interval visits. Group construction uses binary divisions and the modular accumulator uses \(w\) bits. The paid work is \(\widetilde O((Y+N/\sqrt Y)\operatorname{poly}(k+\log N))\), with \(Y\asymp N^{2/3}\) giving the bound above. This is a recurrence for the logarithm of the determinant, distinct from the [summatory character-trace recurrence](reciprocity-and-dirichlet-quotients-for-the-gauss-trace.md#a-paid-summatory-recurrence). Directly differencing the two divisor sums in (3) leaves precisely the indices \(d\mid N\). Efficiently listing only those indices would require a different operation.

For the sign, [the mod-four determinant formula](frobenius-digit-states-for-the-gauss-determinant.md#norm-recurrence-and-the-first-two-residues) gives \(D_0(N)\equiv\prod_{p^a\Vert N}p^{\lfloor a/2\rfloor}\bmod4\). This sign alone is evaluable in \(\widetilde O(N^{1/6}\operatorname{poly}(\log N))\) bit work using [consecutive gcd batching](interval-gauss-readings-and-the-first-divisor.md). On the current odd cofactor \(M\), test all indices through \(\lfloor M^{1/3}\rfloor\) using blocks of length on the order of \(M^{1/6}\). Scan the first nonunit block in increasing order to find the smallest prime factor, strip its exact power, and apply its sign contribution. If no block is nonunit, \(M\) has at most two prime factors counted with multiplicity. At this branch its remaining square-part root is \(\sqrt M\) if it is an exact square, and one otherwise. Successive stripping steps shrink \(M\) by at least three. The sign is therefore fully priced and is smaller than the logarithm work of the displayed implementation.

## Limitation of dyadic residue-class interpolation

For every \(x\in\mathbb Z_2\) with \(x\equiv5\pmod{16}\), there are positive exponents \(a_t,b_t\equiv1\pmod4\) with \(5^{a_t}\to x\) and \(21^{b_t}\to x\) in \(\mathbb Z_2\). Both bases generate the residues \(1\bmod4\) modulo \(2^t\), by the same squaring valuation used for five. Their powers modulo sixteen force the specified exponent classes. The exponents may be made arbitrarily large by adding multiples of the explicit orders.

For \(N=5^a\) in this sequence, each summand of \(v_5(G_N)\) in the half-range formula is even. Thus \(G_N\equiv1\pmod8\) and \(D_0(N)\equiv5\pmod8\). For \(N=21^b=3^b7^b\), \(N\equiv1\pmod4\) and both prime bases are \(3\bmod4\). For each prime, the summand \((N/p^i-1)/2\) is odd exactly when \(i\) is odd. Both exponents are odd since the number of odd indices is \((b+1)/2\), odd when \(b\equiv1\pmod4\). Hence \(G_N\equiv3\cdot7\equiv5\pmod8\), and \(D_0(N)\equiv1\pmod8\). To obtain non-perfect-power sequences with the same prescribed limit \(x\), first choose the powers to approach \(x/17\), which is still five modulo sixteen, and then multiply each modulus by seventeen. For coprime odd \(n,m\), equation (1) together with the mod-four sign gives \(D_0(nm)=D_0(n)^mD_0(m)^n\). Since \(D_0(17)=17^9\equiv1\pmod8\), multiplication by seventeen preserves each displayed residue and introduces a prime of exponent one.

Consequently the determinant residue modulo eight has no continuous extension of its values as a function of the dyadic class of the modulus on this open class. This rules out deriving the digit by a stable dyadic residue-class interpolation alone, including on the displayed non-perfect-power inputs. It does not bound algorithms using the full integer input or additional arithmetic properties. The aggregate recurrence above uses full binary endpoints and its paid state count remains above the target.

## The same issue on distinct semiprimes

The discontinuity persists when the domain is restricted to products of two distinct odd primes. Fix \(b\ge3\) and an odd residue \(R\equiv5\pmod8\). Choose primes in either of the following pairs of classes modulo \(2^b\):
\[
 (p,q)\equiv(1,R),\qquad
 (p,q)\equiv(3,R\cdot3^{-1}).
\]
All four classes are coprime to the modulus, so each contains infinitely many primes by [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1). The two primes within each pair have different residues modulo eight and are therefore distinct. Both products are congruent to \(R\pmod{2^b}\). The [squarefree mod-eight formula](frobenius-digit-states-for-the-gauss-determinant.md#norm-recurrence-and-the-first-two-residues), \(D_0(N)\equiv\prod_{p\mid N,\ p\equiv1\ (4)}p\pmod8\), gives five for the first family, whose prime residues are one and five, and one for the second, whose prime residues are three and seven.

For any fixed distinct-prime semiprime \(N_0\equiv5\pmod8\), take \(R=N_0\bmod2^b\) and choose a member of the family having the opposite determinant digit for each increasing \(b\). The resulting semiprimes converge dyadically to \(N_0\), whereas their determinant digits do not. Thus this digit is not continuous even on that semiprime domain. The argument asserts existence, without a balanced-prime window or a prime-search cost. It is not a running-time lower bound: an algorithm reading the full binary integer need not define a continuous function on \(\mathbb Z_2\).
