# Factor recovery from fixed-order angle grids

Fix the same real function at every input size,
\[
 f(\theta)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
 \frac{\cos(2\pi xy\theta)}{x^{10}y^2},
 \qquad B(Q)=\sum_{h=0}^{Q-1} f(h/Q).
\]
For a positive integer \(N\) of bit length \(L\), complete factorization reduces to \(O(1+\log L)\) readings of \(B\). The sum of the binary lengths of the grid sizes is \(O(L)\). Each raw reading requires \(O(\log(2Q))\) fractional bits at conductor \(Q\). Additional bit work is expected polynomial in \(L\), with verified factors. Individual rational-angle evaluations have polynomial bit cost at these fixed orders. The reduction charges each complete-grid sum as a separate input operation. [Complete angle grids and their point evaluator](factorization-from-unmodulated-complete-angle-grids.md)

## The integer from one grid

Strip the factors 2 and 3 by exact division. For \(3\nmid Q\), put \(C=(1-3^{-10})(1-3^{-2})\zeta(10)\zeta(2)\). Orthogonality retains \(Q\mid xy\). At \(p^a\parallel Q\), the normalized local mass of pairs of valuations \(i+j\ge a\) is given by the independent geometric laws with ratios \(p^{-10},p^{-2}\). Summing first over \(j\), then multiplying by \(p^{2a}\), gives
\[
 \frac{Q B(Q)}{4C}=\prod_{p^a\parallel Q}
 \left(1+(1-p^{-2})\sum_{j=1}^a p^{-8j}\right).
\]
Indeed the local expression before simplification is \((1-p^{-10})\sum_{i=0}^{a-1}p^{-8i}+p^{-8a}\). The polynomial clearing the displayed factor's denominator \(p^{8a+2}\) is
\[
 A_a(X)=X^{8a+2}+(X^2-1)\sum_{i=0}^{a-1}X^{8i}.
\]
Since \(A_a(p)\equiv-1\bmod p\), this denominator is exact locally. The computable global clearing yields
\[
 K_Q=\frac{Q^{11}B(Q)}{4C}
     =\prod_{p^a\parallel Q}p^{2a-2}A_a(p).
\]
The normalized Euler product is at most \(\zeta(8)<2\), so \(K_Q<2Q^{10}\). Approximating both \(B(Q)\) and the fixed \(1<C<2\) to absolute error \(1/(64Q^{11})\) and rounding their scaled quotient recovers the integer. The even zeta values are fixed rational multiples of powers of \(\pi\).

For a primitive twelfth root \(\xi\), write \(t=\xi^2\) and \(y=\xi^8=-t\). Then \(t^2=t-1\), \(y^3=1\), and \(1+y+y^2=0\). Thus \(A_a(\xi)=ty^a+(t-1)\sum_{i<a}y^i\), with the sum starting at zero. Its three values for \(a=0,1,2\bmod3\) are \(t,0,t-1\). In particular \(\Phi_{12}(X)=X^4-X^2+1\) divides \(A_a(X)\) exactly for \(a=1\bmod3\). Given the two readings at \(Q=n,n^2\), the single integer \(K=K_nK_{n^2}\) is divisible by \(\Phi_{12}(p)\) for **every** \(p^a\parallel n\) with \(3\nmid a\). The two queries use the same point function.

## A local splitting trial

Let \(b\) be an odd divisor under consideration with at least two distinct prime divisors, all at least five. Suppose \(\Phi_{12}(p)\mid K\) for one of them. A trial below yields a divisor containing one prime and missing another with probability bounded below by an absolute constant. For any gcd \(d\) found, replace it by \(\gcd(b,d^L)\), which takes all the prime powers of \(b\) supported on \(d\). Accept a proper result greater than one. This form keeps both sides coprime. The local method of using subfields for cyclotomic indices with at most two distinct prime divisors is due to Bach and Shallit. We give the rank test for index 12 explicitly. [Bach and Shallit, *Factoring with Cyclotomic Polynomials*, pp. 215–216](https://www.ams.org/journals/mcom/1989-52-185/S0025-5718-1989-0947467-1/S0025-5718-1989-0947467-1.pdf#page=15)

First try a uniform \(z\bmod b\), its gcd, and for a unit the gcds of \(z^{K/2^i}-1\) with \(b\), for \(0\le i\le v_2(K)\). If some prime \(\ell\mid b\) has \(\ell-1\mid K\), this scalar trial already suffices. When another prime has its group order not dividing \(K\), \(z^K=1\) at the former and differs from one at the latter with conditional probability at least \(1/2\). When all the orders divide \(K\), the 2-adic order exponents of uniform units at two distinct primes differ with probability at least \(1/2\), since each individual distribution has maximum atom at most \(1/2\). The ladder separates the primes. A nonunit supported on a proper nonempty subset already splits \(b\), and the probability that a draw vanishes at every prime is at most \(1/5\). [Bach, Miller and Shallit, Theorem 3](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=3)

Also run the following trial, without needing to know which case holds. Over \(\mathbb Z/b\) form \(D\) by a uniform monic quadratic quotient. Over \(D\) form \(C_3,C_2\) by independent uniform monic cubic and quadratic quotients. In \(C_3\otimes_D C_2\) take a uniform element \(z\) and power it to \(K\). Arrange the six tensor coefficients over \(D\) as a \(3\times2\) matrix. Take the joint gcd of \(b\) and both base coordinates of every \(2\times2\) minor.

At the designated \(p\), require all three defining polynomials to be irreducible over the successive base fields. Then the tensor algebra is \(\mathbb F_{p^{12}}\) over \(D_p=\mathbb F_{p^2}\), since 3 and 2 are coprime. Products from \(\mathbb F_{p^6}^\times\) and \(\mathbb F_{p^4}^\times\) form a subgroup of index
\[
 \frac{(p^{12}-1)(p^2-1)}{(p^6-1)(p^4-1)}=\Phi_{12}(p).
\]
Every \(K\)-th power is a simple tensor or zero, so every minor vanishes.

In the remaining scalar case no prime divisor of \(b\) has \(\ell-1\mid K\). Choose any \(\ell\mid b\) different from \(p\). Require the first quadratic to be irreducible there and both subsequent polynomials to split into distinct linear factors over \(\mathbb F_{\ell^2}\). In the resulting evaluation bases the tensor is a \(3\times2\) matrix of independent uniform field entries before powering. Conditional on four entries in its top square being nonzero, their \(K\)-th powers are independent uniform elements of a subgroup of size at least two, since \(\ell^2-1\nmid K\). That square has nonzero determinant with probability at least \(1/2\). Basis changes preserve rank. To see the uniform probability bounds for these patterns, observe that over a field of size \(s\), the monic irreducible counts in degrees 2 and 3 are \((s^2-s)/2,(s^3-s)/3\), and the distinct fully split counts are \(\binom{s}{2},\binom{s}{3}\). The events at the two primes are independent by CRT. The joint gcd consequently contains \(p\) and misses \(\ell\) with constant probability. All algebras have fixed rank and binary powering uses \(O(\log K)\) multiplications.

## Grouping the cube layers

Start a layer with the remaining integer \(n\) and an exponent multiplier \(3^j\), initially one. Its two readings serve all splits in this layer. Maintain a partition into coprime factors of \(n\), so that each retained prime always carries its full valuation in \(n\). Recognize prime powers by exact integer roots and primality tests, and record their factors with multiplier \(3^j\). Set aside any other exact cube. Every block still active contains at least two distinct primes and some prime whose valuation in \(n\) is nonzero modulo three. It can therefore be split by repeated independent trials with the same \(K\). Once the partition is exhausted, multiply all set-aside cubes, take their exact cube root as the next \(n\), and multiply the exponent multiplier by three. Stop when no cube remains. A layer starting with an exact cube can skip its readings.

The next input is at most \(n^{1/3}\). The number of layers is \(O(1+\log L)\), and summing the lengths of both conductors over them costs \(O(L)\) by the geometric series. Each proper split increases the number of coprime blocks, which is at most \(L\) per layer. This gives expected polynomial additional work, including primality tests, exact roots, and final product verification. A joint evaluator priced in terms of the bit length of \(Q\) must still be charged at each actual grid, whose largest possible size is \(N^2\).
