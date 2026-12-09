# Reciprocity and Dirichlet quotients for the Gauss trace

Reciprocity makes the character in the constant-coefficient divisor sum explicitly periodic. It gives a finite quotient recurrence for the trace without supplied factors, but even with a short character period that recurrence costs \(\widetilde O(N^{2/3})\). The first informative dyadic digit can also be written as a linear floor sum with a gcd weight. Ordinary floor-sum compression evaluates its unweighted part. [The exact trace target](one-constant-coefficient-for-all-odd-inputs.md) · [Public linear inversion and floor sums](public-inversion-counts-and-short-local-relations.md)

Let \(N>1\) be odd and \(1\le u<N\) a unit. The trace target is
\[
 S(u,N)=N[X^0]R_u=\sum_{m\mid N}\varphi(m)(u/m),
 \qquad R_u=P_u/P_1 .
\]
Write \(u=2^\alpha v\) with \(v\) odd. A public period for the character is \(f=4u\). On units \(m\bmod f\), reciprocity gives
\[
 \chi(m)=(2/m)^\alpha(-1)^{((v-1)/2)((m-1)/2)}(m/v).
\]
Set \(\chi(m)=0\) off the units. This defines a completely multiplicative, periodic function, and for all \(m\mid N\) its value is \((u/m)\). The powers of two in \(f\) include modulus eight when \(\alpha>0\). No squarefree-part computation of \(u\) is needed to use this period.

## A convolution formula and the first dyadic digit

For \(n\ge1\), define \(S_\chi(n)=\sum_{m\mid n}\varphi(m)\chi(m)\). Complete multiplicativity and the identity \(\varphi={\rm id}*\mu\) give
\[
 S_\chi=1*({\rm id}\,\chi)*(\mu\chi).
\]
In particular
\[
 \frac{S(u,N)}N=\chi(N)\sum_{d\mid N}
             \frac{\prod_{p\mid d}(1-\chi(p))}{d\,\chi(d)}.       \tag{1}
\]
Indeed \((1*(\mu\chi))(d)\) is the displayed product. Modulo \(2^k\), only divisors with fewer than \(k\) distinct negative-character primes survive. The omitted divisors vanish because each supported distinct prime contributes a factor of two. This truncation still requires the relevant primes and their powers when one evaluates the remaining terms by (1).

There is a short expression for the first digit. For a prime power \(p^e\parallel N\) with \(\chi(p)=-1\), its contribution to the normalized trace is
\[
       (-1)^e\left(1+2\sum_{j=1}^e(-1)^j p^{-j}\right).
\]
If \(p\equiv1\bmod4\), the sum modulo four is zero for even \(e\) and \(-1\) for odd \(e\), giving one modulo eight in either case. If \(p\equiv3\bmod4\), the terms in the sum are each one modulo four, and the factor is \((-1)^e(1+2e)\bmod8\). Thus
\[
 [X^0]R_u\equiv
 1+4\sum_{\substack{p^e\parallel N\\p\equiv3\bmod4,\ \chi(p)=-1}}
                       \lceil e/2\rceil\pmod8.                  \tag{2}
\]
In particular its reduction modulo four is always one. For example, at \(u=N-1\) and squarefree \(N\), the parity in (2) is the parity of the number of primes \(3\bmod4\), already given by \(N\bmod4\). At a general \(u\), the intersection of the negative-character primes with the \(3\bmod4\) primes is extra data.

## The gcd-weighted linear floor sum

Let \(K=(N-1)/2\) and \(U=\{1\le j\le K:[uj]_N>N/2\}\), where \([\,\cdot\,]_N\) denotes the least residue. Put \(L=|U|\) and
\[
                         G=\sum_{j\in U}\gcd(j,N).
\]
The unweighted \(L\) is a difference of two linear floor sums, using the indicator \(\lfloor 2uj/N\rfloor-2\lfloor uj/N\rfloor\), and is computable by Euclidean floor-sum recursion. The negative pair representatives in the finite-product quotient identity correspond bijectively to \(U\) and have the same gcds. Multiplying their projector factors and using \(D_aD_b=D_{\gcd(a,b)}\) gives
\[
 S(u,N)\equiv (u/N)
           \left(N-2G+4\binom L2\right)\pmod8.                   \tag{3}
\]
Indeed the constant coefficient of \(D_g\) is \(g/N\). Every pair gcd is odd, so the quadratic term modulo eight only counts pairs. Hence evaluating the first informative digit in (2) is equivalent to evaluating \(G\bmod4\) after the paid unweighted floor terms. Equation (3) adds a gcd weight even though the upper-half test itself is linear. [Finite product and projector identities](finite-product-ratios-and-primitive-projectors.md#a-finite-product-for-every-order)

More generally, let \(L_d=\#\{j\in U:d\mid j\}\) for a divisor \(d\mid N\). At each supplied \(d\), it is the same unweighted floor count at modulus \(N/d\), on \(1,\ldots,(N/d-1)/2\). Expansion of the finite product at precision \(2^k\) gives
\[
 S(u,N)\equiv (u/N)\sum_{a=0}^{k-1}(-2)^a
                       \sum_{d\mid N}\varphi(d)\binom{L_d}{a}
                         \pmod{2^k}.                             \tag{4}
\]
For \(a\ge1\), expand each joint gcd as a sum of \(\varphi(d)\) over divisors of that gcd, and count \(a\)-subsets of the qualifying \(L_d\) indices. For \(a=0\) the inner sum is \(N\). Every individual \(L_d\) is paid, but the divisor-indexed sum in (4) remains. This does not assert that another Euclidean recurrence is impossible.

## A paid summatory recurrence

The convolution does yield an exact computation without first listing the divisors of \(N\). Define
\[
 A_\chi(x)=\sum_{n\le x}\chi(n),\qquad
 B_\chi(x)=\sum_{n\le x}n\chi(n),\qquad
 M_\chi(x)=\sum_{n\le x}\mu(n)\chi(n),\qquad
 H_\chi(x)=\sum_{n\le x}n\chi(n)\lfloor x/n\rfloor .
\]
Building prefix tables for \(A_\chi,B_\chi\) through one period takes \(O(f)\) Jacobi evaluations and arithmetic steps. A complete period shifted by \(jf\) adds \(jf\) times its unweighted sum to the weighted sum. Thus the two prefixes at any larger public endpoint are obtained by integer division and an arithmetic progression sum at polynomial bit cost. This explicit period-table cost uses \(f=4u\); it need not be small for general \(u\).

For \(x\ge1\), the identity \((\mu\chi)*\chi=\delta_1\) gives the recurrence
\[
       M_\chi(x)=1-\sum_{n=2}^{x}\chi(n)M_\chi(\lfloor x/n\rfloor).
\]
Group the sum into the \(O(\sqrt x)\) constant-quotient intervals. Each interval's coefficient is a difference of two \(A_\chi\) prefixes. Similarly \(H_\chi(x)\) is obtained in \(O(\sqrt x)\) intervals using \(B_\chi\). For the summatory trace,
\[
 C_\chi(X):=\sum_{n\le X}S_\chi(n)
           =\sum_{d\le X}\mu(d)\chi(d)H_\chi(\lfloor X/d\rfloor),
\]
use differences of \(M_\chi\) prefixes over those same intervals. Finally \(S(u,N)=C_\chi(N)-C_\chi(N-1)\), keeping the same character in both terms.

To charge the recursion, sieve \(M_\chi(x)\) through an integer cutoff \(Y\), and compute \(H_\chi(x)\) through \(Y\) by adding \(n\chi(n)\) to every multiple of \(n\) and then taking prefix sums. These take \(\widetilde O(Y)\) bit work. For each \(X=N,N-1\), the large arguments needed for both recurrences belong to \(\{\lfloor X/i\rfloor:\lfloor X/i\rfloor>Y\}\). The set is closed under further floor quotients above \(Y\), because \(\lfloor\lfloor X/i\rfloor/j\rfloor=\lfloor X/(ij)\rfloor\). Evaluate the large states in increasing order or memoize them. The total number of quotient intervals is bounded by
\[
 O\left(\sum_{i\le X/Y}\sqrt{X/i}\right)=O(X/\sqrt Y).
\]
The final two sums use \(O(\sqrt N)\) quotient intervals and endpoints already in the same state sets. Exact accumulator sizes are polynomial in \(\log N+\log f\), as \(|M_\chi(x)|\le x\), \(|H_\chi(x)|\le x^2\), and \(|C_\chi(X)|\le X(X+1)/2\). Taking \(Y\) of order \(N^{2/3}\) gives \(\widetilde O(f+N^{2/3})\) total bit work. Computing modulo a power of two can save numerical precision but does not change the state count in this calculation. This evaluator already exceeds the cost of ordinary divisor trial at small \(f\), and gives no quarter-cost acquisition.

Equations (2) and (3) passed 296 toy unit cases on seven moduli, including repeated prime factors and exponents through four. The quotient recurrence and summatory differencing passed 24 toy cases against exact divisor sums. The [saved checker](check-reciprocity-trace-identities.py) is byte-identical to the successful public inline source; its independent root rerun reproduced the [saved report](reciprocity-trace-identities-check-2026-12-07.json). These checks test the stated identities. Trial factorizations supply toy reference character values and divisor sums; the checks do not benchmark the factor-free evaluator or its asymptotic cost.

A separate public fixture for (4) had aborted before dispatch. The trace audit recovered its source, saved it as [a second checker](check-trace-product-divisor-expansion.py), and executed it successfully: 216 unit cases on eight toy moduli agree modulo 256, including every supplied-divisor floor count. The [recovery report](trace-product-divisor-expansion-check-2026-12-07.json) distinguishes this later execution from the original aborted call. These reference checks enumerate the toy divisors directly.
