# Which frequencies cancel in the carry sum modulo eight?

Fix a public power of two \(H\) and an interval \(I\) of odd addresses \(3\le a\le X\), with \(X^2\le H\). For the free-carry reading at the word \(0\le v<2H\), let \(n=(a+1)/2\) and put
\[
 e_a(v)=\sum_{j=0}^{n-1}\big([2Hj+v]_a\bmod2\big)\quad\text{in }\mathbf F_2,
 \qquad E_I(v)=\sum_{a\in I}e_a(v).
\]
This is one bit from the joint sum over all addresses. In fact the signed parity/comparison sum on one address equals \(a-4t\) over the integers, where \(t\) counts odd canonical residues among the first \(n\) outputs. Thus \(Z_I(v)\equiv\sum_{a\in I}a-4E_I(v)\pmod8\). The four words in the free-carry receiver give the parity of the interval divisor count. [Carry sum and four-word identity](free-carry-parity-and-half-interval-queries.md#four-actual-words)

The result below computes exactly the contribution from every frequency of odd order up to a supplied cutoff. It also identifies which terms cancel when the addresses are combined. A finite linear-recurrence lower bound applies to the resulting *joint* sequence of consecutive public words.

## A common coefficient at every multiple of the order

Regard \(e_a\) as a function of \(v\bmod a\). For \(\zeta^a=1\) in an algebraic closure of \(\mathbf F_2\), use \(\widehat e_a(\zeta)=\sum_{v=0}^{a-1}e_a(v)\zeta^{-v}\). The usual inverse sums \(\widehat e_a(\zeta)\zeta^v\) over the roots; the factor \(1/a\) equals one in this field. All roots are distinct because \(a\) is odd.

Incrementing \(v\) flips each literal parity except at a wrap from \(a-1\) to zero. Therefore
\[
 e_a(v+1)+e_a(v)=n+\sum_{j=0}^{n-1}\mathbf1_{v\equiv-1-2Hj\pmod a}\quad\text{in }\mathbf F_2.
\]
At any nontrivial root this gives
\[
 (1+\zeta)\widehat e_a(\zeta)
   =\zeta\sum_{j<n}\zeta^{2Hj}
   =\frac{\zeta}{1+\zeta^H}.
\]
Indeed \(2Hn=H(a+1)\), and \(1+\zeta^{2H}=(1+\zeta^H)^2\). Both denominators are nonzero because the nontrivial order is odd and \(H\) is a power of two. The zero-frequency coefficient is \(n(a-1)/2=0\) in \(\mathbf F_2\), since the two integer factors are consecutive. Thus the coefficient \(\zeta/[(1+\zeta)(1+\zeta^H)]\) at every nontrivial root is independent of the address among all multiples of its order.

It follows that an entire primitive order \(d>1\) survives in the aggregate precisely when an odd number of the addresses in \(I\) are multiples of \(d\). This is exact for the function of the public word; several surviving orders may still add to zero at a specified \(v\).

## Paying for the bounded-order part

Let \(h_d(v)\) sum the primitive order-\(d\) contributions, with \(h_1=0\). For every odd \(a\) one has \(e_a(v)=\sum_{d\mid a} h_d(v)\). For all odd \(d\le B\), compute \(e_d(v)\) by one ordinary Euclidean floor sum, since the parity of the canonical incoming residue at output \(j\) equals \(v+\lfloor(2Hj+v)/d\rfloor\bmod2\). Process increasing \(d\) and subtract its proper-divisor contributions, or propagate each recovered \(h_d(v)\) to its multiples in a sieve. Contract these bits with the parity of the number of eligible multiples of each \(d\) in \(I\). The count of odd multiples on an interval uses two divisions. The cost is \(O(B\operatorname{poly}(\log H,\log B))\) bit work, including the sieve. With additional literal pins on address digits a binary digit program can count the eligible multiples modulo two using \(d\) remainders and interval bounds; even this version costs only \(B^{O(1)}\operatorname{poly}(\log H)\). For one supplied factored order, ordinary Möbius inversion uses a number of floor sums bounded by its divisor count.

Equivalently, for odd \(d>1\) the order-\(d\) bit is the algebra trace of \(z^{v+1}/[(1+z)(1+z^H)]\) in \(\mathbf F_2[z]/\Phi_d(z)\). This algebra may be a product of fields. Its separability makes the trace the sum over primitive roots. The floor-sum sieve gives the partial reading without constructing this algebra.

## Size of a recurrence after combining addresses

Let \(R\) be the sum of \(\varphi(d)\) over all surviving nontrivial orders. There are exactly \(R\) distinct roots with nonzero coefficients in the aggregate. On a full band of odd \(A\le a<2A\) within the stated domain, each address contributes its own primitive order: it is its only multiple on the band. Consequently \(R\ge\sum_{a\in I}\varphi(a)=\Omega(A^2)\) as \(A\) grows. For a direct lower bound, pair each eligible \(a\) with all \(1\le j\le A\). A pair with nontrivial gcd shares an odd prime. Summing over all odd divisors \(s\ge3\) instead bounds the excluded pairs by \((A^2/2)\sum_{s\ge3,\ s\text{ odd}}s^{-2}+O(A\log A)\). Here \(s\le A\) suffices for the error term and the displayed infinite sum is below \(1/4\). A positive fraction of the \(\sim A^2/2\) pairs are therefore coprime and counted by the totients.

There are enough consecutive public words to realize this recurrence size on the actual finite domain. One has \(R\le\sum_{a\in I}a\le\lfloor(X+1)/2\rfloor^2\), so \(2R-2<H\) for \(X\ge3\). For \(R>0\) the \(R\)-by-\(R\) matrix \((E_I(s+t))_{0\le s,t<R}\) factors over a splitting field as a square Vandermonde matrix, a diagonal matrix of the nonzero coefficients, and the transposed Vandermonde matrix. All three are invertible. The matrix already has rank \(R\) over \(\mathbf F_2\). A constant-coefficient linear recurrence of order less than \(R\) valid on these consecutive words would make its columns dependent. The lower bound covers that sequential representation even after summing over all the addresses. It leaves pointwise evaluation, nonlinear operations, and direct evaluation at the four required words open.
