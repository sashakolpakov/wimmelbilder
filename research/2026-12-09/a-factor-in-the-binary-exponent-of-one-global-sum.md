# A factor in the binary exponent of one global positive sum

For every odd composite \(N\) of binary length \(L\), we construct a positive rational weight \(W_N(X,Y)\) on the full proper operand box \(2\le X,Y<N\). It uses at most 37 reciprocal complex-affine factors. Their coefficients and positive integer powers have \(O(L)\) bits. If \(d\) is the largest proper divisor of \(N\), then

\[
       \left\lfloor\log_2\sum_{2\le X,Y<N} W_N(X,Y)\right\rfloor=4d.
\]

A single factor-two approximation to the global sum therefore reveals \(d\), even if it reports only the binary exponent of its approximate value. Generation of the bank, decoding, and division verification take polynomial bit work. The remaining operation is the global relative-accuracy measurement on this specific bank.

## Construction

Use the exact rational \(\Phi_N\) from the binary-power construction. With \(\epsilon_L=(L+1)2^{-2L-22}\), it satisfies
\[
  \log\Phi_N(X,Y)^2=-192(L+1)(XY-N)^2+2e(X,Y),\qquad 0\le e\le\epsilon_L.
\]
All logarithms without a subscript are natural. [The 36 affine factors and the error estimate](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md#the-rational-weight)

Put \(k=4L+10\). Compute a rational upper estimate \(\ell\) for \(\log 2\) with \(0\le\ell-\log 2\le2^{-k-3}\). For instance, sum the positive series \(2\sum_{j\ge0}3^{-(2j+1)}/(2j+1)\), adding a geometric bound on the omitted tail. \(O(k)\) terms with rational arithmetic suffice. Set \(m=2\lceil 2\cdot2^k\ell\rceil\), so \(0\le m-4\cdot2^k\log 2<3\). Define

\[
       W_N=(\Phi_N^2)^{2^L}\,(1-2^{-k}X)^{-m}.
\]

The last denominator is positive throughout the real operand box. Multiplication of the old powers by \(2^{L+1}\) and the addition of this one even power preserve polynomial binary description length. The bank is also the square of a product of the same affine factors if a squared-weight interface is used.

For \(0\le t\le1/2\), \(0\le -\log(1-t)-t\le t^2\). With \(t=2^{-k}X\), the logarithm of the new factor lies between \(4X\log 2\) and \(4X\log 2+3\cdot2^{-k}X+m2^{-2k}X^2\). Since \(m\le4\cdot2^k,\ X<2^L\), including the original error gives the uniform bound

\[
   \log W_N=4X\log 2-192(L+1)2^L(XY-N)^2+e',\qquad
   0\le e'\le 2^{L+1}\epsilon_L+3\cdot2^{L-k}+4\cdot2^{2L-k}<0.01 .
\]

## Reading the leading place

On every false pair the squared product error is at least one. All such pairs together have weight at most

\[
 2^{2L}\exp\!\left((4\log 2-192(L+1))2^L+0.01\right)<0.01 .
\]

Every proper divisor \(x\) occurs on exactly one true pair, with weight in \([16^x,e^{0.01}16^x]\). For the largest proper divisor \(d\), the global sum \(Z\) consequently satisfies

\[
 1\le Z/16^d\le e^{0.01}\sum_{j\ge0}16^{-j}+0.01/16^d<1.1 .
\]

This proves the claimed binary exponent. If \(\widehat Z\in[Z/2,2Z]\), the exponent \(\lfloor\log_2\widehat Z\rfloor\) differs from \(4d\) by at most one. Round one quarter of that integer to recover \(d\). The exponent has \(O(L)\) bits even though the integer part of \(Z\) may have order \(N\) bits. A supplier may return the exponent in binary or a mantissa and binary exponent. Printing the expanded integer part would entail a different output cost.

Verify \(1<d<N\) and \(d\mid N\). Its complementary divisor \(N/d\) is the smallest prime factor. Even inputs give a factor directly, and prime cofactors can be recognized by primality testing. An available uniform global measurement for each remaining composite would give complete factorization with at most \(L\) calls. The common-log estimates above give an inexpensive per-pair evaluation in logarithmic coordinates. The actual two-operand sum still lacks an all-input quarter-cost supplier. The [short-window calculation for the untilted bank](summing-binary-affine-powers-on-short-factor-windows.md) prices a different domain and error criterion.

## Using fewer bits of the exponent

For a factor witness, even the full binary exponent is unnecessary. Put \(t=\log_2 Z\). Suppose one global reading supplies a positive dyadic \(\widehat t\) with \(|\widehat t-t|\le 2^{-L/4}t\). This is a relative accuracy requirement on the **logarithm**, amounting to \(\lceil L/4\rceil+O(1)\) significant bits. For \(L\ge8\), let \(\rho=2^{-\lfloor L/4\rfloor}\le1/4\). The proved bound \(4d\le t<4d+1\) puts \(d\) in the computable interval
\[
       \left[\frac{\widehat t/(1+\rho)-1}{4},
                       \frac{\widehat t}{4(1-\rho)}\right].
\]
Intersect it with each exact-length band \(2^h\le x<2^{h+1}\) that it meets, rounding outwards. In every such band \(\widehat t=O(2^h)\), apart from bounded small values which may be scanned. The resulting range has length \(O(1+2^{h-L/4})\). Since \(h-L/4\le h^2/L\), it meets only \(O(1)\) aligned low-bit windows of width \(2^{\lfloor h^2/L\rfloor}\) in that band. The monic small-root calculation lists and verifies all possible divisors in each window in polynomial bit time. Across \(O(L)\) bands it therefore recovers a factor, and choosing the largest verified proper divisor in the computed interval recovers \(d\) itself. [Outside-window recovery proof](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

A second measurement contract uses only a fixed threshold with several global queries. For a proposed integer \(s\), multiply \(W_N\) by the constant \(2^{-4s}\), encoded as the reciprocal of a constant affine form raised to a binary power. If \(s\le d\), the new sum is at least one. If \(s>d\), it is below \(1.1/16\). A procedure distinguishing these two ranges on this family finds \(d\) in \(O(L)\) queries by integer bisection. The operand box and every nonconstant factor are identical in those calls.
