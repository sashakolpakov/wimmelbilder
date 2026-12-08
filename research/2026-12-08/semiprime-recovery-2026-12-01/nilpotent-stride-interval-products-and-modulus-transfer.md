# Nilpotent-stride interval products and modulus transfer

A supplied small stride gives an exact, bounded-degree evaluator for long polynomial products modulo a power of that stride. The interval length enters only through its binary representation. This extends the binary odd-product recurrence in [the finite-index Gauss-sum note](finite-index-toric-gauss-sums-at-binary-precision.md). The modulus is part of the hypothesis: the construction does not yet evaluate the quadratic fold modulo an arbitrary unfactored input.

## An exact interval-product algorithm

Let \(B\ge2\) and \(\nu\ge1\) be supplied integers, let \(f\in\mathbb Z[X]\) be supplied densely with degree at most \(D\), and let \(A\in\mathbb Z\), \(L\ge0\) be binary integers. There is a deterministic algorithm for

\[
\mathcal P_f(A,L)=\prod_{a=A}^{A+L-1}f(a)\pmod {B^\nu}
\tag{1}
\]

whose bit cost is polynomial in the numerical parameters \(B,D,\nu\), the coefficient bit lengths, and \(\log(2+|A|+L)\). Primality or a factorization of \(B\) is unnecessary. An empty interval gives one, and zero values or nonunit values of \(f\) require no separate division or root-finding step.

For \(0\le r<B\) and \(m\ge1\), define the ordinary integer polynomial

\[
P_{r,m}(X)=\prod_{i=0}^{m-1}f\bigl(r+B(X+i)\bigr).
\tag{2}
\]

The coefficient of \(X^j\) in each factor is divisible by \(B^j\), by the binomial theorem. The same divisibility holds for the product: every contribution to degree \(j\) contains a total of \(j\) powers of \(B\). Consequently

\[
[X^j]P_{r,m}\equiv0\pmod {B^\nu}\qquad(j\ge\nu).
\tag{3}
\]

Thus the entire polynomial modulo \(B^\nu\), not merely its jet at zero, has degree less than \(\nu\). In particular its translation by an arbitrary integer is determined by those coefficients. This is the feature that permits truncation before a shift.

Start with \(P_{r,1}(X)=f(r+BX)\), and double the block length using

\[
P_{r,2m}(X)=P_{r,m}(X)P_{r,m}(X+m).
\tag{4}
\]

Store only degrees below \(\nu\) modulo \(B^\nu\) at every stage. Equations (3) and (4) show inductively that these are the exact full reduced polynomials. The omitted coefficients are already zero in the coefficient ring, so their translations cannot change any retained coefficient. Alternatively, the class of integer polynomials whose degree-\(j\) coefficient is a multiple of \(B^j\) is closed under multiplication and integer translation.

The addresses in \([A,A+L)\) congruent to \(r\bmod B\) have the form \(r+Bt\), where \(t\) lies in one explicitly computable interval of \(K_r\) consecutive integers. Its starting point is \(\lceil(A-r)/B\rceil\), with its length determined by the upper endpoint. Decompose that interval into consecutive blocks of power-of-two lengths. A block of length \(2^k\) starting at \(t\) contributes \(P_{r,2^k}(t)\). Multiply these values over the blocks and then over the residues \(r\). Commutativity of integer multiplication justifies regrouping the original product by residues. Negative starting points cause no change to the construction.

For completeness, Horner evaluation computes \(f(r+BX)\) with \(O(D\nu)\) arithmetic operations on coefficients modulo \(B^\nu\), retaining the same divisibility throughout. A degree-less-than-\(\nu\) translation by the binomial rule and a multiplication each cost \(O(\nu^2)\) such operations. There are \(O(\log(L+2))\) stored block lengths per residue and at most that many block evaluations. Thus a sufficient operation bound, apart from reading coefficients and binary endpoints, is

\[
O\!\left(B\bigl((D+1)\nu+\nu^2\log(L+2)\bigr)\right)
\tag{5}
\]

on \(O(\nu\log(B+1))\)-bit coefficients. Binomial coefficients, powers of shifts, and endpoint divisions take polynomial work in the same parameters. This proves the bit bound. The bound charges the numerical stride and degree; it is not a bound polynomial in their logarithms.

There is also an input-circuit version that need not pay the numerical degree of \(f\). Suppose \(f\) is supplied by a division-free integer arithmetic circuit with \(s\) addition, subtraction, and multiplication gates, with its integer constants written in binary. Evaluate that circuit at \(r+BX\) in \((\mathbb Z/B^\nu\mathbb Z)[X]/(X^\nu)\). Every intermediate gate is an integer polynomial in \(r+BX\), so its degree-\(j\) coefficient is divisible by \(B^j\). The same reasoning as (3) shows that the stored output is its full reduced polynomial. This costs \(O(s\nu^2)\) coefficient operations per residue, plus reading and reducing the constants. The rest of the algorithm is unchanged. Thus (1) has bit cost polynomial in \(B,\nu\), the written circuit size and constants, and the binary endpoints, even when the degree represented by the circuit is large. A sparse polynomial with nonnegative binary exponents is included by compiling its powers with repeated squaring. Division gates, arbitrary evaluation oracles, and implicit costs of producing a circuit are not included in this statement.

One can also run the same proof directly modulo a supplied \(M\) whenever a supplied pair \((B,\nu)\) satisfies \(B^\nu\equiv0\pmod M\). The coefficient divisibilities then imply (3) modulo \(M\). The proof uses that explicit nilpotence condition, without any claim that such a useful small stride is available for an arbitrary modulus.

## What this gives for the quadratic fold

For odd \(N\) and a unit representative \(1\le\alpha<N\), the saved [quadratic-fold theorem](quadratic-folds-of-the-complete-slope-product.md) identifies

\[
W_\alpha=\prod_{a=1}^{(N-1)/2}(1-\alpha a^2)\pmod N
\tag{6}
\]

as an exact local quadratic-character readout. At each full prime-power component it is zero on the square class and \(2^N\) on the nonsquare class. A target-cost evaluator for (6), together with the already proved randomization and preprocessing, would give the required all-input classical factorization algorithm.

Taking \(f(X)=1-\alpha X^2\) in (1) evaluates the same integer product modulo every supplied small stride power \(B^\nu\) in \(\operatorname{poly}(B,\nu,\log N)\) bit time. There are two precise limits on transferring this operation to (6).

First, the uniform tail-discard rule above is justified by \(B^\nu=0\bmod N\). If \(\gcd(B,N)=1\), every power of \(B\) is a unit, so this condition fails. If \(1<\gcd(B,N)<N\), that gcd already supplies a proper divisor. If \(\gcd(B,N)=N\), a positive stride \(B\) is at least \(N\), and the residue loop in this algorithm costs at least \(N\). This accounts only for the stated nilpotent-stride algorithm. It is not a lower bound on other identities, additional cancellations, or representations of the fold.

Second, reconstructing the whole integer product by ordinary CRT would write an integer of numerical-length size. For \(2\le\alpha<N\), set \(H=(N-1)/2\) and

\[
V_\alpha=\left|\prod_{a=1}^{H}(1-\alpha a^2)\right|
=\prod_{a=1}^{H}(\alpha a^2-1).
\]

Every factor lies between \(a^2\) and \(Na^2\), so

\[
(H!)^2\le V_\alpha\le N^H(H!)^2.
\tag{7}
\]

The logarithm of \(H!\) is \(\Theta(H\log(H+1))\), already by bounding the top half of its factors below and all factors above. Hence \(V_\alpha\) has \(\Theta(N\log N)\) bits as \(N\) grows. Literal whole-integer CRT reconstruction therefore cannot meet \(L_N[1/4,O(1)]\) bit complexity. The representative \(\alpha=1\) gives a zero product and no separating character pattern. Equation (7) concerns reconstruction of the full integer, not a hypothetical cross-modulus identity computing only its remainder modulo \(N\).

The operation proved here is exact and does not scan the long interval at a supplied small-stride-power modulus. The unresolved task is a comparably cheap acquisition of (6) at the input modulus, or another all-input operation that meets the same quarter-exponent target. No numerical fixtures were used in this proof.
