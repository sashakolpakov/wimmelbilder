# Precision and Walsh receivers for quadratic unit counts

A batch of \(O(\log N)\) quadratic unit counts at products of the same random parameters isolates the contribution of the smallest prime with constant probability. On every odd composite, about \(\tfrac14\log_2N+O(\log\log N)\) exact low bits per count suffice for splitting. Estimates with absolute error \(O(N^{1/4})\) also suffice with a smaller constant. Combining the two forms of data trades residue width against absolute error. These are conditional precision requirements for an evaluator. [Exact variable-shift count](variable-quadratic-unit-counts-factor-every-input.md)

Let \(N>1\) be odd and composite. For a unit \(a\bmod N\), let \(K_a(N)=\#\{x\bmod N:\gcd(x^2-a,N)=1\}\). Write \(r=\omega(N)\) and, only in the proof, let \(p\) run through the distinct primes dividing \(N\). Define \(\lambda_p=1-2/p\). For the quadratic character \(\chi_p\), lifting the two forbidden roots modulo each selected prime gives
\[
             R(a)=K_a(N)/N
                    =\prod_{p\mid N}\lambda_p^{(1+\chi_p(a))/2}.
                                                                  \tag{1}
\]
This formula uses the same factors for arbitrary prime multiplicities.

## Isolating a prime from one batch

Put \(n=\lceil\log_2N\rceil\) and take the least \(D=2^k\ge8n\). Draw \(k\) independent uniform integers from \(1,\ldots,N-1\), taking any nonunit gcd as a split. Conditional on all draws being units, call them \(u_1,\ldots,u_k\), and query the \(D\) unit parameters
\[
           a_b=\prod_{j=1}^k u_j^{b_j}\bmod N,\qquad b\in\mathbb F_2^k.
\]
This includes \(a_0=1\). Equal parameters can be reused. At each prime define its signature \(v_p\in\mathbb F_2^k\) by \(\chi_p(u_j)=(-1)^{(v_p)_j}\). By CRT the signatures are independent and uniform, since each draw has independent uniform reductions to the prime unit groups. For the smallest prime \(p_*\), the probability its signature is zero or equals any other signature is at most \(r/D\le1/8\). A batch therefore isolates \(p_*\) at a nonzero signature with probability at least \(7/8\) on the all-unit branch. The algorithm can try every nonzero signature and check any factor by division.

For each \(v\ne0\), let \(e=D/2=2^{k-1}\) and define the multiplicative Walsh product
\[
 W_v=\prod_{b\in\mathbb F_2^k} R(a_b)^{(-1)^{v\cdot b}}
       =\prod_{\substack{p\mid N\\v_p=v}}\lambda_p^e .              \tag{2}
\]
The constant contribution to each exponent in (1) sums to zero. The character contribution sums to \(D/2\) exactly at a matching signature. The \(N\) denominators on the left cancel, so the same product uses the counts in place of the ratios. On a singleton signature \(W_v=\lambda_p^e\). The identity holds over the rationals and modulo any power of two, since the counts are positive odd integers.

## Exact low bits

Suppose every count is supplied modulo \(2^j\) with \(j\ge k+1\). Reject any batch containing an even residue before forming \(W_v\bmod2^j\) by modular inversion and multiplication. On a singleton signature put \(\delta=-\lambda_p\equiv1\bmod4\), which fixes the sign of the root. Since \(e\) is even, \(W_v=\delta^e\). Skip any bucket whose value is outside the principal units. Inside that group, recover its base-five exponent modulo \(2^{j-2}\) one bit at a time, using \(v_2(5^{2^i}-1)=i+2\). This uses polynomial work in \(j\). Skip the bucket if that exponent is not divisible by \(e\). Correct count replies are odd and the singleton identity \(W_v=\delta^e\) satisfies both bucket checks. Dividing its exponent by \(e\) gives the exponent of \(\delta\) modulo \(2^{j-k-1}\), hence \(\delta\bmod 2^{j-k+1}\). Then
\[
                p^{-1}=(1+\delta)/2\bmod 2^{j-k}.
\]
Inverting the odd residue yields \(p\bmod B\) for \(B=2^{j-k}\). The exponent division loses \(k-1\) bits and the final division by two loses one. Applying this computation to other buckets may yield other residues; proper divisibility is always tested.

With \(B\ge16N^{1/4}\), the existing divisor-height receiver works in polynomial bit time from this residue at any prime height. Take \(A=N\), one singleton residue list modulo \(B\), and cover the divisor heights by \(O(\log N)\) dyadic bands \(Y\le x\le X\le2Y\). For \(\beta=\log Y/\log N\) its required gap satisfies
\[
       \log B+\beta^2\log N-\log X
          \ \ge\ (\beta-\tfrac12)^2\log N+\log8>2 .
\]
Its coprimality condition holds because \(N\) is odd. Thus \(\lceil(\log_2 N)/4\rceil+4+k\) supplied low bits per count suffice, including on unbalanced inputs and repeated prime factors. The modulus length is selected by integer power comparisons. [Divisor-height lattice lemma](apr-subgroup-small-divisor-height.md#interpolation-with-exact-divisibility)

## Bounded additive error

First try trial division through \(32n\), or up to \(N-1\) if smaller. This is polynomial bit work and either splits \(N\) or ensures every prime factor exceeds \(32n\). In the latter case (1) gives \(K_a(N)\ge N/2\) for every unit \(a\), since a product of the factors \(1-2/p\) is at least \(1-\sum_{p\mid N}2/p\). Put \(\eta=2E/N\), and suppose \(E\le N/16\). Require all \(D\) estimates in a batch to be simultaneously within \(E\) of their counts. For the target-cost reduction use written rationals with a uniform polynomial bit-length bound in \(\log N\). For longer replies the receiver cost depends polynomially on the actual written lengths.

Let \(\widehat W_v\) use the estimated counts in (2). Under the simultaneous accuracy guarantee, each ratio of estimated to true count is in \([1-\eta,1+\eta]\). Since the numbers of positive and negative exponents are both \(e\),
\[
   \frac{1-\eta}{1+\eta}\le
          (\widehat W_v/W_v)^{1/e}
       \le\frac{1+\eta}{1-\eta}.
\]
These endpoints differ from one by at most \(3\eta\) for \(\eta\le1/8\). A singleton signature gives the exact complementary divisor \(d=N/p=(N/2)(1-W_v^{1/e})\). The error in using the approximate Walsh product is therefore at most \(3E\). Integer rounding and root calculation cost at most one more unit: compute the positive real root by bisection in \([0,2]\) to error \(1/N\), comparing dyadic test points raised to the integer power \(e\) with \(\widehat W_v\) by exact integer arithmetic. On an accurate batch the root lies in that range for every bucket, since \(W_v^{1/e}\le1\). Products of the written inputs have polynomial bit length, and the bisection takes \(O(\log N)\) iterations. Invalid outputs can be rejected or skipped. This gives a verified error budget of \(3E+1\) for a rounded center on the singleton branch.

The smallest prime satisfies \(p_*\le\sqrt N\), even when repeated. Its complementary divisor is therefore at least \(\sqrt N\). For a short-interval decoder, let \(U=\lfloor N^{1/4}/16\rfloor\) and handle the finite range where \(U<1\) directly. Given an integer center \(c\), the unknown divisor \(d\ge\sqrt N\) with \(|d-c|\le U\) is found by a monic linear small-root calculation on \(X+c\) modulo \(N\). At this constant-factor radius, a lattice of dimension \(2h\), \(h=\lceil\log_2(2N)\rceil\), gives a strict gap. For a monic linear \(f\), use
\[
 N^{h-i}f(X)^i\quad(0\le i<h),\qquad X^\ell f(X)^h\quad(0\le\ell<h),
\]
scaled by \(X\mapsto UX\). They evaluate to multiples of \(d^h\) at a target root modulo \(d\). The triangular determinant is \(N^{h(h+1)/2}U^{h(2h-1)}\). The LLL and evaluation bound divided by \(d^h\) is at most
\[
  \sqrt{2h}\,2^{(2h-1)/4}\,
     N^{(h+1)/4}U^{h-1/2}/N^{h/2}
       \ \le\ \sqrt{2h}\,2^{-7h/2+7/4}N^{1/8}<1.
\]
The short polynomial thus vanishes over the integers at the target. Rational polynomial factorization lists its integer roots and proper divisibility verifies candidates. The dimension, scaled coefficient bit lengths and all work at this radius are polynomial in \(\log N\). [Cohn and Heninger, Theorem 1.1 and §3](https://arxiv.org/pdf/1008.1284#page=2) · [Earlier constant-radius lattice calculation](factor-recovery-from-one-unmodulated-window-mass.md#converting-the-interval-to-exact-factors) · [Lenstra, Lenstra and Lovász](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Applying this decoder to the \(D-1\) possible centers gives a polynomial-bit receiver if \(E\le N^{1/4}/128\), using direct factoring on a fixed initial range to absorb rounding. More generally cover each public interval of radius \(3E+1\) by \(O(1+(E+1)/N^{1/4})\) windows and verify each output. An error budget \(N^{1/4}\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), still gives receiver work \(\exp(O(Q_N))\) and meets \(E\le N/16\) on sufficiently large inputs.

## Using both pieces of count information

When both interfaces are supplied at the same parameters, the isolated \(d=N/p_*\) has an interval of radius \(3E+1\) and a public residue \(d_0\bmod B\), where \(B=2^{j-k}\). The latter is \(N(1+\delta)/2\bmod B\) from the low-bit calculation. Intersect the interval with \([2,N-1]\) and write \(d=d_0+Bz\). Cover the resulting integer \(z\)-interval by windows \(|z-z_0|\le U\). At each center apply the preceding lattice to
\[
             f(X)=X+z_0+d_0B^{-1}\pmod N.
\]
Multiplying its value at \(X=z-z_0\) by \(B\) gives \(d\pmod N\). Since \(d\mid N\) and \(\gcd(B,d)=1\), \(d\) divides that value of \(f\). Reconstruct \(d_0+B(z_0+X)\) from every listed integer root and verify its proper divisibility. The number of windows per bucket is
\[
                  O\!\left(1+\frac{E+1}{B N^{1/4}}\right).
\]
This charges every trial bucket and every window. It reduces to the approximate receiver at \(B=1\). For both kinds of data, the sufficient combined condition for quarter-exponential receiver work is \(E\le B N^{1/4}\exp(O(Q_N))\), subject also to the above relative error condition.

## Query cost and complete recursion

A batch uses at most \(D<16n\) queries of each requested kind and tries at most \(D-1\) signatures. The count precision is \(j=k+\log_2 B\) bits per residue, with \(k=O(\log\log N)\). Outside the explicitly counted windows, all modular operations and rational arithmetic use polynomial bit work in \(\log N\) and the written query outputs. For a randomized estimate source with fresh independent calls and correctness at least \(2/3\) per fixed unit parameter, use \(O(\log(D+1))\) calls per parameter and take the median to make its error event at most \(1/(8D)\). The simultaneous error event then fails with probability at most \(1/8\), conditional on the seeds. For a randomized residue source, the same repetition and majority rule gives this guarantee for exact replies. If both sources are randomized, use \(1/(16D)\) per table entry. Correctness of the outputs returned by the receiver follows from division checks, including on inaccurate batches.

The probability of isolating the smallest prime and having a correct table is at least \(3/4\) on the unit branch under those guarantees. Nonunit draws return a split directly. Fresh batches give constant expected repeats even if the cost is correlated with success within a batch, by the renewal equation with the uniform per-query cost bounds. Strip powers of two and apply primality testing at recursion nodes. A proper split can have noncoprime children; the number of prime leaves with multiplicity is at most \(\log_3 N\) after the even part is removed. Thus the \(O(\log N)\) recursion nodes and query repetition contribute only polynomial logarithmic factors under uniform source bounds. These are conditional full-input reductions. No evaluator with the displayed precision and cost is supplied.

Five fixed composites, including repeated prime powers, checked 475 exact and perturbed Walsh products and ten nonempty singleton dyadic and rational readouts against direct unit counts.
