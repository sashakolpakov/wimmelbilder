# Recovering every prime divisor from equal-target collision probabilities

An odd integer \(n>1\) has bit length \(O(L)\), where \(L=\lceil\log_2(2n)\rceil\). Consider \(h\) independent random monic quadratics on one common hidden unit. Prescribe the same pair of observations \((1,1)\) for every quadratic. The probability that the first quadratic takes equal values modulo every prime dividing \(n\) will be denoted by \(M(h)\). We prove that \(2L+1\) such probabilities, at consecutive \(h\) between \(512L\) and \(514L\), determine the complete factorization of \(n\). Each probability needs at most \(800L\) bits of absolute accuracy. Outside the scalar evaluations the algorithm uses deterministic polynomial bit work.

Thus acquiring this one family of scalars at \(L_n[1/4,O(1)]\) cost on every input would suffice for factoring at that cost. The counts, the number of scalars and the requested precision all grow linearly with the input bit length. The converse follows by evaluating the explicit product below given the factors. The argument uses the small failure probability of the collision test. Directly sampling its bit at these counts almost always returns a collision.

## From a collision probability to a sum of powers

The parent \(U\) is uniform on the units before the observations. Each quadratic has two independent uniform lower coefficients modulo \(n\). At each of its two addresses \(U,U^2\), every prime-power component of a unit evaluation is multiplied by a fresh Haar unit square. A component divisible by its native prime receives a fresh Haar unit fill. Condition on both resulting units being one each time. The test on the first quadratic \(f\) is \((f(U)-f(U^2))^L=0\bmod n\). Since \(L\) exceeds every prime exponent, this tests divisibility of the difference by every prime dividing \(n\).

For every distinct \(p\mid n\) define
\[
 u_p=2-1/p,\qquad \delta_p=(2p-1)/p^2,\qquad a_p=(p-2)(1-\delta_p),\qquad
 \beta_p=2/u_p=1+1/(2p-1).
\]
Then
\[
 M(h)=\prod_{p\mid n}\left(1-\frac{a_p}{u_p^h+p-2}\right). \tag{1}
\]
Indeed \(U=1\bmod p\) is the single parent residue giving coincident addresses. Its likelihood relative to each other unit residue after all observations is \(u_p^h\). Given that residue, the first test succeeds at \(p\) surely. Given distinct field addresses, the two evaluations have posterior field probability \(1/p\) at zero and otherwise are uniform on the nonzero squares, independently. Their match probability is \(\delta_p\). Combining these two parent cases gives (1). Uniformity on higher digits and the Chinese remainder theorem give the same formula at every multiplicity. The local calculation and the corresponding two-target experiment are detailed in [The largest prime factor as a threshold for repeated quadratic readings](https://github.com/sashakolpakov/wimmelbilder/blob/3c3f9ecb39b4046c2aa06a2f9cc1e28d4ec702fd/research/2026-12-12-094049-918741Z-hourly-27c520a7ecda/a-largest-prime-threshold-for-repeated-quadratic-readings.md).

For \(h\ge1\) we have
\[
 0\le \sum_{p\mid n}a_p\beta_p^h-2^h(1-M(h))
        \le 2n^4(18/25)^h. \tag{2}
\]
Replacing \(a_p/(u_p^h+p-2)\) by \(a_p/u_p^h\) costs at most \(a_p(p-2)u_p^{-2h}\) per prime. The difference between the sum of the local failure probabilities and the failure probability of their product law is at most half the square of their sum, by the first two bounds of inclusion-exclusion. Use \(u_p\ge5/3\), \(\sum_{p\mid n}p\le n^2\), and multiply through by \(2^h\).

Set \(H=512L\). For \(0\le j\le2L\) read \(M(H+j)\) within \(2^{-800L}\) and multiply its complement by \(2^{H+j}\). Allow a further rounding of \(2^{-800L}\) before the multiplication if a rational answer needs dyadic conversion. The resulting data approximate
\[
 s_j=\sum_{p\mid n} w_p\beta_p^j,\qquad w_p=a_p\beta_p^H\ge4/9
\]
with entrywise error at most \(2^{-220L}\) by (2). All integer parts have \(O(L)\) bits since \(1<\beta_p\le6/5\). This choice of \(H\) suppresses both products of failures at different primes and repeated powers from an individual local denominator.

## Recovering the support without knowing its size

For distinct odd primes \(p_i,p_j\),
\[
 |\beta_{p_i}-\beta_{p_j}|\ge\frac{2}{(2p_j-1)(2p_j+1)}
                              \ge\frac1{2p_j^2}. \tag{3}
\]
The first bound follows from monotonicity by comparing with the two nearest distinct integers to \(p_j\). Its dependence on the index \(j\) matters in a product of separations.

Take any \(r\) of the \(\omega\) distinct native primes, with \(1\le r\le\omega\), and write \(V_{ji}=\beta_{p_i}^j\) for \(0\le j<r\). A row of \(V^{-1}\) consists of the coefficients of the Lagrange polynomial equal to one at node \(i\) and zero at the other selected nodes. By (3) its coefficient \(\ell^1\) norm is at most
\[
 \prod_{j\ne i}\frac{1+\beta_{p_j}}{|\beta_{p_i}-\beta_{p_j}|}
 \le 6^{r}\prod_{j\ne i}p_j^2\le 6^{L} n^2 .
\]
Consequently \(\|V^{-1}\|_2\le 2^{8L}\). This uses the product of the distinct primes just once. A bound that inserts the largest prime at every index would unnecessarily increase the precision.

The \(r\)-by-\(r\) Hankel matrix \(K_r=(s_{i+j})_{0\le i,j<r}\) is a sum of positive rank-one matrices, one at each native prime. For \(r\le\omega\), any \(r\)-node subsum yields \(\lambda_{\min}(K_r)\ge(4/9)2^{-16L}\). For \(r>\omega\) its rank is at most \(\omega\). Test whether \(\widetilde K_r-2^{-20L}I\) is positive definite for \(1\le r\le L\) using exact rational arithmetic on the rounded data. The perturbation norm is at most \(L2^{-220L}\). The largest passing \(r\) is therefore exactly \(\omega\).

Let \(P(X)=X^\omega+\sum_{j=0}^{\omega-1}c_j X^j=\prod_{p\mid n}(X-\beta_p)\). Its coefficient vector solves \(K_\omega c=-(s_{\omega+i})_{0\le i<\omega}\) and satisfies \(\|c\|_1\le3^L\). Solve this same system on the measured data. Subtracting the two equations shows the coefficient error has Euclidean norm at most
\[
 2^{20L}\left(\sqrt L\,2^{-220L}+L2^{-220L}3^L\right)<2^{-180L}.
\]
Here \(2^{20L}\) bounds the inverse norm of the perturbed matrix. The coefficients of \(P\) have a common denominator dividing \(\prod_{p\mid n}(2p-1)\le2^L n\le 2^{2L}\). Continued fractions recover them exactly from the stated error. Rational polynomial factorization gives all roots \(\beta\), each yielding \(p=\beta/[2(\beta-1)]\). Verify divisibility and remove full prime powers from the original input. The linear solves, signs and reconstructions have polynomial bit cost. Removing powers of two first extends the receiver to every integer greater than one. For the polynomial factorization step see [Lenstra, Lenstra and Lovász, Factoring Polynomials with Rational Coefficients](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf).

## What two readings reveal about large prime divisors

There is a simpler way to see the arithmetic in these small failure probabilities. Trial-divide through \(C L^3\) for a sufficiently large absolute constant \(C\), retain the known factors, and apply the following argument to any remaining cofactor. Use \(H=512L\) for the remaining bit length. For \(h=H,H+1\), Taylor expansion gives, uniformly at the remaining primes,
\[
 a_p\beta_p^h=p+h/2-4+O((h+1)^2/p).
\]
Indeed \(a_p=p-4+5/p-2/p^2\) and \((1+1/(2p-1))^h=1+h/(2p-1)+O(h^2/p^2)\) for \(p>h\). The sum of the remainders is less than \(1/32\) after the stated stripping. Equation (2) adds less than \(1/32\). Thus reading \(2^h(1-M(h))\) to absolute error \(1/16\) and rounding to the nearest half integer yields exactly
\[
 B_h=\sum_{p\mid n}p+(h/2-4)\omega(n)
\]
for the remaining cofactor. Then \(2(B_{H+1}-B_H)\) gives the number of remaining distinct prime divisors and \(B_H-(H/2-4)\omega(n)\) gives their sum. For a squarefree semiprime the sum and the original product already determine both factors. The full moment argument recovers the individual bases at arbitrary multiplicities and with any number of distinct bases.

## Acquisition

Given the factorization of \(n\), the counts here are small enough to compute (1) directly in rational arithmetic of polynomial bit length. A fixed power saving on a wider range of counts also suffices in the other direction. Suppose that for every odd modulus \(m\) and every \(1\le h\le514\lceil\log_2(2m)\rceil\) a scalar routine has mean absolute error at most \(C m^{-\epsilon}\), for some fixed \(\epsilon>0\), and uniformly bounded expected work at the claimed scale. Apply it at \(m=n^k\) with a sufficiently large fixed \(k\). The prime support in (1) is unchanged, so \(M_m(h)=M_n(h)\) at the original counts \(h=512L+j\). Choose \(k\) so the mean error is below \(2^{-800L}/8\) on all sufficiently large inputs. Markov's inequality and the median of \(O(\log(L+2))\) independent calls meet the error requirement on all counts with high constant probability. Verify the full prime factorization and retry if verification fails. Fixed-power enlargement preserves the quarter scale. This argument needs the estimator at the original counts on the enlarged modulus. An accuracy promise only in the narrow panel proportional to the enlarged bit length would give different information.

One may cap calls at a sufficiently large constant multiple of their known expected cost, counting a timeout as an erroneous call. Clip each returned scalar to \([0,1]\) and retain only the required fractional bits. The scalar interface may return rounded binary data directly. The bounded failure probability per call still admits median amplification. A failed rational reconstruction, invalid root or incomplete prime product causes a retry under the same cap.

The Bernoulli output itself already has an exact expected-polynomial-time generator on the stated high-count panel. Indeed (1) gives \(1-M(h)\le g=\min(1,n^2(3/5)^h)\). Toss a rational coin of probability \(g\). On zero return a collision. On one, factor \(n\) by trial division, evaluate (1), and return a failure with probability \((1-M(h))/g\). The gate and all arithmetic have polynomial bit length. Its probability times the \(O(\sqrt n)\) trial count is bounded at \(h\ge512L\). Even an adaptive sequence of independent bit draws at these counts produces a failure with probability at most the number of draws times \(n^2(3/5)^{512L}\). Thus one can generate the bit exactly with a cheap expected cost while obtaining its small failure probability to the stated absolute accuracy remains open on unfactored inputs. That scalar evaluation on every input is the step needed for the quarter bound.
