# Zero-displacement masses for two polynomial observations

Take an odd modulus \(n>1\), a uniform unit \(U\bmod n\), and an independent monic quadratic \(f(X)=X^2+aX+b_0\) with uniform lower coefficients. Put \(z_1=f(U)\), \(z_2=f(U^2)\), and \(D=z_1-z_2\). At each prime-power component a unit \(z_i\) is multiplied by an independent uniform unit square; a value divisible by the base prime is replaced by an independent uniform unit. Prescribe the two resulting outputs to be \(1,b\), where \(b\) is any supplied unit. Write \(\mu_{n,b}(c)=\Pr(D=c\mid 1,b)\) and \(G_n(b)=\mu_{n,b}(0)\). Each refers to the normalized posterior. The full posterior at two observations already has an exact polynomial-expected-cost sampler. Estimating a small atom to high relative accuracy is an additional operation. [Full orbit sampler](https://github.com/sashakolpakov/wimmelbilder/blob/4e1d61b37b05b7fac57f93a9b06a7d4a3b023f9b/research/2026-12-12-085441-024442Z-hourly-4e6fa1872965/sampling-polynomial-posteriors-on-one-multiplicative-orbit.md)

We give exact formulas on all prime powers. At an arbitrary **unit displacement**, the scalar mass has a deterministic factor-free relative approximation to tolerance \(\epsilon\) in \((1+\epsilon^{-1})\operatorname{poly}(\log n)\) bit work for \(0<\epsilon\le1/2\). At **zero displacement**, a supplier of mean relative error \(O(n^{-\delta})\) for any fixed \(\delta>0\) over uniformly prescribed \(b\), on every odd input, would yield complete factorization in the supplier's expected cost up to polynomial overhead and a fixed power enlargement of the input. In particular a uniform per-input \(L_n[1/4,O(1)]\) cost cap is preserved. The scalar supplied at zero is always positive.

## Exact local masses

Fix \(p^e\parallel n\), let \(\sigma=(b/p)\), and put
\[
 A_p(\sigma)=\frac{p+(p-1)\sigma}{p+\sigma},\qquad
 B_p(\sigma)=\frac{p-\sigma}{p+\sigma}.
\]
Before observation,
\[
 D=(U-U^2)(U+U^2+a).
\]
Conditional on \(U\), the displacement is uniform among multiples of \(g=\gcd(U-1,p^e)\), and \(z_2\) is uniform and independent of that displacement by the free constant coefficient. Relative to the Haar-unit output probability at each slot, the likelihoods for realized evaluations are \(1+\chi(z_1)\) and \(1+\sigma\chi(z_2)\), where \(\chi\) is the Legendre symbol extended by zero. Averaging their product over \(z_2\) gives \(1+\sigma(1-1/p)\) for \(p\mid D\), and \(1-\sigma/p\) otherwise. Indeed \(\sum_x\chi(x)\chi(x+c)=-1\) for \(p\nmid c\): on \(x\ne0\) the ratio \(1+c/x\) visits the field except for \(1\). Before observation \(p\mid D\) with probability \(2/p\), by separating \(U=1\bmod p\) from its complement. The local relative output normalizer is therefore \(1+\sigma/p\). Dividing the two weights by it gives \(A_p(\sigma)\) and \(B_p(\sigma)\).

With \(v=\min(e,v_p(c))\), taking \(v=e\) at zero, the complete displacement law is
\[
 n\mu_{n,b}(c)=\prod_{p^e\parallel n}
 \begin{cases}
  \displaystyle\frac{p-2}{p-1}B_p(\sigma), & v=0,\\[2pt]
  \displaystyle\left(v+\frac{p-2}{p-1}\right)A_p(\sigma), &0<v<e,\\[2pt]
  (e+1)A_p(\sigma),&v=e .
 \end{cases}                                                     \tag{1}
\]
For the unweighted local distribution one needs \(p^{-e}\mathbb E[g\,\mathbf1_{g\mid c}]\). The probability \(g=1\) is \((p-2)/(p-1)\). Each \(1\le j<e\) has \(\Pr(g=p^j)=p^{-j}\), and \(\Pr(g=p^e)=1/\varphi(p^e)\). The resulting mean at \(c=0\) is \(e+1\), the prime-power instance of Menon's identity. The independence of the posterior CRT components proves (1).

In particular, writing \(\tau(n)\) for the number of positive divisors,
\[
 G_n(b)=\frac{\tau(n)}{n}\prod_{p\mid n} A_p((b/p)),\qquad
 A_p(+)=\frac{2p-1}{p+1},\qquad A_p(-)=\frac{1}{p-1}.           \tag{2}
\]
For \(n=pq\) squarefree and two square-equivalent readings, put \(x=nG_n(1)/4\). Then \(x=(4n-2S+1)/(n+S+1)\) with \(S=p+q\). Solving this one rational equation recovers \(S\); sufficiently small \(O(n^{-2})\) absolute error in the original mass suffices to round the integer. On a balanced semiprime the public approximation \(16/n\) to \(G_n(1)\) has relative error \(O(n^{-1/2})\).

## Unit displacements and additive harmonics

Every unit \(c\) has the same mass. To evaluate \(n\mu_{n,b}(c)\), compute the factors in the first line of (1) for the primes through \(Y\) found by trial division. The remaining factors have logarithm of magnitude \(O(1/p)\), uniformly in the two possible signs, so the omitted log contribution is \(O(\log(2n)/Y)\). Choosing \(Y\) a sufficiently large constant times \(\log(2n)/\epsilon\) proves the relative approximation after ordinary arithmetic rounding. Conditioning \(D\) to be a unit gives exactly a uniform unit. For an arbitrary supplied \(c\), first factor \(\gcd(c,n)\) by trial division and handle its prime powers by (1), leaving a unit displacement on the complement. This gives the same certified relative accuracy for **every** \(c\), with the stated work averaged over uniform residues \(c\bmod n\): the expected number of trial divisors charged to the gcd is at most \(1+\sum_{p\mid n}p\Pr[p\mid c]=1+\omega(n)\), apart from the polynomial charge for multiplicities. For \(\epsilon=\exp(-O(Q_n))\), \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\), the unit-displacement cost is at most \(\exp(O(Q_n))\).

The characteristic value \(\widehat\mu(a)=\mathbb E[\exp(2\pi i aD/n)]\) is real. If its additive character at \(p^e\) has conductor \(p^j\), the local factor is
\[
 1 \ (j=0),\qquad
 1-\frac{p-2}{p-1} B_p(\sigma) \ (j=1),\qquad
 \frac{A_p(\sigma)}{\varphi(p^j)} \ (2\le j\le e).               \tag{3}
\]
For \(j=1\), project (1) to its field distribution, whose nonzero residues all have mass \(p^{-1}(p-2)B_p/(p-1)\). For \(j\ge2\) the weighted uniform displacement at \(g=1\) has zero harmonic since its weight depends only on the field residue. A larger \(g\) forces \(p\mid D\) and has constant observation weight \(A_p\); its harmonic is one exactly if \(p^j\mid g\), an event of probability \(1/\varphi(p^j)\). Multiplication gives the global answer. At squarefree \(n\), a primitive harmonic for equal targets is \(3^{\omega(n)}/\prod_{p\mid n}(p+1)\).

There is an all-input receiver using equal targets throughout. At modulus \(m=n^2\), (2) and the unit-frequency case of (3) give
\[
 \frac{nG_m(1)}{\widehat\mu_{m,1}(1)}=\tau(n^2)\,\varphi(n).
                                                                    \tag{4}
\]
Here \(\varphi(n^2)=n\varphi(n)\). Both masses are at least \(1/m\), and both are at most one. Errors of at most \(1/(64n^5)\) in the two scalars therefore suffice to round (4). The result is a positive multiple of every \(p-1\) for \(p\mid n\). A random-unit square ladder for this multiple separates two distinct odd base primes with constant probability: after raising to the odd part, independent maximal two-power orders either differ already or occur at just one prime with probability at least one half. Take gcds along the ladder and verify each split; prime powers are handled by integer roots. Recursion gives full factorization. Formula (4) prices the required precision and bit-length expansion. A method acquiring both readings at this accuracy would be required.

## Recovering individual prime bases from Haar-mean zero-shift accuracy

Let \(\ell(b)=\log G_n(b)\), and set
\[
 \lambda_p=\log\frac{A_p(+)}{A_p(-)}
      =\log\left(2p-5+\frac{6}{p+1}\right)>0.
\]
Equation (2) gives a constant independent of \(b\), plus \(\frac12\sum_{p\mid n}\lambda_p(b/p)\), for \(\ell(b)\). The multiplicities occur only in its constant. This permits a randomized isolation of the prime contributions without computing any local Legendre symbol at an unknown prime.

Put \(L=\lceil\log_2(2n)\rceil\); take \(t\) minimal with \(2^t\ge 16L^2\). Draw independent Haar units \(s,u_1,\ldots,u_t\) by ordinary gcd rejection. For every \(z\in\mathbb F_2^t\), use one scalar query at the target \(b_z=s\prod_i u_i^{z_i}\). Each \(b_z\) is itself Haar, including at \(z=0\). Define hidden labels \(v_p\in\mathbb F_2^t\) by \((-1)^{(v_p)_i}=(u_i/p)\). They are mutually independent and uniform across prime bases. Except on an event of probability at most \((\omega(n)+\binom{\omega(n)}2)2^{-t}\), they are nonzero and distinct. For \(v\ne0\) the normalized Walsh transform of the logarithms satisfies
\[
 2^{-t}\sum_z(-1)^{v\cdot z}\ell(b_z)
       =\frac12\sum_{p:v_p=v}(s/p)\lambda_p .                     \tag{5}
\]
If the labels are separated, every nonempty slot names just one magnitude \(\lambda_p/2\), even at nonsquarefree \(n\).

Suppose at a Haar unit \(b\) the supplied mean absolute error of \(\log G_n(b)\) is at most \(\epsilon\), including any internal estimator randomness. Every error in (5) is bounded by the mean absolute input error on this query set. Its expectation is at most \(\epsilon\) because of the independent random shift \(s\). Markov's inequality with threshold \(8\epsilon\) controls all slots at once. The queries can use fresh randomness without any independence assumption on errors across target values. If instead the supplier has Haar-mean relative error \(\epsilon\) on \(G_n(b)\), clip its answer to \([n^{-2},1]\) before taking the logarithm; these are valid bounds by (2). On relative error at most \(1/2\) the log error is at most twice the relative error, and elsewhere the clipped range has length \(2\log n\). Thus \(O(L\epsilon)\) is a valid log-error invoice. The logarithms and averages to an additional absolute error \(\eta\) cost polynomial work in the written lengths, \(L\) and \(\log(2/\eta)\), using the usual binary mantissa and exponent or fixed-point input.

For sufficiently small log tolerance compare slot magnitudes with \(\lambda_3/4\) to discard empty slots. Recover the prime indicated by each remaining magnitude by inverting the displayed monotone expression for \(\lambda_p\). For \(x\ge3\), the derivative of \(\lambda_x\) with respect to \(x\) is
\[
 \frac{2}{2x-1}+\frac{1}{x-1}-\frac{1}{x+1}\ \ge\ \frac1x .
\]
So log error \(O(\epsilon)\) in a recovered \(\lambda_p\) gives a relative interval of width \(O(\epsilon)\) for \(p\). Intersect the interval with \([3,n]\) at the endpoints. An absolute log tolerance \(c/n\) with small \(c\) permits rounding and trial verification. Alternatively in a band \([2^j,2^{j+1})\) one can test all divisors on each interval of \(2^{\lfloor j^2/L\rfloor}\) consecutive integers by the published linear small-root calculation. Across the few bands meeting any such estimate this gives outside work \((1+n^{1/4}\epsilon)\operatorname{poly}(L)\), since \(j-j^2/L\le L/4\). This formula uses log-error tolerance; a relative-error supplier incurs the preceding \(O(L)\) conversion. Bad trials can be capped at the same public window budget and unverified candidates discarded. [Divisor-window calculation](https://github.com/sashakolpakov/wimmelbilder/blob/d7ccc258c777754cc117aea3c0e900d646b72e93/research/2026-12-12-064212-858488Z-hourly-c2b6904448b9/finding-a-divisor-from-noisy-jacobi-window-thresholds.md#deterministic-divisor-verification-on-a-band)

In particular, suppose a uniformly priced supplier has Haar-mean log or relative error \(O(m^{-\delta})\) on every odd modulus \(m\), for fixed \(\delta>0\). Apply the algorithm at \(m=n^a\) for a fixed integer \(a\) with \(a\delta>1\), using the bit length of \(m\) to size its hash table. The nonzero Walsh magnitudes remain \(\lambda_p/2\) for the prime bases of the original \(n\); only the unreported constant changes. After the possible logarithmic conversion the tolerance is \(o(1/n)\). Hash collisions and large grid error need not be independent: their union has probability bounded away from one by the two bounds above. Verify divisibility and primality in the original modulus, remove known powers and repeat a fresh table if necessary. With constant probability one table already recovers all remaining prime bases. This proves the factoring implication with polynomial overhead, including the polynomial number of queries. The supplier's time cap is used at every queried input; the random shift also permits an expected runtime bound averaged over Haar \(b\) if that bound controls each fresh invocation uniformly in its internal state.

## Finite arithmetic

The prespecified check takes eight odd moduli \(9,15,25,27,35,45,77,105\) and every possible native sign pattern of the target \(b\). Direct enumeration of 6,027,976 parent and quadratic configurations, integrating the original unit scramblers, agrees with (1) at all 1,650 displacements and with (3) for all 156 additive-conductor comparisons. The integer in (4) was independently checked at all eight squared moduli. A second exact rational calculation at \(45,105,385\) verifies 420 nonconstant Walsh slots across all prescribed sign patterns of the shift, including deliberately colliding and zero hidden labels. No transcendental approximation enters these finite checks. Equation (5) and the bit-cost analysis give the Haar-mean transfer.
