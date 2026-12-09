# Factoring from power-saving accuracy on complete angle grids

For \(3\nmid Q\) write \(A(Q)=QB(Q)/(4C)\), where \(B\) is the complete grid of the fixed order-\((10,2)\) angle function and \(C=(1-3^{-10})(1-3^{-2})\zeta(10)\zeta(2)\). Orthogonality gives
\[
 A(Q)=\prod_{p^a\parallel Q} S_a(p),\qquad
 S_a(p)=1+(1-p^{-2})\sum_{j=1}^a p^{-8j},\qquad
 1\le A(Q)\le\zeta(8)<2 .
\]
The integer \(K_m=m^{10}A(m)\) can therefore be recovered by rounding once \(A(m)\) is known within \(1/(4m^{10})\). After removing 2 and 3, the factor receiver needs \(K_m\) at \(m=n,n^2\) in each of at most \(1+\lceil\log_3 L\rceil\) layers on an \(L\)-bit input. With correct integers it has expected polynomial bit cost in addition to the readings. [Factor recovery from fixed-order angle grids](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

## Padding a single reading

Suppose first that a source returns \(A(Q)\) with absolute error at most \(C_0 Q^{-\delta}\) for every admissible \(Q\), with known fixed positive constants \(C_0,\delta\). Equivalently, raw absolute error of order \(Q^{-1-\delta}\) in \(B(Q)\) suffices. For each required odd \(m>1\), take the smallest \(k\ge0\) for which \(C_0(2^k m)^{-\delta}\le 1/(8m^{10})\), or use a conservative integer upper bound for \(k\) from rational bounds on the constants. A reading at \(Q=2^km\), divided by the known \(S_k(2)\ge1\), gives \(A(m)\) within that error. The local factor is an exact rational of \(O(k+1)\) bits. The fixed conversion constant, if needed, and the final quotient can be evaluated with rounding error at most \(1/(8m^{10})\) in normalized units. The padded grid has \(O(\log(2m))\) bits.

Suppose instead that at most \(C_1 X^{1-\gamma}\) admissible moduli in each dyadic shell \([X,2X)\) are exceptional, where \(0<\gamma\le1\). On the rest assume the same pointwise accuracy, deterministically or with probability at least \(3/4\) per fresh call. Choose a fixed integer \(a>1\) such that
\[
 (a+1)\gamma>1,\qquad (a+1)\delta>10 .
\]
Put \(Y=m^a\), draw a uniform prime \(r\in[Y,2Y)\), and read \(A(mr)/S_1(r)\). Here \(r>m\), the multiplication law is exact, and \(S_1(r)\) is known. The products meet at most two dyadic shells. The probability of an exceptional product is
\[
 O\!\left(C_1\log(2Y)\,m^{\,1-(a+1)\gamma}\right).
\]
Indeed there are at most \(O(C_1(mY)^{1-\gamma})\) bad products, and the sampled primes give distinct products. For \(Y\ge256\) the interval contains at least \(Y/(4\log Y)\) primes, by the explicit inequalities for \(\pi(x)\). Uniform rejection from integers in the interval with exact primality tests takes expected \(O(\log Y)\) trials. [Rosser and Schoenfeld, equations (3.5) and (3.6), p. 69](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=6)

With the given constants and an effective starting shell, take \(m_0\) large enough that the exceptional probability is at most \(1/12\) and the good numerical error at most \(1/(8m^{10})\) for all \(m\ge m_0\). Smaller \(m\) can be factored directly to evaluate \(A(m)\). The one-draw success probability is then at least \(11/16\), including a randomized good-modulus source. For an adaptive run the exceptional-set or accuracy guarantees must hold conditionally on earlier calls, as they do for a fixed exceptional set and fresh independent source coins.

An alternative hypothesis controls the **average absolute error** on admissible moduli in each shell by \(C_2X^{-\delta}\), including expectation over any source coins. The sum of the expected absolute errors on the two shells is \(O_\delta(C_2(mY)^{1-\delta})\). Dividing by the number of sampled primes and using Markov's inequality gives
\[
 \Pr\!\left(\left|\widehat A(mr)-A(mr)\right|>1/(8m^{10})\right)
 \ \ll_\delta C_2\log(2Y)\,m^{\,11-(a+1)\delta}.
\]
Thus \((a+1)\delta>11\) suffices under this hypothesis. This calculation charges the density loss from restricting the average to multiples of the chosen \(m\).

## Verified work and restarts

Let \(s=2(1+\lceil\log_3 L\rceil)\). At each request take enough independent padded readings that the median fails to yield \(K_m\) with probability at most \(1/(10s)\). The sample count is \(O(\log(2s))\) per request from the preceding constant margins. Use a fixed-point response format of \(O(\log(2Q))\) bits at the needed accuracy. Map a timeout or malformed response to zero, and restart an attempt if its median produces an integer outside \([m^{10},2m^{10})\). Assume a stated uniform per-call bit/time budget on padded moduli, including exceptional ones, under which the accuracy hypotheses hold. The maximum padded bit length is \(O(L)\). The extra arithmetic costs expected \(\operatorname{poly}(L)\), apart from the \(O(s\log(2s))\) source calls.

For a Las Vegas wrapper, cap each whole attempt at ten times an effective upper bound on the expected work of an ideal run with correct integers and the same reading budgets, including the prime draws. In the ideal run, Markov bounds timeout probability by \(1/10\). Couple the attempted run to it up to the first erroneous integer. A conditional union bound makes that probability at most \(1/10\) before the ideal run finishes. Accept only a list of certified prime factors whose product with multiplicities equals the input, and otherwise start a fresh attempt. The success probability is at least \(4/5\) per attempt. This preserves a polynomial, or an \(\exp(O(L^{1/4}(\log(2L))^{3/4}))\), bit budget when the uniform source has the corresponding bound in its actual padded input length. The costs require effective fixed source parameters and a bound on the work of a corrupted call, or an explicit cutoff preserving the good-draw margin.

## What a signed consecutive mean supplies

There is a constant predictor for these very grids with small signed average error. Write \(A(m)=\sum_{d\mid m}g(d)\), where \(g(1)=1\) and \(g\) is multiplicative with \(g(p^j)=(1-p^{-2})p^{-8j}\) for \(j\ge1\). For an interval of \(H\ge2\) consecutive positive integers, let \(U\) denote its admissible members. For every \(3\nmid d\), the number of members divisible by \(d\) is \(|U|/d+O(1)\), by counting multiples of \(d\) and \(3d\). Since \(0\le g(d)\le d^{-8}\), summation gives
\[
 \frac1{|U|}\sum_{m\in U}A(m)=
 \mathcal M+O(1/H),\qquad
 \mathcal M=\sum_{3\nmid d}\frac{g(d)}d=
 \frac{\zeta(9)(1-3^{-9})}{\zeta(11)(1-3^{-11})}.
\]
Yet \(\mathcal M-1\ge g(2)/2=(3/4)2^{-9}\), while \(A(m)-1\le\sum_{d\ge5}d^{-8}\) on every odd admissible \(m\). The resulting error of the constant predictor exceeds \(1/1024\) at every such \(m\), including every odd prime padding of an odd \(m\).

For comparison, the algorithm retaining all Euler factors with \(p\le D\) costs \(\operatorname{poly}(D,\log m)\) by trial division. Its omitted positive contribution is \(O(D^{-7})\) uniformly, by the divisor-sum expansion. For sufficiently large \(D\) and \(X\ge D^3\), it misses at least \(cD^{-8}\) on a fraction \(\gg1/\log D\) of admissible \(m\in[X,2X)\). Indeed any prime divisor in \((D,2D]\) contributes \(g(p)\ge cD^{-8}\). The sum of the densities \(1/p\) of these events is \(\asymp1/\log D\) by the same dyadic prime bounds. Their pairwise overlaps contribute \(O(1/\log^2 D)\), with total rounding error \(O(D^2/X)\) when counting admissible integers. This last estimate measures the residual of this particular truncation.
