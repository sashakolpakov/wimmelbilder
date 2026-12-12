# Locating a prime factor from two consecutive orbit collision rates

An ordinary Jacobi zero can single out one unknown prime in a posterior on a multiplicative orbit. Two consecutive observation counts then estimate the size of that prime. The unknown small divisors of its predecessor contribute the same constant to both reciprocal collision rates. This is a joint research result on two-count cancellation and random target signs.

Let \(n\) be an odd composite, \(L=\operatorname{bitlen}(n)\), and \(p\) its least prime divisor. At count \(k\ge2\) start with a Haar unit \(U\) and a uniform monic polynomial \(f\) of degree \(k\) modulo \(n\). Observe prescribed units at \(U^1,\ldots,U^k\). At each native prime power, an observation of a unit polynomial value multiplies it by a fresh uniform unit square, while a nonunit gets a fresh uniform unit fill. All independent local operations combine by CRT. For a supplied target word \(\boldsymbol b\), write
\[
 Y_k(\boldsymbol b)
 =\Pr\big[J_n\big(f(U)-f(U^2)\big)=0\mid\boldsymbol b\big].       \tag{1}
\]
The event detects equality modulo at least one prime even if that prime divides \(n\) to an even power. In the results below an arithmetic client receives estimates of these conditional probabilities, or fresh independent zero indicators under the specified posterior. The cost of producing those inputs is separate. [Local orbit observation law](https://github.com/sashakolpakov/wimmelbilder/blob/a07a9a787506236eec3a7ec5edcb4faa65888ae6/research/2026-12-12-085441-024442Z-hourly-4e6fa1872965/sampling-polynomial-posteriors-on-one-multiplicative-orbit.md)

**Two-count theorem.** After polynomial-time trial division, put \(m=\lceil\log_2 L\rceil\), draw \(m\) independent Haar units modulo \(n\), and use them as the first \(m\) targets, with ones at every subsequent site. With probability \(\gg 1/L\), for \(h=\lfloor\log_2p\rfloor\) the same targets at both counts give
\[
 \left|\,2^h\left(Y_h^{-1}-Y_{h+1}^{-1}\right)-p\,\right|
          \ll L+h^2.                                                   \tag{2}
\]
Both probabilities in (2) are bounded below by an absolute positive constant. Estimates with absolute error \(\epsilon\le1/48\) increase its right side by \(O(p\epsilon)\). No count or target-sign certificate needs to be supplied. Trying all counts in the integer range described below gives a verified split in expected
\[
             (1+n^{1/4}\epsilon)\operatorname{poly}(L)                 \tag{3}
\]
external bit work and \(\operatorname{poly}(L)\) probability calls. Rounding the supplied probabilities to \(O(L)\) fractional bits suffices even if a more accurate real number is available. For \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), additive error \(n^{-1/4}e^{O(Q)}\) gives external work \(e^{O(Q)}\). With independent unit-cost zero indicators alone, sampling and the divisor search together give an \(O(n^{1/6}\operatorname{poly}(L))\) conditional algorithm. These bounds also apply to full factorization if access is available on the recursive inputs.

## The pure local rate

For an odd prime \(\ell\mid n\), the posterior over field parent orders \(d\mid\ell-1\) has prior weights \(\varphi(d)\). Repeated indices in the same residue class modulo \(d\) have the same field evaluation. Distinct sites have independent uniform values before conditioning, by interpolation at at most \(k\) field points. A block of \(a\) visits is pure if its prescribed signs at \(\ell\) agree. Its relative likelihood is
\[
 \ell^{-1}+(1-\ell^{-1})2^{a-1}\quad\text{if pure},\qquad
 \ell^{-1}\quad\text{if mixed}.                                      \tag{4}
\]
At a field zero each site has relative likelihood one. At a nonzero field value the likelihood ratio for a single site is either two or zero. Odd-prime-power unit squares have the same two sign classes as their field reductions, so (4) includes all native exponents.

Suppose all targets at \(p\) are pure. For \(d<k\) put \(W_d\) equal to the product of the \(d\) factors (4), and let \(\alpha_p(k)\) be the posterior probability of field parent one. Orders \(d\ge k\) have weight one per parent. Consequently
\[
 \frac{1}{\alpha_p(k)}
 =\frac{p-1+\sum_{d\mid p-1,\ d<k}\varphi(d)(W_d-1)}{W_1}.
                                                                        \tag{5}
\]
For the two counts \(p/2\le2^k\le2p\), define the single constant
\[
 B_p=\sum_{d\mid p-1}\varphi(d)2^{1-d}.
\]
Write \(W_d=2^{k-d}F_d\) with \(1-d/p\le F_d\le1\), by multiplying the block corrections in (4). In particular \(F_1\ge1-1/p\). Normalize (5) by \(2^{k-1}\). Replacing the \(F_d\) in the numerator by one costs \(O(1/p)\) since \(\sum_{d\ge1}d\varphi(d)2^{-d}<\infty\). The subtracted ones cost at most \(O(k^2 2^{-k})\). Extending the remaining divisor sum through \(d\ge k\) costs \(O(k2^{-k})\). The normalized numerator is \(O(1)\), and division by \(F_1\) costs another \(O(1/p)\). It follows that
\[
 \frac1{\alpha_p(k)}
   =(p-1)2^{1-k}+B_p+O(1/p+k^2 2^{-k}).                              \tag{6}
\]
The leading difference between \(k=h\) and \(k=h+1\) is exactly \((p-1)2^{-h}\). This uses both probabilities for the same prime and eliminates the entire \(B_p\) without computing any divisor of \(p-1\). From \(W_1\ge 2^k/3\) and the normalizer at most \(p+2\cdot2^k\) one has \(\alpha_p(k)\ge1/12\) at these counts. The earlier description method approximates the entire curve from a residue and a location of the prime. [Variable-count description and mixed local laws](https://github.com/sashakolpakov/wimmelbilder/blob/46df5267939369797e5898a3a60ddbb351f2d580/research/2026-12-12-092240-639922Z-hourly-2865b8eb8967/variable-observation-counts-in-shared-difference-jacobi-panels.md)

## One pure prime suffices

Use trial division through \(100(L+1)^3\), returning any proper factor and handling primality separately. On the residual under consideration \(h>m\), so every target word in (2) includes a final one. If \(w\) is the number of distinct native bases, the event that only the least prime sees entirely positive target signs has probability
\[
 2^{-m}(1-2^{-m})^{w-1}\gg 1/L,
\]
since \(w\le L\), and the sign columns of Haar units are independent over distinct odd primes. Each other base \(\ell\) then sees both signs. Haar-unit generation by drawing a residue and taking a gcd either finds a proper divisor or, after discarding the zero residue, returns the required unit on the accepted branch. One can also reject all nonunits and retain exact Haar units, with polynomial expected work.

For an impure prime \(\ell\ge p\), every order with a mixed block has \(d<k\) and likelihood at most \(2^{k-d}/\ell\). Summing its prior weights gives at most \(2^{k+1}/\ell\). Parents of order at least \(k\) give a lower bound \(\ell-1-k^2\gg\ell\) on the normalizer after the stated trials. Thus a mixed block has posterior probability \(O(2^k/\ell^2)=O(1/\ell)\). All other orders at this impure prime have \(d\ge2\) and give distinct first two sites, with independent pure-block values. Each has zero probability at most \(1/\ell\) and equal probabilities on the \((\ell-1)/2\) nonzero values of the prescribed sign, so the largest atom is at most \(2/(\ell-1)\). Their collision therefore also has probability \(O(1/\ell)\). At the pure prime order one forces a collision, and all its other orders contribute at most \(2/(p-1)\) beyond \(\alpha_p(k)\). A union bound gives, for each of the two counts,
\[
         0\le Y_k-\alpha_p(k)\ll\sum_{\ell\mid n,\ \ell\text{ prime}}\ell^{-1}
                 \le L/p.                                             \tag{7}
\]
Inversion on \([1/12,1]\), or on \([1/16,1]\) after input error \(\epsilon\le1/48\) and clipping at one, has bounded derivative. Equations (6) and (7) prove (2) and its error guarantee.

For \(n=pq\) with distinct balanced primes, one can instead choose a single Haar unit of Jacobi sign minus one and use it just at the first position. Exactly one native prime sees a pure word. On the critical band of that prime the other one is comparable in size, so the estimates above retain absolute constants depending only on the fixed balance ratio. The two-count size estimate then works on either choice of the labelled prime.

## Searching the estimated interval

Independently redraw the target prefix on each attempt. Try \(m<h\le\lfloor L/2\rfloor\), with the same first targets at \(h\) and \(h+1\). This range contains the band of the least prime since \(p\le\sqrt n\). Round each estimate to \(L+8\) fractional bits, clamp it to \([1/16,1]\), and center a search interval at \(2^h(1/\widetilde Y_h-1/\widetilde Y_{h+1})\). Intersect the integer band \([2^h,2^{h+1}-1]\) with this interval using radius \(C(2^h\epsilon+L+h^2+1)\) for a sufficiently large absolute constant from the estimates. Clamping cannot increase the estimation error on the good band. Wrong counts and target signs can only produce bounded-length searches. Check every output by division and require a proper divisor.

The divisor-window algorithm lists every divisor in an interval of \(2^{\lfloor h^2/L\rfloor}\) consecutive candidates in that dyadic band with polynomial bit work. It constructs an integer polynomial vanishing at all the required small roots and checks its integer roots. Partition the clipped interval into blocks of that length. Since \(h-h^2/L\le L/4\), this costs at most \((1+2^{L/4}\epsilon)\operatorname{poly}(L)\) per band, including the additive \(O(L+h^2)\) guard. Each full attempt succeeds with probability \(\gg1/L\). A single uniformly guessed band would incur only a further polynomial factor. Bounded-error scalar responses also suffice if, on each prescribed good input, both estimates jointly meet their errors with conditional probability bounded below by a constant independent of the past. The routine checks proposed factors and restarts. There are at most \(O(L)\) nontrivial subproblems in a successful full factorization tree. [Exact-length lattice divisor windows, §2](https://github.com/sashakolpakov/wimmelbilder/blob/ca1ab9bc1e50118834ecbbbd59ea9b44141c8802/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

For \(M\ge1\) fresh Bernoulli draws per count, a constant times \(1/\sqrt M\) bounds each empirical error with joint probability at least \(3/4\) for the two required counts. Use a sufficiently large constant minimum sample size. The combined draw and external arithmetic invoice is
\[
       O\big((M+1+n^{1/4}/\sqrt M)\operatorname{poly}(L)\big).
\]
Taking \(M\asymp n^{1/6}\) gives the stated exponent. At \(M=e^{O(Q)}\) this empirical estimate alone only certifies the radius \(O(p/\sqrt M+L+h^2)\). A finer scalar contractor, a different estimator, or extra arithmetic information could give a smaller radius. The bound is on this verified use of the collision rates and imposes no general sampling lower bound.

## Finite checks

For 372 field words at \(p=5,7,11\) and counts \(2,\ldots,6\), parent-by-parent summation over concrete field values agreed exactly with independent grouped order sums for both the equality and order-one probabilities. Four direct coefficient enumerations modulo 25 reproduced the field zero-event probabilities \(3/5,1/10,1/10,3/5\). On \(73\cdot79\cdot83\), exactly 961 of 32,768 sign matrices isolated the least prime. A fixed successful mask on \(65537\cdot65539\) gave rates \(0.26450149\ldots,0.35957057\ldots\) and estimate \(65509.90452\ldots\). The two inputs are exact rational sums; the displayed estimate has been rounded.

The evidence includes repeated native exponents and a deliberately all-pure control. On the small \(29^2 31^2 37\) fixture the planned mask has five nominal slots while the lower count is four. Its last nominal slot is the identity, so truncating that slot gives the indicated sign pattern and exact order comparison. This fixture checks the local arithmetic only. The theorem trial-divides that input immediately. The finite checks do not time a producer of (1).
