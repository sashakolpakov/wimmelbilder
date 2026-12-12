# Calibrating the variance of Jacobi interval readings

Let \(N\) be odd and composite, \(p\) its least prime divisor, and \(I=(a,U]\) an integer interval of width \(W=U-a\), where \(0\le a<U<2p\). For \(H=1+Nk\), write \(A=S_H(I)\) and \(B=S_H(I/4)\) for the sums of \((H/r)\) over positive odd nonsquares in the respective intervals. The distribution used for calibration takes \(k\) uniform over a full period. At every odd prime outside \(N\) up to \(U\), the local symbol is zero with probability \(1/\ell\) and otherwise has a fair sign, independently across primes. The means are \(\mathbb E A=\#\{\ell\mid N:\ell\text{ prime},\,\ell\in I\}\) and \(\mathbb E B=0\). These statements and the bound \(\operatorname{Var}(A-2B)=O(W)\) follow from the two-scale interval theorem. [Two-scale theorem and finite checks](https://github.com/sashakolpakov/wimmelbilder/blob/a87574b3b91e6b79a93f4cbab5bce193465d4d79/research/2026-12-12-064212-858488Z-hourly-c2b6904448b9/two-scale-variance-for-signed-jacobi-interval-readings.md)

**Calibration theorem.** The input consists of \(N,a,U\) and a requested accuracy \(0<\epsilon\le1\). Using expected \(\operatorname{poly}(\log N,1/\epsilon)\) bit operations, one can estimate all three entries of the covariance matrix of \((A,B)\) to additive \(\epsilon W\) with probability at least \(3/4\). The algorithm uses ordinary integer arithmetic, primality tests, and random bits. It needs neither the factors of \(N\) nor an evaluation of either interval sum.

One can also fit a coefficient \(\widehat\lambda\in[0,2]\) for fresh rows. With \(O(\log(2U)/\epsilon)\) samples of the quantities constructed below,
\[
 \mathbb E_{\rm fit}\operatorname{Var}_{k}(A-\widehat\lambda B\mid\widehat\lambda)
 \le\min_{0\le\lambda\le2}\operatorname{Var}_{k}(A-\lambda B)+O(\epsilon W).
 \tag{1}
\]
The cost of one sample is expected polynomial in \(\log N\). The promise \(U<2p\) is used in the proof. The algorithm itself can run on a proposed band without checking that promise.

## Sampling equal squarefree cores

Every odd nonsquare \(r\) can be written uniquely as \(dh^2\), where \(d>1\) is odd and squarefree and \(h\) is odd. The only positive integers below \(2p\) with a nontrivial common factor with \(N\) are its prime divisors. Their row terms are constant. The other terms have mean zero. Two such terms are orthogonal if their squarefree cores differ. If they have the same core \(d\) and multipliers \(h,j\), their second moment is \(\varphi(dhj)/(dhj)\). A uniformly sampled integer modulo \(dhj\) is coprime to it with exactly this probability.

Write \(\mathcal H_d(J)=\{h>0:h\text{ odd},\,dh^2\in J\}\). Its size and first member are computed by integer square roots and integer division, also for the endpoints of \(I/4\). On the promised band, the sum of the equal-core moments over \(\mathcal H_d(J)\times\mathcal H_d(J')\), over odd squarefree \(d>1\) coprime to \(N\), is the required covariance for \(J,J'\in\{I,I/4\}\).

For \(W\ge U/2\), partition the possible \(d\)'s by \(2^i\le d<2^{i+1}\), using \(m=1+\lfloor\log_2 U\rfloor\) strata. Choose a stratum uniformly, and choose a uniform integer in the entire stratum together with its factorization. Kalai's algorithm on \([1,2^{i+1}-1]\), repeated until its output is in the upper half, does this in expected polynomial time. Return zero on \(d>U\), on inadmissible cores, and when either multiplier set is empty. These zero returns are part of the sampling law. [Kalai, *Generating Random Factored Numbers, Easily*](https://doi.org/10.1007/s00145-003-0051-5)

Otherwise draw one multiplier from each set uniformly and independently. Return \(m\,2^i|\mathcal H_d(J)|\,|\mathcal H_d(J')|\) if the independent coprimality test on \(dhj\) succeeds, and zero otherwise. The expectation is the exact covariance entry. Each output lies in \([0,CmW]\) for an absolute \(C\), since each multiplier count is at most \(\sqrt{U/d}\) and \(U\le2W\).

For \(W<U/2\), first sample the diagonal of each variance separately. Take a uniform candidate integer from the interval in question. Return its candidate interval's integer size on joint success of the eligibility checks and a fresh coprimality test with that integer, or zero otherwise. The eligibility checks remove even integers, squares, and nonunits modulo \(N\). Empty candidate intervals contribute zero. The weight is at most \(W+1\).

For the off-diagonal terms in the two variances, a pair of distinct multipliers satisfies \(d|h^2-j^2|\le W\) and \(h+j\gg\sqrt{U/d}\). The latter also holds for pairs from \(I/4\), since \(a>U/2\). In the covariance the two different intervals give \(d|h^2-4j^2|\le W\), and \(h-2j\ne0\) by parity. Thus in all three remaining sums \(d\le 8W^2/U\). Use the same dyadic sampling up to the smaller of \(U\) and this cutoff, testing the exact cutoff on the last stratum. In either variance, give equal multipliers weight zero. Each multiplier count is \(O(1+W/\sqrt{Ud})\). The unscaled stratum weight therefore satisfies
\[
 2^i|\mathcal H_d(J)|\,|\mathcal H_d(J')|
 \ll d+W^2/U\ll W^2/U\le W .
\]
If the cutoff is below one the off-diagonal sum is empty. This accounts for the many isolated diagonal terms in a narrow window without scanning the denominators.

In every case the resulting sample \(Z\) for a covariance entry is nonnegative and bounded by \(D=CW\log(2U)\), enlarging \(C\) to include the separate diagonal if used. In particular \(\operatorname{Var}Z\le D\,\mathbb EZ\). Sample averages and the bounded-variable inequality or Chebyshev give the stated simultaneous additive accuracy with \(O(\log^2(2U)/\epsilon^2)\) samples. Independent repetitions give any specified confidence at the usual logarithmic cost.

## Fitting without dividing by a small variance

Set \(v=\operatorname{Var}B\), \(c=\operatorname{Cov}(A,B)\). Both are nonnegative. From \(n\) calibration draws form nonnegative averages \(\widehat v,\widehat c\). Minimize \(\lambda^2\widehat v-2\lambda\widehat c\) on \([0,2]\), choosing 2 in a flat tie. This uses rational arithmetic. Put \(q(\lambda)=\operatorname{Var}A-2\lambda c+\lambda^2 v\), and let \(\lambda_*\) minimize \(q\) on the same interval.

If \(v=0\) every coefficient is equivalent. For \(c\le4v\) and \(v>0\), the true excess is at least \(v|\widehat\lambda-\lambda_*|^2\) by the minimizer condition at the boundary or in the interior. Empirical optimality bounds it above by \(|\widehat\lambda-\lambda_*|(2|\widehat c-c|+4|\widehat v-v|)\). The sampling variance bounds \(Dc/n,Dv/n\) give expected excess \(O(D/n)\). For \(c>4v\) the optimum is 2. Choosing a smaller value requires \(\widehat c<2\widehat v\), an event of probability \(O(D/(nc))\) by the same bounds and Chebyshev, even when the estimates are correlated. The excess is at most \(4c\) on that event. This proves (1). The median of independent fitted coefficients raises the confidence for the excess bound because each sublevel set of \(q\) is an interval.

For finite rows with \(k\) uniform on \([0,K)\), use fresh draws independent of the fit. Period errors for the mean and variance are \(O(WU/K)\) and \(O(W^2U^2/K)\), uniformly in \(0\le\lambda\le2\). The mean squared error of the average of \(t\) fresh fitted readings, relative to the true native prime count, is at most
\[
  \frac{\min_\lambda q(\lambda)+O(\epsilon W+W^2U^2/K)}{t}
       +O((WU/K)^2).
\]
The calibration cost is independent of \(t\). On a macroscopic interval the uncorrected high squarefree cores alone still contribute \(\gg W\) to every \(q(\lambda)\). The calibration estimates fluctuation size at scale \(\epsilon W\). Computing the native count from an interval mean requires absolute accuracy smaller than its unit jump.

## Two variants with pointwise control of the square multipliers

On an odd-denominator prefix \(I=(0,U]\), fix the outside primes \(Z\) at which \(H\) vanishes. For each surviving core \(d\), write \(C\) and \(C'\) for the counts of eligible odd multipliers up to \(\sqrt{U/d}\) and \(\sqrt{U/(4d)}\). Since \(0\le C'\le C\), the corrected coefficient has \(|C-2C'|\le C\). Orthogonality of different cores at fixed \(Z\) proves that complete-period variance never increases on a prefix. On the least-prime band one may query the prefix ending at the original window's right endpoint to obtain the same first-divisor threshold. These are different interval readings.

A second choice allows all positive nonsquare denominators, the Kronecker symbol, and the odd numerator \(H=1+2Nk\). The sign at 2 is fair over \(k\bmod 4\) and independent of all odd outside primes. Its square is always one. For any interval the corrected reading becomes a single signed sum on its original support,
\[
 S_H(I)-2S_H(I/4)
 =\sum_{\substack{r\in I\\r>0,\ r\ {\rm nonsquare}}}
       (1-2\mathbf1_{4\mid r})\left(\frac Hr\right)_{\!K}.
\]
Multiplying a denominator by 4 preserves the symbol and the nonsquare condition. For a squarefree core, including an even core, \(4\mid dh^2\) exactly when \(h\) is even. For every zero set, subtracting twice the number of surviving even multipliers gives a coefficient with absolute value at most the total multiplier count. The full-period variance is therefore at most the raw variance for this convention on **every** interval. Counting all multipliers coprime to \(Z\) has main term \(t\prod_{\ell\in Z,\ell\le t}(1-1/\ell)\) on \([1,t]\), with error \(O(2^{|Z\cap[1,t]|})\) by inclusion–exclusion. The two-scale cancellation and short-interval bound from the odd-denominator proof apply, with the even and odd parts of \(h\) consecutive in the full list before the coprimality deletions. In the short cross-pair count one first pairs and cancels the exact \(4s\) incidences, or bounds a single signed list directly by its incidence count for \(d\gg W^2/U\). This gives \(O(W)\) complete-period variance. Finite first and second moments again transfer by their periods, now allowing a factor 4 for the coordinate at 2.

Both complete-period comparisons of variances also hold outside the least-prime band, although the stated prime-count mean need no longer hold there. At any prime the covariance of two powers of its ordinary local sign, with exponent zero interpreted as the constant one, is nonnegative. Two positive odd exponents have positive joint moment, two positive even exponents use the same coprimality indicator, and mixed parity gives zero covariance at a fair sign. Deterministic native signs here are positive. All local means are nonnegative and the coordinates are independent. This proves nonnegative pair covariances for full products. In either comparison write the raw and corrected sums as \(D+E\) and \(D-E\), with \(E\) the smaller prefix or the subset divisible by 4. The full-period variance drops by \(4\operatorname{Cov}(D,E)\ge0\). Each comparison uses the raw sum with the same denominator convention.

## What input dependence the calibration can detect

For the original odd-denominator model, form a reference distribution with a freely uniform residue at every odd prime up to \(U\). Write \(q_{\rm free}(\lambda)\) for the resulting variance. On the promised band,
\[
 q_{\rm free}(\lambda)-q(\lambda)
    =\sum_{\substack{\ell\mid N,\ \ell\ {\rm prime}\\\ell\in I}} (1-1/\ell).
\]
Indeed the only changed terms have denominator exactly \(\ell\). In the reference they are independent centered signs with variance \(1-1/\ell\), independent of every other term. In the native law they are deterministic, and no such term occurs in \(I/4\). In particular \(v,c\) and the entire set of optimal coefficients are functions of the endpoints alone throughout the promised band. For fitting one can use the free model, then reuse the result on every qualifying input.

The variance **difference** would locate a factor at unit resolution. In the matched uniform-candidate calculation all off-diagonal samples and all smaller-interval samples can be taken identical. On a balanced window containing only one native prime, a uniform candidate for the large diagonal hits this prime with probability \(1/W\). Thus a constant chance of observing a distinguishing candidate costs order \(W\) such proposals. This describes that coupling; it leaves joint arithmetic evaluation of the difference open.

## A compact table for every moving window on a band

Fix a dyadic \(Y\) and put \(I_y=(y-Y,y]\) for \(Y+1\le y\le2Y\). In expected \(\operatorname{poly}(\log(2Y),1/\epsilon,\log(1/\delta))\) work one can construct a single piecewise-constant table of fitted coefficients. With probability at least \(1-\delta\), its variance is within \(\epsilon Y\) of optimum **simultaneously at every endpoint**, for every odd input whose least prime exceeds \(Y\). The table requires only \(Y,\epsilon,\delta\). This claim is about fitting. For \(p>Y\) every endpoint meets \(y<2p\), so the universal fit identity applies.

Use the dyadic core proposal with upper bound \(2Y\) in the free model. Draw two odd multipliers independently from the full prefix list \(dh^2\le2Y\), set \(r=dh^2,\ s=dj^2\), and draw the same coprimality coin as above. Give the draw weight \(m2^i|\mathcal H_d((0,2Y])|^2\) on success. This is at most \(2mY\). A weighted draw contributes to \(v(y)\) if both \(4r,4s\) belong to \(I_y\), and to \(c(y)\) if both \(r,4s\) belong. For either pair of locations \(a',b'\), the eligible endpoint set is the one integer interval
\[
      [\,\max(a',b'),\,\min(a',b')+Y-1\,]\cap[Y+1,2Y].
\]
Each draw therefore produces at most four change points across both channels. Sort and sweep these positions to form the sample means and minimize the empirical quadratic on each resulting interval. The same set of draws is used everywhere. Unbiasedness and the uniform range bound give simultaneous additive \(\epsilon Y/16\) estimates of \(c,v\) with \(O(m^2\epsilon^{-2}\log((2Y+2)/\delta))\) draws by the bounded-variable inequality and a union bound. The uniform deviation of the two \(\lambda\)-dependent terms on \([0,2]\) gives the asserted regret. With \(n\) draws, the representation has \(O(n)\) records, each using \(O(\log(2Y)+\log(2n))\) bits for endpoints, integer sums and the rational coefficient. Repeating on all dyadic bands of a given bit length adds only a polynomial factor. This is also one way to calibrate an adaptively selected sequence of windows without any new calibration samples after a query.

## Finite checks

The following checks were made after the nine interval outcomes in the two-scale paper were known. On each of its three widest intervals the exact minimizing coefficient and resulting variance, rounded here, are shown alongside the two fixed choices.

| \(N\) | Raw variance | Variance at 2 | Fitted optimum | Minimum variance |
|---:|---:|---:|---:|---:|
| 13,231 | 22.16870 | 38.50135 | 0.11553 | 22.10708 |
| 1,312,709 | 236.26023 | 425.29094 | 0.17304 | 234.54905 |
| 20,017,003 | 948.85051 | 1668.71888 | 0.21350 | 938.41999 |

The entries use the exact covariance matrix in the earlier public data. Five of the nine intervals admit a strict improvement over the raw variance by fitting a coefficient. The largest improvement is about 1.10%. In the related post-hoc checks the complete-period variance comparison passed on all nine odd prefixes and all eighteen all-denominator window and prefix cases. Exhaustion on \(N=323\) included periods of 15,015 and 60,060 respectively. In the all-denominator model on \([9,17]\), restricting to \(0\le k<64\) made the corrected variance **larger** by exactly \(391/1024\), as allowed by the finite-period statement. These calculations concern the estimator variance. They do not measure a factoring speedup.

The accompanying importance sampler was exercised on the original nine windows and a tenth small exhaustive reference case, with 32,768 seeded draws per case. The largest observed covariance-entry error was \(0.01057W\); the largest excess variance of a fitted coefficient, evaluated against the exact optimum, was below \(0.000008W\). A separate check verified all 3,072 sampled factorizations and their stratum membership. On these cases the conservative 95% certificate for simultaneous \(0.05W\) accuracy calls for between 659 and 675,290 draws, depending on the input. The fixed-size runs are numerical checks. The mathematical guarantees use independent uniform draws.

For the endpoint sweep, 32,768 proposals at each of \(Y=32,256,2048\) produced 8, 85 and 677 records. Direct moment calculations were compared at all 32 endpoints of the first band and five prespecified endpoints on each of the others. The largest covariance-entry error among these 42 comparisons was less than \(0.0053Y\), and the largest variance excess was less than \(0.000054Y\). A separate 512-proposal test reconstructed every endpoint value by direct membership and matched the sweep exactly. The comparison programs use exhaustive arithmetic only for verifying the small references.

The research discussion supplied the paired estimator, and the independent covariance audit supplied the small-variance case in the fitting bound.
