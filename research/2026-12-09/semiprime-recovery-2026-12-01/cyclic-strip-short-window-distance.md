# Distinguishing two positions of an equal-light strip

Move a uniform bright strip of width 64 by one cell on a periodic detector of width 7,571. The two scenes have equal total light. An on/off exposure distinguishes them in the noiseless model exactly when the mask differs at the two strip ends, 64 cells apart. This compares two locations without using a change in total scene brightness.

Here is the minimum number of distinguishing readings over every strip position and every cyclic starting exposure. All three schedules open 3,786 cells per exposure. The pointing error can be any of the integer shifts \(-1,0,1\), shared by the two hypotheses at each exposure and free to change on the next one. The first and second schedules use the same normalized [order-7,572 donor](../../butson_towers/artifacts/hadamard-7572/README.md). The third uses successive one-cell translations of one balanced binary mask.

| Schedule | 64 readings, registered | 256 readings, registered | 64 readings, shared jitter | 256 readings, shared jitter |
|---|---:|---:|---:|---:|
| Stored core row order | 9 | 47 | 0 | 1 |
| Core row stride 4,679 | 13 | 89 | 0 | 8 |
| One balanced cyclic mask | 18 | 105 | 0 | 12 |

For a mask row \(a\), put \(b_i=a_i\mathbin{\rm XOR}a_{i+64}\). The adversarial shared-shift score for one exposure is exactly \(b_{i-1}b_i b_{i+1}\). Summing over a window gives the last two columns. With \(d\) guaranteed distinguishing readings, any \(d-1\) erased exposures still leave at least one distinction. All three minima for 256 jittered readings were reproduced by direct packed-bit extraction and a moving sum or convolution. For the stored order, one minimizer starts at row 2,136 and strip position 7,538 (zero-based), so periodic boundaries matter here. The experiment fixes the two brightness hypotheses and the shared-shift model. Photon noise and the separate estimation of an unknown absolute pointing offset require an observation model. [Reproduction code](cyclic-strip-feature-check.py)

For a finite physical strip, require both candidate locations and their jitter to stay inside the row. Take zero-based left endpoints \(1\le c\le7505\), and require the entire time window to fit in one scan. The 256-exposure minima under shared jitter become **7, 8, and 12**, respectively. With 64 exposures all three minima are zero. A second implementation reproduced the 256-exposure interior results. This boundary convention is appropriate for the moving-ground-strip comparison.

### Equal incident photons

Let each of the 64 bright cells receive a mean of 100 photons per exposure. Assume unit detection efficiency for transmitted photons, zero background, a known common pointing trajectory, and independent Poisson counts. Each schedule receives 6,400 incident photons per exposure. The mean reaching the detector is 100 times the number of open bright cells. For two neighboring strip positions with mean-count sequences \(\mu,\nu\), independent Poisson observations have affinity \(\exp(-S/2)\), where \(S=\sum_i(\sqrt{\mu_i}-\sqrt{\nu_i})^2\). At equal prior probabilities, the optimal two-position test has error at most half the affinity, by \(\min(a,b)\le\sqrt{ab}\).

For each allowed interior strip and nonwrapping sequence of 256 exposures, minimize each summand over the three shared shifts. This gives the worst conditional score over all monitored pointing paths. Minimize in turn over positions and scan starts. The resulting values are as follows.

| Schedule | Minimum \(S\) | Upper bound on pairwise error |
|---|---:|---:|
| Stored donor core | 4.975596 | 4.155% |
| Interleaved donor core | 6.120781 | 2.344% |
| Balanced cyclic mask | 8.300596 | 0.788% |

Two implementations obtained the same minima to six decimals. The stored-order minimizing scan starts at 5,639, with the strip at 7,398. The interleaved minimizer starts at 4,259, with the strip at 1,015. The cyclic mask attains its minimum at phase 1,681. Error bounds are rounded upwards. Comparing bounds here orders the worst-case affinities; determining the actual errors or blind localization accuracy requires the corresponding test.

### Hidden random pointing

As a separate physical assumption, let the shifts at successive readings be independent with probabilities \((0.1,0.8,0.1)\), and give the decoder only this distribution. Each hypothesis now predicts a mixture of three Poisson distributions per reading. If \(P_i,Q_i\) are the two resulting count distributions, use
\[
 S_{\rm mix}=-2\sum_i\log\left(\sum_{k\ge0}\sqrt{P_i(k)Q_i(k)}\right).
\]
The same upper bound \(\tfrac12 e^{-S_{\rm mix}/2}\) holds for the equal-prior optimal pair test. Jitter is averaged within each read before taking the affinity. Neither the observed counts nor the unobserved shifts are simulated. The full input photon budget, 256-exposure windows, and physical interior positions are the same as above. Minimizing the resulting score over all allowed scan starts and positions gives:

| Schedule | Minimum \(S_{\rm mix}\) | Upper bound on pairwise error (rounded up) |
|---|---:|---:|
| Stored donor core | 35.01158 | \(1.25\times10^{-8}\) |
| Interleaved donor core | 33.24829 | \(3.02\times10^{-8}\) |
| Balanced cyclic mask | 37.59032 | \(3.44\times10^{-9}\) |

The count summation includes \(k=0,\ldots,8000\). For mean at most 6,400 the omitted Poisson tail is below \(\exp[-8000\log(8000/6400)+8000-6400]<10^{-80}\) by Chernoff. The computation uses double precision. The two donor schedules reverse their ordering between the adversarial shared-shift count and this random-jitter score. Both metrics address a single one-cell displacement of a known strip, with different pointing information and assumptions.

## Why a single cyclic mask works at arbitrary widths

Let \(a_0,\ldots,a_{n-1}\) be independent fair bits on the cycle. Take an offset \(d\ne0\bmod n\) and \(m\) consecutive shifts. The observed comparisons \(a_x\mathbin{\rm XOR}a_{x+d}\) are independent fair bits whenever \(m\le\lfloor n/2\rfloor\). Indeed a dependence would require a cycle in the multigraph of those \(m\) edges. A full orbit of addition by \(d\) occupies a coset modulo \(g=\gcd(d,n)\). Its shortest containing interval has \(n-g+1\) sites, greater than \(n/2\). Thus the graph is a forest, including the antipodal case. Every edge labeling of a forest has the same number of preimages under vertex XOR differences.

In a window with shared jitter of radius one, the guaranteed count equals the number of occurrences of \(111\) among \(m+2\) consecutive comparison bits. This uses \(m+2\le\lfloor n/2\rfloor\). The \(\lceil m/3\rceil\) disjoint triples provide independent Bernoulli trials of parameter \(1/8\). Conditioning the seed to have exactly \(\lceil n/2\rceil\) open cells costs at most the reciprocal of \(P_n=2^{-n}\binom{n}{\lceil n/2\rceil}\) in an upper bound. A union bound for **all** pairs of positions and all window starts is
\[
\Pr_{\rm balanced}(\text{some pair and window have fewer than }k
  \text{ guaranteed differences})
\le
\frac{\binom n2}{P_n}
\Pr\!\left[\operatorname{Bin}(\lceil m/3\rceil,1/8)<k\right].
\]
Moving the window start simply relabels all pairs, so there is no extra factor \(n\). For any fixed tolerated erasure count \(k-1\), choosing \(m=C_k\log n\) with a sufficiently large constant makes this bound tend to zero. Equal-brightness spots or the endpoints of a translated strip therefore admit logarithmic-length distinguishing windows at all sufficiently large widths in this model. Arbitrary independent pointing offsets under the two hypotheses can make a displacement of the scene unidentifiable.

For the tested cyclic mask, covering every nonzero separation as well as every position gives minima of 84 registered and two guaranteed jittered differences in 256 readings. Its largest full-cycle absolute sign autocorrelation at a nonzero shift is 309. The short-window distance directly measures the feature in this example. A full-frame spectral bound measures a different property of the same mask bank.
