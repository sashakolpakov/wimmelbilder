# How much of the group did the width-32 section cover?

The modulus-only experiment examined eight prewritten curves at each of two scalar cutoffs on each input. All 63,488 paired resultants across the four inputs were coprime to their moduli. The published factors of ARSE-100 let us count precisely how much of the active group those comparisons covered. On all eight curves the ordinary rectangle and the two tensor sections together selected **3,430 distinct right points**. Choosing one of the eight curves uniformly, holding its observed eligible prime fixed, and redrawing an accepted conic slope hits their union with probability **$2^{-139.8331}$** at either cutoff. [Modulus-only results](../results.md) · [Exact control probabilities](ARSE-100-coverage.json)

| Comparison | Distinct targets alone | Additional targets in the displayed order |
|---|---:|---:|
| Ordinary odd rectangle | 1,650 | 1,650 |
| Aligned tensor section | 1,650 | 1,648 |
| Permuted tensor section | 1,578 | 132 |

The counts refer to signed elliptic points. Each target set is closed under negation and contains no two-torsion. The full union therefore corresponds to exactly **1,715 physical abscissas** at the eligible prime.

On ARSE-100 the ordinary rectangle alone had mean hit probability $2^{-140.8888}$. The two sections roughly doubled that probability. Across the eight curves, the two scalar cutoffs 255 and 8,191 gave identical finite probabilities **curve by curve**. The complete modulus-only measurements took 0.305 and 28.783 CPU seconds, respectively, on these eight curves. The seeded experimental outcomes are deterministic. The probabilities describe an independently redrawn uniform conic slope conditional on the original curve, left point and eligible prime. They concern the displayed group equations before subsidiary guards. [Sealed individual observations](../summary.json) · [Conic sampling law](../../linked-torsor-prime-menu-theory.md)

## Comparison with the eight ARSE-250 curves

All eight ARSE-250 point counts are complete. The signed target counts in the table were the same at both cutoffs on every one of the 16 curves across the two controls. The group sizes give very different probabilities.

| Control | Mean union probability at 255 | Mean union probability at 8,191 | CPU seconds at 255 | CPU seconds at 8,191 |
|---|---:|---:|---:|---:|
| ARSE-100 | $2^{-139.8331}$ | $2^{-139.8331}$ | 0.305 | 28.783 |
| ARSE-250 | $2^{-383.0086}$ | $2^{-374.0842}$ | 0.678 | 32.411 |

On ARSE-250 the extra scalar reduced the size of the projected group on seeds 1, 2 and 3 by factors of 421, 3,931 and 2,797. It acted as a permutation on the other five groups. Holding the sampler and section fixed, the longer scalar raised the eight-curve mean incidence by a factor of 485.86, at 47.79 times the measured CPU cost. That is a 10.17-fold improvement in conditional incidence per CPU second under this curve mixture. Its absolute probability remained about $2^{-374.08}$. [Exact probabilities and image orders](ARSE-250-coverage.json) · [Independent checks of the eight counts and sixteen original observations](ARSE-250-verification.json)

## Timing the same section with GMP

We replayed every sealed observation on the two published controls using the original recurrence and the existing GMP recurrence. Both implementations reproduced the ordered abscissa digest, the six modular products, their gcds, the guards and the final status on all 32 observations. Each backend ran once per row, with execution order alternating across seeds. The outer timer includes origin generation, both points, both sections, child-process CPU and final garbage collection. Compilation, imports and receipt verification fall outside the timer. Wall time varied with other work on the host. [Replay source](../timing/replay.py) · [Inputs, versions and source hashes](../timing/manifest.json)

| Control | Cutoff | Reference CPU seconds | GMP CPU seconds | Speedup |
|---|---:|---:|---:|---:|
| ARSE-100 | 255 | 0.355 | 0.310 | 1.14× |
| ARSE-100 | 8,191 | 29.168 | 1.802 | 16.19× |
| ARSE-250 | 255 | 0.776 | 0.727 | 1.07× |
| ARSE-250 | 8,191 | 33.917 | 4.207 | 8.06× |

With GMP the longer cutoff cost about 5.8 times as much on either control. On ARSE-100 it bought zero additional active-group coverage. On ARSE-250 the previously graded 485.86-fold increase in mean conditional hit probability gave **83.99 times the incidence per CPU second**. The longer cutoff improved that measure on three of the eight individual curves. Dropping each curve in turn gave seven-curve ratios from 77.16 to 314.57. These ratios combine the finite conic probabilities on the originally held eligible primes with measured local CPU time. The replay produced zero proper divisors. [All timings and per-curve calculations](../timing/summary.json) · [Independent row verification](../timing/independent-bindings.json)

### Timing variation on the saved rows

The 32 replay receipts match their original coordinate digests. The replay's outer reference CPU clock includes the evaluation and final garbage collection. On 12 rows that outer clock already fell below the original evaluation's inner CPU clock, on five by more than 5%. The largest relative decrease occurred on ARSE-250, seed 6, cutoff 8,191. The original inner clock read 4.007800 s and the replay outer clock read 3.750676 s. The replay evaluation therefore used at least 0.257124 s less CPU time to the displayed precision. Each row has one GMP measurement.

On ARSE-250 each cutoff had four GMP-first and four GMP-second runs. Their CPU totals in execution order were 0.398306 and 0.328987 s at cutoff 255, and 2.095081 and 2.112151 s at cutoff 8,191. The read-only audit checks the receipt chain and recomputes those totals. [Receipt audit](../timing/audit_receipts.py)

## Counting distinct points

The two cutoffs select the same event at every right point on all eight ARSE-100 eligible groups. Indeed, write $t=M_{8191}/M_{255}$. On each curve $\gcd(t,|[M_{255}]G|)=1$. Applying $[t]$ to both sides of any signed coefficient relation preserves the relation in both directions. This explains why the extra scalar multiplication bought zero additional coverage even when the same bank is reused. Other primes and subsidiary guards require their own checks. [Per-curve gcds](ARSE-100-coverage.json)

Let $G=E(\mathbb F_r)$ on the prime where the twist parameter is a square, $M$ be the scalar, $P$ the original left point, $R=[M]P$ and $K=[M]G$. A paired equality requires $[2u]R+[2v]Q=O$ with $0<|u|,|v|\le63$. On every graded ARSE-100 row, $|K[2v]|=1$ for all such $v$. Each equation therefore names one point, $Q=[-u/v]R$. Equal rational slopes name the same point. If two different slopes name the same point then their nonzero determinant, of absolute value at most 7,938, annihilates $R$. Writing $N=|G|$ and $L=\operatorname{lcm}(1,\ldots,7938)$, the calculation verifies $[\gcd(N,ML)]P\ne O$ in each case. This excludes every such coincidence. The targets include both $R$ and $-R$ and omit infinity. [Coefficient and determinant checks](coverage.py)

The group $G$ has rank at most two and its smaller invariant factor divides $r-1$. If $d=\gcd(N,M)$, its scalar kernel has size between $d$ and $d\gcd(N/d,M,r-1)$. Those bounds agree on all eight ARSE-100 curves at both cutoffs. The resulting image sizes range from $2^{148.819}$ to $2^{160.378}$. The separate calculation of $|K[2v]|$ uses the possible two invariant exponents at each prime dividing $2v$. [Point-count and coefficient calculation](grade.py)

For the exact sampling weights let $H$ be the index-two abscissa descent kernel, $h=|H|=N/2$, and $t_2=|(P+H)\cap E[2]|$. Since $K$ has odd order, $[M]H=K$. Each target has $k=h/|K|$ preimages in the descent coset. Removed two-torsion projects to infinity. Both $P$ and $-P$ have half weight, which subtracts a total of one from each menu containing their images. Its finite hit probability for $J$ targets is therefore

\[
\frac{kJ-1}{h-t_2-1}.
\]

The calculation obtains $t_2$ using the square class of the actual starting abscissa. It grades the original two scalar cutoffs against the sealed observation hashes. [Individual results](ARSE-100-coverage.json)

## How much does comparing every pair buy?

Suppose $B$ fresh accepted slopes supply independent right points on one held curve and its eligible prime. Each contracted point has probability at most $k/(h-t_2-1)$. An abscissa equality allows either sign, so the probability that at least one of the $\binom B2$ pairs has equal abscissas on that prime is at most $B(B-1)k/(h-t_2-1)$. The bound includes all pair comparisons, regardless of how cheaply the computation groups them. At $B=2^{50}$ it is below $2^{-48.81}$ even on the best of these eight curves. For comparison, $2^{50}$ draws against the fixed 3,430 targets have probability at most $2^{-89.83}$ under the uniform eight-curve mixture. These are finite probability bounds on two specified experiments. A different residual, such as a function of two dependent points, has its own collision law. [Exact image sizes and conic weights](ARSE-100-coverage.json)

## A limit on scalar coefficients for these curves

For independent uniform points $Q_1,\ldots,Q_m$ in one finite abelian group $K$, the sum $\sum_i [a_i]Q_i$ is uniform on $[g]K$, where $g=\gcd(a_1,\ldots,a_m)$. Its image lies in $[g]K$, and Bézout's identity gives every point of that subgroup a preimage. All fibers of the homomorphism have equal size. Thus an additional independent point with coefficient 1 gives the full group as the output support at every arity. If the inputs instead repeat one point $Q$ along a diagonal, the output is $[\sum_i a_i]Q$. The kernel of that single scalar measures the compression. This argument is specific to sums on one group. The computations below measure the possible kernels where this argument applies.

On six of the eight ARSE-100 curves **every** scalar from 1 through $2^{20}$ acts by a permutation on $K$. On seed 3 the only nontrivial divisor of $|K|$ in that range was 533,321. On seed 7 it was 18,289. The corresponding kernel sizes were exactly 533,321 and 18,289. These are exhaustive divisor counts on the graded groups. They apply to scalar multiplication on this section. A section using a nonlinear map or a different joint distribution of its points requires a separate incidence calculation. [Divisor and kernel bounds](ARSE-100-coverage.json)
