# A public half-width strip exposes distance to the hidden period

Use the averaged two-strip measurement from [the shorter-window calculation](zero-bin-distance-and-rectangular-lag-search.md), fix the named prime orientation, and set the public window width to \(U=(N-1)/2\). Here \(N=pq\) has distinct odd prime factors. Write \(d_m\) for the distance from the queried integer offset \(d\) to \(m\mathbb Z\). With \(S(d)\) the mean of the binary bin conditional on the first bin being zero, the following is the exact formula for the norm-weighted ideal table \(f(x)=\chi_p(x)\mathbf1_{q\nmid x}\).

\[
 C_m(d)=(m^2-1)/4-md_m,\qquad
 F(d)=q(q-2)C_p(d)+C_N(d)-C_q(d),\qquad S(d)=F(d)/F(0).
\]

Indeed, for \(m=p,q,N\), the sum over the nonconstant harmonics modulo \(m\) of the unnormalized squared window transform times the shift phase is \(C_m(d)\). Complete periods of the rectangular window disappear for these harmonics. The remaining length is \((m-1)/2\), whose cyclic overlap with its translate is \((m-1)/2-d_m\). Orthogonality gives the claimed formula by subtracting the constant harmonic. The nonzero Fourier powers of \(f\) on frequencies \(qj\), \(1\le j<p\), are \((q-1)^2\) times those at unit frequencies. Frequencies divisible by \(p\) have zero power. Inclusion and exclusion give \(F\). Its denominator is \(F(0)=q(q-1)(p^2-1)/2\).

Consequently the public residual \((1-S(d))/2-d_N/N\) gives \(d_p/p\) up to \(O(1/q+1/p^2)\) uniformly in \(d\). This accounts for the harmonics at unit frequencies even after conditioning. The norm-weighted probability of the zero bin is exactly \((p+1)/(2U^2)\), obtained by dividing \(F(0)\) by \(U^2 q(q-1)(p-1)\). On balanced inputs this probability is of order \(N^{-3/2}\).

The [compact-table comparison](conditional-frequency-strips-and-divisor-multiples.md) applies with a larger public precision setting. The squared norm of the ideal table on either interval is uniformly within \(3/U\) of its global average, which is bounded below. Removing the norm tilt costs a multiplicative \(1+O(1/U)\) in probabilities, including after conditioning. Before projection, the expected squared amplitude error between normalized compact and ideal tables is \(O(N2^{-t})\). After projecting onto the zero bin, renormalization therefore gives conditional error \(O(U\sqrt{N2^{-t}/p})\) in total variation. Taking \(t=4\lceil\log_2N\rceil\) pays for this comparison in written table size. This estimate concerns the distribution of the binary output after conditioning. It supplies no sampling algorithm for that event.

## Recovering a period at constant additive precision

Suppose the residual can be estimated at chosen offsets to uniform error \(1/4096\), on one simultaneous high-probability event. Fixed small prime factors may be tested first. Start at \(d=1\) and double up to the first estimate of \(d_p/p\) at least \(1/8\). At this first crossing the true \(d/p\) lies between \(1/8-1/4096\) and \(1/4+2/4096\). This follows by doubling while below the threshold, starting on the branch \(d<p/2\). No wrap occurs before the crossing. If the measured distance is \(v\), set \(P=d/v\), so \(|P/p-1|<1/400\). Take \(h=\operatorname{round}(P/4)\), \(b_0=\operatorname{round}(P)\). Whenever \(|b_i-2^i p|\le p/16\), the distance at \(b_i+h\) is the ordinary positive difference \(b_i-2^ip+h<p/2\). From an estimate \(v_i\) of its ratio to \(p\), form

\[
 b_{i+1}=2\big(b_i-\operatorname{round}(P v_i-h)\big).
\]

For large \(p\), \(|b_{i+1}-2^{i+1}p|\le 2(p/800+P/4096+1/2)<p/16\). The initial error is below \(p/16\) as well. Stop when \(2^i\ge4P\) and round \(b_i/2^i\) to recover \(p\). Check the gcd and cap both loops at \(O(\log N)\) steps even on erroneous readings. Independent binary samples with sufficiently small fixed mean bias need \(O(\log\log N)\) repetitions per offset to achieve the simultaneous estimation guarantee. The remaining requirement for quarter time is an actual factor-or-binary sampler for this public window at the stated bias and cost, including its acquisition and failures.

Direct integer enumeration of the ideal rectangular sums and all their cyclic autocorrelations checked the formula and the conditioning mass at 511 offsets across five small semiprime orientations. On six additional primes, 24 deterministic tracks with deliberately perturbed distance estimates recovered the correct integer period. These checks exercise the formula and decoding given the reading.
