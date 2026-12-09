# Estimating both bin powers from the same signed records

Consider the [prescribed Fourier reading](one-balanced-fourier-reading-for-general-inputs.md) at bin one, on a favorable fixed setup. Spatial records have independent uniform locations, and their signs have the prescribed conditional means. This calculation tests replacing the unknown signed signal by its empirical Fourier transform and using the same records to estimate both powers. It includes exact averaging over the known padding mask.

## The empirical ratio and its self-pairs

Use the padded length \(M=tN\), aperture \(W<P\le Q<2P\), \(M=PQ\), and \(\alpha=W/P\in[0.96,0.99]\). For a fixed nonzero numerator \(v\bmod B\) at an odd prime \(B\nmid N\), put \(c=\operatorname{round}(Mv/B)\). Set \(e(x)=\exp(2\pi i x)\) and \(f(k)=|W^{-1}\sum_{j<W}e(j(k/M-1/W))|^2\), where the sum begins at zero. For a bank of \(m\ge1\) locations and signs write \(Z(k)=\sum_i \sigma_i e(-kX_i/M)\). The estimator under test returns
\[
 R_m=\frac{\sum_k |Z(k)|^2 f(k)\cos(2\pi ck/M)}{\sum_k |Z(k)|^2 f(k)} .
\]
Set it to zero for a zero denominator or no observations. Its values lie in \([-1,1]\). On the underlying signal the corresponding ratio is exactly the target conditional mean.

Define \(K(d)=\sum_k f(k)e(kd/M)\) and \(T(d)=[K(d+c)+K(d-c)]/2\). Then the denominator and numerator are sums of \(K\) and \(T\) over the ordered record pairs, weighted by their sign products. For centered \(d\), provided \(2W-1\le M\), Fourier orthogonality gives
\[
 K(d)=\frac{M}{W}(1-|d|/W)_+e(d/W).
\]
In particular \(K(0)=A=M/W\). For the raw ratio bound assume \(\operatorname{dist}(c,M\mathbb Z)>W-1\), so that \(T(0)=0\). The mean of \(|K|\) on the uniform difference group is exactly one by the triangle area, and the mean of \(|T|\) is at most one. These properties also hold with the reverse sign convention by conjugation.

For a fresh bank on a fixed query, let \(\tau\) count started observations. The decision to start observation \(i\) can use the earlier observations and independent randomness. Define \(L_m=\sum_{i\ne j}(|K(X_i-X_j)|+|T(X_i-X_j)|)\), \(L_0=0\). Write the denominator as \(mA+d_m\) and the numerator as \(s_m\), so \(|s_m|+|d_m|\le L_m\). The identity \(mA R_m=s_m-d_mR_m\) and boundedness of the ratio give \(mA|R_m|\le L_m\). At a zero denominator the numerator also vanishes by the defining power formula. For a positive count, \(L_\tau/\tau\le\sum_{i\le\tau}(L_i-L_{i-1})/i\). Conditional on a start and the previous records, each of the \(i-1\) new pair differences is uniform. The expected increment of \(L\) is at most \(4(i-1)\), including both orders. Consequently
\[
 \mathbb E|R_\tau|\le \frac{4}{A}\,\mathbb E[(\tau-1)_+] .
\]
This proof allows correlation between running time, signs and the returned ratio. It also covers the sign of an independently randomized binary response whose mean on the observed bank is \(R_\tau\), in the sense that the absolute **mean** of that response obeys the same bound.

## Removing the explicit padding coordinates

The padded signal multiplies each signed base record at \(x\bmod N\) by a known sign mask \(b\) on an independent CRT coordinate \(u\bmod t\). Replace the Fourier amplitude of each record by its exact mean over all \(t\) coordinates **before** squaring and taking the ratio. Equivalently each base record contributes all its masked lifts with weights \(1/t\). If \(\delta\) is a difference modulo \(N\), the new pair kernels are
\[
 \widetilde K(\delta)=\frac1t
       \sum_{\substack{d\bmod M\\d=\delta\bmod N}}R_b(d\bmod t)K(d),
 \qquad
 R_b(\ell)=\frac1t\sum_{u\bmod t} b(u)b(u+\ell),
\]
and the same formula with \(T\). Indeed the two coordinates in the product of the averaged amplitudes are summed independently, also when they arise from one base record. Averaging the powers of randomly lifted banks instead would leave the original self-pair unchanged. The amplitude average keeps the target population Fourier amplitudes by conditional expectation.

Here \(|R_b|\le1\) and \(R_b(0)=1\). The mean absolute values of both new kernels on the uniform base difference group are at most one by the triangle inequality and summation over the residue classes. Suppose \(W\le N\) and \(N/B-1/2>W-1\). The nonzero numerator satisfies \(\operatorname{dist}(c,N\mathbb Z)\ge N/B-1/2\) since \(B\nmid t\). Only \(d=0\) contributes to \(\widetilde K(0)\), and all terms vanish in \(\widetilde T(0)\). The self-pair height therefore falls exactly to \(A'=M/(tW)=N/W\). The new ratio remains bounded because both powers are computed from the same averaged amplitudes. The preceding expected-count inequality holds with \(A'\).

One can evaluate these kernels without a length-\(t\) sum. Each of the three support windows has length \(2W-1<2N\), giving at most two candidate lifts per window. For the individual Rudin–Shapiro masks in the reduction, a requested autocorrelation has polynomial bit cost in \(\log(2t)\). To see this, form length-\(2h\) words \(X=(A,\epsilon_X D)\), \(Y=(A,\epsilon_Y D)\) from length-\(h\) children \(A,D\), with the two signs distinguishing the words. For the aperiodic correlation \(C_{XY}(j)=\sum_i X_iY_{i+j}\) on the overlapping indices, when \(0\le j<h\),
\[
 C_{XY}(j)=C_{AA}(j)+\epsilon_X\epsilon_Y C_{DD}(j)
             +\epsilon_Y C_{DA}(h-j).
\]
For \(h\le j<2h\) it equals \(\epsilon_Y C_{AD}(j-h)\). At the child length the endpoint correlation is zero. Only shifts congruent to the original shift up to sign modulo the current length are needed, hence at most two shifts and four word pairs per level. For the final mask \(b=(S,-S)\) with \(|S|=l=t/2\), \(R_b(j)=[C_{SS}(j)-C_{SS}(l-j)]/l\) on \(0\le j\le l\), and a shift by \(l\) reverses its sign. The case \(t=1\) has constant mask. The rational mask correlations are exact and the remaining elementary phases admit \(b_0\)-bit additive kernel accuracy in \(\operatorname{poly}(\log M,b_0)\) work per pair. The sample-count bound grants exact ratios even for small empirical denominators.

## Comparison with the required grid mean

At \(B=5\), on the favorable channel the [true mean](balanced-one-bin-readings-for-all-semiprime-ratios.md) at each \(v\) is within \(0.182\) of \(\cos(2\pi Qv/5)\), for \(P>400\). The sum of the four nonzero absolute cosines is \(\sqrt5\). Thus achieving grid mean absolute error \(0.01\) requires the sum of absolute output means over the nonzero numerators, divided by five, to be at least \((\sqrt5-4\cdot0.182)/5-0.01>0.29\). Averaging the predictable-count bound gives \(\Omega(M/W)\) expected raw records for the first ratio and \(\Omega(N/W)\) expected base records for the ratio of averaged amplitudes, on each fixed eligible input. Counts may depend on the numerator. On genuinely balanced semiprimes at \(t=1\) these quantities are both \(\Theta(\sqrt N)\). On the balanced padded try, \(N/W\) lies between \(s\) and \(2s/0.96\) for the original odd conductor \(s=P/t\).

Deleting both diagonals gives a different statistic. Without an off-diagonal pair in the three support windows both sums are zero. On the difference group of size \(G=M\), or \(G=N\) after averaging, their union occupies a fraction \(\eta\le\min(1,3(2W-1)/G)\). For a fixed query the conditional probability that the \(i\)-th draw creates a first hit is at most \((i-1)\eta\). Among the first \(n\) starts after the first draw this hazard is at most \(n\eta\), while any later hit requires \((\tau-1)_+\ge n+1\). Taking \(n=\lfloor\eta^{-1/2}\rfloor\) gives hit probability at most \(2\sqrt\eta\,\mathbb E[(\tau-1)_+]\) for \(\eta>0\). Hence a bounded version returning zero on \(0/0\), or retrying on that event, still needs \(\Omega(\sqrt{G/W})\) expected records for constant useful grid mean. This last bound counts the opportunity for a signal; it gives no successful estimator at that cost.

These bounds apply to the stated ratios of empirical powers for fixed queries on fresh independent records. A method using extra arithmetic information, a different coupled source, or a different rule on uninformative banks has a different analysis. The all-input expected \(L_N[1/4,O(1)]\) goal remains open.
