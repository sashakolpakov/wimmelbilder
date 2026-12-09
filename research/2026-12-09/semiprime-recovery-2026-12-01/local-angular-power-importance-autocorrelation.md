# Paid importance ratios for the acquired local reading

Date: 2026-12-06. Author: `shared_field_retained_measure`.

This is standard classical importance sampling with a bounded regularization, applied to the newly acquired exact spatial-power law. It supplies reliable normalized autocorrelations and normalized Fourier bucket masses of the **local** reading. It does not sample Fourier frequencies or recover the uniform-angular mean.

## 1. Actual finite input

The completed input is `/Users/sasha/rumor/semiprime-recovery-2026-12-01/local-angular-reading-spatial-power-sampler.md`, 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`. Keep exactly its integer `N>=3`, height `H=ceil(sqrt(N))`, rational `V>=1`, constants, public dyadic grid size `M`, and decidable guard

\[
 H\ge(4E_0/c_*)^2V^8.                                      \tag{1}
\]

Write `G=Z/MZ`, `f_j=I_V(j/M)`, and `Z=M^{-1} sum_j |f_j|^2`. The input proves

\[
 Z\ge Z_0:=c_*H/(2V)>0,\qquad
 |f_j|\le A_0V^2\sqrt H,\qquad R=2A_0^2V^4H.              \tag{2}
\]

It supplies an exact, almost surely terminating sampler

\[
 \rho(j)=|f_j|^2/(MZ)                                    \tag{3}
\]

in expected bit work polynomial in numerical `V`, `log N`, and written parameter lengths. Every rejected proposal and precision refinement is included. The completed evaluator computes each `f_j` to certified absolute error `2^{-b}` in polynomial work in these parameters and `b`. No enumeration of `G` or evaluation of `Z` is required. All shifts below are modulo `M`. No claim is made outside (1), or at heights outside the actual input theorem.

## 2. Exact ratio, zeros, and tiny denominators

For a fixed `t in G`, set `X_t(j)=f_{j+t}/f_j` when `f_j!=0`, and zero otherwise. Direct summation gives

\[
 \mathbb E_\rho X_t=\mu(t):=\frac1{MZ}\sum_j\overline{f_j}f_{j+t},
 \qquad
 \mathbb E_\rho|X_t|^2
 =\frac1{MZ}\sum_{f_j\ne0}|f_{j+t}|^2\le1.                \tag{4}
\]

The inequality is intentional: the shift can place a nonzero value above a zero denominator. Exact zeros have zero sampled mass. In fact, for all real `a>=0`,

\[
 \Pr_\rho\{|f_j|\le a\}\le a^2/Z\le a^2/Z_0.             \tag{5}
\]

Even unregularized division is affordable in expectation: refine absolute dyadic evaluations until the denominator is certified nonzero, then use its certified lower bound and the public numerator envelope to refine the quotient. Failure of the denominator test at precision `b` implies `|f_j|<=C 2^{-b}`. Equation (5) gives a tail at most `C'4^{-b}/Z_0`, capped by one. For `0<eta<=1`, the precision needed for absolute quotient error `eta` is `O(1+log(2+U)+log(1/eta)+log_+(1/|f_j|))`, with a constant allowing the squared-denominator sensitivity. Every fixed polynomial moment of this precision is therefore polynomially bounded in the written parameters and `log(1/eta)`. This includes the ratio's written length. It makes no exact-zero decision assumption. The bounded construction below avoids that stopping test altogether.

## 3. Public regularization

Given rational `0<epsilon<=1`, choose dyadic rationals by exact comparisons so that

\[
 \sqrt R\le U<2\sqrt R,\quad
 \tfrac12\sqrt{Z_0}<\nu\le\sqrt{Z_0},\quad
 \lambda=\epsilon\nu/8.                                 \tag{6}
\]

Powers of two, including negative powers for `nu`, suffice. Define

\[
 Y_t(j)=\frac{\overline{f_j}f_{j+t}}{|f_j|^2+\lambda^2}.
                                                               \tag{7}
\]

This is defined at all coordinates, with

\[
 |Y_t(j)|\le B_*:=U/(2\lambda),\qquad
 \mathbb E_\rho|Y_t|^2\le1.                              \tag{8}
\]

The first inequality uses `a/(a^2+lambda^2)<=1/(2lambda)`; the second follows because on the sampled support, `Y_t` is `X_t` times a real number in `[0,1]`. Moreover

\[
 \mathbb E_\rho\left(\frac{\lambda^2}{|f_j|^2+\lambda^2}\right)^2
 =\frac1{MZ}\sum_j\frac{|f_j|^2\lambda^4}{(|f_j|^2+\lambda^2)^2}
 \le\frac{\lambda^2}{4Z}.
\]

Cauchy--Schwarz with (4) proves

\[
 |\mathbb E_\rho Y_t-\mu(t)|\le\lambda/(2\sqrt Z)
 \le\epsilon/16.                                        \tag{9}
\]

There is no hidden numerical `H` in the output bound:

\[
 U^2/Z_0<16A_0^2 V^5/c_*,\qquad
 B_*\le32A_0V^{5/2}/(\epsilon\sqrt{c_*}).                \tag{10}
\]

These statements require neither independent numerator and denominator nor a random-phase hypothesis.

## 4. Fixed-precision implementation

Put `K=(2U+1)(lambda^{-2}+U^2 lambda^{-4})`. Approximate both complex values in (7) by rationals to absolute error `d<=1`. The numerator error and the squared-modulus error are at most `(2U+1)d`. Both exact and approximate denominators, when formed with the exact positive rational `lambda^2`, are at least `lambda^2`. Therefore the rational computed quotient obeys

\[
 |\widetilde Y_t-Y_t|\le Kd.                             \tag{11}
\]

Choose dyadic `d<=min(1,epsilon/[16(1+K)])`. Then

\[
 |\widetilde Y_t-Y_t|\le\epsilon/16,\quad
 |\widetilde Y_t|\le B_*+1,\quad
 |\mathbb E\widetilde Y_t-\mu(t)|\le\epsilon/8,\quad
 \mathbb E|\widetilde Y_t|^2<2.                           \tag{12}
\]

The last bound is the `L2` triangle inequality applied to (8). The necessary precision has polynomial length in `log N`, the written parameters, and `log(1/epsilon)`. All rational arithmetic has that polynomial bit cost as well. In particular this implementation has no near-zero threshold decision or exceptional denominator failure.

## 5. Reliable estimates and all failed work

For each requested shift take fresh independent samples from (3), computing (12). Form block means with `L=ceil(512 epsilon^{-2})` samples per block. Their squared error about their expectation is at most `2/L`; thus their complex error exceeds `epsilon/4` with probability at most `1/16` by Chebyshev's inequality.

Use an odd number `g>=4 log(1/delta)+1` of independent blocks, for `0<delta<1`, and take the median separately in the real and imaginary coordinates. A majority of good blocks gives complex error less than `epsilon/2` about the expectation. The probability of a bad majority is at most `exp(-g/4)<=delta`, by the elementary binomial/Hoeffding bound. With (12), the final absolute error from `mu(t)` is less than `epsilon`.

The total expected bit work is

\[
 \operatorname{poly}\big(V,\log N,\operatorname{bits}(V),
 \operatorname{bits}(\epsilon),\operatorname{bits}(t),
 \operatorname{bits}(\delta),\epsilon^{-1},\log(2/\delta)\big).
                                                               \tag{13}
\]

Every sampling failure/rejection and every refinement in the input's exact sampler is included in its expected cost. The new evaluations use fixed precision, and the number of evaluations is fixed for the request. The algorithm terminates almost surely. The untruncated algorithm has no additional positive-probability numerical failure; its statistical failure is at most `delta`. If a deterministic deadline is desired, a public polynomial upper bound for expected cost and Markov's inequality supply a cap with a separately allocated time-failure probability, at a polynomial inverse-failure overhead. That cap is optional, not hidden in (13).

Shifts and tolerances may depend on the entire history **before each new query**. Conditional on that history, use fresh samples; the laws and bounds are uniform in the requested shift. A finite adaptive query sequence may allocate error probabilities whose sum is its total budget. Choosing a shift after observing the current sample, or using such a sample-dependent choice as if it were fresh, is not covered by (4).

For numerical `V<=exp(O(Q_N))`, polynomial written lengths, `epsilon^{-1}=poly(log N)`, and logarithmic confidence budgets, (13) is `exp(O(Q_N))`, where `Q_N=(log N)^{1/4}(log log N)^{3/4}`. This statement is restricted to guard (1).

## 6. Accessible Fourier statistics and their normalization

Define the normalized finite transform `fhat(k)=M^{-1} sum_j f_j e(-kj/M)`. Exact finite orthogonality gives

\[
 Z=\sum_k|\widehat f(k)|^2,\qquad
 \mu(t)=\sum_k p_k e(kt/M),\qquad
 p_k=|\widehat f(k)|^2/Z.                                \tag{14}
\]

Thus the new interface evaluates the characteristic function of the local-reading Fourier power distribution. For an integer `0<=b<=log_2 M` and a residue `a mod 2^b`, choose `t` uniformly in the subgroup of multiples of `M/2^b`. This costs `b` fair bits, without enumeration. Then

\[
 \mathbb E_t[e(-at/M)\mu(t)]
       =\sum_{k\equiv a\pmod{2^b}}p_k.                   \tag{15}
\]

An actual sample for this expectation first draws that shift and then a fresh `j` from (3), using `e(-at/M)Y_t(j)`. Its second moment is at most one; (9) bounds its bias. Evaluate the root-of-unity phase to error small compared with `epsilon/(B_*+1)` and run the preceding block/median estimator with smaller internal tolerances. This estimates (15) to additive `epsilon` with failure at most `delta` and the same polynomial expected-work form. It is an additive normalized bucket-mass oracle, not a relative-accuracy guarantee for a tiny bucket, an exact Bernoulli coin, or a Fourier-frequency sampler.

On balanced odd semiprimes `N=pq`, `p<q<2p`, this distinction is concrete. At the prime divisor `p`, put `q_p=exp(-H/(Vp))`. The physical coefficient of the local reading is exactly

\[
 d_p=A(p/H)\left(1-\frac{1-q_p}{1-q_p^p}\right)
     =A(p/H)\frac{q_p-q_p^p}{1-q_p^p}.                    \tag{16}
\]

Every numerator phase is one, and precisely multiples of `p` fail the primitive gate. On balanced inputs under (1), `p/H` lies in a fixed compact interval, `q_p` is bounded below, and `q_p^p=exp(-H/V)` is uniformly small. Thus `d_p` is bounded above and below by positive absolute constants; the same holds for `q`. The finite-grid coefficient at `p` differs only by rows congruent to `p` above `M`, whose absolute total is at most `4H exp(-M/H)` by the source envelope. This is negligible in the stated regime.

The input's upper and lower norm estimates give

\[
 c_*H/(2V)\le Z\le6H/V.
\]

Consequently the prime-divisor frequency weights in (14) are `Theta(V/H)`, rather than constant. Fixed-additive-accuracy access to (14) or (15) does not automatically resolve them. No lower bound for other decoders or factoring algorithms is asserted.

## 7. Provenance and limits

The ratio identity, regularized importance sampling, and median-of-means argument are standard finite probability tools. The positive application here is their fully paid use with the new exact law (3), its explicit normalization bound, and its arbitrary-precision evaluator. The parent suggested the importance-ratio interface; the author derived the regularization, precision invoice, and finite-query statements. No new general importance-sampling theorem or comprehensive literature novelty claim is made.

The author read the complete sampler input bound in section 1 and the complete underlying evaluator proof:

`/Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-angular-readings-and-the-factor-coefficient.md`, 9,525 bytes, SHA256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`.

A bounded filename/text search identified different reflected-angular and projected-series moment calculations, but no existing application of this importance ratio to the new spatial-power sampler. Those different moments are not mathematical inputs to this note. The completed source's analytic and exact-sampling results are imported as stated; no new full audit of all of their primary proofs is claimed.

This note does not acquire the uniform-angular mean `C_H`, a conditional zero-angular-mode law, a useful constant Fourier coefficient, or a factor. A prospective deterministic interval-mass method is a separate task and is not assumed here. The present interface is a proved Monte Carlo additive-accuracy result with all expected costs paid. No source/factoring instance, numerical experiment, build, Git operation, or stopped-task output was used.
