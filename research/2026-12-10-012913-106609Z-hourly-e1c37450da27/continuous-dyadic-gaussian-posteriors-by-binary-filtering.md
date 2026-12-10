# Continuous dyadic Gaussian posteriors by binary filtering

A continuous Haar master with observations at dyadic multiples has a positive posterior sampler whose cost is polynomial in the number of observations. The construction uses a low-degree forward density and binary backward choices; it does not list the \(2^k\) inverse branches. The master in this theorem is continuous. Replacing it by an unknown cyclic grid is a different operation.

Let \(k\ge1\). Supply angles \(\theta_0,\ldots,\theta_{k-1}\in\mathbb R/\mathbb Z\) and variances \(1/16\le\tau_i^2\le1/8\). Written rational inputs suffice. More generally each parameter may be supplied by a precision oracle with a stated polynomial bit-cost bound; that cost is included below. Put
\[
 f_i(x)=\sum_{m\in\mathbb Z}
 \frac{\exp(-(x-\theta_i+m)^2/(2\tau_i^2))}{\sqrt{2\pi}\tau_i}
 =\sum_{h\in\mathbb Z}e^{-2\pi^2\tau_i^2h^2}e^{2\pi ih(x-\theta_i)},
 \qquad
 L(a)=\prod_{i=0}^{k-1}f_i(2^ia).
                                                                    \tag{1}
\]
For a Haar \(A\), (1) is the likelihood of the supplied observations with independent wrapped Gaussian noise. Its normalizer and posterior are
\[
                   Z=\int_0^1L(a)\,da,\qquad \pi(a)=L(a)/Z.             \tag{2}
\]

**Theorem.** The normalizer \(Z\) can be evaluated to absolute error \(2^{-b}\), or to relative error \(2^{-b}\), in polynomial bit work in \(k,b\) and the effective parameter input size. There is also an exact posterior sampler: it produces consistent lazy binary digits of \(A\sim\pi\), with polynomial expected work for any requested \(b\) digits. The constants are uniform over the displayed variance range. All intermediate normalization factors and numerical guards are explicitly controlled below.

The same theorem allows a written common shift of the dyadic phase: absorb it into the supplied \(\theta_i\). No unknown modulus, divisor, or hidden-grid membership test is an input to this theorem.

## Positive finite Fourier envelopes

Uniformly in \(i,x\), the wrapped Gaussian satisfies
\[
                             1/16\le f_i(x)<3.                         \tag{3}
\]
The lower bound follows from the nearest integer lift in the first expression of (1); the upper bound follows from \(2\pi^2\tau_i^2\ge\pi^2/8>1\) and \(\sum_{h\in\mathbb Z}e^{-h^2}<3\).

Set \(\eta=1/[1024(k+1)]\), and choose an integer
\[
                    H\ge1,\qquad 4e^{-H^2}\le\eta .
\]
Thus \(H=O(\sqrt{\log(k+2)})\). Let \(f_i^{[H]}\) be the Fourier truncation in (1) to \(|h|\le H\), and define the real trigonometric polynomial
\[
                             q_i=f_i^{[H]}+\eta .
\]
Indeed \(2\sum_{h>H}e^{-2\pi^2\tau_i^2h^2}\le4e^{-H^2}\), so
\[
 f_i\le q_i\le f_i+2\eta,\qquad
 1/16\le q_i<4,\qquad
 1\le q_i/f_i\le1+\frac1{32(k+1)}.                                    \tag{4}
\]
All these are pointwise inequalities, including at very unlikely observations. In particular
\[
           1\le\prod_i q_i(2^ia)/L(a)\le e^{1/32}<2.                   \tag{5}
\]
The envelope has degree \(H\), not degree \(2^iH\) in its own state variable.

## A forward filter with bounded degree

Let \(x_i=2^ia\bmod1\), and write
\[
       (\mathcal TF)(x)=\tfrac12\{F(x/2)+F((x+1)/2)\}.
\]
This is the pushforward of a density under doubling. It preserves its integral and positivity. In Fourier coordinates it deletes the odd frequencies and divides each even frequency by two.

Start with \(F_0=q_0/\zeta_0\), where \(\zeta_0=\int_0^1q_0\). Recursively define
\[
 \zeta_i=\int_0^1q_i(x)(\mathcal TF_{i-1})(x)\,dx,\qquad
 F_i(x)=q_i(x)(\mathcal TF_{i-1})(x)/\zeta_i,\quad 1\le i<k.             \tag{6}
\]
Then \(F_i\) is the normalized density of \(x_i\) after the first \(i+1\) likelihood factors, and \(\prod_i\zeta_i=\int\prod_iq_i(2^ia)\,da\). Every \(F_i\) is a positive trigonometric polynomial. Its degree obeys
\[
 \deg F_0\le H,\qquad
 \deg F_i\le H+\lfloor\deg F_{i-1}/2\rfloor\le2H.                       \tag{7}
\]
Polynomial multiplication, deletion of odd coefficients, and extraction of the constant coefficient implement (6). Even the elementary convolution implementation uses only \(O(kH^2)\) coefficient operations. There is no enumeration of the original Fourier cube or the inverse-branch tree.

Equation (4) gives \(1/16\le\zeta_i<4\). Furthermore
\[
                   F_i(x)\ge64^{-(i+1)}.                              \tag{8}
\]
Every Fourier coefficient of a normalized nonnegative \(F_i\) has absolute value at most one. Consequently \(\sup F_i\le4H+1\) and \(\sup|F_i'|=O(H^2)\). These upper bounds are polynomial, while the exponential lower bound (8) costs only \(O(k)\) precision bits.

## Backward sampling and exact correction

Sample \(x_{k-1}\) from the density \(F_{k-1}\). Its CDF is an explicit integral of a degree-\(2H\) trigonometric polynomial, with one linear term and the integrated nonzero Fourier terms. It is strictly increasing by (8); certified bisection with an independent uniform target gives its exact lazy inverse.

For \(i=k-1,\ldots,1\), conditional on \(x_i=x\), choose \(e\in\{0,1\}\) and set \(x_{i-1}=(x+e)/2\), with probabilities
\[
 \Pr(e\mid x_i=x)=
 \frac{F_{i-1}((x+e)/2)}
      {F_{i-1}(x/2)+F_{i-1}((x+1)/2)}.                                \tag{9}
\]
The new likelihood \(q_i(x)\) cancels from this conditional distribution. Equations (6) and (9) are therefore the exact forward and backward conditionals of the same weighted deterministic doubling path. The resulting \(a=x_0\) has density proportional to \(\prod_iq_i(2^ia)\).

Accept this proposed \(a\) with probability
\[
                           \prod_i\frac{f_i(2^ia)}{q_i(2^ia)}.          \tag{10}
\]
The probability lies in \([e^{-1/32},1]\) by (5), and the accepted density is exactly (2). No target normalizer is needed for this rejection. Fewer than two independent proposals are required in expectation. The original dyadic arguments can also be read from the sampled states \(x_i\); a numerical \(2^k\)-length orbit is never formed.

## Precision, normalizers and the output contract

Fourier coefficients in (4) are elementary exponentials and phases at \(|h|\le H\). They can be evaluated to \(t\) bits with polynomial work and polynomially many bits of the parameter oracles. Normalizing each stage prevents coefficient growth. In \(L^1\) distance, the map \(F\mapsto q_i\mathcal TF/\int q_i\mathcal TF\) is Lipschitz by an absolute constant, since \(q_i\in[1/16,4]\), \(\mathcal T\) is an \(L^1\) contraction, and its normalization is bounded below. Coefficient rounding contributes at most \(O(H)\) times the coefficient error in \(L^1\). Thus \(t=b+O(k+\log(k+H+2))\), with fixed conservative constants, controls the cumulative errors to the requested level. Intermediate approximate denominators can be certified above \(1/32\) before division.

For the inverse CDF and backward ratios, (8) supplies \(O(k)\) further guards. The polynomial derivative bound controls the effect of an approximate state. A fresh uniform comparison threshold is unresolved with probability \(O(2^{-j})\) after \(j\) extra accuracy bits, uniformly in the already fixed parameters and states. The final-state CDF inverse has Lipschitz constant at most \(64^k\); locating it to a requested spatial precision therefore uses only \(O(k)\) extra CDF bits. To identify its exact first \(b\) binary digits, refine any interval crossing a dyadic boundary: \(\sup F_{k-1}\le4H+1\) gives a geometric refinement tail after an additional \(O(\log(H+2))\) guards beyond the \(b\)-bit spatial precision. These statements include exact ties, which need no numerical equality decision because the uniform thresholds have continuous laws.

The acceptance test (10) uses positive denominators at least \(1/16\). Each full \(f_i\) is evaluated by its convergent Gaussian Fourier series; degree \(O(\sqrt{t+1})\) suffices at precision \(t\). Independent thresholds again give geometric refinement tails. The number of records, filters and backward branches is \(O(k)\), so a union bound or separate per-comparison guards adds only logarithmic precision. Even accounting for the \(2^i\) argument maps directly would require at most \(k\) extra bits; the stored states avoid that issue. This proves the polynomial expected invoice for consistent \(b\)-bit lazy output. Parameters supplied by real oracles must retain their stated precision-cost bound; the theorem does not manufacture a hidden real parameter.

For a fine value of \(Z\), repeat the forward calculation with a smaller envelope error \(\eta_b\). For example choose \(0<\eta_b\le2^{-b-4k-4}/k\) and a corresponding truncation \(H_b=O(\sqrt{b+k+1})\). A telescoping product and \(f_i,q_i<4\) give
\[
 0\le\int\prod_iq_i(2^ia)\,da-Z\le2k\eta_b4^{k-1}<2^{-b-1}.
\]
The forward product of normalization factors, computed with the preceding guards and a further polynomial number of bits, supplies the remaining half of the error budget. Since \(Z\ge16^{-k}\), requesting an additional \(4k+O(1)\) absolute bits gives relative accuracy \(2^{-b}\). This is a fine scalar contractor as well as a posterior sampler.

## A supplied grid and the unsupplied interface

For comparison, suppose a positive integer \(Q_0\) is supplied and one wants the discrete posterior with masses proportional to \(L(t/Q_0)\), \(0\le t<Q_0\). If \(2^k/Q_0\) is bounded by a fixed constant, the continuous contractor gives a polynomial-cost exact source for this discrete law too. The wrapped Gaussian and its derivative are uniformly bounded, with a uniform positive lower bound, so \(|(\log L)'|\le C2^k\). Draw \(a\) from (2), set \(t=\lfloor Q_0a\rfloor\), and accept with probability
\[
                        \frac{L(t/Q_0)}{C_0L(a)},\qquad
                C_0\ge\exp(C2^k/Q_0).
\]
Here a fixed rational \(C_0\) suffices under the stated ratio bound. Integrating over the \(t\)-th cell gives accepted mass proportional to \(L(t/Q_0)/Q_0\); the same derivative bound gives a constant lower acceptance probability. All rounding and likelihood evaluations have polynomial bit cost. This corollary requires the actual integer \(Q_0\).

In the finite-pilot application the needed grid is \(Q_0=JPB\), with hidden \(B\). The continuous filter neither supplies this integer nor performs \(\lfloor Q_0a\rfloor\). Its low-state Fourier recurrence computes the equality constraint \(\sum_i2^ih_i=0\), while the discrete trace requires \(\sum_i2^ih_i=0\bmod Q_0\). It does not automatically price that different terminal condition. The [exact finite-bank contractors](arbitrary-written-dilation-banks-certified-by-local-order-tests.md) and their native extensions have separate invoices. No all-input \(L_n[1/4,O(1)]\) factorization conclusion follows from this posterior source alone.
