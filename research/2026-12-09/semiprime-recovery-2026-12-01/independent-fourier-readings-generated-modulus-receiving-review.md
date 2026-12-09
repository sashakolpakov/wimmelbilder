# Whole receiving review: independent Fourier readings at one generated modulus

Verdict: PASS within the mathematical and expected-bit-cost scope stated below. This is an ordinary receiving review, not a formal verification or a new factoring result. The reviewer did not author the common-modulus construction.

## Exact inputs and actual reading

The following files in `/Users/sasha/rumor/semiprime-recovery-2026-12-01/` were read ENTIRE during this review, and their final bytes were hashed afterwards:

| File | Bytes | SHA256 |
| --- | ---: | --- |
| `independent-fourier-readings-at-one-generated-modulus.md` | 12862 | `3658a3b67c95d969ce6e794f5f5cb17d5fd9c82b8fb735605c7a59a22b5fe4a7` |
| `exact-sampling-of-nonzero-angular-multiples.md` | 8118 | `a03670851ef7542bc6d109303b9f313ac08c60a6e63f5a2724e87224818a077c` |
| `random-angular-divisibility-and-zero-label-recovery.md` | 8577 | `ed5fbd7fcd170352652a56a3f4e3a433e0afc428ba3e96d0643e4514e747ce33` |
| `joint-angular-and-spatial-fourier-power-sampling.md` | 10561 | `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c` |
| `factor-mass-at-generated-angular-moduli.md` | 8857 | `f0f2e6cc1cdf2b85e79ecf4c4aaa17b357ff669da36e10bac08f24a25d1b5e23` |

No further linked proof or external primary paper was freshly read in this receiving pass. In particular, this is not a fresh proof audit of Shiu's theorem, Kalai's algorithm, deterministic primality testing, or the analytic cell-integral derivation underlying the original Fourier law. The exact original law and its displayed elementary sampling argument were read and checked here. Kalai's primary algorithm had been read in an earlier review; that prior reading is not relabeled as new. The common-modulus acquisition uses the elementary first-moment alias estimate, not the Shiu-based second-moment refinement.

## Source law and normalization checked

Let \(w_{h,k}\) be the original unnormalized Fourier power, \(\mathcal T=\sum_{h,k}w_{h,k}\), and
\[
 m_D=\sum_{h\ge1,\,t\ne0}w_{h,Dt}=\mathcal T u_D.
\]
The accepted tuple has probability
\[
 \Pr(D=d,\,(h_i,t_i)_{i=1}^s)
   =\frac{\prod_{i=1}^s w_{h_i,dt_i}}
          {\sum_{X\le e<2X}m_e^s}.
\]
Thus \(D\) has mass \(u_d^s/\sum_eu_e^s\), and, conditional on \(D=d\), the rows are independent with probabilities \(w_{h,dt}/m_d\). Summing over \(h\) gives the corresponding quotient law. This is not a uniform-modulus experiment. Repeated quotients have their ordinary conditional iid probability; there is no distinctness gate. Restricting to \((D,N)=1\) restricts and renormalizes this same law. The existing polynomial cost for that restriction is asserted only in the balanced matched-height regime proved in the source.

The canonical prime-exponent decomposition is unique. I checked its overlap identity, the shared-factor product bound, the rational proposal submass bound (2), CRT stride and count, likelihood ratio, rational envelope, and Jensen lower bound on total accepted mass. The even-row lower bound for the one-reading alias mass includes the small-height cases. The real acceptance probabilities are enclosed at the written rational arguments, and the geometric precision tail pays rejected comparisons.

## Expected work and available data

The expected proposal invoice \((4L)^{2^s-s-1}C^s(1+H^s/X)\) follows with an absolute polynomial exponent for raw bit work. The claim includes failed canonical and CRT tests, rejected proposals, factored interval generation, merged prime lists, and factoring the independent inverse-square multiplier by trial division. Its \(v^{3/4}\) moment is finite. With the stated growing \(s\) and \(X=H^s\), these operations cost \(\exp(O(Q_N))\) in expectation. This is acquisition of the stated records, not acquisition of a useful square relation.

The output supplies complete factorizations of \(h_i\) and \(t_i\), but does not supply a factorization of \(D\) or \(N-Dt_i\). Consequently \(-Dt_i\) must not be described as fully factored from this source alone. Signed integer products can nevertheless be multiplied and tested for being squares by integer arithmetic without factoring their operands.

All fixed polynomial moments of the raw written lengths have the indicated polynomial bound. For any nonnegative polynomial output-length cost \(G\), the accepted-output expectation is at most \(\mathbb E_{\rm raw}G/\Pr_{\rm raw}(\mathrm{accept})\). This charges polynomial postprocessing of the accepted tuple without assuming that cost and acceptance are independent. Enumerating \(2^s\) subsets also fits the stated quarter-exponent acquisition budget. The source's quotient-tail proof, including the conditional divisor mean and uniform singleton-block divisor bound, was checked.

## Precise scope for a subsequent relation test

The source supplies no independently saved scalar-root fiber for deterministic integer square roots of products. Conditional independence of Fourier rows at fixed \(D\) does not provide such a fiber. A reader using \(L_i=N-Dt_i\) and \(R_i=-Dt_i\) must prove its own joint square-event and mixed-local-sign probability under the displayed accepted tuple law. Conditioning further on clean gcds or on a square event changes that law and must be charged explicitly.

The existing individual-label gcd and bounded-linear-combination estimates have only their stated readout scopes. They do not bound arbitrary subset-product algorithms. Conversely, the constant proper-factor probability of a hypothetical full-mask draw that includes \(k=0\) does not mean that the acquired nonzero records already provide that draw. No matching lower bound, useful-sign probability, or expected quarter-exponent factoring algorithm is established by this review.

No source or factoring instances, numerical experiments, builds, Git operations, stopped-task inputs, or subject-file edits were used. Direct coordination supplied the exact conditional laws and the output-length correction to both agents studying the separate subset test.
