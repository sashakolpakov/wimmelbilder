# Independent whole review: exact local frequency sampler

Date: 2026-12-06. Reviewer: `expected_lattice_transfer`.

**Verdict: PASS in the stated guarded domain.** I read the entire subject and independently checked every displayed formula and the complete expected-work argument. No correction or subject edit was needed.

Subject: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/exact-local-angular-frequency-power-sampling.md`, 9,025 bytes, SHA256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`.

The Möbius formula retains every wrap and cancels the zero numerator for `h>1`; the separate `h=1` coefficient is exactly one. The denominator lower bound controls certified absolute evaluation, including cancellation and very large exponential arguments, with polynomial guard-bit length. Supplied factorization pays divisor enumeration without factoring `N`.

I independently checked the proposal normalization: the interval contains exactly `H` integers, Kalai interval rejection costs `B+1` calls in expectation, and the geometric interval mass times the stated acceptance probability is exactly `|b_h|^2/(8H)`. The envelope makes acceptance a valid probability. Exact random-bit comparisons need no zero test and have geometrically decaying refinement tails conditional on each proposal. The elementary average bound for `tau(h)`, together with geometric moments of `B`, pays all divisor work and every rejected factored-integer draw. Renewal multiplies unconditional proposal cost by inverse acceptance without requiring within-proposal cost/acceptance independence.

The imported continuous Parseval estimate and public guard yield acceptance at least `3c_*/(32V)`. This proves the stated `O(V)` times polynomial written-input expected bit bound. The output-size claim is also consistent with the actual exponential row tail: after normalization, the probability of `h/H>t` is at most `min(1,C V exp(-2t))`, so fixed moments of its written length are polynomially bounded in the written inputs.

For balanced odd semiprimes, the two prime rows give the constant unnormalized lower mass, while summing the envelope over all multiples of either prime gives the constant upper mass. Dividing by `Z_infinity=Theta(H/V)` proves `Theta(V/H)` for precisely the stated proper-gcd readout. This is not a restriction on other uses of the returned factorizations or several samples.

Fresh primary reading: Adam Kalai, *Generating Random Factored Numbers, Easily*, the complete one-page algorithm and analysis at <https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf>. Its prime-occurrence calculation and rejection step give the exact uniform factored-integer law and polynomial expected number of primality tests. The subject correctly uses deterministic polynomial-time primality decisions to avoid an error in that law. I did not reprove a primality-testing theorem.

I also freshly read the entire completed `joint-angular-and-spatial-fourier-power-sampling.md`, which is properly credited for the factored-shell proposal. The local-reading analytic inputs were reviewed previously; this is an independent review of their new finite Möbius/rejection application, not a claim to have repeated every analytic or external primary proof.

Freshly verified completed input pins, all under `/Users/sasha/rumor/semiprime-recovery-2026-12-01/`:

- `local-angular-reading-spatial-power-sampler.md`: 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`.
- `primitive-angular-readings-and-the-factor-coefficient.md`: 9,525 bytes, SHA256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`.
- `numerator-averaging-of-local-primitive-readings.md`: 9,229 bytes, SHA256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`.
- `joint-angular-and-spatial-fourier-power-sampling.md`: 10,561 bytes, SHA256 `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c`.

The acquired output is an exact positive integer Fourier frequency of the local angular mean, with its complete factorization. This is genuinely different from the earlier spatial-power sampler. The input is integer `N>=3`, rational `V>=1`, the stated height, and the explicit public guard. No uniform-angular-mean frequency law, quarter-exponent factoring conclusion, deterministic interval-unranking method, or saved-root incidence is imported. No instances, experiments, builds, Git operations, or stopped-task material were used.
