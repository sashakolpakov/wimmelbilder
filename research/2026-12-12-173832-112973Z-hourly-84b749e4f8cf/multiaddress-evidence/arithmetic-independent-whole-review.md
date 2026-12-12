# Independent whole-file review

Reviewer: arithmetic-support agent. Date: 2026-12-12. Public-clear mathematical and executable review receipt.

PASS for `common-noise-harmonic-reports-at-several-prescribed-addresses.md`, 21,366 bytes, SHA-256 `1a9c5e487a439a69c140fe9c9064b6b7621987b3ac9f53fd3e4bbec5d947c207`. I read the whole final source, including the standalone/proper-gcd scope clarification, the strictly probabilistic small-unit receiver, and the passive fixed-sector decoder, and verified the final file hash. No mathematical correction is requested.

The review covers the literal common-rank translation; signed (A,B) path expansion; the protected half-integer rotation using odd q; the shared triangular comparison; all-input least-prime repair on the same retained pad and ticket; the prime-block density estimate and its multiplication by the pad-uniform reach bound; and the average total-variation estimate. The latter uses fixed unsigned expansion weights and precommitted carriers, so post-pad address and sine/cosine choices do not invalidate the average. The exact standalone claim now explicitly requires every signed carrier sum to be a unit or a multiple of n and both public tests; other sums permit a separately stated verified-divisor exit.

I also checked the two-independent-record section. The exact triangular collision probability is (2s-1)/(3s(s-1)). Averaging over the nonzero local multiplier classes gives (p Pr(W=W')-1)/(p-1), asymptotic to 1/(3p), with the stated O(n/C) perturbation. Screening the centered local residual leaves an unnormalized tail O(1/(p(1+J)^3)); no post-rejection normalization is silently omitted. The common-W alternative and the tiny-address paired-cosine identity have a different coupling, as stated. The public parity in the single odd-address alias formula is correct.

Executable audit and fresh replay used the global Python virtual environment with python-flint:

`python3 -B check.py > arithmetic-replay.json`

The replay was byte-identical to `results.json`, SHA-256 `419e1ea064b3fd26ff09a9112962caae9c98c8d6064552b62e4f7eb82303c23d`. It verifies 168 direct path probabilities, 42 small transcript draws (all gcd repair), a 199*227 repair at height 16, three public-clearance runs on the 239-bit fixture, and two rejected unprotected rotations. The three large gcd counts are respectively 524272, 98292, and 262136, agreeing with the manuscript. Their labels match the native grader on the original tickets. This executable fixes B0=n^3; its tested frequency trees are a subset of the theorem's general input contract.

Reviewed production files:

- `protocol.md`: `d1fc5fb7c9cf99376a533aa8f342747d121920568df3f2130aec7b90cf526041`
- `sampler.py`: `6738d5acce423eea6c9f2ea55c45933600218c2114405c661afdee07cbe5efeb`
- `check.py`: `bdfe654cdc6339a7143272286c65b020637bb08743f8f443c72d353d16b074cd`

My separate registered forward controls, result SHA-256 `aac9aa22da5d763fbafb6daee423af6c0d034a19371099ca4ae19a580cfbef47`, supplied the manuscript's independent counts: 1152 signed words, 3596 certified characteristic bounds, and 144 direct path comparisons. Those controls include repeated powers, a three-row aligned extension, and a large unit frequency. I verified the collision formula mathematically but did not independently replay the separate 984-case collision experiment mentioned in the final paragraph. No test here acquires the excluded factor-bearing joint report.

## Final tuned-unit and passive additions

For the small post-pad unit, the exact jitter is lambda W/p, not lambda W/(2p). The final source uses the corrected expression. The inverse exists because 0<k<C, and b is a unit modulo n. The triangular tail formula gives a central event of probability greater than 3/4; on that event the semicircle decision is strictly correct. The source correctly distinguishes fresh per-bit repetitions from one common-W path. The soft amplitude bound, its positive half-step phase, and its separation of the two antipodal candidates also pass. The fact that this post-pad carrier triggers a whole-modulus alias on every pad is correctly distinguished from the rare failure used by the positive sampler.

I authored and freshly replayed the independent registered controls under `20261212-tuned-single-unit`. Result SHA-256 `92abe6203f2aca79ad1c2a4dded68a3ce2a62860fb3b9696d76efc3d11e14c0b` is byte-identical. They check 280 exact phase identities, 81 certified characteristic comparisons, 41 exact hard success probabilities, and the reported 239-bit soft and hard paths. Three of sixteen large shared-W paths fail and remain in the data; the thirteen central paths all succeed. The deterministic endpoint counterexample and the corrected prime-search helper are documented in that bundle. These are known-prime forward controls, not a factor-free report supplier.

The passive extension is valid uniformly over its admissible pads. After the small-prime pretest, the phase perturbation is below 0.025 turn. Sector midpoint error is at most pi/256, and adding 0.02 complex-mean error still leaves less than 1/16 turn. The nearest-lift recursion uses 3/16 of the candidate spacing, so it stays on the correct branch. Its final reciprocal rounding is justified by p^2<=n. Averaging over pads preserves the common phase sector; neither pad nor frequency is needed by the decoder.

I read and replayed the passive checker with the global Python environment. Its output was byte-identical to result SHA-256 `9b439acd5bfa83af800dcbf2d2d798ec6c31f16f7a9cbe0ae63dbbbeaab40c3c`. The three fixtures use 22528, 32768, and 491520 records; the last has 240 arms and at least 1926 records per arm. All three return the verified least prime. The code uses two fixed admissible prime pads per fixture, independently selected on each record, as its protocol states. It is not a replay of uniform dyadic prime generation. Passive protocol SHA-256: `a5550c8e1183f51903a36255308c10500e2e3e7d999ebf0b4c9426e1738c760c`; checker SHA-256: `18e1627316707343d2775be647ed3aaf12e4273150def3b9cad3255a9090df84`.
