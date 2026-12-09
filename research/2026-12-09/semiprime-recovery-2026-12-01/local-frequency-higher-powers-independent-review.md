# Ordinary whole review of higher local frequency powers

Date: 2026-12-06. Reviewer: `expected_lattice_transfer`.

**Verdict: PASS with the subject's stated domain and qualifications.** I read the entire saved subject, including the sampler invoice, exact expansion, coprime resonant-row estimate, and final statistical scope. No correction or subject edit was needed.

Subject: `/Users/sasha/rumor/semiprime-recovery-2026-12-01/local-frequency-higher-powers-and-resonant-rows.md`, 7,327 bytes, SHA256 `c8e0fb8aab06809ba5d85bb9122b88007d9507afb7ea1ca8d3203da0c616f306`.

Disclosure: before this file was written, I checked the root's proposed argument and supplied the explicit qualifications that the tail constant exceed two and that the prime-block count uses `V/log H -> infinity`, not merely the earlier sampler guard. This is a whole-file check with independent verification of the calculations, not independent authorship of the argument. The saved choice `L=ceil(8 V log log V)` and the explicit parameter range retain both qualifications.

The powered acceptance probability is valid, and its raw accepted mass is exactly the displayed weight divided by `8H`. Certified interval powering on `[0,1]`, using rounded repeated squaring, requires only polynomial work in precision and `log t`; the Lipschitz bound pays the extra guard bits. The unchanged proposal's average divisor count and geometric interval-index moments pay all rejected work. Exact probability comparisons retain geometric refinement tails. Thus the invoice is `H/Z_t` times the stated polynomial, without a hidden enumeration of numerator tuples. The substituted Jensen estimate uses the earlier norm estimate on its imported guard, which the asymptotic range here eventually satisfies.

For every resonant row, the prime numerators not dividing the row contribute at least `1/(64 e log V)`. The stated eventual condition `V>=16 log(2H)`, with `log(V/2)>=log V/2`, pays the removed prime divisors. The complete remaining tail is at most `(log V)^(-4)`. The bound `Re B_h>=1/(128 e log V)` therefore follows for sufficiently large inputs.

The phase has second derivative comparable to `k/H`. The resulting exponential-sum estimate and finite discrepancy inequality give exactly the claimed `H/(3L)+O(H^(2/3))` resonant count for `H<=h<2H`, with the endpoint conventions harmless within that error. Removing at most eight noncoprime rows is valid on balanced semiprimes. The error is negligible under the stated range of `V`. Taking logarithms of (5), uniformly for integer `1<=t<=C_t log H/log V`, gives coprime weight `H^(1-o(1))`. The total weight on all multiples of either factor is bounded by an absolute constant, so the proper-gcd probability is at most `N^(-1/2+o(1))` for this law.

Fresh input pins: `exact-local-angular-frequency-power-sampling.md`, 9,025 bytes, SHA256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`; `local-angular-reading-spatial-power-sampler.md`, 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`, both in the subject's directory. These completed inputs were previously read and reviewed. In the preceding argument check I also read Elkies's second-derivative statement and proof and an authoritative finite Erdos--Turan statement; I do not claim a new whole review of all primary sources cited by the author.

This is a statement about the specified escort weights and direct proper-gcd readout. It does not prove a lower bound for other decoders, sample combinations, parameter ranges, or factoring algorithms. The estimate `H/Z_t=H^(o(1))` by itself is not an expected quarter-cost bound. No instances, experiments, builds, Git operations, source extensions, or stopped-task inputs were used.
