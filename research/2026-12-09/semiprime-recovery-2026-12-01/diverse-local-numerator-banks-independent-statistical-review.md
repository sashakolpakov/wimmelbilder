# Ordinary whole review: diverse numerator banks

Date: 2026-12-06. Reviewer: `expected_lattice_transfer`.

**Verdict: PASS.** I read all eight sections of the frozen subject and independently verified the finite statistical inequalities and their relation to the declared acquisition policies. No correction or subject edit was needed.

Subject: `/tmp/diverse-local-numerator-banks-and-joint-posterior.md`, 12,958 bytes, SHA256 `2a1e360841a06bb8936e29fb747e954c1ee0b6667ab476a733dfed9310d5431f`.

The actual domain is balanced odd semiprimes, unchanged `H=ceil(sqrt(N))`, rational `1<=V<=H`, and positive integer `t,K`. The multiplier coordinates are independent and uniform on the complete interval `[0,K)`; zero and nonunits are retained. Rows are not assumed independent.

Checks performed:

- Grouping modulo `h/gcd(h,N)` gives the exact nonnegative periodic second moment. Complete periods, or the finite geometric sum, give the discrepancy at most `min(1,d_h/K)` without an extra residue-count factor. The `h=1` exception is included correctly.
- The assumption `V<=H` pays the denominator bound. The coprime second-moment estimate, both weighted sums in (9), and the Lipschitz bound for the integer power give (10) with its displayed constants, including all small and large rows.
- The prime row is unchanged by every multiplier. Its weight and Bernoulli's inequality give the pointwise `g_0=3^(-20)/2` floor when `V>=16t`. The all-multiples bounds `D_0` and `G_a<=8` are valid.
- The separately normalized posterior estimate follows from this pointwise floor, not a ratio of expectations. Markov's inequality gives the stated high-prior-probability statement. The differently normalized joint law and its different bank marginal are correctly distinguished.
- With `1<V<=H`, the minimal integer in (15) exists. The guard `[4(t+1)]^4<=V` implies both the factor-floor hypothesis and (16). The stated exponential-quarter envelopes eventually satisfy the finite guards; no distribution over input integers is used.
- The acquired factored-row formula accepts numerator `aN` with only its written-length cost changed. The bank is held fixed in (18)--(19); eventual acceptance is certain because of the factor floor. Redrawing the bank instead yields the stated normalizer-weighted law. The proposal normalization and Jensen inequalities in (20) correctly retain `Theta(H)` proposal counts in the concrete family, rather than turning high posterior success into quarter-cost acquisition.

Disclosure: I provided the preliminary direct checks of period, discrepancy, factor floor, and weighted-tail constants credited in section 8, and previously reviewed the completed samplers. This whole review is not represented as independent authorship or as a fresh proof of all imported analytic and primality algorithms. The separate cost reviewer owns an additional independent invoice check.

Freshly verified input pins under `/Users/sasha/rumor/semiprime-recovery-2026-12-01/`:

- `numerator-averaging-of-local-primitive-readings.md`: 9,229 bytes, SHA256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`.
- `exact-local-angular-frequency-power-sampling.md`: 9,025 bytes, SHA256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`.
- `local-angular-reading-spatial-power-sampler.md`: 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`.

The positive result is concentration of the specified normalized posterior under the original uniform bank law. The cost statement concerns the specified rejection policies only. Other factor exits, alternative acquisition, and multi-sample arithmetic are excluded; no all-input or quarter-exponent factoring result follows. No instances, experiments, builds, Git operations, coefficient tuning, or stopped-task inputs were used.
