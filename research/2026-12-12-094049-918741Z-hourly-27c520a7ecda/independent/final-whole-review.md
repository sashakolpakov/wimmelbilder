# Independent whole mathematical review and exact replay

Reviewed the complete 99-line, 15,884-byte workspace source `a-largest-prime-threshold-for-repeated-quadratic-readings.md`, SHA-256 `cf72753d736e77a0e2a1eece327da8a775349aea0a00546ab6e7ea1d7e3dacc5`.

Result: PASS. One earlier threshold-range issue was reported and corrected before this version: with two possible 1/20 errors, 0.68 was not a safe comparison level; the frozen proof fixes 0.76. No remaining mathematical correction was identified.

The whole read checks:

- The local collapsed-parent weights and first equal-pair collision probability give the stated c-plus/c-minus formulas. Averaging separately normalized posteriors over the external Haar unit gives the product of half-sums. It is not a ratio of forward-weighted sums. The argument holds at repeated prime powers.
- H_t is strictly increasing with derivative comparable to (t+1)/x. The threshold constants after trial division through 11, capped noisy bisection, logarithm guards without exact real comparisons, and the length-dependent complete divisor windows give the stated all-input receiver. The general divisor windows are essential; a fixed n^(1/4) radius for large divisors alone would not justify the complete relative-window invoice.
- For nearby ratios, omitted positive-sign changes are uniformly negligible when t exceeds the specified precision/length guard; omitted negative-sign changes cancel against the same endpoint baseline. The fallback covers the complementary parameter range. Binary counts are handled through logarithmic odds, not through explicitly expanding their powers. Relative enclosures give exact Bernoulli comparison, with rare high-precision/fallback work paid by the lazy-uniform tail.
- In the added final section, telescoping gives Z>1/3 and Z=O(omega). The geometric bound places at least 3/4 of the normalized increment mass near a native-prime transition. The unconditional height/flag sampler is genuinely polynomial at the specified t, but its positive flag is rare. Given factors, the two-sided envelope has constant mass per component (the displayed unscaled integer kernel has mass 7), rejection costs O(omega), and the selected offset supplies the denominator guard. This does not acquire a normalized positive-height draw without factors.
- The distinction between binary repetition parameters and a forward execution of a numerical number of quadratic records is explicit. Neither an absolute threshold supplier nor the normalized positive-height supplier is claimed to follow from the attained adjacent coins.

## Independent finite evidence

The protocol was written before implementation. The declared small fixtures are n=9,15,25,35; the checker enumerates every monic quadratic and unit parent, and every external target b. It acquires one-quadratic likelihood/collision tables directly and uses independence to combine them at every h,t in {1,2,3,4}. In total this checks 44,186 coefficient/parent pairs, 1,076 local kernel entries, and 64 separately normalized Haar posterior laws against the product formula. All 64 external averages differ from their forward-weighted counterparts. For example, n=15,h=t=1 gives 285/637 externally and 1/2 with forward weighting.

Rational threshold controls use the declared lists of bases {13,17}, {13,17,19}, {13}, and the repeated-power fixture 13^2*17. The original h<=64 sweep had no upper-threshold triggers under its conservative integer slack. That fact was recorded, its output retained, and a prospective extension to h<=160 was added to the protocol before rerunning. The final run checks 50 lower-threshold implications, 967 conservative upper-threshold implications, and 960 exact adjacent/multistep ratio identities. All pass. The independent replay is byte-identical. These finite checks do not implement the divisor-window lattice or prove the asymptotic runtime; those are covered by the mathematical review above.

Evidence pins:

- `protocol.md`: `a19dd6f1454c3d11c2860c5e10f2d913d659aff054bbbdb858770ccbd6cea7cb`
- `check.py`: `caf322ad5a7409ffd5654ea6d836184ab265f25d16e3b82a1336e0eac6dd378d`
- `results.json` and identical `replay.json`: `48903a3689cadfac831a3f56210cacc2a531062872efebf8c658ee61fc9a3f0d`
- Retained `initial-64-results.json`: `5bf78cf6f74cf4d70f5778edbd3871be6f958d3bffd6ecc6c68e145b14b64682`

No large arithmetic targets, factoring benchmarks, workspace source edits, or Git operations were performed by this reviewer.

## Final finite-evidence append, 105-line version

Bound the final 17,095-byte / 105-line source, SHA-256 `5ab619d583869145effe70c63c89535d4b1f5e23b911c792967f4b5006a56b84`. Its first 99 lines hash exactly to the previously reviewed `cf72753d...`; the sole addition is the finite-check heading and two paragraphs.

All quoted independent counts match the frozen result above: 44,186 coefficient/parent pairs; 64 Haar laws; 50 lower, 967 upper and 960 ratio checks; the example 285/637 versus 1/2 is exact. I also read the root sweep protocol and code in `rumor-binary-threshold-root-20261212`, reran the sweep, and compared its output byte for byte to the frozen results. Its six fixtures give 56 ratio checks in total. The three t=2^64 cases take exactly 71,72,73 comparisons and each returned search interval has two integer sites and contains the largest prime. The reported distinction between factor-supplied curve evaluation, direct finite divisibility verification, and the proved asymptotic window algorithm is accurate. The sweep uses 85-digit Decimal arithmetic and is a numerical control, not an exact-arithmetic proof of the 30-bit estimate.

Root-sweep evidence pins: protocol `510212a9facb6ac3013de6f9b01c4ed16980f73cbb212b7b15e56160035d08ad`; checker `3ff03e625de207dbae4c86178be233d645066fb5be1dc6a2f8c5df2ef5681d1a`; frozen results and independent replay `a0f0da3924aa5d10cdf1a0affc8445363b37cae6034ec7ab24fc9d49c4eb66ca`.

Final result: PASS, with no manuscript or Git edits by this reviewer.
