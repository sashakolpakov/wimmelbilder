# Independent whole-file review and replay

Date: 2026-12-12. Reviewer: arithmetic_support_structure.

**PASS.** I read the entire final manuscript `arbitrary-translations-in-fourier-band-grams-of-jacobi-panels.md`, including the affine-input extension and finite-verification section. The reviewed file is 10,791 bytes, SHA-256 `e58d95988461c584add1cf074cb1ad38260217770c718b9b2227405e7054b566`. No mathematical correction was found.

The proof review checked conditional arc discrepancy (rather than total variation to continuous Haar), Fejer smoothing at half-open endpoints, the local characteristic factors for odd and even prime exponents, parity, the exceptional-offset CRT enumeration, the high-subset product contraction and subtraction of low subsets, the precision/cost budget, and the exact affine-input sign relabeling and relative translation. The retained offsets cover zero and negative harmonics, including the zero resonance when high subsets remain. The result is a priced normalized band-Gram computation on the supplied screened panel; it does not supply physical interval localization or a factoring algorithm.

I also read `check.py`, the original protocol, and its documented precomparison coverage amendment, then independently replayed the checker using the global Python environment. The replay output is byte-for-byte identical to `results.json` and is saved as `independent-replay-results.json`.

- Checker: 5,791 bytes, SHA-256 `f0ea6e9eac6d76f342edd80e4b38413c4628a0498c5f16e83030f13b9af9b683`.
- Protocol: 2,037 bytes, SHA-256 `99290e0fe121028a66c50588fb167ad574325687e8b66c151ac4573715023d8d`.
- Coverage amendment: 616 bytes, SHA-256 `d85a0e1eebef8c5d318f237e40397b8143c303dd280bbe0e427de96dc383c1f1`.
- Saved and replayed results: each 817 bytes, SHA-256 `43b47fe4ca9898108f1e742adbe1f5b1521471b5fcf4893c317c2aed31f7e623`.

All 140 Gram comparisons, 35 separate high-subset smoothing/omission checks, and 15 affine-input comparisons passed. Maximum exact-expansion/FFT discrepancy was `1.2967404927621828e-13`; sparse approximation error was `0.0019107349973016194`; the largest observed total error/budget ratio was `0.06025363770909503`; affine-input discrepancy was `8.461906972813293e-17`. These are synthetic finite identity and error-bound checks at period 92,378, not arithmetic-target or factorization experiments. No publication or Git state was changed by this review.
