# Independent whole-proof and finite verification receipt

2026-12-12 — arithmetic_support_structure.

PASS for `additive-product-noise-on-a-hidden-crt-value.md`, 12,329 bytes, SHA-256 `fa3c314afd4cbe40590d406c9765b280d32cba76a8b00f05d25c671a0136c3d4`.

I read the whole manuscript and its final all-input addition. The conditional sampler for (X,Z), physical density (1), interval discrepancy, integer four-center selector (2), and factor recovery pass. For the fresh-bank attachment the X values are drawn independently before generating the bank, which preserves the required joint law; it does not condition a new hidden value on externally fixed coefficient rows. For arbitrary odd n, factoring only gcd(X,n) has the stated expected trial cost, and the locally computable prime-power center supplies exactly the uniform image coset. The expectation of the gcd and the displayed product discrepancy bound are correct. The limitation on globally ordered factor rules is necessary and stated.

The unit-separated four-corner extension passes: common unit scaling makes every nonzero corner difference uniform on its primitive additive-order class. Constant-size coarse blocks isolate a signed atom with constant probability after the specified small-prime removal; repeated signed bisection then reaches an actual corner and its gcd verifies the factor.

The Fourier normalization is correct for the unnormalized sum of characteristic coefficients. The addressed score is computable from the three gcds, and its expectation is exactly the density. The dyadic proposal has normalizer O(log n), the corrected complex sample is bounded by four times that normalizer, and the geometric denominator admits the stated polynomial guard precision. The contrast removes its one-prime and uniform terms. Equal-axis corners and the two ordinary polynomial roots must be treated explicitly, as the manuscript does. Every remaining root of the translated monic quadratic gives a proper factor when the axis difference is a unit. I checked the cited Coppersmith survey's polynomial-time extension to the full N^(1/d) radius (printed page 23); in degree two this justifies the translated square-root-sized root-listing calls and the covering invoice. The resulting deterministic contrast accuracy is O(n^-1/2); this does not provide the finer physical prefix oracle.

Before execution I wrote `protocol.md` and then independently implemented `check.py` in this directory. It exhausts 7,379 ordered product pairs across n=15,35,77 and checks both native orientations. All 1,016 point-density comparisons, 59,032 ticket terms, 31,064 canonical interval comparisons, 260 calibrating prefixes, 4,160 dyadic perturbation cases, and 520 disjoint-rectangle prefix identities pass. All six binary-search decoders return verified proper divisors. A second run reproduced the JSON byte for byte.

I also read and independently replayed the separate supplied Fourier checker in `../20261212-product-noise-fourier`. It reproduced its JSON byte for byte: 508 conditional histograms, 508 exact mean-score comparisons, 144 addressed bands, and 36 contrasts. The Fourier comparisons use the declared 1e-9 tolerance; the first suite uses exact integers and fractions throughout. Both finite summaries match the manuscript. No test implements or benchmarks Coppersmith or supplies the fine prefix oracle.

No manuscript or Git edits were made. This receipt and the small evidence files are public-clear.

## Primary-source check

[Coppersmith, Finding Small Solutions to Small Degree Polynomials, printed page 23](https://cr.yp.to/bib/2001/coppersmith.pdf#page=4).

## Evidence pins

- `20261212-product-noise-audit/protocol.md`: 2187 bytes; SHA-256 `441c444650e374bf2dd3fc4b51a592ea35c74487798e9f1630fd1f34d23608b7`.
- `20261212-product-noise-audit/check.py`: 4650 bytes; SHA-256 `744a4822562a7b831c90b617f209957a32a5f80a74d1c392eed49cf637aba17f`.
- `20261212-product-noise-audit/results.json`: 3242 bytes; SHA-256 `07fded1dd050a04eea34cdcb4fcfa63bf9e8673c5ddbd4be887a808259d8153b`.
- `20261212-product-noise-audit/replay-results.json`: 3242 bytes; SHA-256 `07fded1dd050a04eea34cdcb4fcfa63bf9e8673c5ddbd4be887a808259d8153b`.
- `20261212-product-noise-fourier/protocol.md`: 956 bytes; SHA-256 `b3583b445e6b112ec900bcaeab4233884a59b8b8c2354f26e373442374e4bee1`.
- `20261212-product-noise-fourier/check.py`: 3467 bytes; SHA-256 `ae24a34cf2fbb9e60f8939eaf085d15f20a7df423058ba0bf542de98fa3f3f7e`.
- `20261212-product-noise-fourier/results.json`: 445 bytes; SHA-256 `ce21dbf3c0664448aadf7094cf949a47891ca2209e154369d7381894611f574a`.
- `20261212-product-noise-fourier/independent-results.json`: 445 bytes; SHA-256 `ce21dbf3c0664448aadf7094cf949a47891ca2209e154369d7381894611f574a`.
