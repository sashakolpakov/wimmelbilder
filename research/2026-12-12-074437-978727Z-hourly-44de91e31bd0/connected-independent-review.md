# Independent review of arbitrary-shift Fourier band Grams

Reviewed the complete manuscript arbitrary-translations-in-fourier-band-grams-of-jacobi-panels.md, 10,791 bytes, SHA-256 e58d95988461c584add1cf074cb1ad38260217770c718b9b2227405e7054b566.

The Fejér smoothing is applied to the interval indicator before the modulation. Its integrated symmetric-difference bound follows by splitting the kernel majorant at 1/(2G), giving (1/2+log G)/G and two private-unit discrepancies. This remains uniform at endpoints and for every signed shift. The even-exponent local characteristic away from a multiple of its prime is (p−2)/(p−1), including the unit-indicator contribution. The two private Gauss coordinates per active row give the missing divisibility factors in the bound for unlisted harmonics.

I checked that each r-prime product exceeds the whole offset range length, the residue solution is valid for negative shifts and zero, and subtracting the explicitly handled low subsets from the Euler product retains their sharp values only once. The per-subset errors sum against probabilities totaling one. The cutoff, enumeration count, rational denominator heights and guarded Fourier coefficients justify the stated cost without a numerical factor in the translation. The affine-input sign relabeling and relative translation follow with the displayed conjugation convention and fixed parity coordinate. The sign invariance is properly restricted to these panel Grams.

I reran the frozen check.py (SHA-256 f0ea6e9eac6d76f342edd80e4b38413c4628a0498c5f16e83030f13b9af9b683). Its output was byte-identical to results.json (43b47fe4ca9898108f1e742adbe1f5b1521471b5fcf4893c317c2aed31f7e623), covering 140 Gram comparisons, 35 high-subset checks and 15 affine comparisons. I also read the pre-comparison coverage amendment. The reported bounds and roundings match those results.

Whole mathematical and numerical review passed. Independent connected-relations reviewer, 12 December 2026.
