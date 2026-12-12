# Calibration receipt

Corrected replay: 10 predeclared windows, 32768 draws each; 19.978 seconds including 3072 factored-sampler validation draws.

Largest absolute covariance-entry error: 0.01056959 W. Largest empirical standardized entry error: 1.7432. These are diagnostics, not confidence claims.

Largest exact excess variance from the fitted clipped lambda: 7.84094794e-06 W.

| Case | Mode | Estimated lambda | Exact clipped lambda | Exact excess / W | Certified draws for entry error .05 W, failure .05 (not run separately) |
|---|---|---:|---:|---:|---:|
| tiny_323/wide | macroscopic_all_pairs | 0 | 0 | 0 | 70796 |
| near_100/wide | macroscopic_all_pairs | 0.1223417 | 0.1155278 | 3.6956e-06 | 61367 |
| near_100/lower | narrow_diagonal_split | 0 | 0 | 0 | 15342 |
| near_100/upper_narrow | narrow_diagonal_split | 2 | 2 | 0 | 1400 |
| near_1000/wide | macroscopic_all_pairs | 0.164176 | 0.1730428 | 7.8409e-06 | 447115 |
| near_1000/lower | narrow_diagonal_split | 0.07714486 | 0.07774574 | 3.4562e-08 | 22715 |
| near_1000/upper_narrow | narrow_diagonal_split | 0 | 0 | 0 | 659 |
| near_4000/wide | macroscopic_all_pairs | 0.2091659 | 0.2135034 | 1.9235e-06 | 675290 |
| near_4000/lower | narrow_diagonal_split | 0.08998348 | 0.08805169 | 3.7022e-07 | 35465 |
| near_4000/upper_narrow | narrow_diagonal_split | 0 | 0 | 0 | 1855 |

The initial source and results are preserved. Replayed covariance summaries and all sampling counters agree exactly with the initial run. The flat-tie case now returns lambda=2 as required. The rigorous sample-count calculation is exact rational and uses an upward integer logarithm bound. The fixed smoke count is below the conservative count for several cases; the observed errors are not substituted for that certificate.

Python 3.14.6; python-flint 0.9.0. Primality cache: {'hits': 16370430, 'misses': 8190, 'maxsize': 100000, 'currsize': 8190}. Cached entries are booleans only. No factorization of N or candidate denominators was called.

Checks passed: 3072 factored outputs multiply back to their sampled integers and lie in their declared strata; ten covariance/counter replays match exactly; five clipping/tie checks; nonpositive-draw rejection; rational certificate parameters down to 1/10^20. Uniformity follows from the written Kalai proof, not from a histogram test.

No manuscripts, archive inventories or git state were changed.
