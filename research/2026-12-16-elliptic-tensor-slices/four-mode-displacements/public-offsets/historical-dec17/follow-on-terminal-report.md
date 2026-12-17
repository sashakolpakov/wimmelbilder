# Terminal historical benchmark results

The audit recorded 0 distinct inputs with a verified proper divisor. The terminal state was `deadline`. The run began at 2026-12-17T01:47:22.786060+00:00 and ended at 2026-12-17T11:47:23.308955+00:00.

| Input | Completed tensor batches | Interrupted tensor batches | Completed ECM curves | Interrupted ECM curves |
| --- | ---: | ---: | ---: | ---: |
| RSA-100 | 47,949 | 2 | 5,431 | 0 |
| RSA-250 | 47,945 | 6 | 5,429 | 2 |
| RSA-280 | 47,945 | 7 | 5,430 | 1 |
| matched-hard-0 | 47,944 | 7 | 5,428 | 3 |

| Input | Arithmetic backend | Bound | Completed tensor batches | Sum of worker wall s | Geometry CPU s | Comparison CPU s |
|---|---|---:|---:|---:|---:|---:|
| RSA-100 | gmp | 255 | 15,538 | 15,170.02 | 829.84 | 6,657.50 |
| RSA-100 | gmp | 2047 | 15,538 | 22,700.05 | 4,938.23 | 6,596.87 |
| RSA-100 | gmp | 8191 | 15,541 | 47,188.85 | 18,888.00 | 6,572.34 |
| RSA-100 | original | 255 | 446 | 325.93 | 106.08 | 190.85 |
| RSA-100 | original | 2047 | 445 | 1,449.49 | 1,202.30 | 208.28 |
| RSA-100 | original | 8191 | 441 | 10,819.33 | 10,351.38 | 375.41 |
| RSA-250 | gmp | 255 | 15,537 | 31,344.73 | 1,918.84 | 11,654.13 |
| RSA-250 | gmp | 2047 | 15,537 | 49,533.24 | 11,806.89 | 11,628.58 |
| RSA-250 | gmp | 8191 | 15,539 | 107,559.30 | 45,585.02 | 11,611.79 |
| RSA-250 | original | 255 | 446 | 592.61 | 145.82 | 330.15 |
| RSA-250 | original | 2047 | 445 | 1,928.09 | 1,457.82 | 347.07 |
| RSA-250 | original | 8191 | 441 | 12,039.40 | 11,350.73 | 510.61 |
| RSA-280 | gmp | 255 | 15,537 | 35,763.52 | 2,329.59 | 12,860.51 |
| RSA-280 | gmp | 2047 | 15,537 | 58,450.88 | 14,710.72 | 12,850.08 |
| RSA-280 | gmp | 8191 | 15,539 | 131,662.42 | 57,179.40 | 12,817.65 |
| RSA-280 | original | 255 | 446 | 659.43 | 156.53 | 361.54 |
| RSA-280 | original | 2047 | 445 | 2,051.03 | 1,527.02 | 378.07 |
| RSA-280 | original | 8191 | 441 | 12,379.39 | 11,633.96 | 544.60 |
| matched-hard-0 | gmp | 255 | 15,537 | 36,159.11 | 2,330.22 | 12,872.34 |
| matched-hard-0 | gmp | 2047 | 15,537 | 57,720.48 | 14,572.13 | 12,842.10 |
| matched-hard-0 | gmp | 8191 | 15,538 | 130,741.73 | 56,759.07 | 12,812.53 |
| matched-hard-0 | original | 255 | 446 | 655.39 | 155.83 | 361.14 |
| matched-hard-0 | original | 2047 | 445 | 2,056.03 | 1,531.50 | 377.25 |
| matched-hard-0 | original | 8191 | 441 | 12,356.13 | 11,610.99 | 542.57 |

Each row retains its recorded backend. Legacy rows without a marker used the original evaluator. The JSON gives the section totals for each backend and clock.

The aggregate audit includes per-input, per-setting and per-section results, interruption counts, and SHA-256 identifiers for the original terminal receipts. [Aggregate audit](follow-on-terminal-audit.json) · [Earlier pilot](historical-dec17-benchmark-report.md)
