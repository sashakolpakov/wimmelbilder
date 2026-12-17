# Exact matrix-rank diagnostic on the unchanged sixteen inputs

Using only \(N\), the adaptive policy recovered a factor by genuine rank difference on **16/16** controls; fixed degree five did so on **10/16**. One ordinary rational chart \(c=1\) achieved both totals. Each identity-matrix control had equal ranks and returned no proper gcd.

| Proper division from the given observable | Adaptive degree | Fixed degree five |
|---|---:|---:|
| Rank at \(c=0\) | 5 | 1 |
| Rank at \(c=1\) | 16 | 10 |
| Rank at first quadratic chart | 16 | 10 |
| Rank at second quadratic chart | 16 | 10 |
| Rank on any chart | 16 | 10 |
| Individual scalar entries at \(c=0\) | 6 | 3 |
| Individual scalar entry only, beyond all ranks | 0 | 2 |
| All ranks or individual zero-chart entry | 16 | 12 |
| Total chart process CPU, seconds | 3.246 | 1.244 |

The [frozen program](tensor-adaptive-smith-protocol.md) uses the same curve choices and all four numerical matrices as the earlier sixteen-input holdout. For integer coordinates at \(c=0,1\), take canonical lifts and the ordinary integer Smith normal form. For \(a+bS\), \(S^2=D\), replace each entry by its multiplication block over \(\mathbb Z/N\), then lift and use the Smith form of the \(2g\times2g\) matrix. Integral unimodular changes of basis remain invertible modulo every prime. At any \(r\mid N\) its native rank equals the number of Smith factors nonzero modulo \(r\). Since the Smith factors form a divisibility chain, a proper gcd occurs precisely when these numerical restriction-matrix ranks differ at the two primes. The solver also records each individual zero-chart entry as a separate observable.

The original modulus-only [solver](tensor-adaptive-smith.py) sealed 128 matrices and their Smith and gcd values before [native verification](tensor-adaptive-smith-grade.py) by direct Gaussian elimination at both primes, producing 256 matching ranks. That grade also verifies exact division and the identity negative for each used dimension. [Raw numerical matrices](tensor-adaptive-smith.jsonl) · [Per-input divisions, ranks and times](tensor-adaptive-smith-grade.json).

The [cached-mixer comparison](tensor-fixed5-cached-mix-results.md) nevertheless recovered all four earlier fixed-degree misses under their original adaptive CPU budgets, and the matched identity-matrix mixer also succeeded on all four. The Smith result locates an actual rank gain while the mixer result shows how ordinary chance divisibility can saturate this particular small-prime benchmark. Neither comparison measures acquisition of the large coefficient matrices on a challenge-size input.
