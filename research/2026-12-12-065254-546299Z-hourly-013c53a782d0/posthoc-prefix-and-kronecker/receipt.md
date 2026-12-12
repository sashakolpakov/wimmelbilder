# POST-HOC exact prefix and Kronecker extension receipt

This was explicitly planned after the original results. The original directory files were not modified.

All nine odd-prefix variance comparisons and all eighteen Kronecker window/prefix comparisons passed exactly. Every exact mean equals the native-prime count. Literal and folded Kronecker moments agreed exactly.

| Fixture | Law | Interval | Native mean | Raw variance | Control variance |
|---|---|---|---:|---:|---:|
| near_100 | odd_prefix | wide_prefix [1,115] | 1 | 49.074719 | 37.964762 |
| near_100 | odd_prefix | lower_prefix [1,86] | 0 | 36.606209 | 27.387162 |
| near_100 | odd_prefix | upper_narrow_prefix [1,107] | 1 | 45.678877 | 34.035587 |
| near_100 | kronecker | wide [58,115] | 1 | 47.062598 | 40.357836 |
| near_100 | kronecker | wide_prefix [1,115] | 1 | 181.518471 | 48.370905 |
| near_100 | kronecker | lower [58,86] | 0 | 22.138028 | 22.138028 |
| near_100 | kronecker | lower_prefix [1,86] | 0 | 126.039899 | 36.261810 |
| near_100 | kronecker | upper_narrow [100,107] | 1 | 4.969748 | 4.969748 |
| near_100 | kronecker | upper_narrow_prefix [1,107] | 1 | 164.268539 | 44.301926 |
| near_1000 | odd_prefix | wide_prefix [1,1145] | 1 | 679.930057 | 364.840810 |
| near_1000 | odd_prefix | lower_prefix [1,858] | 0 | 492.123850 | 273.081870 |
| near_1000 | odd_prefix | upper_narrow_prefix [1,1035] | 1 | 603.559424 | 327.930559 |
| near_1000 | kronecker | wide [573,1145] | 1 | 567.866771 | 411.512248 |
| near_1000 | kronecker | wide_prefix [1,1145] | 1 | 2802.950910 | 475.477102 |
| near_1000 | kronecker | lower [573,858] | 0 | 248.463141 | 215.590239 |
| near_1000 | kronecker | lower_prefix [1,858] | 0 | 2011.276130 | 356.971363 |
| near_1000 | kronecker | upper_narrow [1001,1035] | 1 | 26.245490 | 26.245490 |
| near_1000 | kronecker | upper_narrow_prefix [1,1035] | 1 | 2491.798134 | 431.661650 |
| near_4000 | odd_prefix | wide_prefix [1,4474] | 1 | 3014.294753 | 1437.200933 |
| near_4000 | odd_prefix | lower_prefix [1,3355] | 0 | 2211.949540 | 1083.253582 |
| near_4000 | odd_prefix | upper_narrow_prefix [1,4052] | 1 | 2702.622206 | 1301.131560 |
| near_4000 | kronecker | wide [2237,4474] | 1 | 2401.030592 | 1608.494130 |
| near_4000 | kronecker | wide_prefix [1,4474] | 1 | 13265.563394 | 1866.907817 |
| near_4000 | kronecker | lower [2237,3355] | 0 | 1015.849271 | 850.844944 |
| near_4000 | kronecker | lower_prefix [1,3355] | 0 | 9517.869442 | 1400.266047 |
| near_4000 | kronecker | upper_narrow [3914,4052] | 1 | 111.290157 | 111.290157 |
| near_4000 | kronecker | upper_narrow_prefix [1,4052] | 1 | 11856.013209 | 1688.117305 |

Tiny N=323: exhaustive period 15015 for the odd law and 60060 for the Kronecker law. All first, second and mixed moments agreed exactly; the full-period 2-symbol mean was zero. The termwise identity was checked on every tiny Kronecker draw.

Short initial k-ranges are a different law. Preselected finite-K cases with larger controlled variance:

- kronecker, original_interval, K=31: variance increase 0.145682
- kronecker, original_interval, K=64: variance increase 0.381836

All exact fractions and finite-K mean drift are recorded in results.json. No asymptotic or performance extrapolation is made. To reproduce, copy PLAN.md, fixtures.json and check.py into a fresh directory and run that copy of check.py. Outputs are exclusive.
