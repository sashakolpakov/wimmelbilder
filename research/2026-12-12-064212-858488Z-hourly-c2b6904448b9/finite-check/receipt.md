# Finite Jacobi two-scale check receipt

All precommitted fixtures completed. Native unit readings and exact means passed. The tiny complete-period enumeration agreed exactly with every first, second and mixed moment. The three larger fixtures used only the frozen seeds and draw counts.

| Fixture | Inclusive I | Exact mean (both) | Exact raw variance | Exact control variance | Direct raw variance | Direct control variance |
|---|---|---:|---:|---:|---:|---:|
| tiny_323 | wide [9,17] | 1 | 2.365501 | 5.032168 | 2.366604 | 5.034515 |
| near_100 | wide [58,115] | 1 | 22.168698 | 38.501345 | 21.972228 | 39.193983 |
| near_100 | lower [58,86] | 0 | 10.912309 | 22.885536 | 10.752269 | 23.326553 |
| near_100 | upper_narrow [100,107] | 1 | 2.438088 | 2.438088 | 2.464323 | 2.464323 |
| near_1000 | wide [573,1145] | 1 | 236.260230 | 425.290943 | 234.935027 | 424.317912 |
| near_1000 | lower [573,858] | 0 | 114.704020 | 215.699877 | 114.052946 | 214.592569 |
| near_1000 | upper_narrow [1001,1035] | 1 | 13.441974 | 26.896578 | 13.509462 | 27.503598 |
| near_4000 | wide [2237,4474] | 1 | 948.850507 | 1668.718881 | 972.753586 | 1679.739780 |
| near_4000 | lower [2237,3355] | 0 | 459.061926 | 864.011285 | 461.516986 | 874.343360 |
| near_4000 | upper_narrow [3914,4052] | 1 | 54.520064 | 113.389053 | 52.732540 | 107.416292 |

Direct variances are unbiased sample estimates for the larger fixtures. For the exhaustive tiny fixture that displayed estimator has the usual finite-population n/(n-1) factor; the exact population moments were separately asserted equal as rational numbers. Full fractions, sample histograms, periods, diagnostic z-scores and metadata are in results.json.

This checks finite instances only. It does not establish an asymptotic variance bound or a target-time arithmetic supplier. No performance extrapolation or manuscript change was made.

Reproduction: python3 /tmp/jacobi-two-scale-review/check.py, after copying the three input files to a fresh directory (outputs are exclusive and cannot be overwritten).
