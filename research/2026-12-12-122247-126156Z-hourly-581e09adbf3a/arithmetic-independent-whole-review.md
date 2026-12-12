# Independent whole-proof and exact-control review

Public-clear review of `first-deviation-of-a-quadratic-mean-square-and-factor-pairs.md`, 6706 bytes, SHA-256 `a4e8a323f6cb2fa8f72d8efa104d1fff617b982b726ccb2d557ad4dba4a1c9d0`.

Result: PASS. I independently read the complete final manuscript and checked the counting identity, the physical-shift identity, the paid near-threshold interval, the padded all-input receiver, and the example excluding coverage by those near-threshold intervals. No mathematical correction is requested.

For the main identity, after grouping by absolute magnitude, the equal-magnitude contribution is exactly `1+4j`. Under `j^2<2m`, any distinct colliding magnitudes have square difference exactly `m`. Oddness makes their parity signs opposite. Nonzero smaller magnitude gives eight negative ordered terms; zero gives four. This verifies both the factor-pair coefficient and the separate square correction. The physical-shift identity follows from the midpoint reflection and the one-step parity recurrence, including the modular inverse of 4 and the overall sign.

For the acquired near-threshold computation, the smaller divisor lies in `[j-sqrt(j^2-m),sqrt(m)]`, whose width is at most `sqrt(j^2-m)=O(m^(1/4)*sqrt(delta))`. Throughout the stated range its lower endpoint exceeds `(sqrt(2)-1)*sqrt(m)`. The cited all-divisors small-root window therefore covers it in `O(1+sqrt(delta))` windows, with polynomial additional bit work. The fixed-divisor theorem lists composite divisors as well as prime divisors; this is required here.

For recovery, stripping 2 and 3 and recursively removing square blocks leaves a nonsquare block coprime to 3. Each padded modulus remains nonsquare. The explicitly subtracted pairs are exactly the pairs whose operands have only trivial gcds with the original block, with no duplicate pairs. Their subtraction leaves a monotone count. Error at most one gives error at most one eighth after division by eight, so nearest-integer recovery is sound even at the endpoints of the allowed error. At the first positive index, sum and product determine the unique new pair. For a prime divisor `p<=sqrt(n)`, the proposed power of 3 gives squared half-sum at most `4m/3`, safely below `2m`, including repeated prime factors. Padded moduli are at most the square of the original input. The near-threshold coverage example is valid: for the stated prime intervals, every useful ratio after any power-of-three padding is at least `3/2`, hence its excess above the square-root threshold is a fixed positive fraction of that square root.

The finite protocol was written before the checker was executed. I freshly replayed `python3 -B check.py` and compared its output byte-for-byte with `results.json`. The replay passed:

- 18,092 exact physical-shift coefficient-histogram comparisons;
- 1,996 exact mean-square/factor-pair identities, including square moduli;
- 13 factor-free receiver executions using the exact-mean emulator with alternating errors `+1,-1`;
- 1,029 subthreshold variance inequalities;
- 160 power-of-three factor-pair gap checks on the two declared prime fixtures.

The receiver tests use a numerical exact-mean emulator, not an efficient supplier of the requested means. The variance control concerns only the literal independent uniform-multiplier estimator. When `2j^2<m`, differences do not alias modulo `m`, and contributions having the same square difference have the same sign. Keeping their individual squared contributions gives `Var >= 16j^2-8j`. The recorded near-threshold variances are finite values only; no corresponding asymptotic lower bound is asserted. Neither these tests nor the proof establish a general quarter-cost evaluator of the wider means required by the receiver.

Artifact pins:

- `protocol.md`: `3034f556e2b45d4b8817aa43d54597ccddf86b7f2b2de566702dbbed1ec73bca`
- `check.py`: `f1a83be61164b13d66259a8e99449fb95f2c974b9937aab195e4b413754961c2`
- `results.json` and fresh `replay.json`: `682c5d4a6605c94af813073bfaab32d30a3045c4438b9f0a4ef042a83ee5530e`

No manuscript or Git state was changed. This receipt, protocol, checker and results may accompany the public source.
