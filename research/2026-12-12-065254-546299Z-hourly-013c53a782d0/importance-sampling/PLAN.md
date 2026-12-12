# Predeclared covariance calibration

Task: implement the complete-period covariance sampler for the ORIGINAL odd nonsquare Jacobi law, with numerator H=1+Nk. The mathematical applicability premise is U<2p, p the least prime divisor of N. The implementation does not test that premise by factoring N.

The ten cases are the existing tiny case and all nine published windows in /tmp/jacobi-two-scale-review/results.json. The sampler is passed only N,A=lo-1,U=hi. It never receives the stored p,q or candidate/factor tables. Existing exact results are read only after each independent estimate for comparison. There are 32768 independent outer draws per case, with seeds 20261212001 through 20261212010 in stored order. No case selection, seed retries, or sample-count adaptation based on outcomes.

Each outer draw estimates all three entries Var(S(I)), Var(S(I/4)), Cov(S(I),S(I/4)). Macroscopic windows use uniform dyadic core strata and exact uniform factored core proposals. Narrow windows split off diagonals using uniform odd candidates, square/gcd checks and a uniform gcd coin; the off-diagonal and cross terms use only d<=min(U,ceil(8W^2/U)). Every factored proposal uses Kalai's decreasing-uniform chain, primality tests and exact integer rejection coins. No factorization of N or a candidate r, no sieve/table of all factorizations, and no cached factorizations are permitted. Optional primality caching alone is enabled.

Use FLINT fmpz.is_prime for primality. Record rejection/chain/primality and timing counters. The only randomness is Python random.Random(seed), used through randrange; the mathematical idealization is independent uniform random bits.

Before the run, acquire only the scalar exact reference entries and windows to a compact cases.json. Report entry estimates, empirical standard errors, normalized errors relative to W, exact and estimated optimal lambda, and the exact variance achieved by the estimated lambda. Empirical SE and a smoke-test threshold are diagnostics, not rigorous coverage.

Also expose a certified sample-count calculation for additive epsilon*W accuracy of all three entries, from explicit deterministic per-draw ranges and Hoeffding's inequality. Do not conflate the 32768-draw smoke run with that conservative guarantee; record its requested count at epsilon=.05, failure=.05 without automatically running it.

Validation includes all 12 selected dyadic strata j=1,...,12 with 256 accepted factored draws each (separate seed 20261212999), checking product/factors/stratum membership. This is not a statistical proof of uniformity. The proof of exact uniformity is documented in the module and receipt.

No source manuscript or archive file will be changed. Outputs stay in this /tmp directory.
