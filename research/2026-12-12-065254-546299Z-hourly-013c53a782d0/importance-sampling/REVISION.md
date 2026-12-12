# Post-review implementation corrections, before the second replay

The original PLAN.md and cases.json are unchanged. The initial implementation and results are preserved as sampler-v1.py and results-v1.json. All initial estimates remain recorded; no seed, fixture, sample count or core-sampling algorithm was tuned.

The reviewed fit is the minimum on lambda in [0,2]. Both empirical and reference fits now clip C/V_child to this interval, choosing lambda=2 when V_child=0, including a sampled C>0. The reported excess is the actual exact q(lambda_hat)-q(lambda_star), rather than the unrestricted interior identity.

Live use without --seed now uses SystemRandom. Explicit seeds retain deterministic illustrative replay. Nonpositive draws are rejected. A one-draw empirical standard error is reported as null, not zero.

The certified draw count now uses exact Fractions and the integer-shift upper bound ceil(log2(6/failure)) >= ln(6/failure), so no floating-point rounding enters the guarantee. JSON decimal diagnostics do not affect any coin or draw-count decision.

Calibration uses the frozen reference scalars already in cases.json. The original external reference file is hash-checked only when present; its absence does not prevent replay.

Rerun exactly the original ten seeds and 32768 draws per case. The numerical covariance estimates must agree exactly with results-v1.json. Only clipped/tie fits, certified counts, timings and metadata may change.

FLINT is_prime supplies proved primality in this implementation; all calibration primality inputs are word-sized. The abstract polynomial-bit-cost theorem uses an available polynomial-time primality decision algorithm. No unconditional polynomial asymptotic bound for FLINT's particular general-purpose primality prover is asserted.
