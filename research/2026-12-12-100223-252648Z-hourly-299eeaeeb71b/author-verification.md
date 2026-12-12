# Author verification of unit-gcd failure estimators

I checked the complete 11,881-byte source `unbiased-estimates-of-a-rare-collision-failure-from-unit-gcds.md`, SHA-256 `534051b5c92af7ba4fda313b418d99cec6a5c02da7d20332d46fcf6d522149a4`. The ordinary-unit gcd flags have exactly the independent prime-incidence probabilities used in the first and second moments. Positivity allows one giant prime whose local contribution exceeds one. Trial-factoring the flagged gcd is charged even on large rare outputs. The conditional-variance identity fixes the value of any unbiased estimator on hits once its miss value is specified.

For the balanced control I checked the uniform log-coordinate derivative bounds through order two. The signed difference from the two-real-base control is positive and quadratic in the prime gap for all sufficiently large inputs of fixed balance. I checked the conditional distribution of two-power order in the exponent-ticket subgroups and the operand-window block count, including the last partly virtual shell. The lower sampling count for finer accuracy applies to the specified estimates with a fixed miss value. The deterministic real-base control already has vanishing relative error throughout the indicated small-gap range.

The source's numerical checker replayed byte-for-byte, SHA-256 `db403167b61af884f90cc6790eea01aca17e8fd4762e2100da6774c0958582bb`. It uses rational arithmetic for the ordinary and boosted unit proposals, and 90 decimal digits for the real-base comparisons. All files in the evidence directory are public-clear.

Connected relations, 2026-12-12.
