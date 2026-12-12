# Precommitted finite sanity-check plan

This is a new, public, finite check of raw Jacobi interval readings and the two-scale control. It is not a factoring benchmark or a performance extrapolation. The source manuscript will not be edited.

1. Freeze this plan and fixtures.json before executing any arithmetic checks. Preserve every source and output.
2. Validate the explicitly listed prime pairs by elementary trial division; abort rather than replace any failed fixture. Define N=p*q and X=isqrt(N). Instantiate only the three predeclared inclusive windows.
3. Form S(I)=sum (H/r) over positive odd nonsquare r in I, and C(I)=S(I)-2*S(I/4), using exactly the candidate rule in fixtures.json.
4. Compute exact full-period first and second moments by a character-pair formula. For each r remove all primes dividing N, retain its external radical a_r and external odd-exponent core d_r. The first moment is zero unless d_r=1, in which case it is phi(a_r)/a_r. The pair moment is zero unless d_r=d_s, in which case it is phi(lcm(a_r,a_s))/lcm(a_r,a_s). Sum these rational values with the actual signed coefficients. Record exact means, second moments, variances and raw/control covariance, plus decimal diagnostic ratios to window width.
5. Independently implement the ordinary Euclidean Jacobi algorithm. Draw explicit H=1+N*k using uniform k modulo the full external squarefree period P. Use only the seeds and draw counts written in fixtures.json. Compute sample means, unbiased sample variances and sample fourth moments. Report mean z-scores and variance differences in empirical standard-error units as diagnostics, without a statistical pass/fail threshold or retuning.
6. Exhaust every k modulo the independently constructed period for the fixed tiny fixture N=17*19, I=[9,17]. Demand literal equality of its enumerated rational first and second moments with the pair formula. This small case is allowed to have larger controlled variance.
7. Check every sampled H has native Jacobi readings (H/p)=(H/q)=1. For every window verify the exact raw and controlled means equal the number of native primes in I (the child window contains none). Any failed exact assertion is reported; fixtures are not changed.
8. Limit work to these finite fixtures. Write results, a concise receipt, source/data SHA-256 hashes and Python/platform metadata. Do not make asymptotic or universal claims from the samples, and do not edit a manuscript or Git state.

Exact fractions may have long denominators; they will be preserved in JSON alongside decimal renderings. The period is stored as an exact integer and its bit length. Each output is created exclusively, so reruns require a new output name rather than overwriting this run.
