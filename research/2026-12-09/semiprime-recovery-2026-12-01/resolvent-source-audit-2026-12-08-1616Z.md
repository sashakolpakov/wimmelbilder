# Resolvent source audit — 2026-12-08 16:16 UTC

The active objective remains classical complete factorization of every input in expected bit work exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4). It is **unachieved**. The numerical cube-root evaluator is a baseline, not a substitute target. This audit records symbolic research and source checks; no numerical target runs or factorization fixtures were used.

## Strongest current conditional source

The [native integer-center reduction](../divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md) needs only the fixed function

    H(T) = sum_{1<=x,y<=T} x / (1+(xy-T)^2)

at O(log N) integer inputs within O(log N) of 2N or 4N, with absolute error 2^-12 at each input. A bounded-norm Fourier filter, followed by the exact divisor identity 3 sigma(2u)-sigma(4u)=2 sigma(u), recovers sigma(N). More precisely the off-center filter taps are odd, and 3 sigma(v)-sigma(2v)=0 for odd v; these terms cancel before the central identity is used. The evaluator may have adversarially correlated errors. Coefficient arithmetic uses O(log N) internal bits, but the requested fractional precision of the native values stays constant.

The two padded-square conversions require only explicit unit-axis sums; their remaining strip mass is bounded by 4D/T and is discarded within the error budget. No physical prefix oracle, variable height, rational center, derivative oracle or fine one-dimensional source is needed in this final reduction. Small inputs are treated explicitly. Query inputs have the same bit length as N up to an additive constant, so an exp(O(Q_T)) evaluator would preserve the stated goal after polynomially many queries and the randomized divisor-sum-to-factorization reduction. No such evaluator has been acquired.

Root read the complete 7618-byte native proof and checked its final hash. The companion's independent reviews and root's separate Fourier/padding checks agree. The earlier antidifference construction was only an intermediate proof; it is not the principal source contract.

## New root publications

The [public-row phase-list bound](public-row-phase-rank-for-fixed-height-resolvents.md) uses the literal row x=2 for every N>=2. Uniform wordwise error at most 1/(16 sqrt(floor(N/2))) requires at least N/96 arbitrary complex exponential nodes. The proof uses trace and Frobenius norm and does not assume a normal matrix. It does not lower-bound scalar-specific algorithms, nonlinear contractions or representations with additional operand-dependent weights. Author, root and independent whole reads passed, followed by published-byte verification.

The [Bessel coefficient calculation](bessel-poisson-coefficients-and-divisor-weights.md) computes a full-quadrant Abel coefficient with all continuation branches retained. Its positive-frequency logarithmic correction, after the exact dual normalization, is k/(z+hk)^3. The isolated absolutely convergent sum of these corrections is the original sigma-weighted resolvent. The proof includes the Eisenstein/Laplace derivation of the normalization. It does not assert a global unregularized Poisson formula or omit axes, zero frequencies, principal-logarithm remainders or finite-cutoff terms. Author, root and independent whole/diff reads passed; final published bytes match the preserved draft.

## Acquired partials and their outstanding costs

The [cube-root evaluator](../cube-root-evaluation-of-the-fixed-height-product-resolvent.md) genuinely computes the complete finite resolvent at numerical N^(1/3) times polynomial bit cost. Root and beta independently read the entire file, including four-line continued-fraction corrections, exact clipped moments, the far-box expansion and signed precision. Its inventory is not quarter-exponential.

The [regularized trace conversion](../regularized-divisor-traces-and-finite-product-resolvents.md) replaces the finite square by an absolutely convergent infinite divisor trace with polynomial-cost corrections. Root checked the whole proof. Negative-real-axis values are acquired by dyadic analytic boxes. Its generic-histogram continuation limitation is not an arithmetic impossibility theorem.

The [single 5-adic reading](../one-5-adic-reading-of-the-fixed-height-product-resolvent.md) recovers sigma(N) with polynomially many base-five digits under a distinct output contract. Root and analytic whole reads passed. At half the inverse-lift depth, each named low-digit class becomes an affine lattice polygon, but acquiring every class has a numerical inventory. At shallower depth the canonical cutoff becomes a polynomial carry strip. The exact recurrence retains full multiplicand prefixes; cheap comparison flags do not remove that correlation.

The inspected analytic suppliers also retain charged work. Li's smoothed divisor-summatory algorithm explicitly factors the nearby integers needed for its smoothing correction. Its polynomial-phase tables and local block restrictions do not constitute a free fine resolvent evaluator. [Primary source, sections 2 and 4](https://arxiv.org/pdf/2609.29949)

The next source task is therefore the joint native function H(T) above, at its stated constant absolute accuracy. A priced row, phase, inverse class or Bessel coefficient is only a partial operation until its entire required inventory is accounted for.

## Frozen receipts

Paths are relative to this audit. These bytes were rechecked at 16:16 UTC.

| File | Bytes | SHA-256 |
|---|---:|---|
| public-row-phase-rank-for-fixed-height-resolvents.md | 4356 | ad66376d42c25c59e4bf93b948cacd862d406720a08bfed3d5167ff8c703de79 |
| bessel-poisson-coefficients-and-divisor-weights.md | 9513 | fbbf78fb0b6482c4a5197d39dd8ca757c315302f3bfbf0b96ecff71256919cab |
| ../divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md | 7618 | 41ccbda410279c983794b2534b680b725ca52295d247d668f8e38b055daf0971 |
| ../cube-root-evaluation-of-the-fixed-height-product-resolvent.md | 6004 | a79c6c35b9e4b3dbe6574bae682975e1071609c2629d5b3d6d873dc8f5ad9f3f |
| ../regularized-divisor-traces-and-finite-product-resolvents.md | 6509 | 75f7726c8e809d3b552ad081489708edbb9e61b9b1a4e4ded73914f932adc76c |
| ../one-5-adic-reading-of-the-fixed-height-product-resolvent.md | 3988 | 5429a1c59804f417a52e55526be57b1d5e523ab5bc102402a9863914dcab2fcf |
