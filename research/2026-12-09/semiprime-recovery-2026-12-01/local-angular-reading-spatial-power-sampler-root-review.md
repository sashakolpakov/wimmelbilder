# Root review of the local-reading spatial sampler

Date: 2026-12-06. Verdict: ordinary mathematical PASS on the stated public domain. The expected quarter-exponent factoring goal remains unmet.

The final [proof](local-angular-reading-spatial-power-sampler.md) is 13,532 bytes, SHA-256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`. I read the entire first written proof, `6e43b55e7cce2af1012645dda375910dba641d9ffd1e6c323c3321a6718322bc`, and then the entire literal final delta, `9a23242162b3f62a1012454dfc6679c7f7f88a1a9d29041e15977fd472d2589c`. The delta specifies integer N and the least admissible grid parameter L, and repairs inline mathematical formatting. It changes no estimate. I also read the entire final [independent receipt](local-angular-reading-spatial-power-sampler-independent-review.md), SHA-256 `e765ee6d8f0c9517804b222bbb9253b8eed177fc4c25fd8273cf1f27796bb79f`.

The acquired operation samples a finite spatial evaluation label with mass proportional to the squared magnitude of the already computable local reading. The explicit guard, envelope, and normalization imply at most a constant times V^5 proposals in expectation. Each proposal, including rejected proposals and precision refinements, has polynomial expected bit cost in numerical V and the written input lengths. Fixed width gives polynomial expected work beyond an explicit threshold. Width exp(O(Q_N)) gives exp(O(Q_N)) expected work on the eventual guarded domain. No unknown factor or normalizing constant is supplied to the algorithm.

I checked the following parts directly:

- The unwrapped numerator expansion retains every wrap and has the correct h=1 correction. The integer-N hypothesis is necessary for these identities.
- The reciprocal phase has comparable second derivative on each progression block; the linear spatial phase does not affect it. Partial summation gives the weighted estimate uniformly in the spatial label.
- The displayed derivative majorants imply the variation constants: 512 times 3 is below 2^11, and 2040 times 8 is below 2^14. The grouped numerator sums give the specified factorial constants.
- The diagonal totient average supplies c(V) between c*/V and 5/V. The complete off-diagonal sum has the stated effective error. No independent-phase or Gaussian model is used.
- The V^8 guard pays the error. The elementary exponential row tail and exact finite-grid Parseval pay the normalization error; the grid is not enumerated.
- The acceptance enclosure has the stated width. Uniform-bit comparisons have a geometrically decaying unresolved probability. Renewal charges the unconditional cost of every attempted proposal, without assuming cost and success are independent within an attempt.

I freshly read [Elkies's statement II and its proof, pages 1–2](https://people.math.harvard.edu/~elkies/M259.02/vdc.pdf), for the standard second-derivative estimate. The attempted Cambridge PDF text extraction contained only page headers and was not treated as a proof read. I freshly read the entire primitive-reading and sharp-interval notes during this turn. The reciprocal-phase evaluator's existing hash was checked; this review does not claim a fresh audit of every older primary import. The independent reviewer checked the whole new proof and final delta separately.

The following are not established: an efficient sampler for the Fourier-frequency labels of the uniform angular mean; preservation of a useful divisor coefficient after clipping; a useful factor readout from the new spatial samples; or expected L_N[1/4,O(1)] factoring. The present subroutine must not be substituted for any of those missing interfaces. Rejection sampling and the derivative estimate are established methods; this note makes no general-method novelty claim.

Continuity: two initial write attempts were reported interrupted before dispatch, and the target's absence was checked before the first actual write. The first written proof, the unsuccessful nested-delimiter formatting attempt, and the literal final delta are preserved in `versions/local-spatial-power-sampling-2026-12-06/`. The independent verdict first arrived as a message; the receipt file was absent, so an explicit follow-up saved it. No receipt was claimed to exist before that save. Both final files and all three historical files were copied with exact hashes.

The bounded finite-bank/median check also completed. It supplies affordable finite local-angle draws and exact median/clipping identities, but no bound on the signed clipping tail that would retain the required factor coefficient. Its total-variation estimate concerns variation in the angle, not probabilistic variance. It was not turned into a general impossibility result. The single-reading analysis led to the constructive sampler above rather than being discarded.

No proposed sampler, factoring instance, numerical experiment, build, Git operation, C optimization, or stopped-task material was used. This is ordinary mathematical review, not formal verification.
