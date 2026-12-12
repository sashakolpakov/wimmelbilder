# Independent equal-target moment review and replay

Whole-read mathematical PASS for `recovering-every-native-prime-from-equal-target-collision-probabilities.md`, 10,536 bytes / 77 lines, SHA-256 `2abd9f6b5392aa650e0151e7c3b2eb95a7b30e42980c9630e80723fb93118575`.

The local product law, inclusion-exclusion/denominator remainder, scaling H=512L and absolute precision800L give the stated moment accuracy. The index-dependent node separation is valid; multiplying it over the other distinct native primes gives the claimed O(L)-bit Vandermonde inverse bound. Positive Hankel subsums justify the support-size test, including the first failing size. The recurrence perturbation, common denominator bound2^(2L), rational reconstruction, and root conversion beta/[2(beta-1)] all check. This does not require balanced or squarefree inputs.

The added large-prime two-reading calculation checks after the stated polynomial stripping: the Taylor remainder sums to a constant below the half-integer rounding margin when its absolute constant is chosen sufficiently large. The wider-count fixed-power amplification uses the invariance of prime support and explicitly requires the original counts on the enlarged modulus. Its capped independent medians and verified retry are sound. The last exact-bit generator is a distinct positive operation: the public rare gate bounds the genuine failure probability, and its tiny probability pays complete trial division. It supplies neither the failure mass to relative precision nor a normalization that bypasses the scalar acquisition problem.

## Finite implementation

The protocol was written before the checker. The emulator receives the declared factors; the decoder receives only n and dyadic M readings. Its source uses no integer factorization of n. It performs exact rational shifted-Hankel positive-definiteness tests until the first failure, solves the recurrence, applies the public denominator bound, and invokes rational-polynomial factorization. Primality/divisibility tests and division of the recovered prime powers verify the result.

All six fixtures and four error modes pass: n=9,45,4199,1113121,3027,1275125; modes are nearest and dyadic points just inside the positive, negative, and alternating endpoints of the allowed error interval. Every one of the 688 readings satisfies the absolute2^(-800L) contract by an exact integer inequality. All 24 decodes recover the correct number of native primes, exact rational roots, and complete prime powers. The close-base fixture recovers nodes202/201,206/205,214/213; the nonbalanced fixture recovers6/5 and2018/2017. The checker uses SymPy1.14.0 for rational-polynomial factorization and primality verification only. A fresh execution is byte-identical to the frozen JSON.

Evidence pins:
- protocol.md: `a0832d20df1b92130eefef936b98ff5be9fbdc333c4aed981208136ba742bb64`
- check.py: `2bc34d1923bcacf1891c030e3f00f2417007da26f464b91d59ff754edfa54016`
- results.json and replay.json: `6bfcea19b0fb862037a0852cf781e695fcddb259c81250b5307a9dfc3f7124ac`

These are explicitly declared small arithmetic-law fixtures, not target-factorization performance tests. No manuscript or Git changes were made by this reviewer.
