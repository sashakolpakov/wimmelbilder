# Independent whole-proof and replay receipt

Reviewer: arithmetic_support_structure, 2026-12-12. Public-clear for the authorized archive checkpoint.

**PASS, with no required source changes.** I read the complete final `the-first-moment-of-a-hidden-prime-padding-residue.md`, 12,607 bytes, SHA-256 `1c3dc3a09199cce87061d5fab489830c7fbb3303cf8464e0d41eebc0a518dde7`, including all four numerical paragraphs. This receipt binds those exact bytes. No manuscript or Git changes were made.

I independently checked the paired prime-residue transformation, the deleted-shift mean, the weighted first power sum, the zero-orientation branch, the stated uniform-weight comparison, scalar rounding and sample precision, ordinary CRT recovery, and the input-only outer padding. The latter selects exactly the prime `ell=4h+3` through an outer input of `h` bits and removes the known outer prime's square before reconstruction.

The prime-search invoice is effective: at prime modulus ell congruent to 3 modulo 4 the only possible exceptional real nonprincipal character is odd, so its contributions at t and -t cancel. Here log U is comparable to ell, placing ell within the classical effective uniform range. The remaining error and prime-power terms are negligible against the paired main term. This supplies the expected polynomial rejection cost together with deterministic polynomial-time primality testing; it does not assume a separate effective lower bound in each individual class. I checked the cited [effective AP theorem, Exercise 55](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) and the [AKS primary abstract](https://annals.math.princeton.edu/2004/160-2/p12). The bounded initial range and finite-field-only small examples have the qualifications stated in the manuscript.

For the direction decoder, the no-tie and two tie cases give ratios `3`, `13/9`, and `19/25`. Their differences are `14/9`, `56/25`, and `154/225`; together with nonzero first moments this proves the stated uniqueness for the permitted primes at least 19. Arbitrary directions on arms dividing p+1 need not identify the correct residue. If their product is E, then E is at most p+1 and the CRT value satisfies `R/P=k/E+q/P`. The manuscript's bound on P gives the strict continued-fraction approximation needed even after reducing k/E. Testing integral recovered candidates by division preserves correctness. All these arguments allow repeated native prime factors.

The modulus-seven example also checks literally: both 85 and 323 have divisor-residue multiset `[1,1,3,5]`, while their complementary factors have squared residues 2 and 4. It is a limitation of the stated field data, not of computations using the full integer input.

I read the registered protocols and executable sources, then freshly replayed all three commands with the global Python environment. All outputs were byte-identical:

- Weighted scalar `check.py`: `results.json`, SHA-256 `42299c3e58ae5a1d075496ed0ad911dcc447c7a379de9b06fc4fa3fc67c97781`.
- Outer-index `outer_check.py`: `outer-results.json`, SHA-256 `3b805c3be6c0597fb1f89f8b1b97162a752ddd1597bb5626f976013f71985d65`.
- `../20261212-paired-prime-pad-moment-controls/check.py`: `results.json`, SHA-256 `4b287911d34d3353a253d6e0662b6d82f40c03eb001b77cea9f320502ca8cd19`.

The manuscript's counts, prime ranges, padded bit lengths, CRT sizes, conceptual stream populations, and rounded error bounds agree with those records. The exact direction census includes 21,492 vectors, of which 21,396 are in the unique-recovery range. The 88-bit correction fixture verifies its actual condition `P>2qE^2` for the three corrupted arms; it uses a smaller modulus than the manuscript's universal worst-case bound and is described as a finite correction example. The statistical experiments use disclosed known-factor forward models and compressed binary64 binomial counts. They establish these finite arithmetic and decoding controls, not an unfactored-input native scalar supplier. The remaining supplier cost is explicitly left open.
