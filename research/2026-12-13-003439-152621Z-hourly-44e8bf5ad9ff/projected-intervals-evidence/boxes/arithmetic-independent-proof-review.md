# Independent whole-proof review

Reviewed by arithmetic_support_structure, 2026-12-13 research label.

Whole mathematical PASS on `exact-sampling-of-projected-arithmetic-intervals-and-cartesian-boxes.md`, 14409 bytes, SHA-256 `f1ae6d92300610fadd2132ea876d3c6906150c7383c501d55ba0d08797969962`. This receipt includes the all-odd-composite Cartesian subsection formerly pinned as `920a43e2`, as well as the original semiprime algorithm and its finite-scope paragraphs. No manuscript edits were made.

The local interval variance ratio and endpoint proof are exact. Tensorizing the one-coordinate second moments gives E >= V/2 for every nontrivial box at every odd composite, including prime powers. The full residue-vector margins are distinguished correctly from a tensor product of one-dimensional zero-margin projections. Centered margins for distinct prime bases are orthogonal even at repeated powers.

The stopping guard is essential and is present: strip every discovered prime completely, then certify a remaining prime or a prime power with prime root. If factorization is still incomplete, at least two distinct unknown primes exceed R. Taking the penultimate largest prime t gives sum(r/n) <= s/(3^(s-2)t) <= 2/R, even if small primes were previously found. The pointwise error 2d/R and missing mass <= 8d/R follow. They justify retaining the original proposal and ticket without restarting after a small factor.

The complement expansion is a positive sum of at most d^2 product measures after squaring, so its row-square envelope can be sampled from constant-level local tables. The polynomial envelope/energy ratio, exact residual correction and cancellation of inverse reach probability check. The clear branch returns the correct sign, and complementing the input flips it. Lazy rational comparisons have the required unconditional geometric bit tail.

The semiprime source/code/replay was independently reviewed in the parent directory's `arithmetic-independent-code-review.md` (SHA-256 cf703d16f8f05f14555cd0b2c5f27d4699922aec87b523a93afc84486b436a44). This added receipt is proof-only for the new box implementation; its numerical totals were scope-read, not independently rerun here. Connected_relations owns that replay. The finite implementation's <2^64 primality scope is explicit; the arbitrary-bit theorem uses exact roots and polynomial-time primality.

Public-clear evidence receipt. No additional factoring or projector-value acquisition is inferred from the exact site sampler.
