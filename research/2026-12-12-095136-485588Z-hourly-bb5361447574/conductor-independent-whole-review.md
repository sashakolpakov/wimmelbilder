# Independent review of one canonical collision count

I read the complete manuscript, 9,057 bytes, SHA-256 44f77e4c750ba0918823269d1480e1bcc520f107f2469440939804da16f8d5a4. The mathematical arguments pass.

The two adjacent filler ratios put an integer in the open-left, closed-right cell with the exact canonical height. Stripping 3 and 5 makes the correction factor independent of the unknown prime support. Its lower bound is 1/5. Dividing before scaling yields the stated fixed-power gain, while the underlying moment approximation retains its rank threshold and rational denominator bounds at the increased starting height. Input lengths remain a fixed multiple of the original length. Sampling one high-count bit cheaply does not supply the approximate scalar.

At the inverse-modulus error boundary, stripping primes through a sufficiently large constant times the cube of the bit length controls the sum of the Taylor remainders. Heights differing by the residual bit length separate adjacent values of the distinct-prime count after rounding. The bounded list of prime sums and polynomial enumeration recover two distinct bases with arbitrary exponents, even when the primes have very different sizes. No unrestricted multi-base recovery at that boundary is asserted.

The exceptional-moduli extension uses a fresh uniform prime from a factor-two interval at every repetition. Its calibration factor is at least one half, because the prime exceeds the height, its local parent-one weight is at least 2 to the power h−1, and that is at least the prime itself. At least a constant times 2 to the power h divided by nh choices give distinct padded moduli, so the claimed power-density exceptions consume a small fixed fraction at the chosen heights. Corrected samples at different primes share one center. Independent medians, advertised work caps and final factor verification justify the stated recovery guarantee.

I separately read check.py and reran it in the global Python environment. The output is byte-identical to results.json. It confirms all 6,536 dyadic cells, 40 signed-error calibrations and the separate squarefree and repeated-base boundary examples. This is an arithmetic verification on supplied finite fixtures.

Public release cleared. December 12, 2026.
