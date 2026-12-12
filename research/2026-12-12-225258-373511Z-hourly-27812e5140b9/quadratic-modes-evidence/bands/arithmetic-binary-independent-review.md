# Independent binary-mode section review

Reviewer: arithmetic_support_structure. Date: 2026-12-12. Result: PASS for the section and executable scope stated here.

I whole-read `binary-section.md`, checked the complete `check_binary_mode_cover.py`, and reran it with the global Python environment and python-flint. Fresh output was byte-identical to `binary-results.json`.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `binary-section.md` | 6713 | `edb589e4028c7a0015738e310fdf03f1a439f3e360fe2f8017819727fafbc78d` |
| `check_binary_mode_cover.py` | 8312 | `36f1071ca2ca7ed900e2d19fada4a6f1825bb51679cf56cdd1ef38bf65a1fc51` |
| `binary-results.json` | 45755 | `6d0da3ca4742cc87d0c16e23d4e8bdc2c26a664f735c76230b10ce5f3aa7437b` |

The annihilator estimate retains the constant normalized term and divides by the product of the shift-operator coefficient norms; integer exponent separation supplies the stated tanh lower bound. Recursive deletion of the dominant exponent correctly supplies the derivative sign after a positive rescaling. Its exceptional boxes contain every derivative zero, so the remaining intervals are monotone. Certified bisection and the short near-zero interval bound retain all required sites, including boundary zeros. The chosen tick size makes the total physical length of the returned boxes proportional to their count, even after boxes merge. Binary logarithmic coefficient evaluation includes the precision lost to the written large exponents; it does not expand n raised to those exponents.

The theorem is a verified-divisor superset search. Returned factors need not satisfy the original band or relative-smallness test. This is both explicitly stated and necessary: the repeated-zero fixture `(x-7)^2` at n=91 returns 7 and 13, while its stipulated root is 7. Another fixture returns the additional divisor 2. Those outputs are valid splits and are not evidence that every returned factor qualifies for the band. No filtering claim or complete factorization claim is inferred.

The replay contains nine named fixtures, including 193-bit binary exponents, and 72 exact-grid controls. The latter exhaustively check relative-smallness inclusion at every integer in each small input range; planted targets are separately declared. The implementation uses distinct exponent inputs and integer coefficients, while the proof also allows written rational coefficients. It fixes a generous Arb precision and asserts the required enclosures in these controls; the theorem's general precision refinement is not benchmarked for every possible input. This receipt does not whole-review the separate polynomial-degree or local-lattice sections of the surrounding article.
