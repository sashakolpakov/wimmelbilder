# Independent final whole review

Reviewed 2026-12-12 by arithmetic_support_structure. Full source: `/Users/sasha/rumor/affine-jacobi-shifts-and-prediction-of-long-prefix-means.md`, 19106 bytes, 136 lines, SHA-256 `8deb33e1e4a6547a63061f9a0f8586b8255e1f14f1b9475a9777ac51fa19580b`.

PASS. I read the complete final manuscript, including both additions after my earlier squarefree/sparse-transcript review. The exact affine transfer, two-shift coefficients, sparse-span annihilator, fixed transcript and adaptive query-tree bounds retain their stated scopes and normalizations. The balanced public approximation has absolute error O(N^{-5/4}). Its squarefree padded receiver correctly removes the known prime's factor, takes an absolute logarithm, and discards the unknown constant Walsh coefficient; it requires the stated estimator on unbalanced padded inputs.

For repeated prime powers I independently derived equation (6). Odd exponents retain the signed character correlation; even exponents remove only the single zero residue. The small-factor/square-remainder predictor gives the stated uniform absolute estimate. Under odd powering, exponent parity and the entire observable are unchanged while the assumed all-input numerical accuracy improves. The lower bound |C_N| >= N^{-2}, log accuracy, Walsh threshold, and inverse derivative suffice for exact rounding. The integer labels are p and p(p-2)^2; their common case p=3 is harmless, and verification handles all other candidates. No conclusion is drawn from the balanced-only source about these powered calls.

I replayed both frozen finite scripts. Their stdout is byte-identical to the saved JSON. The added script checks 904 exact radical-basis equalities and 17316 shifted Jacobi comparisons, including all unit lifts at the declared cubed moduli. These are exhaustive finite checks; the asymptotic error and algorithmic claims are proved separately in the text. No factoring target or randomized asymptotic experiment was run.

Evidence pins:

- `protocol.md`: 1381 bytes, SHA-256 `356ccb230a0d78da72de85a1e66a4e4e57702313669dedd7697df6fd42fcf6b9`.
- `check.py`: 4634 bytes, SHA-256 `58263d9954679dc4a55df2d3ea7f926c878e7adfdb3c3417ae5488292a3b3ee2`.
- `results.json`: 5297 bytes, SHA-256 `43d9b35e29484ed873e5b125fefe261f7d5751008a449f2c51b1a4738996ce8f`.
- `powers-protocol.md`: 618 bytes, SHA-256 `d249fecee6a78cc2567a6d258be3d653a89dc60a977a42be72ba62f0729a1c3e`.
- `check_powers.py`: 2271 bytes, SHA-256 `347452e8e4db9b8c8838fef647a93810dbab011f28f3216910f19fd16735d7c5`.
- `powers-results.json`: 1414 bytes, SHA-256 `478a5170eac7f713bdddba7a55ffeb84b0ea652de418740cdc442ee9409e50a4`.
