# Both-sign all-sheet solver: author validation

Final solver: `all_sheet_norm_solver.py`, 5493 bytes, SHA-256 `8423859262c5bba3006fcc2a076a9326c4b8c685475c76e256410ad4310b0cde`.

The fixed protocol was saved before computation. All 360 prescribed cases passed exhaustive pair enumeration, using 1032 solver calls to check full, single and duplicated supplied auxiliary-root lists. The final code was rerun after a coverage-label and CLI omitted-root guard edit; every point list and deterministic count is unchanged from the initial pass. There were no failed mathematical cases or timeouts. The final run took about 21 seconds. Sixty-six real cases had nonempty solutions and exercised repeated-point removal across dyadic boxes. Exact half-integer Gauss ties and disk boundaries passed four additional brute comparisons.

The separately selected old real rectangle completed 352 metric disks and 3480 candidate tests in under a second. The frozen B=28 cap yields no points because 2^(2B)<C. This empty outcome and its independently checked reason are retained. It is not a factoring-success observation. The compact fixture is newly written from the already public census coefficients and helper-prime labels; the replay has no private or absolute-path input dependency.

Static checks cover rational metrics, exact interval bounds, skipping nonprimitive central-line multiples, both real embeddings, primitive/sign conventions, height and denominator endpoints, and final exact equation tests. Additional functional checks confirmed that a candidate cap raises instead of returning an incomplete list as complete, and that the CLI rejects an omitted auxiliary-root list for C>1. Squarefreeness of C remains an explicit caller promise rather than an unpriced factorization.

The final solver and all verification files are project-authored and publicly cleared. The artifact is an implementation of the listing theorem; the tests make no claim of an input-uniform useful-root probability. An independent static review by conductor covered the entire mathematical implementation before the two final interface-only edits, and the final delta has been sent for binding.
