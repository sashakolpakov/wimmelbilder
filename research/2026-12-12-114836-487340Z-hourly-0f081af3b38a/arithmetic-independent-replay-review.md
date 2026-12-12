# Independent input-derived totient-list replay

Reviewer: arithmetic-support agent. Date: 2026-12-12. Public review receipt.

**PASS.** I read `protocol.md` (1,649 bytes, SHA-256 `2b918f0d8bee37d07672ab258c5534d777ac209b7c7c820a1353765458f8bf70`) and the complete `local_totient_rules.py` (3,220 bytes, SHA-256 `789e8eda348c4dbf732aef80699ea71435affff1b8533849f5d8e407185401d7`). The system Python initially lacked FLINT; rerunning with the installed `$HOME/.venvs/global/bin/python3 -B` succeeded. Its output `arithmetic-replay.json` is byte-identical to `results.json`: 16,987 bytes, SHA-256 `119a6549d96b3cf3f7ff19e1ecb5f5679af5bb285001469f6eeb4b32a2928b37`.

The fixed seed generates the specified 32 prime pairs, with the factors used only by the grader. Every predictor receives only their product and the auxiliary prime. There are 464 auxiliary primes per input, hence 14,848 addresses per rule. Lists are deduplicated sets of at most two residues. The elliptic rule checks nonsingularity, uses valid group operations at `(0,1)`, and has the declared fallback. Its 464 first-input reductions by an independently counted curve order agree with full-exponent multiplication. The integer-square-root rule uses the full magnitude of the input.

The grading formula is `phi(n)=(p-1)(q-1)`. The computations of `G`, `B` and `G/(4 sqrt(log_2(2n) B))` match the declared interpolation comparison. The resulting totals and maximum ratios are:

| Rule | Correct addresses | Maximum threshold ratio |
|---|---:|---:|
| Fixed operands | 9 | 0.00594750 |
| Auxiliary curve | 7 | 0.00590791 |
| Integer square root | 5 | 0.00297396 |

Every input has at least 95 binary digits. The displayed logarithmic weights and ratios are floating-point summaries, rounded as specified by the script; the integer residue hits and list membership tests are exact. Their distance from the threshold is substantial, so rounding does not affect the reported failure of this sufficient criterion on these fixtures. No population or all-input impossibility follows from these 32 tests, and no predictor is given planted correct residues or a localized native factor.
