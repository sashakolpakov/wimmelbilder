# Registered author replay receipt

Author/tester: arithmetic_support_structure. Date: 2026-12-12.

The protocol was written and pinned before implementation and execution. I ran `python3 -B check.py --transcript trials.jsonl > results.json`, then ran the same command with fresh output paths. Both aggregate results and complete transcripts were byte-identical. The test does not read its saved results. No protocol, implementation or fixture changes were made between these runs, and no observed failures were removed.

| File | SHA-256 |
|---|---|
| `protocol.md` | `cd6dec528701810e27f37d061e72f6a69e63a2d25e1b2cecccfb286084743ba0` |
| `receiver.py` | `e2e361cf8d703de62a5f10f3017276c6d03539cc6dea4ee2f7891a87f71fa2f9` |
| `check.py` | `610be7c4afdb30dffec21d15f29ea9060d3e7484a9db9102e541ea4773961185` |
| `tables.json` | `af94549642000b59b17fcbbbcae09a9aeb7b486fe05924d2ac101a0ac8463607` |
| `results.json` | `478b7d9e61619ee5aed180b716f59925ca18b705199fc4db7384fb46f683caa2` |
| `trials.jsonl` | `333f0f1b40c3f10471fd5a3dadbc1b8ec8bf562f886eac7e93fca855a49eed5f` |

The 2,364 exhaustive known-field comparisons and all native full-law comparisons passed. Every returned number was verified as a proper divisor using only the threshold and public n. The eight-row random cohort recovered the least inert prime in 4,003 of the 4,004 panels with one; its single earlier nondivisor threshold is explicitly retained. The 1,036 random panels without inert targets all had absent eight-row thresholds. Prefix reuse, deterministic a=1 controls, supplied grading factors, finite B<=13, and the paid explicit-table cost are stated in the protocol and README.

This receipt verifies this registered execution and interface scope. It is not an independent third-party review or an asymptotic acquisition theorem. The exact public archive inventory is `manifest.json`; replays need the two Python files, tables.json, and the six coefficient files.
