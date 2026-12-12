# Shorter shared-frequency source: author binding and public inventory

The final manuscript is `exact-hidden-index-words-at-shorter-averaging-lengths.md`, 11713 bytes, SHA-256 `d8bc8f794c687de3d65b394f13697eb980b9cb8091f6ff72056fad04611cd409`. Its final revision repairs inline math delimiters; the zero-spectrum guard, exact finite-law proof and reference-code scope are explicit. The final bytes were queued using the archive cadence command.

The following existing public reference files were read and left unchanged. They implement and check the earlier long-index, literal-scan sampler. They do not implement or numerically validate the new shorter-index lattice complexity theorem. This inventory makes no claim of a new executable factoring test.

| File | Bytes | SHA-256 |
|---|---:|---|
| `check.py` | 4252 | `366589d5789cd10b2e9e6c330570a43aa9700f689eee7cf2215e2cd69a2799e4` |
| `word.py` | 10229 | `6e13a4e9bed86555b629d93efb0dbe54f2ef9e61af1152d65ba7dd63074349a2` |
| `verify.py` | 2037 | `5de797462d29c009e1164b0e53b03f40a71e8e7a957fad90177938a225fcc259` |
| `quadrature_check.py` | 3252 | `23af2060a7ee7d63f8a4b00c3ae9f141363573748aae786ab8ddbdd2dcb856ec` |
| `results.txt` | 1048 | `666fb02f0041752d1be8bea3894604edcad17b77596c596166f2c4b79884d975` |

The two programs `check.py` and `word.py` are the reference implementations. `verify.py` checks retained-threshold finite-law agreement, and `quadrature_check.py` checks compatible-grid quadrature and incompatible-grid counterexamples. `results.txt` is the original recorded output. Their directory is `/tmp/rumor-shared-frequency-20261212/`. No original file or recorded result was rewritten.

The separate exploratory files `jitter.py` and `coupling_check.py` are excluded from this manuscript's evidence inventory. Their additional coupling questions are not asserted solved by the published theorem.

The mathematical predecessor was `/tmp/rumor-shorter-shared-frequency-sampling-v2.md`, SHA-256 `b74d52626ad9917ae8d0ccba4a152bf1a78d59bffac27bbd2d7f67d5ff6d25c2`, which received the independent mathematical review. The final manuscript adds the byline, stable source attribution and explicit empty-spectrum guard, and repairs mathematical formatting.

The immutable dependency is the uniform outside-window small-root construction: https://github.com/sashakolpakov/wimmelbilder/blob/66296d45113aa73cc1b437d607941f6658d3561a/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md . The linked proof includes the uniform lattice parameters and eight low-three-bit residue branches used here.

This receipt and its listed reference files are public-clear. Git, TeX conversion and release checkpointing remain with the release reviewer.
