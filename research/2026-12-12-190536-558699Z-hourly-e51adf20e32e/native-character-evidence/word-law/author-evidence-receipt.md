# Independent exact-law evidence receipt

Reviewer: arithmetic_support_structure. Date: 2026-12-12.

PASS for the finite scope registered in `protocol.md` (SHA-256 `94c7899034c6ea0bbb7bea9188c09cbd9ac52d928147550d6368d0093265d381`). The registration preceded implementation and execution. No registered case was removed, and no mathematical or test failure occurred. A second fresh invocation of `python3 -B check.py` reproduced the saved JSON byte for byte.

Bindings:

* `sampler.py`: 3,939 bytes, SHA-256 `8db034f559c6f7a321a624b5e00dd350aff5fb7fc25abac515163c91107b892d`.
* `check.py`: 5,233 bytes, SHA-256 `a7fbe8811638b83846b6cd4d336f71c8e8badc84cf24220a7e61b81364ba0f55`.
* `results.json`: 11,240 bytes, SHA-256 `662ec721eafd578c134be03d37548afa8a1213d0c5357ae1ad479f8c9ba82b9e`.

All 18 registered (n,k) cases passed, including powers of 3, 5, 257 and 4099, the nonsquarefree 257^2*263, and unbalanced 257*65537. All 1,482 public dyadic tickets were enumerated: 538 discovered-prime branches and 944 fair branches. Each discovery event was exactly U <= g_floor(log2 p), every residual probability was nonnegative, and the full ticket-averaged word law equaled an independent direct histogram. No field table was accessed on a fair branch. Reference factors are confined to the independent grader; the sampler accepts n and k only.

On fields 7, 11, 257 and 4099, all 64 four-sign probabilities agree. The 64 even-degree root substitutions include 16 quartic substitutions and 69,920 pointwise inverse-map comparisons. The missing root and zero-address terms give exactly M_f = M_g - 1. Normalized conditional latent-T fibers agree in all 69,898 checked cells, including 65,508 zero-likelihood cells. These are mathematical reference fibers, not an extra output furnished by the word sampler.

The executable deliberately uses small-fixture trial division and field enumeration. It verifies the actual gate, word law and residual subtraction, but provides no finite performance evidence for fast product/remainder trees, Harvey point counting, adaptive queries, parity queries, or physical-address extensions. This receipt is an independent finite-law control, not an independent review of those asymptotic algorithms.

The listed files are public-clear for the parent-authorized least-prime character manuscript and its companion evidence. The reproducible inventory is in `manifest.json`; the disposable replay is excluded.
