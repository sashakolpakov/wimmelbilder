# Exact controls for hidden-prime common-T words

Run with the Python standard library:

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
```

The deterministic replay matches `results.json` byte for byte. `protocol.md` was saved before the checker was written or run.

The executable receives only an odd composite `n`, a numerical `k`, and public randomness. For example:

```python
from sampler import HiddenPrimeWords
word = HiddenPrimeWords(257 * 521, 2).sample()
```

The returned tuple contains the fair-filled quadratic characters at consecutive shifts of one uniform element of the least-prime field. The executable discovers a prime only by its own gated trial search. It then computes the exact field law by enumeration and Walsh inversion. These finite backends do **not** implement or benchmark the faster product-tree search and curve point-counting algorithms of the mathematical paper. The constructor relies on the stated odd-composite promise; it is not a primality validator.

The grader separately receives known reference primes and constructs literal common-T histograms with independent fair coins at every zero. Reference inputs never enter `HiddenPrimeWords`. Exact enumeration covers 18 input/shift-count cases and 1,482 gate tickets, including 538 tickets that discover the least prime and 944 that return a uniform word without accessing a field table. All mixtures agree with the independent reference. The nontrivial opening probabilities include 1/2, 1/8 and 3/8.

The field controls cover 64 even-degree/root transformations, including 16 transformations of degree four, and 69,920 pointwise inverse-map checks. They compare all 64 four-sign pattern probabilities and 69,898 cells of the conditional latent-T distributions on positive patterns. The latter are reference-law checks; the inexpensive word-only interface does not return a latent T. The suite does not grade adaptive queries, parity-only queries, or the paper's extra physical-address samplers.

Public archive inventory: `protocol.md`, `sampler.py`, `check.py`, `results.json`, this README, `author-evidence-receipt.md`, and `manifest.json`. `replay.json` is a disposable local replay, not an additional artifact.
