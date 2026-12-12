# Exact full-coordinate and interval-label sampler

This standard-library implementation accompanies `two-broad-probabilities-of-common-rank-divisor-gap-sites.md`. It is a forward sampler, not a fine-precision probability evaluator or a factoring algorithm with a new worst-case bound.

From this directory:

```sh
python3 -B check.py > replay-results.json
cmp results.json replay-results.json
python3 -B broad_sampler.py 77 --cuts 0 2965 5929 --v 10 --draws 4 --seed 12
```

Omit `--seed` for `SystemRandom`. Seeded replay is illustrative. The second command samples on the default pad `C=n=77`, so the modulus is 5929; the first bin is the integer half interval. The output contains the full `v=B/n`, its equivalent `B`, and a zero-based interval label.

Python interface:

```python
from broad_sampler import sample
v, label = sample(n, cuts, k=1, ell=0, C=None, v=None)
```

The input promises are that `n>=25` is composite and coprime to 6, and that `n*C` has the same least prime as `n`. `C=None` means `C=n`, which preserves the latter promise. `C=1` also works and is checked. The routine does not factor the input to validate these promises. It rejects an invalid range, nonunit `k`, or malformed partition. A supplied `v` may be any integer in `[0,C)`; absent `v`, it draws that coordinate uniformly. Signed binary `k,ell` are allowed, with `gcd(k,n)=1`. Cuts include 0 and `n*C` and increase strictly. The precise report is the label of `[kA+ellB]_(nC)` conditional on the chosen full second coordinate.

The fast path certifies a retained binary ticket against the uniform CDF using the proven error at most `1/isqrt(n)`. On repair it finds the least prime by ordered trial division and evaluates the finite triangular-weight grid CDF. It completes inversion with the *same* ticket. This is exact and has polynomial expected bit cost; a rare single draw can take numerical `sqrt(n)` work. No factors or factor table enter production sampling. Optional caller-owned diagnostics record branch and ticket state for grading, outside the returned probabilistic report.

`decode_first` and `decode_rectangle` only verify candidates obtained from externally supplied fine scalar means. They do not compute those means. The rectangle decoder uses the unconditioned rectangle probability, not the conditional half probability.

The protocol was saved before implementation and experiment. The frozen run checks:

- 65,028 physical floor-law atoms, 8,372 conditional CDF profiles and 4,438 `(v,W)` fibers, including repeated native powers and pads `1,n,n²`.
- 432 seeded calls (128 fast, 304 repair), 72 deliberately forced repair prefixes and four validation failures.
- 32 independent seeded tickets on the public 239-bit fixture. All use the fast branch and agree with the exact safe-coordinate half CDF `(q+1)/(2q)`. Known factors are used only by the grader. This does not benchmark numerical repair at 239 bits.
- 104 protocol-specified imperfect-mean decoder cases plus 26 supplemental direct rectangle cases at the manuscript's larger error `±1/(16n)`. The latter were present in the first executed checker but not itemized in the protocol. The power controls use `N=n^8` and errors through `N^(-5/4)`.

`results.json` retains the large ticket prefixes and all perturbed scalar numerators and denominators. The whole suite runs with exact integer and rational arithmetic, with no simulated approximate probabilities. `manifest.json` binds the code, protocol, results, README and author arithmetic receipt; the root manuscript is maintained separately.
