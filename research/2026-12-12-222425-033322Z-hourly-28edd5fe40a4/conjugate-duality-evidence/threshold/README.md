# Finite Boolean common-threshold receiver controls

Run with the Python standard library:

```sh
python3 -B check.py --transcript replay-trials.jsonl > replay-results.json
cmp results.json replay-results.json
cmp trials.jsonl replay-trials.jsonl
```

`receiver.py` contains the actual source and reader. The source accepts bare n, a public unit a, public rows (u,v), and six public modular-polynomial tables. It computes the prescribed gcd internally and exposes only a Boolean callable. The reader receives only n and that callable, binary-searches the level list, and verifies only the resulting numerical threshold by division. It never receives native factors, polynomial values or gcd values. This is an interface separation, not a claim of Python object security. The explicit polynomial-table evaluations are paid operations; no large-level contraction is implemented.

`check.py` separately owns all fixture factorizations and evaluates modular polynomials directly in the native quadratic algebras for grading. Its 84 moduli comprise the full registered exponent panel from 5,7,11,13. There are 60 uniform-unit panels and one separately marked a=1 control for each modulus. Prefix sizes 1,4,8 reuse the same eight rows. Native data in `trials.jsonl` are grader annotations, not reader inputs.

The protocol was saved before the new implementation or panel was run. Two complete runs reproduced both the aggregate JSON and all 5,124 transcript records byte-for-byte. There are 15,372 reader runs and 2,364 preliminary independent forward comparisons. All source/grader laws agree at all six cutoffs, every output is a proper divisor, and prefix thresholds are nondecreasing.

For the 5,040 uniform-unit panels at each h:

| h | Least-inert target recovered | Other verified divisor with an inert target | Verified divisor without an inert target | Nondivisor threshold | No threshold |
|---|---:|---:|---:|---:|---:|
| 1 | 1,842 | 155 | 99 | 2,305 | 639 |
| 4 | 3,924 | 20 | 4 | 62 | 1,030 |
| 8 | 4,003 | 0 | 0 | 1 | 1,036 |

There are 4,004 panels with an inert native prime and 1,036 without one. The one h=8 failure is n=3575=5^2*11*13, panel 22, a=443: all eight rows have hit a level at most 3 modulo 5, so the first common threshold is 3 and the reader correctly rejects it as a nondivisor. All failures remain in the transcript. In the separate 84 a=1 controls, h=1 has 9 incidental verified divisors, 35 rejected nondivisor thresholds and 40 absent thresholds; h=4 and h=8 have no threshold in every case.

The six coefficient files are byte copies of the already archived `research/2026-12-12-201147-739000Z-hourly-78f94865a8ca/hom-shell-evidence/public-contraction/coefficients` bundle. Their original source is [Sutherland's modular-polynomial database](https://math.mit.edu/~drew/ClassicalModPolys.html); `tables.json` binds each original URL and byte hash. The scalar symmetric recurrence follows that archive's `hecke.py`, SHA-256 `17be1c547203463ed93a4cd5fef90e156cf0c3930cf7cc673a49b9e59b3c1008`. The native grader uses a different direct quadratic-algebra evaluation.

These finite controls cover only B<=13 and small disclosed-prime fixture populations, including prime powers, repeated factors, and three- and four-prime products. They do not establish an asymptotic success probability, a public native-Hom acquisition algorithm, or a quarter-time factorization bound. No manuscript is included. This evidence inventory is public-clear for the parent-authorized archive checkpoint.
