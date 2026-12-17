# Horizontal ordinate comparisons and two Jacobi eligibility tests

[Results](bielliptic-horizontal-results.md) include the formulas, bounds, protocols and timings. The graded per-input tables, modulus-only receipts and independent affine incidence census accompany the note. Run with Python 3.11+ and python-flint. Authenticate the files with `shasum -a 256 -c SHA256SUMS` first.

To regrade the supplied receipts, run the following in a scratch copy. These commands write fresh copies of the grading tables there.

```sh
python3 bielliptic-horizontal-grade.py
python3 bielliptic-horizontal-selector-grade.py
python3 bielliptic-horizontal-discriminant.py
```

To rerun the blind searches in a *separate* scratch copy, move the six existing `bielliptic-horizontal-{group}-{shard}of{shards}.jsonl` and six `bielliptic-horizontal-selector-{group}-{shard}of{shards}.jsonl` receipts aside. The programs use exclusive creation to protect sealed outputs. For each of `bielliptic-horizontal.py` and `bielliptic-horizontal-selector.py` run the three holdout shards with arguments `holdout --shard 0 --shards 3`, then shard 1 and shard 2; run the other three with arguments `hard`, `known`, `matched`. CPU times change across runs. The grading key is read only by the independent grading programs. The SHA-256 protocol digests are recorded in every live solver receipt. The original diagonal receipts and matching point generation/trajectory code are included. The four-curve product tree and its local arithmetic dependencies are the same sources used by the earlier public checkpoint.
