# Normalized products of twenty independently marked Hessian curves

The report is in [elliptic-twenty-normalized-results.md](elliptic-twenty-normalized-results.md). All 244 literal per-input solver outputs, the original raw comparator receipts, both protocols, inputs, an independently repeatable grade, and a grading-only factor key for the 160 fresh controls are here. The hard and historical benchmark solvers take only public integers and registered lane coordinates. Python 3.11+ and python-flint are required.

Check the saved bytes with `shasum -a 256 -c SHA256SUMS`. Use a copy of this directory to replay, since the scripts write local JSON or TSV files.

```sh
python3 elliptic-twenty-normalized.py --selftest
python3 elliptic-twenty-normalized.py --group holdout --shards 2 --shard 0
python3 elliptic-twenty-normalized.py --group holdout --shards 2 --shard 1
python3 elliptic-twenty-normalized.py --group hard
python3 elliptic-twenty-normalized.py --group known
python3 elliptic-twenty-normalized.py --group matched
python3 elliptic-twenty-normalized-grade.py
python3 elliptic-twenty-normalized-support.py
```

The two final commands also grade the supplied solver outputs directly. Exact arithmetic witnesses, local counts and section decisions reproduce; process CPU and elapsed times are per-run measurements. The packaged projective ladder and affine addition routines are the self-contained extraction used in the archived Hessian four-curve control.
