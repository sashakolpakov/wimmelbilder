# Reproducing the variance calibration checks

The manuscript, mathematical reviews and two experiment directories in this checkpoint cover the odd-denominator estimator, its fitted coefficient and the endpoint table. The original nine-window study and its exact reference data are already archived. [Original two-scale study and evidence](https://github.com/sashakolpakov/wimmelbilder/tree/a87574b3b91e6b79a93f4cbab5bce193465d4d79/research/2026-12-12-064212-858488Z-hourly-c2b6904448b9)

## Exact variance comparisons

Copy `PLAN.md`, `fixtures.json` and `check.py` from `posthoc-prefix-and-kronecker` into an empty directory. Run `python3 check.py` there using Python 3.14.6. The program writes the full-period and finite-range results. The plan identifies the checks as post hoc. The receipt reproduces byte-for-byte. The JSON records elapsed times and machine metadata.

## Single-window covariance sampling

Copy `importance-sampling` to a working directory. With Python 3.14.6 and python-flint 0.9.0 installed, run `python3 sampler.py --calibrate` from that copy. It writes `results.json`. The pinned `cases.json` supplies the published reference values, so this run works without the original temporary directory. In that case the field `external_reference_present_and_checked` is false. The elapsed times also depend on the machine. The mathematical theorem permits a polynomial-time primality test. The implementation uses the FLINT primality test on the stated finite inputs.

`PLAN.md` specifies the fixtures, ten seeds and sample counts. `REVISION.md` records the implementation amendments. The predecessor and its original results are included as `sampler-v1.py` and `results-v1.json`. The current implementation uses the constrained fit with the flat tie at 2 and rounds the finite-sample guarantee upwards using exact rational arithmetic. An ordinary unseeded call uses the operating system random source. The exact comparison routines use additional arithmetic for validation.

## Moving-window sweep

In the same working copy run `python3 sweep.py --verify > fresh-sweep.json`. Compare the result with `sweep-results.json`. The check has no timestamps. `SWEEP-PLAN.md` records which endpoints were checked before this sweep was run. `python3 sweep.py --Y 256 --samples 32768 --seed 2026121456` instead emits the full fitted table for one of the three published cases.
