# Replaying the complete binomial rows

The registered run uses Python 3 and python-flint. To compare the complete output, run the following command in this directory.

```sh
python3 -B check.py | cmp - results.json
```

The function `public_gcd(n, m)` computes the norm gcd for an unfactored integer n and a supplied conductor m. For a single example, `public_gcd(32881, 7)` returns 251. The separate `ground_truth` routine uses a known prime to grade the resultant by a Frobenius calculation and a polynomial gcd in that field. The two finite bands deliberately avoid ramification. The original protocol was recorded for discussion before the census; the author subsequently authorized the three original files and this replay information for archival with the manuscript.

A separately registered supplement computes the ordinary scalar trace at three targets on eight conductors, gives a native cofactor check of each, and checks the finite-field shifted-zero lemma. Run `python3 -B scalar_check.py | cmp - scalar-results.json` for that output. Production uses Ramanujan sums; the grader uses the trace of a multiplication matrix in each known native field. The seven named files in the updated manifest are cleared for the same publication.
