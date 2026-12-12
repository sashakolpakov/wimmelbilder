# Running the common-quantile residue controls

Use Python 3.9 or later with python-flint installed. The recorded run used python-flint 0.9.0. In the directory containing quantile_residues.py and check.py, run

```sh
python3 -B check.py
```

The JSON on stdout is the saved results.json. The bare sampler is available as `sample(n,m)`; an optional RNG must implement `randrange`. A certified lower bound may be supplied with `lower=P0`. A callable `factor_backend(n)` must return the actual least prime divisor. Its default is trial division. A rigorous full-factor backend returning the minimum prime realizes that backend's corresponding expected-cost bound. The finite checker deliberately uses a small-input trial backend on the rare promised branches.

The additional independent LattE program takes three arguments: the directory containing the saved shared_gap.py interface, the directory containing quantile_residues.py, and the LattE-integrale count executable. The program is in the companion native evidence directory. From the directory containing that check.py, run

```sh
python3 -B check.py /path/to/shared-gap-interface /path/to/quantile-residue-source /path/to/latte/count
```

Its stdout is the saved results.txt. The interface was published with the earlier shared-angular experiment. [Archived shared_gap.py](https://github.com/sashakolpakov/wimmelbilder/blob/322778c1f3070c708f2e36c9d77a2151a9916a8a/research/2026-12-12-145551-442053Z-hourly-8b8d492a7603/independent-directions-evidence/native/shared_gap.py).

Run check_draws.py with the same three arguments and Python environment to reproduce draw-results.json. It compares 32 complete 239-bit-native draws modulo 2^100 with a same-ticket replay that performs 69 exact counts using the grading endpoints.
