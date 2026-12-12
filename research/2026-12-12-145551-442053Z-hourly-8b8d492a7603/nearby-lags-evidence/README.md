# Running the nearby-multiplier sampler

Use Python 3 with python-flint installed. From this directory, run `python3 -B check.py` and compare its standard output with `results.json`. A seeded run is part of that checker.

The function `reports_on_lower_gap(n,t,reports)` in `fixed_lag.py` returns the public uniform multiplier and the joint membership bits. Each item in `reports` is an integer triple (shift, start, width). The circular interval starts at start and includes exactly width consecutive residues modulo n. The lower-address interface requires 1 ≤ t ≤ floor(sqrt(n)); the native site and its bounding divisors are hidden.

The separate function `sample_at_upper_address(n,t)` returns the full site on any 1 ≤ t < n. Its expected numerical work is proportional to 1+n/t up to bit-length factors. For reproducible controls a caller can pass a Python random generator to either function. The default uses system randomness.
