# Replaying the frequency comparisons

With Python, NumPy and python-flint installed, run `python3 check.py > fresh.json` in a working copy and compare with `results.json`. The review used Python 3.14.6 and python-flint 0.9.0. The program checks the coefficients, Parseval identity and Gaussian family contributions with a prespecified absolute tolerance of 1e−10. Floating-point results can vary slightly across arithmetic libraries. The published run and the independent replay with the same environment gave identical JSON bytes.
