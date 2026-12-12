# Reproducing the finite arbitrary-shift Gram checks

Run `OPENBLAS_NUM_THREADS=1 python3 check.py` with NumPy installed. The script prints JSON for comparison with `results.json`. Integer CRT and divisibility computations are exact. FFTs, Fejér harmonics and sums involving complex phases use double precision. The error budgets printed in the JSON cover analytic smoothing and the removal of unlisted harmonics. The separately reported FFT comparisons check floating-point implementations.

The original plan and the pre-comparison coverage change are retained in `protocol.md` and `implementation-note.md`.
