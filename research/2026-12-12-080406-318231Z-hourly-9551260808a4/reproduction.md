# Reproducing the single-row checks

The primary protocol, script and results in this directory test the filtered law, including agreement between raw and progression enumeration. Run from the archive directory with Python 3.

~~~sh
python3 check.py > replay.json
cmp results.json replay.json
~~~

The independent-controls directory has its own prior protocol. Its program uses Python 3 and NumPy. It tests the unfiltered reference and square-related residue classes, using full numerical Fourier transforms on small fixtures and exact finite progression sums on larger ones.

~~~sh
python3 independent-controls/check.py > controls-replay.json
~~~

Rational fields and counts are exact. Floating-point Fourier discrepancies can depend on the NumPy and FFT implementation. The independent review in that directory records precisions and results. Neither experiment attempts to estimate the unresolved identity-class signed mean on large inputs.
