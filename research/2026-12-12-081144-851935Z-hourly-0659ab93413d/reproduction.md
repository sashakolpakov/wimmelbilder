# Reproducing the Legendre prefix checks

The proof cites the effective prime-distribution theorem in its first section. The finite checks test the complete local target, the all-integer square background, small prime pools, and the Fourier conventions. The tested small prime intervals are separate from the height used in the theorem.

Run with Python 3 and NumPy from this directory.

~~~sh
python3 check.py > replay.json
~~~

The exact integer and rational results and the stated error tolerances can be checked across implementations. The independent reviewer reports byte-identical output on the original Python/NumPy environment. Read protocol.md for the complete input list and independent-review.md for the reported counts.
